# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Live polars for AeroPressure: re-generate every panel's 2D polar from the deformed
# structure each VSM solve, instead of reading a table on a flap angle. The chordwise
# deformation reaches the aerodynamics as the shape it is, so nothing has to be
# projected onto a single hinge angle first.

using VortexStepMethod: AirfoilAero

"""
    SEARCH_ANGLES

The angles of attack [rad] every panel's polar is sampled at where no
[`circulation`](@ref) says which angle it flies at.
"""
const SEARCH_ANGLES = deg2rad.(-45.0:3.0:45.0)

"""
    LivePolarState(source, search, control_point, control_offset)

Per-wing state of the live polar path: the
[`LivePolars`](@ref VortexStepMethod.AirfoilAero.LivePolars) sources that own the base
airfoils and the fit, plus the control points each panel reads its chordwise
deformation from and where those points sat in the reference geometry.

The control points are the distinct structural points a panel's surface nodes map to
(`AeroPressure.station_point`), so they are exactly the wing nodes that already carry
that panel's load — a chord-line beam's nodes today, a membrane's nodes later. Their
current offset off the deformed chord line, minus the reference offset stored here, is
the camber increment handed to
[`deform_kulfan`](@ref VortexStepMethod.AirfoilAero.deform_kulfan).
"""
mutable struct LivePolarState
    "The polar source: base airfoils, CST basis, reference angles and network scratch."
    source::AirfoilAero.LivePolars
    "The same airfoils, sampled at [`SEARCH_ANGLES`](@ref)."
    search::AirfoilAero.LivePolars
    "Structural point indices of each spanwise station."
    control_point::Vector{Vector{Int64}}
    "Reference offset off the chord line, over chord, of every control point."
    control_offset::Vector{Vector{SimFloat}}
    "Panel each station reads its chord frame from."
    station_panel::Vector{Int64}
    "Stations bracketing each panel and how far between them it lies."
    panel_blend::Vector{Tuple{Int64, Int64, SimFloat}}
    "Camber increment per station on the CST basis stations, rewritten every refresh."
    station_deflection::Vector{Vector{SimFloat}}
    "Camber increment per panel, interpolated from the stations either side."
    deflection::Vector{Vector{SimFloat}}
    "Chord fraction of every contour node, panel by panel, at δ = 0."
    contour_x::Vector{Vector{SimFloat}}
    "Undeformed normal offset of every contour node, panel by panel, at δ = 0."
    contour_y_ref::Vector{Vector{SimFloat}}
    "Normal offset of every contour node with the deformation added, per solve."
    contour_y::Vector{Vector{SimFloat}}
    "CST shape matrix at each panel's contour fractions, built once."
    contour_shape::Vector{Matrix{SimFloat}}
    "Contour node index of each panel's leading edge, splitting upper from lower."
    leading_edge::Vector{Int64}
    "`Cp` per contour node, regenerated from the deformed shape every solve."
    contour_cp::Vector{Vector{SimFloat}}
    "Skin friction per contour node, regenerated every solve."
    contour_cf::Vector{Vector{SimFloat}}
end

"""
    chord_frame_coordinates(panel, chord_weight, pos_b) -> (fraction, offset)

Where a body-frame position sits in a panel's chord frame: along-chord fraction off the
mid leading edge and offset off the chord line, both over the panel chord. The frame is
`VortexStepMethod.panel_axes` over the panel's [`panel_corners`](@ref), which is the
frame [`loft_contour_node`](@ref) lofts the panel's contour along. `chord_weight` is the
panel's blend weight ([`corner_chord_weights`](@ref)).
"""
function chord_frame_coordinates(panel, chord_weight, pos_b)
    le_1, te_1, le_2, te_2 = panel_corners(panel)
    axes = VortexStepMethod.panel_axes(le_1, te_1, le_2, te_2, chord_weight, 1)
    offset = SVector{3}(pos_b) .- 0.5 .* (le_1 .+ le_2)
    return (dot(offset, axes.x_airf) / axes.chord,
            dot(offset, axes.z_airf) / axes.chord)
end

"""
    station_control_points(sam, wing_idx) -> Vector{Vector{Int64}}

The control points of wing `wing_idx` of `sam` grouped into the spanwise stations the
structure declares. A station already names the points of one station — its leading edge,
its trailing edge and the control points between them — so the grouping is read rather than
inferred from geometry or from the beam graph, and it holds for a wing with no beam
joints at all.

Ownership is taken from the points rather than from the station's `wing`. A station
names its leading and trailing edge as well as the control points running between them,
and the first and last of those often sit on the very same nodes, so coincident points
are kept once: they are one place on the chord, and a fit handed the same station twice
has no answer.
"""
function station_control_points(sam, wing_idx)
    points = sam.definition.points
    owned = [station.points for station in sam.definition.spanwise_stations
             if length(station.points) >= 2 &&
                all(point_wing(sam, i) == wing_idx for i in station.points)]
    return [unique(i -> round.(points[i].pos_ENU; digits = 9), group) for group in owned]
end

"""
    panel_strut_blend(mode::AeroPressure, n_stations, n_panels)
        -> Vector{Tuple{Int64, Int64, SimFloat}}

The two stations each panel lies between and how far it lies towards the second, taken
from the refined-section interpolation the loft carries rather than measured off the
panel's position. Load and deformation both read this one answer: a panel is deformed by
the points it is loaded through, so the two cannot be allowed to disagree. A panel
spans two refined sections, so it sits at the mean of their places.

A section's weight is its share of `strut[left]`, which puts it at `left + (1 - w)` in
strut units. Averaging the weights themselves only holds while both sections name the
same left strut: across a strut the two are shares of different pairs, and their mean
says nothing. A panel straddling a strut then lands on the far one.
"""
function panel_strut_blend(mode::AeroPressure, n_stations, n_panels)
    left, weight = mode.section_left_strut, mode.section_left_weight
    length(left) == n_panels + 1 || error(
        "AeroPressure: the refined-section interpolation has $(length(left)) entries " *
        "for $(n_panels + 1) sections; the loft and the mesh disagree.")
    maximum(left) <= n_stations || error(
        "AeroPressure: the loft names strut $(maximum(left)) but the wing declares " *
        "only $n_stations stations; sections and stations do not correspond.")
    place(i) = left[i] + (1 - weight[i])
    centre = [0.5 * (place(i) + place(i + 1)) for i in 1:n_panels]
    return map(centre) do c
        lo = clamp(floor(Int, c), 1, n_stations)
        (lo, min(lo + 1, n_stations), clamp(c - lo, 0.0, 1.0))
    end
end

"""
    live_polar_settings(sam, wing_idx) -> LivePolarSettings

The live-polar sampling the VSM settings of `sam` ask of wing `wing_idx`: the `airfoil:`
block of the `vsm_set` wing of the same name, or of the first wing when no name matches,
which is the single-wing case every VSM-backed kite is built as. Without a `vsm_set` the
package defaults stand.
"""
function live_polar_settings(sam, wing_idx)
    vsm_set = sam.vsm_set
    (isnothing(vsm_set) || isempty(vsm_set.wings)) &&
        return AirfoilAero.LivePolarSettings()
    name = sam.definition.wings[wing_idx].name
    match = findfirst(wing_settings -> wing_settings.name == name, vsm_set.wings)
    return AirfoilAero.LivePolarSettings(vsm_set.wings[something(match, 1)].airfoil)
end

"""
    build_live_polars!(mode::AeroPressure, sam, wing_idx;
                       settings=live_polar_settings(sam, wing_idx))

Build the [`LivePolarState`](@ref) of wing `wing_idx` of `sam` from the reference geometry:
fit each panel's undeformed Kulfan parameters off its surface contour, take the spanwise
stations the wing declares, and record where each of their control points sits in that
station's chord frame. Run after [`build_station_point_map!`](@ref), which binds each
panel to one of those same stations, and while the mesh still stands on the undeformed
structure — the offsets stored here are the zero the live deformation is measured
against.

Deformation and load read the same declared stations, so the points a panel is deformed
by are the ones it is loaded through. Measuring per station and interpolating onto the
panels is what keeps the deformation smooth across the span: a panel between two stations
has no structural points of its own, and binding it to a single station would make the
deformation a staircase.
"""
function build_live_polars!(mode::AeroPressure, sam, wing_idx;
                            settings=live_polar_settings(sam, wing_idx))
    name = sam.definition.wings[wing_idx].name
    panels = mode.vsm_aero.panels
    base = AirfoilAero.panel_kulfan_parameters(panels)
    source = AirfoilAero.LivePolars(base; settings)
    search = AirfoilAero.LivePolars(base;
        settings=AirfoilAero.LivePolarSettings(settings; offsets=SEARCH_ANGLES))
    n_panels = length(panels)
    body_idx = wing_body(sam, wing_idx)
    body_of(i) = initial_body_position(sam, body_idx, sam.definition.points[i].pos_ENU)

    control = station_control_points(sam, wing_idx)
    n_stations = length(control)
    n_stations >= 2 || error(
        "AeroPressure wing $name: live polars need at least two spanwise " *
        "stations; this wing declares $n_stations.")
    panel_blend = mode.panel_blend
    length(panel_blend) == n_panels || error(
        "AeroPressure wing $name: the station blend has $(length(panel_blend)) " *
        "entries for $n_panels panels; run build_station_point_map! first.")
    centre = [lo + weight for (lo, _, weight) in panel_blend]
    station_panel = [argmin(abs.(centre .- station_idx)) for station_idx in 1:n_stations]

    chord_weight = corner_chord_weights(mode)
    control_offset = Vector{Vector{SimFloat}}(undef, n_stations)
    for (station, group) in enumerate(control)
        panel = panels[station_panel[station]]
        weight = chord_weight[station_panel[station]]
        control_offset[station] = SimFloat[
            chord_frame_coordinates(panel, weight, body_of(i))[2]
            for i in group]
    end

    maximum(length, control) <= 2 && @warn(
        "Live polars see no chordwise deformation: every station names at most two " *
        "points, which are the chord ends the frame is built on. Add chordwise " *
        "control points to the wing, or the polars only track α and Reynolds.",
        wing=name)
    n_basis = length(source.basis.x)
    contour = [VortexStepMethod.section_surface(panel.section_aero, 0.0, 0.0)
               for panel in panels]
    contour_x = [collect(SimFloat, c[1]) for c in contour]
    contour_y() = [collect(SimFloat, c[2]) for c in contour]
    node_buffer() = [zeros(SimFloat, length(x)) for x in contour_x]
    mode.live = LivePolarState(source, search, control, control_offset,
        station_panel, panel_blend,
        [zeros(SimFloat, n_basis) for _ in 1:n_stations],
        [zeros(SimFloat, n_basis) for _ in 1:n_panels],
        contour_x, contour_y(), contour_y(),
        [AirfoilAero.contour_shape_matrix(x, source.basis.n_weights)
         for x in contour_x],
        [argmin(x) for x in contour_x], node_buffer(), node_buffer())
    return nothing
end

"""
    update_live_deflection!(mode::AeroPressure, sam, wing_idx)

Refresh every spanwise station's camber increment of wing `wing_idx` of `sam` from the
deformed structure, then interpolate those increments onto the panels. Each control point
contributes its current offset off its station's deformed chord line minus its
reference offset, placed at its current chord fraction; the chord's own rotation and
stretch are already absorbed by the frame, which the mesh rebuild took from the deformed
leading and trailing edges. What travels spanwise is the increment, not the airfoil, so
a panel between two stations keeps its own base fit. Fills `mode.live.deflection`, ready
for [`refit_live_polars!`](@ref).
"""
function update_live_deflection!(mode::AeroPressure, sam, wing_idx)
    state = mode.live::LivePolarState
    panels = mode.vsm_aero.panels
    body_idx = wing_body(sam, wing_idx)
    chord_weight = corner_chord_weights(mode)
    for station in eachindex(state.control_point)
        assigned = state.control_point[station]
        panel = panels[state.station_panel[station]]
        weight = chord_weight[state.station_panel[station]]
        fractions = Vector{SimFloat}(undef, length(assigned))
        deflections = Vector{SimFloat}(undef, length(assigned))
        for (k, i) in enumerate(assigned)
            fraction, offset = chord_frame_coordinates(panel, weight,
                                                       point_position_b(sam, body_idx, i))
            fractions[k] = fraction
            deflections[k] = offset - state.control_offset[station][k]
        end
        state.station_deflection[station] .= AirfoilAero.control_point_deflection(
            state.source.basis, fractions, deflections)
    end
    for i in eachindex(panels)
        lo, hi, blend = state.panel_blend[i]
        @. state.deflection[i] = (1 - blend) * state.station_deflection[lo] +
            blend * state.station_deflection[hi]
    end
    return nothing
end

"""
    panel_reynolds(mode) -> Vector{SimFloat}

Reynolds number of every panel of VSM aero `mode`, from the solver's air properties and
the panel's own apparent wind and chord.
"""
panel_reynolds(mode) = [mode.vsm_solver.density * norm(panel.va_vec) * panel.chord /
                        mode.vsm_solver.mu for panel in mode.vsm_aero.panels]

"""
    refit_live_polars!(mode::AeroPressure, wing_idx, alpha) -> Float64

Regenerate every panel's polar of wing `wing_idx` at the stored deformation and write it
into the panel's own table about `alpha` [rad] per panel. Reynolds is per panel from the
solver's air properties and the panel's own apparent wind and chord. Returns the
lowest NeuralFoil analysis confidence over the wing; warns once below `0.5`, which
means a deformed section has left the region the network was trained on.
"""
function refit_live_polars!(mode::AeroPressure, wing_idx, alpha)
    state = mode.live::LivePolarState
    confidence = AirfoilAero.refresh_live_polars!(state.source, mode.vsm_aero.panels,
        alpha, panel_reynolds(mode); deflection=state.deflection)
    confidence < 0.5 && @warn("Live polar off the trained shape range",
        wing=wing_idx, confidence, maxlog=1)
    return confidence
end


"""
    check_live_polar(sam, wing_idx; panel_idx=nothing) -> NamedTuple

XFoil against the live polar one panel of wing `wing_idx` of `sam` is flying, at the state
the model is in now: the panel's own deformed shape, the angle of attack its circulation
gives it and its Reynolds. `panel_idx` defaults to the panel NeuralFoil is least confident
about, which is the one worth asking about. See `AirfoilAero.compare_live_polar` for what
comes back.

The `Live polar off the trained shape range` warning says the network is extrapolating.
This says whether the extrapolation is any good, which the confidence cannot: it scores
the input shape, not the answer. One viscous solve, so it is cheap enough to call from
the REPL mid-run and far too slow to call every step.
"""
check_live_polar(sam::SymbolicAWEModel, wing_idx; panel_idx=nothing) =
    check_live_polar(sam.aero[wing_idx], sam, wing_idx; panel_idx)

check_live_polar(::AbstractAeroModel, sam, wing_idx; panel_idx=nothing) =
    error("check_live_polar: wing $wing_idx is not flying live polars.")

function check_live_polar(mode::AeroPressure, sam, wing_idx; panel_idx=nothing)
    mode.live_polars || error("check_live_polar: wing $wing_idx is not flying live polars.")
    state = mode.live::LivePolarState
    idx = isnothing(panel_idx) ? argmin(state.source.confidence) : panel_idx
    return AirfoilAero.compare_live_polar(state.source, mode.vsm_aero.panels[idx], idx,
        circulation_alpha(sam, wing_idx)[idx], panel_reynolds(mode)[idx])
end

"""
    refresh_live_pressure!(mode::AeroPressure)

Regenerate the surface traction pattern from the deformed shape at the converged angle
of attack: the contour offset by the deformation's own camber increment, `Cp` from one
batched NeuralFoil pass over every panel, and skin friction from the flat-plate closure
at each panel's own Reynolds.

This is what keeps force and placement telling the same story. The polars already make a
panel's total force follow its deformed shape; without this the pattern spreading that
force over the structure would still be the undeformed section's. Both halves matter:
`Cp` sets how hard each node is pulled, and the contour sets which way — every traction
is `-Cp·n̂` with `n̂` a finite difference of neighbouring node positions, so an
undeformed contour points the whole load the wrong way wherever the section has moved.

Run it after the solve has converged, on the shapes [`refit_live_polars!`](@ref)
evaluated. The nodes move but their assignment to structural points does not: that map
is baked into the generated equations, which is what keeps the scatter continuous when
the section deforms.
"""
function refresh_live_pressure!(mode::AeroPressure)
    state = mode.live::LivePolarState
    reynolds = panel_reynolds(mode)
    AirfoilAero.live_shape_offset!(state.contour_y, state.source, state.contour_shape)
    for i in eachindex(state.contour_y)
        state.contour_y[i] .+= state.contour_y_ref[i]
    end
    AirfoilAero.refresh_live_pressure!(state.contour_cp, state.source,
        state.contour_x, state.contour_y, state.leading_edge,
        collect(SimFloat, mode.vsm_solver.lr.alpha_dist), reynolds)
    AirfoilAero.live_surface_friction!(state.contour_cf, state.contour_x, reynolds)
    return nothing
end

"""
    surface_pattern(mode::AeroPressure, panel, panel_idx, alpha) -> (x, y, cp, cf)

The contour a panel's force is spread over and the traction pattern over it. Tabulated
polars read the section's own `(α, δ)` tables. Live polars read the same contour at
δ = 0 with the contour, `Cp` and skin friction all regenerated from the deformed shape
by [`refresh_live_pressure!`](@ref).
"""
surface_pattern(mode::AeroPressure, panel, panel_idx, alpha) =
    if mode.live_polars
        state = mode.live::LivePolarState
        (state.contour_x[panel_idx], state.contour_y[panel_idx],
         state.contour_cp[panel_idx], state.contour_cf[panel_idx])
    else
        VortexStepMethod.section_surface(panel.section_aero, alpha, panel.delta)
    end

"""
    solve_with_live_polars!(mode::AeroPressure, sam, wing_idx)

Solve wing `wing_idx` of `sam` with polars regenerated from its current shape, sampled
about the angles its [`circulation`](@ref) flies at ([`solve_about_circulation!`](@ref)).
Where it has none, or that solve fails or lands past the sampled range, the circulation
is first found on polars sampled over a wide range ([`search_circulation!`](@ref)).

A sampled polar holds its last value past either end rather than extrapolating. Warns once
where the wing still lands past the range: there a panel's polar is flat and no longer
tracks the shape. The traction pattern is regenerated from the same deformed shapes once
the solve has converged, so the forces and their placement both follow the deformation.
"""
function solve_with_live_polars!(mode::AeroPressure, sam, wing_idx)
    update_live_deflection!(mode, sam, wing_idx)
    if !solves_in_range!(mode, sam, wing_idx)
        search_circulation!(mode, sam, wing_idx)
        drift = solve_about_circulation!(mode, sam, wing_idx)
        drift > 1.0 && @warn("Live polars solved past the sampled range; those panels " *
            "are flying the last sampled value", wing=wing_idx,
            drift=round(drift; digits=2), maxlog=1)
    end
    freeze_circulation!(mode)
    refresh_live_pressure!(mode)
    return nothing
end

"""
    solve_about_circulation!(mode::AeroPressure, sam, wing_idx) -> Float64

Solve wing `wing_idx` of `sam` on polars sampled about its [`circulation_alpha`](@ref) on
the current geometry. Returns how far the solve landed from those angles, as a fraction of
the sampled range (`AirfoilAero.polar_drift`).
"""
function solve_about_circulation!(mode::AeroPressure, sam, wing_idx)
    update_influence!(mode)
    refit_live_polars!(mode, wing_idx, circulation_alpha(sam, wing_idx))
    solve_circulation!(sam, wing_idx, mode.vsm_solver, mode.vsm_aero)
    return AirfoilAero.polar_drift(mode.live.source,
        collect(SimFloat, mode.vsm_solver.lr.alpha_dist))
end

"""
    solves_in_range!(mode::AeroPressure, sam, wing_idx) -> Bool

Whether wing `wing_idx` of `sam` has a [`circulation`](@ref) and
[`solve_about_circulation!`](@ref) converges from it inside the sampled range.
"""
function solves_in_range!(mode::AeroPressure, sam, wing_idx)
    all(iszero, circulation(sam, wing_idx)) && return false
    try
        return solve_about_circulation!(mode, sam, wing_idx) <= 1.0
    catch failure
        failure isa VortexStepMethod.SolveFailure || rethrow()
        return false
    end
end

"""
    search_circulation!(mode::AeroPressure, sam, wing_idx)

Solve wing `wing_idx` of `sam` from the solver's initial distribution on polars sampled at
[`SEARCH_ANGLES`](@ref), and keep the converged [`circulation`](@ref).
"""
function search_circulation!(mode::AeroPressure, sam, wing_idx)
    state = mode.live::LivePolarState
    AirfoilAero.refresh_live_polars!(state.search, mode.vsm_aero.panels,
        zeros(SimFloat, n_vsm_panels(mode)), panel_reynolds(mode);
        deflection=state.deflection)
    safe_vsm_solve!(mode.vsm_solver, mode.vsm_aero, nothing)
    circulation(sam, wing_idx) .= mode.vsm_solver.sol.gamma_distribution
    return nothing
end

"""
    restore_live_shape!(mode::AeroPressure, sam, wing_idx)

Re-derive every panel's deformed airfoil of wing `wing_idx` of `sam` from a replayed log
frame, so the shape a plot draws is the one that frame's structure gives rather than the
one the last live solve left on the panels. Only the shape is rebuilt: a replayed frame
is never solved, so its polars would say nothing and the network pass they cost would
buy nothing. No-op unless the wing is actually on live polars.
"""
function restore_live_shape!(mode::AeroPressure, sam, wing_idx)
    mode.live_polars || return nothing
    state = mode.live
    isnothing(state) && return nothing
    update_live_deflection!(mode, sam, wing_idx)
    AirfoilAero.apply_live_shapes!(state.source, mode.vsm_aero.panels;
                                   deflection=state.deflection)
    return nothing
end
