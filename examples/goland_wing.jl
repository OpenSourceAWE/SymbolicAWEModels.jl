# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The cantilever wing of Goland (1945), a standard flutter benchmark, as a beam wing:
# Timoshenko tubes along its elastic axis, with leading and trailing edge points on their
# bodies and a thin-airfoil polar. `flutter_boundary.jl` sweeps it, and
# `test/test_flutter.jl` holds it to the published flutter speed. The wing's data are
# Goland's as later papers tabulate them, listed in `docs/src/unsteady_aero.md`.

using LinearAlgebra
using KiteUtils: KiteUtils, Settings, get_data_path, set_data_path
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry, Point, VortexStepMethod

"""
Goland's wing: lengths [m], mass [kg/m] and pitch inertia about the centre of mass [kg m]
per unit span, the elastic axis as a fraction of the chord, the centre of mass aft of it
[m], and the bending and torsional rigidities [N m²].
"""
GOLAND_WING = (; semispan=6.096, chord=1.8288, mass=35.71, pitch_inertia=7.452,
               elastic_axis=0.33, mass_offset=0.18288, EI=9.77e6, GJ=0.987e6)

"""Rotation that puts a body's x axis along the span, world y."""
SPANWISE = [cos(π / 4), 0.0, 0.0, sin(π / 4)]

"""
    strip_wing_files(directory, span_positions, leading_x, trailing_x)

Write the settings and aero geometry of a flat, unswept wing with a section at each of
`span_positions` [m], tip first, and one panel between each pair into `directory`, and
return its VSM settings. Its polar is the thin airfoil's `cl = 2πα` without drag or moment.
"""
function strip_wing_files(directory, span_positions, leading_x, trailing_x)
    data = joinpath(pkgdir(SymbolicAWEModels), "data")
    cp(joinpath(data, "beam", "settings.yaml"), joinpath(directory, "settings.yaml");
       force=true)
    vsm_settings = joinpath(directory, "vsm_settings.yaml")
    cp(joinpath(data, "2plate_kite", "vsm_settings.yaml"), vsm_settings; force=true)
    write(joinpath(directory, "system.yaml"), """
        system:
            sim_settings: "settings.yaml"
            aero_geometry: "aero_geometry.yaml"
            vsm_settings: "vsm_settings.yaml"
        """)
    polar = join(("$angle,0.0,$(2π * deg2rad(angle)),0.0" for angle in -20:0.5:20), "\n")
    write(joinpath(directory, "polar.csv"), "alpha,Cd,Cl,Cm\n" * polar * "\n")
    sections = join(("    - [1, $leading_x, $y, 0.0, $trailing_x, $y, 0.0]"
                     for y in span_positions), "\n")
    write(joinpath(directory, "aero_geometry.yaml"), """
        wing_sections:
          headers: [airfoil_id, LE_x, LE_y, LE_z, TE_x, TE_y, TE_z]
          data:
        $sections
        wing_airfoils:
          alpha_range: [-20, 20, 0.5]
          reynolds: 1.0e6
          headers: [airfoil_id, type, info_dict]
          data:
            - [1, polars, {csv_file_path: "polar.csv"}]
        """)
    vsm_set = VortexStepMethod.VSMSettings(vsm_settings; data_prefix=false)
    vsm_wing = only(vsm_set.wings)
    vsm_wing.n_panels = length(span_positions) - 1
    vsm_wing.spanwise_panel_distribution = VortexStepMethod.BILLOWING
    vsm_wing.billowing_percentage = 0.0
    vsm_set.solver_settings.flow_curvature = true
    return vsm_set
end

"""
    goland_wing(unsteady; n_tubes=12, directory=mktempdir(), backend=KernelBackend())

The model of [`GOLAND_WING`](@ref), clamped at its root, as `n_tubes` tubes and as many
panels, flown with the [`UnsteadyAero`](@ref) `unsteady` in sea-level air without gravity.
"""
function goland_wing(unsteady; n_tubes=12, directory=mktempdir(), backend=KernelBackend())
    (; semispan, chord, mass, pitch_inertia) = GOLAND_WING
    (; elastic_axis, mass_offset, EI, GJ) = GOLAND_WING
    leading_x, trailing_x = -elastic_axis * chord, (1 - elastic_axis) * chord
    tube_length = semispan / n_tubes
    nodes = 0:n_tubes
    data_path = get_data_path()
    set_data_path(directory)
    vsm_set = strip_wing_files(directory, tube_length .* reverse(nodes), leading_x,
                               trailing_x)
    set = Settings("system.yaml")
    set.g_earth = 0.0
    set.temp_ref = 15.0

    bodies = map(nodes) do node
        share = node in (0, n_tubes) ? tube_length / 2 : tube_length
        bending_inertia = mass * share^3 / 12
        inertia = [pitch_inertia * share, bending_inertia,
                   bending_inertia + pitch_inertia * share]
        Body(; name=Symbol(:node_, node), pos_ENU=[mass_offset, node * tube_length, 0],
             Q_KA2ENU=SPANWISE, extra_mass=mass * share,
             extra_inertia_KA=Matrix(Diagonal(inertia)), fixed=node == 0,
             model=BodyModel(; com_offset_b=[0, -mass_offset, 0]))
    end
    materials = [Material(; name=:breukels2011, law="breukels2011",
                          parameters=KiteGeometry.tube_law_parameters(:breukels2011))]
    tubes = [Tube(; name=Symbol(:spar_, node), material=:breukels2011, diameter=0.1,
                  pressure=3e4, bodies=(Symbol(:node_, node - 1), Symbol(:node_, node)),
                  model=TimoshenkoTubeModel(; EA=1e9, GA=1e12, GJ, EIy=EI, EIz=100EI,
                      damping=0.0, anchor_a=zeros(3), anchor_b=zeros(3)))
             for node in 1:n_tubes]
    points = [Point(; name=Symbol(edge, node), pos_ENU=[x, node * tube_length, 0],
                    body=Symbol(:node_, node), extra_mass=0.0)
              for node in nodes for (edge, x) in ((:leading_, leading_x),
                                                  (:trailing_, trailing_x))]
    append!(points, [Point(; name, pos_ENU, fixed=true, extra_mass=0.0)
                     for (name, pos_ENU) in (:origin => [0, 0, 0], :below => [0, 0, -1],
                                             :outboard => [0, 1, 0])])
    stations = [SpanwiseStation(; name=Symbol(:station_, node), wing=:main_wing,
                    points=[Symbol(:leading_, node), Symbol(:trailing_, node)],
                    model=StationModel(; type="STATIC", moment_frac=elastic_axis))
                for node in reverse(nodes)]
    wing = KiteGeometry.Wing(; name=:main_wing, pos_ENU=zeros(3), body=:main_wing,
        model=WingModel(; dynamics_type="PARTICLE_DYNAMICS", origin_idx=:origin,
                        z_ref_points=[:below, :origin], y_ref_points=[:origin, :outboard]))
    push!(bodies, Body(; name=:main_wing, pos_ENU=zeros(3), extra_mass=0.0,
                       extra_inertia_KA=Matrix(1.0I, 3, 3)))
    definition = system_definition("goland_wing_$n_tubes", set; points, materials, bodies,
                                   tubes, spanwise_stations=stations, wings=[wing])
    sam = SymbolicAWEModel(set, definition; vsm_set, backend,
                           aero=Dict(:main_wing => ContinuousAero(; unsteady)))
    set_data_path(data_path)
    return sam
end

"""
    start_in_wind!(sam, speed)

Start the wing `sam` at rest and unloaded in wind of `speed` [m/s], without a VSM solve, so
without induced velocity: strip theory.
"""
function start_in_wind!(sam, speed)
    sam.set.v_wind = speed
    KiteUtils.init!(sam; prn=false, lin_vsm=false)
    return nothing
end

"""
    wing_modes(sam, speed; least_damping=1e-5) -> Vector{ComplexF64}

The oscillations of the wing `sam` started in wind of `speed` [m/s]
([`start_in_wind!`](@ref)), slowest first, each as its growth rate [1/s] plus `im` times its
angular frequency [rad/s]. A mode whose damping ratio is below `least_damping` either way is
one the air does not act on, such as a sideways one, and is left out.
"""
function wing_modes(sam, speed; least_damping=1e-5)
    start_in_wind!(sam, speed)
    modes = filter(eigvals(state_jacobian(sam))) do mode
        imag(mode) > 1e-6 && abs(real(mode)) > least_damping * abs(mode)
    end
    return sort(modes; by=imag)
end

"""
    flutter_point(sam, speeds; tolerance=1e-3) -> (speed, frequency)

The lowest wind speed [m/s] at which an oscillation of the wing `sam` grows, and its angular
frequency [rad/s] there ([`wing_modes`](@ref)). It scans `speeds` upwards and
bisects the first interval that turns unstable down to `tolerance` [m/s].
"""
function flutter_point(sam, speeds; tolerance=1e-3)
    grows(speed) = any(mode -> real(mode) > 0, wing_modes(sam, speed))
    above = findfirst(grows, speeds)
    isnothing(above) && error("No flutter up to $(last(speeds)) m/s.")
    above == 1 && error("Already unstable at $(first(speeds)) m/s.")
    stable, unstable = speeds[above - 1], speeds[above]
    while unstable - stable > tolerance
        middle = (stable + unstable) / 2
        grows(middle) ? (unstable = middle) : (stable = middle)
    end
    modes = wing_modes(sam, unstable)
    return unstable, imag(modes[argmax(real.(modes))])
end
