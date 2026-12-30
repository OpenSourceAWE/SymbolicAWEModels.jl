# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Shared helpers for the test suite. Not picked up automatically
# by runtests.jl (filename must start with `test_`); included
# explicitly from runtests.jl.

using Test
using SymbolicAWEModels
using SymbolicAWEModels: panel_force_slots, panel_force_eqs
using SymbolicAWEModels.ModelingToolkit: Symbolics
using Profile
using LinearAlgebra

"""
    wind_frame_force(force_b, va_b; span_b=[0,1,0]) -> (; drag, lift, side)

Signed projections of a body-frame aero force onto the wind-axis triad, the same
basis the force reconstruction uses: `drag` along the apparent wind, `lift` along
`va × span`, `side` completing the triad. Comparing these separately is what keeps
a drag error visible — `|F|` is lift-dominated, so a norm budget tight enough to
look strict still hides several percent of drag.
"""
function wind_frame_force(force_b, va_b; span_b = [0.0, 1.0, 0.0])
    drag_dir = normalize(collect(va_b))
    lift_dir = normalize(cross(drag_dir, collect(span_b)))
    side_dir = cross(lift_dir, drag_dir)
    return (; drag = dot(force_b, drag_dir),
            lift = dot(force_b, lift_dir),
            side = dot(force_b, side_dir))
end

"""
    wing_nodes(sam, wing_idx)

The indices of the structural nodes of wing `wing_idx` of the run `sam`.
"""
wing_nodes(sam, wing_idx) = [i for i in eachindex(sam.definition.points)
    if run_value(sam, :points, i, :is_wing_node) &&
       run_value(sam, :points, i, :owning_wing) == wing_idx]

"""
    pin_wing_nodes!(sam, wing_idx, pinned)

Freeze (or release) every node of wing `wing_idx` of `sam` via its definition's
`fix_static`, so a deformed shape can be held against the aero without the structure
relaxing into it; a fresh `init!` reads it, without a rebuild.
"""
function pin_wing_nodes!(sam, wing_idx, pinned::Bool = true)
    for i in wing_nodes(sam, wing_idx)
        sam.definition.points[i].fix_static = pinned
    end
    return nothing
end

"""
    wing_node_positions(sam, wing_idx)

`point index => pos_w` for every node of wing `wing_idx` of `sam`, the baseline a
deformation is applied from.
"""
wing_node_positions(sam, wing_idx) =
    Dict(i => run_value(sam, :points, i, :pos_w) for i in wing_nodes(sam, wing_idx))

"""
    deform_trailing_edge!(sam, wing_idx, base_pos, delta)

Mirror-antisymmetric deformation from `base_pos`: each station's trailing
edge moves `±delta` along the wing's body z, signed by its span station. Prescribed
twist cannot do this on a `PARTICLE_DYNAMICS` wing — there a multi-point `STATIC`
surface is an inert aero-section marker (`station_eqs.jl`) and the free
points carry the deformation.
"""
function deform_trailing_edge!(sam, wing_idx, base_pos, delta)
    normal_w = run_value(sam, :wings, wing_idx, :R_b_to_w)[:, 3]
    for (i, pos) in base_pos
        sam.points[i].pos_w = pos
    end
    body_idx = SymbolicAWEModels.wing_body(sam, wing_idx)
    for surface in sam.definition.spanwise_stations
        length(surface.points) >= 2 || continue
        trailing = surface.points[2]
        span = SymbolicAWEModels.initial_body_position(sam, body_idx,
            sam.definition.points[trailing].pos_ENU)[2]
        abs(span) < 1e-9 && continue
        pos = run_value(sam, :points, trailing, :pos_w)
        sam.points[trailing].pos_w = pos + (sign(span) * delta) * normal_w
    end
    return nothing
end

"""
    set_twist!(sam, twists)

Prescribe `twist` per station name, e.g. `(; left=0.06, right=-0.06)`.
Surfaces not named keep their value. Only meaningful for `STATIC` stations,
where the angle is held rather than integrated.
"""
function set_twist!(sam, twists)
    for (station_idx, surface) in enumerate(sam.definition.spanwise_stations)
        haskey(twists, surface.name) &&
            (sam.spanwise_stations[station_idx].twist = twists[surface.name])
    end
    return nothing
end

"""
    asymmetric_twist(delta=0.06)

Mirror-antisymmetric twist: `+delta` on the left surface, `-delta` on the right,
centre flat. Passing `-delta` gives the mirrored configuration.
"""
asymmetric_twist(delta = 0.06) =
    Dict(:left => delta, :center => 0.0, :right => -delta)

"""
    settle_aero!(sam; steps=25, dt=0.02)

Run the model forward, then take one `dt=1e-5` refresh step so the model and a VSM
reference see the same geometry. Deliberately does **not** call `init!`: the whole
point is to measure aero in a moved, deformed state, and re-initialising would
discard exactly the motion the contract is about.
"""
function settle_aero!(sam; steps::Integer = 25, dt = 0.02)
    for _ in 1:steps
        next_step!(sam; dt, vsm_interval = 1)
    end
    next_step!(sam; dt = 1e-5, vsm_interval = 1)
    return nothing
end

"""
    validate_rhs_allocs(sam; max_bytes=0, diagnose=true)

Run the ODE RHS three times (two warmups, one measured) and
`@test` that allocations are within `max_bytes`. A nonzero
count usually means a `Vector{Num}` intermediate (e.g.
`vec/scalar` or an unscalarised cross product) survived MTK
codegen as a runtime broadcast. When `diagnose=true` and
allocations exceed `max_bytes`, samples `Profile.Allocs` and
prints the top allocation sites with stack traces.
"""
function validate_rhs_allocs(
    sam; max_bytes::Integer = 0, diagnose::Bool = true)
    isnothing(sam.integrator) && error(
        "validate_rhs_allocs: integrator not initialised; " *
        "call init!(sam) first.")
    f = sam.integrator.f
    u = copy(sam.integrator.u)
    p = sam.integrator.p
    t = sam.integrator.t
    du = similar(u)
    f(du, u, p, t)
    f(du, u, p, t)
    bytes = @allocated f(du, u, p, t)
    if bytes > max_bytes && diagnose
        diagnose_rhs(f, du, u, p, t)
    end
    @test bytes <= max_bytes
    return bytes
end

"""
    validate_sysstate_roundtrip(sam; rtol=1e-10)

`@test` that this model survives a round trip through a
`SysLog` on disk: log the state, scramble the structure, load
it back, re-seed the integrator, and check `integrator.u` is
unchanged. That is the proof that everything reaching `u0` is
covered, without needing to know which fields those are — and
which they are depends on the model and on what the compiler
tears, so running this for every model the suite builds is what
covers the combinations.

Scrambling matters: without it an `update_from_sysstate!` that
restored nothing would still pass, since the run already
holds the right values. `state_vars` scrambles every field a
component can carry state in, with no `DynamicsType` filter — a
field that never reaches `u0` is invisible to the assertion
anyway, so filtering can only lose coverage. Every `SysState` column a
run quantity is held in is scrambled too, and must come back as logged.

`rtol` is not zero because bodies are logged in the body frame
and rebuilt into the principal frame, which costs a few ULP in
the quaternion/matrix conversions.
"""
function validate_sysstate_roundtrip(sam; rtol = 1e-10)
    expected = copy(sam.integrator.u)
    isempty(expected) && return nothing
    path = mktempdir()
    logger = Logger(sam, 1; precision = Float64)
    log!(logger, SysState(sam; precision = Float64))
    save_log(logger, "roundtrip", false; path)
    reloaded = load_log("roundtrip"; path)
    # No teardown: load_log mmaps the Arrow file, and Windows locks a mapped file.
    SymbolicAWEModels.set_state_vars!(sam,
        1.5 .* vec(SymbolicAWEModels.state_vars(sam)) .+ 0.25)
    columns = SymbolicAWEModels.QUANTITY_COLUMNS
    foreach(name -> getfield(sam.sysstate, name) .+= 0.25, columns)
    update_from_sysstate!(sam, reloaded.syslog[1])
    @test isempty(filter(name -> !isequal(getfield(sam.sysstate, name),
                                          getfield(reloaded.syslog[1], name)), columns))
    init!(sam; remake = false, prn = false)
    @test length(sam.integrator.u) == length(expected)
    @test isapprox(sam.integrator.u, expected; rtol)
    return nothing
end

"""
    parameter_paths(sam) -> Vector{Tuple}

The `(collection, index, quantity)` of every quantity the integrator of `sam` holds as a
parameter only a run writes.
"""
function parameter_paths(sam)
    paths = [(collection, i, quantity)
             for (collection, quantities) in pairs(SymbolicAWEModels.QUANTITIES)
             for i in eachindex(getproperty(sam.definition, collection))
             for quantity in keys(quantities)]
    return filter(paths) do path
        SymbolicAWEModels.sync_class(path) === :run &&
            !isnothing(SymbolicAWEModels.parameter_access(sam, path))
    end
end

"""
    refused_writes(write!, sam, paths) -> Vector{Tuple{Symbol, Symbol}}

The `(collection, quantity)` of each of `paths` that does not read its own value back from
the run `sam` after `write!(path, value)`.
"""
function refused_writes(write!, sam, paths)
    refused = filter(paths) do path
        value = run_value(sam, path...)
        try
            write!(path, value)
            return !isequal(run_value(sam, path...), value)
        catch
            return true
        end
    end
    return unique((collection, quantity) for (collection, _, quantity) in refused)
end

"""Whether the definition of `sam` holds the quantity at `path`."""
function definition_holds(sam, path)
    collection, i, quantity = path
    try
        SymbolicAWEModels.definition_cell(sam, Val(collection), i, Val(quantity))
        return true
    catch
        return false
    end
end

"""The value a reset of `sam` gives the parameter at `path`."""
function reset_value(sam, path)
    integrator = sam.integrator
    sam.integrator = nothing
    value = run_value(sam, path...)
    sam.integrator = integrator
    return value
end

same_value(a, b) = a === b
same_value(a::Union{Real, AbstractArray}, b::Union{Real, AbstractArray}) =
    isapprox(collect(a), collect(b); rtol=1e-9, atol=1e-9, nans=true)

"""The `(collection, quantity)` of each parameter of the run `sam` a reset would change."""
drifted_parameters(sam) = unique((collection, quantity)
    for (collection, i, quantity) in parameter_paths(sam)
    if !same_value(run_value(sam, collection, i, quantity),
                   reset_value(sam, (collection, i, quantity))))

"""
    validate_parameter_writes(sam)

Test that every parameter of the run `sam` takes its own value again and reads it back,
written to the run alone and, for those its definition holds, through the field of its
item. The definition written to is a copy, so `sam` keeps its own.
"""
function validate_parameter_writes(sam)
    paths = parameter_paths(sam)
    @test refused_writes(sam, paths) do path, value
        SymbolicAWEModels.set_run_value!(sam, path..., value)
    end == []
    design = sam.definition
    sam.definition = copy(design)
    @test refused_writes(sam, filter(path -> definition_holds(sam, path), paths)) do path,
                                                                                    value
        collection, i, quantity = path
        setproperty!(getproperty(sam, collection)[i], quantity, value)
    end == []
    sam.definition = design
    return nothing
end

"""
    test_init!(sam; max_bytes=0, diagnose=true, roundtrip=true, kwargs...)

Wrapper around `init!` for the test suite. Forwards `kwargs`
to `init!`, then runs `validate_rhs_allocs(sam; max_bytes,
diagnose)` to ensure the generated ODE RHS is allocation-
clean, `validate_parameter_writes(sam)`, and `validate_sysstate_roundtrip(sam)` unless
`roundtrip=false`. Returns the integrator (same as `init!`).
"""
function test_init!(
    sam;
    max_bytes::Integer = 0,
    diagnose::Bool = true,
    roundtrip::Bool = true,
    kwargs...)
    integ = init!(sam; kwargs...)
    validate_parameter_writes(sam)
    validate_rhs_allocs(sam; max_bytes, diagnose)
    roundtrip && validate_sysstate_roundtrip(sam)
    return integ
end

"""
    load_2plate_sys(system_name; geometry="particle_structural_geometry.yaml")
        -> (sys, set, vsm_set, transforms)

The 2plate kite's `SystemDefinition` of the structural `geometry` file, its settings,
its VSM settings and its transforms, loaded from a scratch copy of `data/2plate_kite`;
the global data path is left as it was.
"""
function load_2plate_sys(system_name; geometry = "particle_structural_geometry.yaml")
    data_path = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path)
    data_path_before = get_data_path()
    set_data_path(data_path)
    set = Settings("system.yaml")
    vsm_set = SymbolicAWEModels.VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml"); data_prefix=false)
    for wing in vsm_set.wings
        wing.geometry_file = SymbolicAWEModels.optional_project_file("aero_geometry")
    end
    sys, transforms = load_authoring(joinpath(data_path, geometry);
                                     name=system_name, set)
    set_data_path(data_path_before)
    return sys, set, vsm_set, transforms
end

"""
    scalar_equation_pairs(eq) -> Vector{Tuple}

`eq` as scalar `(left, right)` pairs, splitting an array-valued equation into one
pair per component.
"""
function scalar_equation_pairs(eq)
    left = eq.lhs
    is_array = left isa AbstractArray ||
        Symbolics.symbolic_type(left) === Symbolics.ArraySymbolic()
    is_array || return [(left, eq.rhs)]
    return collect(zip(collect(Symbolics.scalarize(left)),
                       collect(Symbolics.scalarize(eq.rhs))))
end

"""
    evaluate_panel_equations(sections, flow, coefficients, spanwise, scale,
                             chord_weight) -> NamedTuple

One panel of `panel_force_eqs` evaluated numerically. The equations are built on
numeric `sections`/`flow` and substituted forward in the order they are emitted,
so every returned quantity is the expression the model compiles rather than a
reimplementation of it. `coefficients` maps the resulting angle of attack to
`(cl, cd, cm)`, which are folded into `force` and `couple`.
"""
function evaluate_panel_equations(sections, flow, coefficients, spanwise, scale,
                                  chord_weight)
    slots = panel_force_slots(1)
    polar_symbols = [Symbolics.variable(name) for name in (:cl, :cd, :cm)]
    polars = Tuple(_ -> symbol for symbol in polar_symbols)
    values = Dict{Any, Any}()
    for equation in panel_force_eqs(slots, 1, sections, flow, polars, spanwise,
                                    scale, chord_weight, nothing),
        (left, right) in scalar_equation_pairs(equation)
        values[Symbolics.value(left)] =
            Symbolics.substitute(right, values; fold = Val(true))
    end
    readout(slot) = Symbolics.value(values[Symbolics.value(slot)])
    angle_of_attack = Float64(readout(slots.alpha[1]))
    polar_values = Dict(Symbolics.value(symbol) => value for (symbol, value) in
                        zip(polar_symbols, coefficients(angle_of_attack)))
    fold(slot) = Float64(Symbolics.value(Symbolics.substitute(
        readout(slot), polar_values; fold = Val(true))))
    triple(slot) = [Float64(readout(slot[k, 1])) for k in 1:3]
    return (; chord = Float64(readout(slots.chord[1])),
              width = Float64(readout(slots.width[1])),
              q_dyn = Float64(readout(slots.q_dyn[1])),
              alpha = angle_of_attack,
              x_airf = triple(slots.x_airf), y_airf = triple(slots.y_airf),
              z_airf = triple(slots.z_airf), v_eff = triple(slots.v_eff),
              dir_lift = triple(slots.dir_lift),
              dir_drag = triple(slots.dir_drag),
              force = [fold(slots.panel_force[k, 1]) for k in 1:3],
              couple = [fold(slots.panel_couple[k, 1]) for k in 1:3])
end

function diagnose_rhs(f, du, u, p, t)
    f(du, u, p, t)
    f(du, u, p, t)
    Profile.Allocs.clear()
    GC.enable(false)
    try
        Profile.Allocs.@profile sample_rate=1.0 f(
            du, u, p, t)
    finally
        GC.enable(true)
    end
    results = Profile.Allocs.fetch()
    n = length(results.allocs)
    if n == 0
        println(stderr,
            "[validate_rhs_allocs] Profile.Allocs sampled " *
            "no allocations on the next call — they may be " *
            "GC-triggered or already amortised. Try " *
            "increasing run count or inspect generated eqs.")
        return nothing
    end
    println(stderr,
        "\n[validate_rhs_allocs] RHS allocated. ",
        "Profile.Allocs captured ", n,
        " sample(s); top sites:")
    sorted = sort(results.allocs; by = a -> -a.size)
    seen = Set{Tuple{Any, Symbol, Int}}()
    shown = 0
    for a in sorted
        st = a.stacktrace
        top_func = isempty(st) ? :_ : st[1].func
        top_line = isempty(st) ? 0 : st[1].line
        sig = (a.type, top_func, top_line)
        sig in seen && continue
        push!(seen, sig)
        shown += 1
        shown > 8 && break
        println(stderr,
            "  [", shown, "] type=", a.type,
            "  size=", a.size, " B")
        for fr in first(st, 6)
            println(stderr, "      ",
                fr.file, ":", fr.line, "  ", fr.func)
        end
    end
    return nothing
end

"""
    dense_jacobian(f, u, p, t)

The Jacobian `f.jac` writes at `(u, p, t)`, filled into `f`'s Jacobian prototype, or a
dense matrix where it has none, and returned dense.
"""
function dense_jacobian(f, u, p, t)
    prototype = f.jac_prototype
    filled = isnothing(prototype) ? zeros(length(u), length(u)) :
             fill!(similar(prototype), 0)
    f.jac(filled, u, p, t)
    return Matrix(filled)
end

"""
    build_plate_kite(data_root)

The kps4 flat-plate kite built programmatically: three 1-point `STATIC` twist
surfaces (`main`, `right_tip`, `left_tip`) carrying one shared CL/CD polar set.
Returns `(set, sys, transforms)`.
"""
function build_plate_kite(data_root)
    data_path = joinpath(data_root, "kps4")
    cp(joinpath(dirname(@__DIR__), "data", "kps4"), data_path; force=true)
    set_data_path(data_path)
    set = Settings("system.yaml")
    set.upwind_dir = rad2deg(-pi / 2)

    particles = KiteUtils.get_particles(set.height_k, set.h_bridle,
        set.width, set.m_k)
    pos_kcu, pos_nose, pos_top = particles[2], particles[3], particles[4]
    pos_right, pos_left = particles[5], particles[6]

    kite_mass = set.mass
    k_nose = set.rel_nose_mass * kite_mass
    k_top = set.rel_top_mass * (1.0 - set.rel_nose_mass) * kite_mass
    k_side = 0.5 * (1.0 - set.rel_top_mass) * (1.0 - set.rel_nose_mass) * kite_mass
    set.mass = 0.0

    pos_map = Dict(:kcu => pos_kcu, :nose => pos_nose, :top => pos_top,
        :right => pos_right, :left => pos_left)
    bridle_l0(a, b) = norm(pos_map[b] - pos_map[a]) * 0.9975

    points = KiteGeometry.Point[
        Point(; name=:ground, pos_ENU=zeros(3), fixed=true),
        Point(; name=:kcu, pos_ENU=pos_kcu, extra_mass=set.kcu_mass),
        Point(; name=:nose, pos_ENU=pos_nose, extra_mass=k_nose),
        Point(; name=:top, pos_ENU=pos_top, extra_mass=k_top),
        Point(; name=:right, pos_ENU=pos_right, extra_mass=k_side),
        Point(; name=:left, pos_ENU=pos_left, extra_mass=k_side),
    ]
    pairs = [(:kcu, :nose), (:right, :nose), (:right, :left), (:top, :right),
             (:left, :kcu), (:right, :kcu), (:top, :left), (:left, :nose),
             (:nose, :top)]
    segments = KiteGeometry.Segment[
        KiteGeometry.line_segment(Symbol(a, :_, b), (a, b), set;
                                  rest_length=bridle_l0(a, b), diameter=0.001 * set.d_line,
                                  model=SegmentSpring())
        for (a, b) in pairs]
    tethers = [KiteGeometry.expand_tether!(points, segments, fill(nothing, length(points)),
        :main_tether, :ground, :kcu, set.segments, set;
        init=(; init_stretched_length=set.l_tethers[1]), model=KiteGeometry.NoModel(),
        segment_model=SegmentSpring())]
    winches = [Winch(; name=:winch, tethers=[:main_tether], winch_point=:ground)]

    rel_side = set.rel_side_area / 100.0
    stations = [
        SpanwiseStation(; name=:main, wing=:plate_wing, points=[:top],
            model=StationModel(; type="STATIC", moment_frac=0.0, chord=[1.0, 0.0, 0.0],
                               y_airf=[0.0, 1.0, 0.0], area=set.area,
                               twist=deg2rad(set.alpha_zero))),
        SpanwiseStation(; name=:right_tip, wing=:plate_wing, points=[:right],
            model=StationModel(; type="STATIC", moment_frac=0.0, chord=[1.0, 0.0, 0.0],
                               y_airf=[0.0, 0.0, -1.0], area=set.area * rel_side,
                               twist=deg2rad(set.alpha_ztip))),
        SpanwiseStation(; name=:left_tip, wing=:plate_wing, points=[:left],
            model=StationModel(; type="STATIC", moment_frac=0.0, chord=[1.0, 0.0, 0.0],
                               y_airf=[0.0, 0.0, 1.0], area=set.area * rel_side,
                               twist=deg2rad(set.alpha_ztip))),
    ]
    wing = KiteGeometry.Wing(; name=:plate_wing, pos_ENU=zeros(3), body=:plate_wing,
        model=WingModel(; aero_mode="AeroPlate", dynamics_type="PARTICLE_DYNAMICS",
            z_ref_points=[[:right, :left], :top], y_ref_points=[:left, :right],
            origin_idx=:kcu, drag_corr=0.93 * (1.0 - rel_side)))
    body = Body(; name=:plate_wing, pos_ENU=zeros(3), extra_mass=0.0,
                extra_inertia_KA=Matrix(Diagonal(ones(3))),
                model=BodyModel(; angular_damping=0.0))
    sys = system_definition("plate_aero_test", set; points, spanwise_stations=stations,
        segments, tethers, winches, wings=[wing], bodies=[body])
    transforms = [Transform(; name=:main_tf, elevation=deg2rad(set.elevation),
        azimuth=0.0, heading=0.0, base_pos=zeros(3), base_point=1, body=1,
        points=collect(2:length(sys.points)), bodies=[1])]
    place!(sys, transforms)
    return set, sys, transforms
end
