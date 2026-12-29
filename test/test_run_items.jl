# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The items of a model: a field set on one reaches its run and its definition, or neither.

using Test
using LinearAlgebra
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry, Parameter, RowValue, parameter_access
using KiteUtils

@isdefined(test_init!) || include("util.jl")

"""A model with an item of every kind but wings and stations: a winched and a free tether, a
rope over a pulley, a free spring, and two bodies joined by a tube with a point on each and
by a tube that takes its rigidities from its material."""
function every_item_model(set)
    points = [Point(; name=:ground, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
              Point(; name=:kite, pos_ENU=[0.0, 0.0, 20.0], extra_mass=1.0),
              Point(; name=:left, pos_ENU=[-2.0, 0.0, 22.0], fixed=true),
              Point(; name=:right, pos_ENU=[2.0, 0.0, 22.0], fixed=true),
              Point(; name=:hang, pos_ENU=[4.0, 0.0, 18.0], extra_mass=0.5),
              Point(; name=:rider, pos_ENU=[10.0, 1.0, 10.0], body=:root, extra_mass=0.2),
              Point(; name=:on_tube, pos_ENU=[10.5, 0.1, 10.0], tube=:tube, extra_mass=0.1)]
    line(name, ends; model=SegmentSpring(; unit_damping=50.0)) =
        KiteGeometry.line_segment(name, ends, set; diameter=0.004, unit_stiffness=1e4,
                                  model)
    segments = [line(:main, (:ground, :kite)),
                line(:left_leg, (:kite, :left)), line(:right_leg, (:kite, :right)),
                line(:spring, (:right, :hang);
                     model=SegmentSpring(; damping_per_stiffness=0.01)),
                line(:bridle, (:rider, :left))]
    foreach(segment -> segment.material = segments[1].material, segments)
    inertia = Matrix(Diagonal([0.1, 0.2, 0.3]))
    bodies = [Body(; name=:root, pos_ENU=[10.0, 0.0, 10.0], extra_mass=1.0,
                   extra_inertia_KA=inertia),
              Body(; name=:tip, pos_ENU=[11.0, 0.0, 10.0], extra_mass=1.0,
                   extra_inertia_KA=inertia)]
    tubes = [Tube(; name=:tube, bodies=(:root, :tip),
                  model=TimoshenkoTubeModel(; EA=1e4, GA=1e3, GJ=50.0, EIy=100.0,
                                            EIz=100.0)),
             Tube(; name=:inflated, bodies=(:root, :tip), diameter=0.1, pressure=3e4,
                  material=KiteGeometry.Material(; name=:breukels2011, law="breukels2011",
                      parameters=KiteGeometry.tube_law_parameters(:breukels2011)))]
    pulleys = [Pulley(; name=:pulley, segments=(:left_leg, :right_leg),
                      model=PulleyModel(; type="DYNAMIC"))]
    tethers = [Tether(; name=:tether, segments=[:main], init_stretched_length=20.0)]
    winches = [Winch(; name=:winch, tethers=[:tether], winch_point=:ground)]
    sys = system_definition("run_items", set; points, segments, bodies, tubes, pulleys,
                            tethers, winches)
    return SymbolicAWEModel(set, sys)
end

"""A value of the same kind as `value`, but another one."""
other_value(value::Real, quantity) =
    quantity in (:fix_static, :fix_sphere, :speed_controlled, :brake,
                 :group_points_moment) ? value != 1 : 1.1 * value + 0.01
other_value(value::AbstractArray, quantity) = 1.1 .* value .+ 0.01 .* (size(value, 2) == 1)

"""Reset the run of `sam` without looking its compiled model up again."""
reset!(sam) = SymbolicAWEModels.reinit!(sam, sam.integrator; prn=false)

"""The `(collection, i, quantity)` of each field of an item of the run `sam` that takes a
value."""
function settable_fields(sam)
    return [(collection, i, quantity)
            for (collection, table) in pairs(SymbolicAWEModels.QUANTITIES)
            for (quantity, spec) in pairs(table)
            if spec isa Union{Parameter, RowValue}
            for i in eachindex(getproperty(sam, collection))
            if definition_holds(sam, (collection, i, quantity)) &&
                !(spec isa Parameter &&
                  isnothing(parameter_access(sam, (collection, i, quantity))))]
end

"""
    validate_field_writes(sam)

Test that each field of each item of the run `sam` that takes a value reads it back, leaves
the run with the parameters a reset would give it, and keeps its compiled model.
"""
function validate_field_writes(sam)
    model_key() = SymbolicAWEModels.model_key(sam; sparse=false, analytic_jacobian=false)
    key = model_key()
    misread, drifted, rekeyed = [], [], []
    fields = settable_fields(sam)
    column(path) = (first(path), last(path))
    for (collection, quantity) in unique(column.(fields))
        for path in filter(path -> column(path) == (collection, quantity), fields)
            item = getproperty(sam, collection)[path[2]]
            value = other_value(getproperty(item, quantity), quantity)
            setproperty!(item, quantity, value)
            same_value(getproperty(item, quantity), value) || push!(misread, path)
        end
        # A rope's mass reaches a body at a reset.
        quantity in (:sum_len, :rest_length) && reset!(sam)
        isempty(drifted_parameters(sam)) || push!(drifted, (collection, quantity))
        model_key() == key || push!(rekeyed, (collection, quantity))
    end
    @test misread == []
    @test drifted == []
    @test rekeyed == []
end

"""
    validate_write_backs(sam)

Test that giving each field of each item of the run `sam` the value it already reads leaves
every value of the run as it was.
"""
function validate_write_backs(sam)
    fields = settable_fields(sam)
    values = union(fields, parameter_paths(sam))
    read_all() = [run_value(sam, path...) for path in values]
    held = read_all()
    moved = []
    for (collection, i, quantity) in fields
        value = run_value(sam, collection, i, quantity)
        setproperty!(getproperty(sam, collection)[i], quantity, value)
        all(splat(same_value), zip(read_all(), held)) ||
            push!(moved, (collection, i, quantity))
    end
    @test moved == []
end

"""The 2-plate kite of `geometry` whose wing carries no mass of its own, so that its nodes
share a kite mass of 3 kg."""
function shared_mass_kite(name, geometry)
    sys, set, vsm_set, transforms = load_2plate_sys(name; geometry)
    set.mass = 3.0
    foreach(point -> point.extra_mass = nothing, sys.points)
    return SymbolicAWEModel(set, sys; transforms, vsm_set)
end

@testset "Fields of a model's items" begin
    data_path_before = get_data_path()
    data_path = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path)
    set_data_path(data_path)
    set = Settings("system.yaml")
    sam = every_item_model(set)

    @testset "before init! a field is the definition's, and reaches the run" begin
        sam.segments[:spring].compression_frac = 0.3
        @test sam.definition.segments[:spring].compression_frac == 0.3
        @test sam.segments[:spring].compression_frac == 0.3
        test_init!(sam; prn=false)
        @test sam.segments[:spring].compression_frac == 0.3
    end

    @testset "items are found by index and name" begin
        @test length(sam.points) == length(sam.definition.points)
        @test sam.points[:kite] === sam.points["kite"] === sam.points[2]
        @test sam.points[:kite].pos_w == run_value(sam, :points, :kite, :pos_w)
        @test repr(sam.points[:kite]) == "run_items.points[:kite]"
        @test :unit_stiffness in propertynames(sam.segments[1])
        @test_throws "no quantity" sam.points[1].nonsense
        @test_throws "Cannot replace" sam.points = sam.points
    end

    @testset "a stiffness set mid-run acts at once and outlasts a reset" begin
        spring = sam.segments[:spring]
        shared = sam.segments[:bridle].unit_stiffness
        spring.unit_stiffness = 5e4
        @test spring.unit_stiffness == 5e4
        @test spring.unit_damping ≈ 0.01 * 5e4
        next_step!(sam; dt=0.01, vsm_interval=0)
        strain = spring.len / spring.rest_length - 1
        velocity = sam.points[:hang].vel_w - sam.points[:right].vel_w
        along = normalize(sam.points[:hang].pos_w - sam.points[:right].pos_w)
        damping = spring.unit_damping / spring.rest_length * dot(velocity, along)
        @test spring.force ≈ 5e4 * strain + damping rtol = 1e-6
        reset!(sam)
        @test spring.unit_stiffness == 5e4
        # The material the segment shared is still the others'.
        @test sam.segments[:bridle].unit_stiffness == shared
    end

    @testset "every field set leaves the run as a reset would, and its compiled model" begin
        validate_write_backs(sam)
        validate_field_writes(sam)
        wing_sam = shared_mass_kite("run_items_wing", "rigid_structural_geometry.yaml")
        test_init!(wing_sam; prn=false)
        validate_write_backs(wing_sam)
        validate_field_writes(wing_sam)
    end

    @testset "one mass set keeps the other nodes' shares of the kite mass: $geometry" for
            geometry in ("rigid_structural_geometry.yaml",
                         "particle_structural_geometry.yaml")
        masses(kite) = [point.extra_mass for point in kite.points]
        fresh() = shared_mass_kite("run_items_shares", geometry)
        shares = masses(fresh())
        node = findfirst(>(0), shares)
        @test sum(shares) ≈ 3.0
        for mass in (shares[node], 2.0, 0.0)
            kite = fresh()
            total = kite.bodies[1].total_mass
            kite.points[node].extra_mass = mass
            @test masses(kite) == [i == node ? mass : shares[i] for i in eachindex(shares)]
            @test kite.bodies[1].total_mass ≈ total + mass - shares[node]
        end

        # With no mass left on the wing, its nodes would share the kite mass again.
        kite = fresh()
        others = filter(i -> i != node && shares[i] > 0, eachindex(shares))
        foreach(i -> kite.points[i].extra_mass = 0.0, others)
        held = masses(kite)
        @test_throws "share the settings' kite mass" kite.points[node].extra_mass = 0.0
        @test masses(kite) == held
    end

    @testset "a rigid wing's own mass adds to its nodes' shares of the kite mass" begin
        kite = shared_mass_kite("run_items_shares", "rigid_structural_geometry.yaml")
        total = kite.bodies[1].total_mass
        kite.bodies[1].extra_mass = 1.5
        @test kite.bodies[1].total_mass ≈ total + 1.5
    end

    @testset "a rope is never set shorter than the run has on its first side" begin
        pulley = sam.pulleys[:pulley]
        pulley.len = 0.9 * pulley.sum_len
        @test_throws "leaves none" pulley.sum_len = 0.8 * pulley.sum_len
        pulley.sum_len = 0.95 * pulley.sum_len
        @test sam.segments[:right_leg].rest_length > 0
    end

    @testset "state is the run's alone" begin
        design = copy(sam.definition.points[:kite].pos_ENU)
        sam.points[:kite].pos_w = [0.5, 0.0, 19.0]
        sam.tethers[:tether].len = 19.5
        @test sam.definition.points[:kite].pos_ENU == design
        reset!(sam)
        @test sam.points[:kite].pos_w ≈ [0.5, 0.0, 19.0]
        @test sam.segments[:main].rest_length ≈ 19.5
    end

    @testset "a refused write changes neither the run nor the definition" begin
        function refused(set!, item, quantity, message)
            design = SymbolicAWEModels.KiteGeometry.to_yaml(sam.definition)
            held = getproperty(item, quantity)
            @test_throws message set!(item)
            @test isequal(getproperty(item, quantity), held)
            @test SymbolicAWEModels.KiteGeometry.to_yaml(sam.definition) == design
        end
        refused(item -> (item.unit_stiffness = strain -> 1e4 * strain),
                sam.segments[:spring], :unit_stiffness, "a number and a law")
        refused(item -> (item.unit_stiffness = nothing), sam.segments[:spring],
                :unit_stiffness, "give unit_stiffness a value")
        refused(item -> (item.force = 10.0), sam.segments[:spring], :force,
                "each step computes force")
        refused(item -> (item.rest_length = 10.0), sam.segments[:main], :rest_length,
                "set the tether's len")
        refused(item -> (item.rest_length = 1.0), sam.segments[:left_leg], :rest_length,
                "set the pulley's len or sum_len")
        refused(item -> (item.sum_len = 0.1), sam.pulleys[:pulley], :sum_len, "leaves none")
        refused(item -> (item.total_mass = 2.0), sam.bodies[:root], :total_mass,
                "follows from the rest")
        refused(item -> (item.ext_force_w = [1.0, 2.0]), sam.bodies[:root], :ext_force_w,
                "takes a value of size")
        refused(item -> (item.ext_force_w .= 1.0), sam.bodies[:root], :ext_force_w,
                "setindex!")
    end

    @testset "an array set on two items is neither's to share" begin
        force = [1.0, 2.0, 3.0]
        foreach(body -> body.ext_force_w = force, sam.bodies)
        force .= 0.0
        reset!(sam)
        @test all(body -> body.ext_force_w == [1.0, 2.0, 3.0], sam.bodies)
    end

    @testset "a torque set every step does not allocate" begin
        set_torque!(sam, torque) = (sam.winches[1].set_value = torque; nothing)
        set_torque!(sam, -1.0)
        @test @allocated(set_torque!(sam, -2.0)) == 0
        @test sam.winches[:winch].set_value == -2.0
    end
    set_data_path(data_path_before)
end
nothing
