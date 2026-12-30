# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_structure_document.jl - SystemDefinition → awesIO structure document →
# SystemDefinition, in both encodings and through a run's log, against the
# structure_schema.yml KiteGeometry ships and the golden document in test/data.
# Regenerate the golden by writing to_yaml of its system to
# data/2plate_kite_structure.yml.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry
using KiteUtils
using LinearAlgebra
using VortexStepMethod
using JSON
using JSONSchema
using YAML

"""
    two_plate_kite(set, vsm_set) -> (SystemDefinition, transforms)

The rigid-dynamics 2-plate kite from `data/2plate_kite`, the system the golden
document describes, with the transforms placing it.
"""
function two_plate_kite(set, vsm_set)
    return load_authoring(
        joinpath(get_data_path(), "rigid_structural_geometry.yaml");
        name="2plate_kite", set)
end

"""
    bodies_and_tubes(set) -> SystemDefinition

A clamped root body, a free tip body and a hub whose own mass sits off its origin,
linked by one Timoshenko tube and one elastic tube of `formulation`, with a segment
between two body-anchored points.
"""
function bodies_and_tubes(set; formulation=ForceLaws)
    # The hub's own mass sits 0.01 m along its x axis from its frame's origin at 2 m.
    hub_com_offset_b = [0.01, 0.0, 0.0]
    bodies = Body[
        Body(; name=:root, pos_ENU=[0.0, 0.0, 0.0], extra_mass=1.0,
             extra_inertia_KA=Matrix(Diagonal([0.01, 0.01, 0.01])), fixed=true),
        Body(; name=:tip, pos_ENU=[1.0, 0.0, 0.0], extra_mass=1.0,
             extra_inertia_KA=Matrix(Diagonal([0.01, 0.01, 0.01]))),
        Body(; name=:hub, pos_ENU=[2.0, 0.0, 0.0] + hub_com_offset_b, extra_mass=0.5,
             extra_inertia_KA=Matrix(Diagonal([0.02, 0.03, 0.04])),
             model=BodyModel(; com_offset_b=hub_com_offset_b))]
    points = Point[
        Point(; name=:tip_anchor, pos_ENU=[1.0, 0.0, 0.0], body=:tip),
        Point(; name=:hub_anchor, pos_ENU=[2.0, 0.0, 0.0], body=:hub)]
    segments = Segment[
        KiteGeometry.line_segment(:link, (:tip_anchor, :hub_anchor), set;
            rest_length=1.0, diameter=0.004, unit_stiffness=1000.0, density=724.0,
            model=SegmentSpring(; unit_damping=10.0, compression_frac=0.1,
                                compression_damping_frac=1.0))]
    breukels = Material(; name=:breukels2011, law="breukels2011",
        parameters=KiteGeometry.tube_law_parameters(:breukels2011))
    # A tube's anchors are from each body's frame origin.
    tubes = Tube[
        Tube(; name=:beam, bodies=(:root, :tip), diameter=0.12, pressure=3.0e4,
             material=breukels,
             model=TimoshenkoTubeModel{formulation}(; EA=1.0e4, GA=1500.0, GJ=50.0,
                 EIy=100.0, EIz=100.0, shear_coeff=0.8333, damping=0.05)),
        Tube(; name=:spring, bodies=(:tip, :hub), diameter=0.1, pressure=3.0e4,
             material=breukels,
             model=ElasticTubeModel{formulation}(; stiffness_axial=1.2e5,
                 stiffness_shear=4.0e4, stiffness_torsion=900.0, stiffness_bending=1500.0,
                 damping=0.002, anchor_a=[0.1, 0.0, 0.0], anchor_b=[-0.1, 0.0, 0.0]))]
    return system_definition("structure_document_bodies", set; points, segments,
        bodies, tubes)
end

"""
    pretensioned_tether(set; winches=Winch[]) -> SystemDefinition

A ground point and a top point on one two-segment tether whose rest length is 99 % of
its length, reeled by `winches`.
"""
function pretensioned_tether(set; winches=Winch[])
    points = Point[Point(; name=:ground, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
                   Point(; name=:top, pos_ENU=[0.0, 0.0, 10.0], extra_mass=1.0)]
    segments = Segment[]
    tethers = Tether[KiteGeometry.expand_tether!(points, segments,
        fill(nothing, length(points)), :line, :ground, :top, 2, set;
        init=(; init_stretched_length=10.0, init_stretch_frac=0.99),
        model=TetherModel(),
        segment_model=SegmentSpring(; compression_frac=0.1, compression_damping_frac=1.0))]
    return system_definition("structure_document_tether", set; points, segments,
                             tethers, winches)
end

"""
    every_model_column(set, vsm_set) -> Vector{SystemDefinition}

The 2-plate kite, a winched tether and the bodies and tubes system, with every column of
each model SymbolicAWEModels declares filled off its default in some row.
"""
function every_model_column(set, vsm_set)
    kite, _ = two_plate_kite(set, vsm_set)
    point = kite.points[1]
    point.body_frame_damping = [1.0, 2.0, 3.0]
    point.world_frame_damping = 0.5
    point.area = 0.2
    point.drag_coeff = 0.9
    point.fix_sphere = true
    point.fix_static = false
    point.anchor_b = [0.1, 0.2, 0.3]
    point.apparent_mass = 0.05
    point.ext_force_w = [1.0, 2.0, 3.0]
    point.wing_idx = 1
    segment = kite.segments[1]
    segment.unit_damping = 12.0
    segment.damping_per_stiffness = 0.003
    segment.compression_frac = 0.2
    segment.compression_damping_frac = 0.5
    station = kite.spanwise_stations[1]
    station.type = "STATIC"
    station.moment_frac = 0.3
    station.damping = 50.0
    station.stiffness = 20.0
    station.bodies = [1]
    station.flap_bodies = [1, 1]
    station.flap_points = [1, 2, 3]
    station.flap_axis = [0.0, 1.0, 0.0]
    station.chord = [1.0, 0.0, 0.0]
    station.y_airf = [0.0, 1.0, 0.0]
    station.area = 0.5
    station.twist = 0.1
    station.flap_chord_refs = [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
    wing = kite.wings[1]
    wing.model = WingModel(; (column => getfield(wing.model, column)
                              for column in fieldnames(WingModel))...,
        aero_mode="AeroDirect", angular_damping=[1.0, 150.0, 2.0], aero_scale_chord=0.9,
        aero_z_offset=0.1, principal_frame_method="Y_ROTATION",
        com=[0.0, 0.0, 0.5], unit_inertia=[[1.0, 0.0, 0.0], [0.0, 2.0, 0.0],
                                           [0.0, 0.0, 3.0]],
        drag_corr=0.95, group_points_moment=true)
    pulley = kite.pulleys[1]
    pulley.type = "STATIC"
    pulley.efficiency = 0.9
    pulley.damping = 3.0
    pulley.brake = true
    pulley.friction_epsilon = 0.2
    body = kite.bodies[1]
    body.wing = 1
    body.angular_damping = [1.0, 2.0, 3.0]
    body.world_frame_damping = 0.1
    body.body_frame_damping = 0.2
    body.fix_sphere = true
    body.fix_static = false
    body.ext_force_w = [1.0, 2.0, 3.0]
    body.ext_force_b = [4.0, 5.0, 6.0]
    body.ext_moment_b = [7.0, 8.0, 9.0]
    body.principal_frame_method = "EIGEN_DECOMP"
    body.apparent_mass = 0.3
    body.com_offset_b = [0.01, 0.0, 0.0]
    body.wind_disturb = [0.1, 0.2, 0.3]
    body.drag_frac = 0.8
    winch_model = WinchModel(; init_vel=1.5, brake=1.0, speed_controlled=true,
        friction_epsilon=3.0, coulomb_friction=10.0, viscous_coefficient=0.5,
        inertia_total=0.2,
        dynamics=CascadedLengthWinch(; v_max=2.0, position_gain=3.0, velocity_gain=4.0,
                                     friction_epsilon=3.0))
    tether = pretensioned_tether(set; winches=[Winch(; name=:reel, tethers=[:line],
                                                     winch_point=:ground,
                                                     model=winch_model)])
    tether.tethers[1].body_frame_damping = 0.4
    tubes = bodies_and_tubes(set)
    tubes.tubes[:beam].model.anchor_a = [0.05, 0.0, 0.0]
    tubes.tubes[:beam].model.anchor_b = [-0.05, 0.0, 0.0]
    return [kite, tether, tubes, bodies_and_tubes(set; formulation=StrainEnergy)]
end

"""Winch dynamics no package ships."""
mutable struct DocumentTestWinch <: AbstractWinchModel
    gain::Float64
end
DocumentTestWinch(; gain) = DocumentTestWinch(gain)

"""The model types SymbolicAWEModels registers for the rows of each block."""
const SAM_MODELS = (points=(PointModel,), segments=(SegmentSpring,),
                    tethers=(TetherModel,),
                    spanwise_stations=(StationModel,), wings=(WingModel,),
                    pulleys=(PulleyModel,), bodies=(BodyModel,), winches=(WinchModel,),
                    tubes=(TimoshenkoTubeModel, ElasticTubeModel))

"""Whether the model cell `read` is the cell `written` read back: a winch's dynamics of the
same type and fields, numbers equal to rounding, anything else equal."""
same_cell(read, written) = isequal(read, written)
same_cell(read::AbstractWinchModel, written::AbstractWinchModel) =
    typeof(read) == typeof(written) &&
    all(isequal(getfield(read, field), getfield(written, field))
        for field in fieldnames(typeof(written)))

"""World position of the centre of mass of body `body_idx` of `sam`, in its initial pose."""
com_w(sam, body_idx) = SymbolicAWEModels.origin_ENU(sam, body_idx) .+
    SymbolicAWEModels.initial_rotation(sam.definition.bodies[body_idx]) *
    run_value(sam, :bodies, body_idx, :total_com_offset_b)

"""World position of the end of tube `tube_idx` of `sam` on its body B."""
function tube_end(sam, tube_idx)
    body_idx = sam.definition.tubes[tube_idx].bodies[2]
    return SymbolicAWEModels.origin_ENU(sam, body_idx) .+
        SymbolicAWEModels.initial_rotation(sam.definition.bodies[body_idx]) *
        run_value(sam, :tubes, tube_idx, :anchor_b_b)
end

"""The `header` cells of the rows of `block` in `document`, by row name."""
function cells(document, block, header)
    table = document[block]
    column = findfirst(==(header), table["headers"])
    return Dict(row[1] => row[column] for row in table["data"])
end

"""The first VortexStepMethod object reachable through the fields of `value`, or
`nothing`."""
function reachable_vsm_object(value, seen=IdDict{Any, Nothing}())
    isbits(value) && return nothing
    haskey(seen, value) && return nothing
    seen[value] = nothing
    parentmodule(typeof(value)) == VortexStepMethod && return value
    if value isa AbstractArray || value isa AbstractDict || value isa Tuple
        for item in value
            found = reachable_vsm_object(item, seen)
            isnothing(found) || return found
        end
        return nothing
    end
    for name in fieldnames(typeof(value))
        isdefined(value, name) || continue
        found = reachable_vsm_object(getfield(value, name), seen)
        isnothing(found) || return found
    end
    return nothing
end

@testset verbose = true "Structure document" begin
    pkg_root = dirname(@__DIR__)
    set_data_path(joinpath(pkg_root, "data", "2plate_kite"))
    set = Settings("system.yaml")
    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(get_data_path(), "vsm_settings.yaml"); data_prefix=false)
    schema = Schema(YAML.load_file(joinpath(pkgdir(KiteGeometry), "src", "awesio",
                                            "structure_schema.yml")))
    golden = YAML.load_file(joinpath(@__DIR__, "data", "2plate_kite_structure.yml"))
    tmpdir = mktempdir()

    @testset "connectivity_sha hashes the preimage the schema documents" begin
        # The schema's worked example reads `3;1,2;2,3;2;1,2;1;1,2,3;`.
        @test connectivity_sha(
            (3, [(1, 2), (2, 3)]), (2, [(1, 2)]), (1, [(1, 2, 3)])) ==
            "1f9a31aca7b6d655aaae4f5de9872d3fd489f907f90316e8f33e3125b1fd18ea"
    end

    @testset "the 2plate kite writes the golden document" begin
        document = structure_document(first(two_plate_kite(set, vsm_set)))
        @test isnothing(JSONSchema.validate(schema, document))
        @test golden == document
    end

    @testset "a document holds the initial pose, not where a run moved the system" begin
        sys, transforms = two_plate_kite(set, vsm_set)
        sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
        document = structure_document(sys)
        init!(sam; prn=false)
        for _ in 1:3
            next_step!(sam)
        end
        kcu = cells(structure_document(sys), "points", "pos_ENU")["kcu"]
        @test !(kcu ≈ run_value(sam, :points, :kcu, :pos_w))
        @test structure_document(sys) == document
    end

    @testset "a point names its body, and carries its own mass and drag" begin
        document = structure_document(first(two_plate_kite(set, vsm_set)))
        @test cells(document, "points", "body")["le_left"] == "main_wing"
        @test [cells(document, "points", header)["kcu"]
               for header in ("extra_mass", "area", "drag_coeff")] == [1.0, 0.1, 1.0]
    end

    @testset "a model builds its own VSM engine" begin
        sys, _ = two_plate_kite(set, vsm_set)
        @test isnothing(reachable_vsm_object(sys))
        first_sam = SymbolicAWEModel(set, sys; vsm_set)
        second_sam = SymbolicAWEModel(set, sys; vsm_set)
        @test first_sam.aero[1].vsm_wing !== second_sam.aero[1].vsm_wing
        @test isnothing(reachable_vsm_object(sys))
    end

    @testset "a winch's friction_epsilon is written as its column" for
            sys in (first(two_plate_kite(set, vsm_set)),
            pretensioned_tether(set;
                                winches=[Winch(; name=:reel, tethers=[:line],
                                               winch_point=:ground)]))
        winch = only(sys.winches)
        winch.model.friction_epsilon = 3.0
        document = structure_document(sys)
        @test only(values(cells(document, "winches", "friction_epsilon"))) == 3.0
    end

    @testset "a winch read back keeps its row's drum over the settings'" begin
        sys = pretensioned_tether(set;
                                  winches=[Winch(; name=:reel, tethers=[:line],
                                                 winch_point=:ground)])
        winch = only(sys.winches)
        winch.gear_ratio = 2 * set.gear_ratio
        winch.drum_radius = 2 * set.drum_radius
        reread = SystemDefinition(structure_document(sys))
        @test (only(reread.winches).gear_ratio, only(reread.winches).drum_radius) ==
              (2 * set.gear_ratio, 2 * set.drum_radius)
    end

    @testset "custom winch dynamics are refused when written until registered" begin
        model = WinchModel(; dynamics=DocumentTestWinch(2.5))
        sys = pretensioned_tether(set; winches=[Winch(; name=:reel, tethers=[:line],
                                                      winch_point=:ground, model)])
        refusal = @test_throws ArgumentError structure_document(sys)
        @test occursin("register_winch_dynamics!", sprint(showerror, refusal.value))
        register_winch_dynamics!(DocumentTestWinch)
        reread = only(SystemDefinition(structure_document(sys)).winches)
        delete!(SymbolicAWEModels.WINCH_DYNAMICS, "DocumentTestWinch")
        @test reread.model.dynamics isa DocumentTestWinch
        @test reread.model.gain == 2.5
    end

    @testset "a station names the wing whose twist it carries" begin
        document = structure_document(first(two_plate_kite(set, vsm_set)))
        @test all(==("main_wing"), values(cells(document, "spanwise_stations", "wing")))
    end

    @testset "a document with wings reads back in its initial pose" begin
        sys, _ = two_plate_kite(set, vsm_set)
        reread = SystemDefinition(structure_document(sys))
        @test [point.pos_ENU for point in reread.points] ≈
              [point.pos_ENU for point in sys.points]
        wing_origin(definition) = SymbolicAWEModels.origin_ENU(
            SymbolicAWEModel(nothing, definition),
            KiteGeometry.row_index(definition.bodies, :main_wing))
        @test wing_origin(reread) ≈ wing_origin(sys)
        @test reread.bodies[:main_wing].Q_KA2ENU ≈ sys.bodies[:main_wing].Q_KA2ENU
    end

    @testset "bodies and tubes round-trip through $extension" for
            extension in (".yml", ".json")
        sys = bodies_and_tubes(set)
        document = structure_document(sys)
        @test isnothing(JSONSchema.validate(schema, document))
        path = joinpath(tmpdir, "bodies_and_tubes" * extension)
        json = extension == ".json"
        write(path, json ? to_json(sys) : to_yaml(sys))
        text = read(path, String)
        reread = json ? from_json(text) : from_yaml(text)
        @test structure_document(reread) == document
        @test reread.bodies[:root].fixed
        @test reread.tubes[:beam].bodies[1] == KiteGeometry.row_index(reread.bodies, :root)
        @test reread.tubes[:beam].model.EA ≈ 1.0e4
        @test reread.tubes[:spring].model.stiffness_axial ≈ 1.2e5
        @test reread.points[:hub_anchor].body == KiteGeometry.row_index(reread.bodies, :hub)
        sam, reread_sam = SymbolicAWEModel(nothing, sys), SymbolicAWEModel(nothing, reread)
        for name in (:tip, :hub)
            body_idx = KiteGeometry.row_index(sys.bodies, name)
            reread_idx = KiteGeometry.row_index(reread.bodies, name)
            for quantity in (:total_mass, :inertia_principal)
                @test run_value(reread_sam, :bodies, reread_idx, quantity) ≈
                      run_value(sam, :bodies, body_idx, quantity)
            end
            @test com_w(reread_sam, reread_idx) ≈ com_w(sam, body_idx)
        end
        @test tube_end(reread_sam, KiteGeometry.row_index(reread.tubes, :spring)) ≈
              tube_end(sam, KiteGeometry.row_index(sys.tubes, :spring))
    end

    @testset "a document is read in its initial pose, its tethers' rest lengths kept" begin
        sys = pretensioned_tether(set)
        @test sum(segment.rest_length for segment in sys.segments) ≈ 9.9
        document = structure_document(sys)
        reread = SystemDefinition(document)
        @test structure_document(reread) == document
        reread_sam = SymbolicAWEModel(nothing, reread)
        @test [run_value(reread_sam, :points, i, :pos_w)
               for i in eachindex(reread.points)] == [point.pos_ENU for point in sys.points]
    end

    @testset "a run's log carries the structure document of the system that ran" begin
        sys, transforms = two_plate_kite(set, vsm_set)
        sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
        init!(sam; prn=false)
        logger = Logger(sam, 3)
        state = SysState(sam)
        for step in 0:2
            step > 0 && next_step!(sam)
            update_sys_state!(state, sam)
            log!(logger, state)
        end
        save_log(logger, sys, "2plate_kite_run"; path=tmpdir)
        run_log = load_log("2plate_kite_run"; path=tmpdir)
        topology = JSON.parse(run_log.metadata["topology"])
        @test isnothing(JSONSchema.validate(schema, topology))
        @test topology["metadata"]["connectivity_sha"] ==
              golden["metadata"]["connectivity_sha"]
        @test length(run_log.syslog) == 3
    end

    @testset "every declared model column round-trips through $extension" for
            extension in (".yml", ".json")
        filled, mismatches = Set{Tuple{Symbol, Symbol}}(), []
        for sys in every_model_column(set, vsm_set)
            text = extension == ".json" ? to_json(sys) : to_yaml(sys)
            reread = extension == ".json" ? from_json(text) : from_yaml(text)
            for block in keys(SAM_MODELS)
                length(getproperty(reread, block)) == length(getproperty(sys, block)) ||
                    push!(mismatches, (block, :rows))
                for (row, reread_row) in zip(getproperty(sys, block),
                                             getproperty(reread, block))
                    M = typeof(row.model)
                    typeof(reread_row.model) == M ||
                        push!(mismatches, (block, row.name, :model, M))
                    for column in KiteGeometry.model_columns(M)
                        written = getfield(row.model, column)
                        isnothing(written) ||
                            push!(filled, (nameof(M), column))
                        same_cell(getfield(reread_row.model, column), written) ||
                            push!(mismatches, (block, row.name, column, written))
                    end
                end
            end
        end
        @test isempty(mismatches)
        declared = Set((nameof(M), column) for models in SAM_MODELS for M in models
                       for column in KiteGeometry.model_columns(M))
        @test isempty(setdiff(declared, filled))
        @test (:WinchModel, :dynamics) in declared
    end

    @testset "a material holding a Julia callable is refused by both writers" begin
        points = Point[Point(; name=:ground, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
                       Point(; name=:hang, pos_ENU=[0.0, 0.0, -1.0], extra_mass=1.0)]
        segments = Segment[KiteGeometry.line_segment(:spring, (:ground, :hang), set;
            rest_length=1.0, diameter=0.001,
            unit_stiffness=strain -> 3000.0 * strain, density=0.0,
            model=SegmentSpring(; unit_damping=1.0))]
        sys = system_definition("structure_document_callable", set; points, segments)
        @test !(only(sys.materials).parameters["unit_stiffness"] isa Real)
        for writer in (to_yaml, to_json)
            refusal = @test_throws ArgumentError writer(sys)
            @test occursin("materials row", sprint(showerror, refusal.value))
            @test occursin("cannot write", sprint(showerror, refusal.value))
        end
    end

    @testset "a wing's unit_inertia given as a matrix is written as its rows" begin
        inertia = [1.0 0.1 0.0; 0.1 2.0 0.0; 0.0 0.0 3.0]
        model = WingModel(; unit_inertia=inertia)
        @test model.unit_inertia == [[1.0, 0.1, 0.0], [0.1, 2.0, 0.0], [0.0, 0.0, 3.0]]
        @test SymbolicAWEModels.unit_inertia_tensor(model.unit_inertia) == inertia
    end

    @testset "a document whose connectivity_sha does not describe it is refused" begin
        document = structure_document(bodies_and_tubes(set))
        document["metadata"]["connectivity_sha"] = repeat("0", 64)
        @test_throws "does not describe" SystemDefinition(document)
    end

    @testset "a point's damping is per unit mass, and a document in N*s/m is refused" begin
        document = structure_document(first(two_plate_kite(set, vsm_set)))
        points = document["points"]
        columns = [findfirst(==(name), points["headers"])
                   for name in ("body_frame_damping", "world_frame_damping")]
        @test all(==("1/s"), points["units"][columns])
        points["units"][columns] .= "N*s/m"
        @test_throws "must be in 1/s" SystemDefinition(document)
    end

    @testset "a document of another major version is refused" begin
        document = structure_document(bodies_and_tubes(set))
        document["metadata"]["awesIO_version"] = "1.0.0"
        @test_throws "major version" SystemDefinition(document)
    end
end
