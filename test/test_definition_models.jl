# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_definition_models.jl - SymbolicAWEModels' own authoring YAMLs load through
# KiteGeometry, its columns read into the models it registers.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

using Test
using SymbolicAWEModels
using KiteUtils

"""The component of `components` named `name`."""
named(components, name) = only(filter(row -> row.name == Symbol(name), components))

@testset verbose = true "Definition models" begin
    kite = joinpath(dirname(@__DIR__), "data", "2plate_kite")
    set_data_path(kite)
    set = Settings("system.yaml")
    load_kite(dynamics) =
        first(load_authoring(joinpath(kite, "$(dynamics)_structural_geometry.yaml"); set))

    @testset "the $dynamics 2-plate kite reads SAM's columns" for
            (dynamics, point_type, station_type, moment_frac, damping) in
            (("particle", "DYNAMIC", "STATIC", 0.75, 50.0),
             ("rigid", "BODY_STATIC", "DYNAMIC", 0.25, 100.0))
        system = load_kite(dynamics)
        le_left = named(system.points, "le_left")
        @test le_left.model isa SymbolicAWEModels.PointModel
        @test string(SymbolicAWEModels.point_type(le_left)) == point_type
        @test le_left.model.body_frame_damping == 10.0
        @test le_left.model.world_frame_damping == 0.0
        @test le_left.area == 0.0
        @test le_left.drag_coeff == 0.0
        @test isnothing(le_left.tube)
        center = named(system.spanwise_stations, "center")
        @test center.model.type == station_type
        @test center.moment_frac == moment_frac
        @test center.damping == damping
        @test isnothing(center.model.stiffness)
        pulley = named(system.pulleys, "left")
        @test pulley.model.type == "DYNAMIC"
        @test isnothing(pulley.model.efficiency)
        @test only(system.wings).model isa SymbolicAWEModels.WingModel
        @test length(system.canopy_faces) == 2
    end

    @testset "a wing's spec is KiteGeometry's of its model" begin
        @test SymbolicAWEModels.wing_spec === SymbolicAWEModels.KiteGeometry.wing_spec
        spec = wing_spec(only(load_kite("rigid").wings).model)
        @test spec isa SymbolicAWEModels.KiteGeometry.WingSpec
        @test !spec.particle
    end

    @testset "a rigid wing weighs as the .obj mesh its settings name" begin
        mesh_dir = mktempdir()
        # a 2 m by 1 m plate 3 m up, as two triangles
        write(joinpath(mesh_dir, "plate.obj"),
              "v 0 0 3\nv 2 0 3\nv 2 1 3\nv 0 1 3\nf 1 2 3\nf 1 3 4\n")
        mesh_set = Settings("system.yaml")
        mesh_set.model = "plate.obj"
        rigid = SymbolicAWEModels.WingModel(; dynamics_type="RIGID_DYNAMICS")
        com, unit_inertia = unit_inertia_from_obj(joinpath(mesh_dir, "plate.obj"))
        @test com ≈ [1.0, 0.5, 3.0]
        @test unit_inertia ≈ [1/12 0 0; 0 4/12 0; 0 0 5/12] atol=1e-12
        set_data_path(mesh_dir)
        try
            spec = wing_spec(rigid, mesh_set)
            @test spec.com == com && spec.unit_inertia == unit_inertia
            given = SymbolicAWEModels.WingModel(; dynamics_type="RIGID_DYNAMICS",
                                                com=[0.2, 0.0, 2.0])
            @test wing_spec(given, mesh_set).com == [0.2, 0.0, 2.0]
            @test wing_spec(given, mesh_set).unit_inertia ≈ spec.unit_inertia
            particle = SymbolicAWEModels.WingModel(; dynamics_type="PARTICLE_DYNAMICS",
                                                   origin_idx=1)
            @test isnothing(wing_spec(particle, mesh_set).com)
        finally
            set_data_path(kite)
        end
        @test isnothing(wing_spec(rigid, set).unit_inertia)
    end

    @testset "a wing's aero_z_offset reads into its model" begin
        @test only(load_kite("rigid").wings).aero_z_offset == 0.0
        @test isnothing(only(load_kite("particle").wings).aero_z_offset)
    end

    @testset "a body's dynamics type reads into its model" begin
        authored = read(joinpath(kite, "rigid_structural_geometry.yaml"), String)
        file = joinpath(mktempdir(), "rigid_structural_geometry.yaml")
        write(file, authored * """
            bodies:
              headers: [name, extra_mass, pos, inertia_principal, type]
              data:
                - [hub, 1.0, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], STATIC]
            """)
        body = named(first(load_authoring(file; set)).bodies, "hub")
        @test body.model isa SymbolicAWEModels.BodyModel
        @test body.fixed
    end

    @testset "a point's damping reads as one number or one per axis" begin
        authored = read(joinpath(kite, "rigid_structural_geometry.yaml"), String)
        authored_row = "main_wing, main_transform, 0.1, 10.0, 0.0,"
        file = joinpath(mktempdir(), "rigid_structural_geometry.yaml")
        damped_row = "main_wing, main_transform, 0.1, [1, 2, 3], 4,"
        write(file, replace(authored, authored_row => damped_row; count=1))
        point = first(first(load_authoring(file; set)).points)
        @test point.model.body_frame_damping == [1.0, 2.0, 3.0]
        @test point.model.world_frame_damping === 4.0
    end

    @testset "a point's damping of two numbers is refused" begin
        points = [Point(; name=:free, pos_ENU=[0.0, 0.0, 1.0], extra_mass=1.0,
                        model=PointModel(; body_frame_damping=[1.0, 2.0]))]
        sys = system_definition("two_dampings", set; points)
        @test_throws Exception run_value(SymbolicAWEModel(nothing, sys), :points, :free,
                                         :body_frame_damping)
    end

    @testset "a tube reads into the model it names, a point into its anchor" begin
        beam(tubes) = """
            bodies:
              headers: [name, extra_mass, inertia_principal, pos, type]
              data:
                - [nodeA, 1.0, [0.01, 0.01, 0.01], [0.0, 0.0, 0.0], STATIC]
                - [nodeB, 1.0, [0.01, 0.01, 0.01], [1.0, 0.0, 0.0], DYNAMIC]
            points:
              headers: [name, pos_cad, type, body_idx, anchor_b]
              data:
                - [tip, [1.0, 0.0, 0.0], BODY_STATIC, nodeB, [0.0, 0.0, 0.0]]
            tubes:
            """ * tubes
        function load_beam(tubes)
            file = joinpath(mktempdir(), "beam.yaml")
            write(file, beam(tubes))
            return first(load_authoring(file; set))
        end
        system = load_beam("""
              headers: [name, bodies, diameter, pressure, law, model, anchor_a,
                        stiffness_axial, stiffness_shear, stiffness_torsion,
                        stiffness_bending]
              data:
                - [tube, [nodeA, nodeB], 0.1, 30000.0, breukels2011, elastic,
                   [0.5, 0.0, 0.0], 10000.0, 1500.0, 50.0, 100.0]
            """)
        tube = only(system.tubes)
        @test tube.model isa SymbolicAWEModels.ElasticTubeModel
        @test tube.stiffness_bending == 100.0
        @test tube.anchor_a == [0.5, 0.0, 0.0]
        @test only(system.points).anchor_b == zeros(3)
        @test named(system.bodies, "nodeA").fixed
        tube = only(load_beam("""
              headers: [name, bodies, diameter, pressure, law, EA, damping]
              data:
                - [tube, [nodeA, nodeB], 0.1, 30000.0, breukels2011, 10000.0, 0.05]
            """).tubes)
        @test tube.model isa SymbolicAWEModels.TimoshenkoTubeModel
        @test tube.EA == 10000.0
        @test isnothing(tube.GJ)
    end

    @testset "a point on a wing naming a tube and no body rides the tube" begin
        authored = replace(read(joinpath(kite, "rigid_structural_geometry.yaml"), String),
                           "\r\n" => "\n")
        rider_row = "    - [rider, [0.0, 0.0, 2.5], BODY_STATIC, main_wing, " *
                    "main_transform, 0.1, 10.0, 0.0, 0.0, 0.0, nothing, strut]\n"
        authored = replace(authored,
            "area, drag_coeff, body_idx]\n  data:\n" =>
            "area, drag_coeff, body_idx, tube]\n  data:\n" * rider_row; count=1)
        file = joinpath(mktempdir(), "rigid_structural_geometry.yaml")
        write(file, authored * """
            bodies:
              headers: [name, extra_mass, inertia_principal, pos, type]
              data:
                - [nodeA, 1.0, [0.01, 0.01, 0.01], [0.0, 0.0, 2.5], DYNAMIC]
                - [nodeB, 1.0, [0.01, 0.01, 0.01], [0.0, 0.5, 2.5], DYNAMIC]
            tubes:
              headers: [name, bodies, diameter, pressure, law, EA]
              data:
                - [strut, [nodeA, nodeB], 0.1, 30000.0, breukels2011, 10000.0]
            """)
        sys, _ = load_authoring(file; name="tube_rider", set)
        rider = sys.points[:rider]
        @test rider.tube == findfirst(tube -> tube.name == :strut, sys.tubes)
    end

    @testset "a segment's damping is resolved from its row and material" begin
        material = KiteGeometry.Material(; name=:line, law="linear",
            parameters=Dict{String, Any}("density" => 724.0, "youngs_modulus" => 1.0e9))
        spring_row(; columns...) = KiteGeometry.Segment(; name=:line_seg, points=(1, 2),
            rest_length=1.0, diameter=0.002, material=1,
            model=SymbolicAWEModels.SegmentSpring(; columns...))
        stiffness = KiteGeometry.unit_stiffness(material, 0.002)
        damping(set=(; rel_damping=0.1); columns...) =
            SymbolicAWEModels.segment_unit_damping(spring_row(; columns...), material, set)
        @test damping(; unit_damping=3.0) == 3.0
        @test damping(; damping_per_stiffness=0.002) == 0.002 * stiffness
        @test damping() == 0.1 * stiffness
        @test_throws "not both" damping(; unit_damping=3.0, damping_per_stiffness=0.002)
        @test_logs (:warn, r"no rel_damping") damping((; rel_damping=0.0))
        law = KiteGeometry.Material(; name=:law, law="unit_stiffness",
            parameters=Dict{String, Any}("density" => 724.0, "unit_stiffness" => identity))
        @test_throws "give `unit_damping` for a nonlinear" (
            SymbolicAWEModels.segment_unit_damping(spring_row(), law, (; rel_damping=0.1)))
    end

    @testset "a run reads a segment's compression from its row, else 0.1 and 1.0" begin
        points = [Point(; name=:a, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
                  Point(; name=:b, pos_ENU=[0.0, 0.0, 1.0], extra_mass=1.0)]
        segment(name; columns...) = KiteGeometry.line_segment(name, (:a, :b), set;
            diameter=0.002, model=SegmentSpring(; columns...))
        sys = system_definition("compression", set; points,
            segments=[segment(:plain), segment(:soft; compression_frac=0.2)])
        sam = SymbolicAWEModel(set, sys)
        @test run_value(sam, :segments, :plain, :compression_frac) == 0.1
        @test run_value(sam, :segments, :plain, :compression_damping_frac) == 1.0
        @test run_value(sam, :segments, :soft, :compression_frac) == 0.2
    end

    @testset "a definition lists the materials its segments carry, each once" begin
        points = [Point(; name=:a, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
                  Point(; name=:b, pos_ENU=[0.0, 0.0, 1.0], extra_mass=1.0)]
        line(name, unit_stiffness) = KiteGeometry.line_segment(name, (:a, :b), set;
            diameter=0.002, unit_stiffness, model=SegmentSpring())
        sys = system_definition("carried_materials", set; points,
            segments=[line(:one, 1.0e4), line(:two, 1.0e4), line(:three, 2.0e4)])
        @test [material.name for material in sys.materials] == [:one, :three]
        @test [segment.material for segment in sys.segments] == [1, 1, 2]
    end

    @testset "a run refuses a segment that gives no diameter" begin
        points = [Point(; name=:a, pos_ENU=[0.0, 0.0, 0.0], fixed=true),
                  Point(; name=:b, pos_ENU=[0.0, 0.0, 1.0], extra_mass=1.0)]
        material = KiteGeometry.Material(; name=:line, law="linear",
            parameters=Dict{String, Any}("density" => 724.0, "youngs_modulus" => 1.0e9))
        segments = [KiteGeometry.Segment(; name=:bare, points=(:a, :b), rest_length=1.0,
                                         material=:line, model=SegmentSpring())]
        sys = system_definition("no_diameter", set; points, segments,
                                materials=[material])
        @test_throws "gives no diameter" run_value(SymbolicAWEModel(set, sys), :segments,
                                                   :bare, :diameter)
    end

end
