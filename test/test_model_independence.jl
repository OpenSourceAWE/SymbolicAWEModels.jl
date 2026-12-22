# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Two models built on one definition, with one settings object, change neither each
# other nor what they were built from.

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry
using KiteUtils

@testset "Two models on one definition keep to themselves" begin
    data_path = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path)
    set_data_path(data_path)
    set = Settings("system.yaml")
    physical_model = set.physical_model

    points = [Point(; name=:ground, pos_ENU=zeros(3), fixed=true),
              Point(; name=:kite, pos_ENU=[0.0, 0.0, 10.0], extra_mass=1.0)]
    segments = [KiteGeometry.line_segment(:line, (:ground, :kite), set;
                    diameter=0.004, unit_stiffness=1e4, model=SegmentSpring())]
    tethers = [Tether(; name=:tether, segments=[:line], init_stretched_length=10.0)]
    winches = [Winch(; name=:winch, tethers=[:tether], winch_point=:ground)]
    sys = system_definition("model_independence", set; points, segments,
                            tethers, winches)
    transforms = [Transform(; name=:tf, elevation=deg2rad(80), azimuth=0.0, heading=0.0,
                            base_pos=zeros(3), base_point=1, rot_point=[2 => 1.0],
                            points=[2])]

    @testset "a definition keeps a winch's drum as authored" begin
        @test isnothing(sys.winches[:winch].gear_ratio)
        @test isnothing(sys.winches[:winch].drum_radius)
    end

    other_set = Settings("system.yaml")
    other_set.gear_ratio = 2 * set.gear_ratio
    other_set.drum_radius = 3 * set.drum_radius
    sam_a = SymbolicAWEModel(set, sys; transforms)
    sam_b = SymbolicAWEModel(set, sys; transforms)
    sam_c = SymbolicAWEModel(other_set, sys; transforms)

    @testset "building a model leaves its settings as they were" begin
        @test set.physical_model == physical_model
    end

    @testset "a model's transforms are its own" begin
        sam_a.transforms[:tf].elevation = deg2rad(40)
        sam_a.transforms[:tf].base_pos .= [1.0, 2.0, 0.0]
        @test sam_b.transforms[:tf].elevation == deg2rad(80)
        @test sam_b.transforms[:tf].base_pos == zeros(3)
        @test transforms[1].elevation == deg2rad(80)
        @test transforms[1].base_pos == zeros(3)
    end

    @testset "placing a model moves neither the definition nor another model" begin
        design_pos = copy(sys.points[:kite].pos_ENU)
        design_rest = sys.segments[:line].rest_length
        kite_pos(sam) = run_value(sam, :points, :kite, :pos_w)
        function elevation(sam)
            from_base = kite_pos(sam) - run_value(sam, :points, :ground, :pos_w)
            return atan(from_base[3], hypot(from_base[1], from_base[2]))
        end
        sam_b.transforms[:tf].elevation = deg2rad(30)
        place!(sam_a)
        place!(sam_b)
        @test sys.points[:kite].pos_ENU == design_pos
        @test sys.segments[:line].rest_length == design_rest
        @test elevation(sam_a) ≈ deg2rad(40) atol=1e-9
        @test elevation(sam_b) ≈ deg2rad(30) atol=1e-9
        @test sam_a.definition.points[:kite].pos_ENU ≈ kite_pos(sam_a)
        @test kite_pos(SymbolicAWEModel(set, sys; transforms)) == design_pos
    end

    @testset "a model column written on one model's row reaches only that run" begin
        damping(sam) = run_value(sam, :segments, :line, :unit_damping)
        function stepped_velocity(sam)
            init!(sam; prn=false)
            next_step!(sam; dt=0.01)
            return run_value(sam, :points, :kite, :vel_w)
        end
        other = SymbolicAWEModel(set, sys; transforms)
        velocity = stepped_velocity(SymbolicAWEModel(set, sys; transforms))
        sam_a.definition.segments[:line].unit_damping = 50.0
        @test isnothing(sys.segments[:line].unit_damping)
        @test isnothing(other.definition.segments[:line].unit_damping)
        stepped_velocity(sam_a)
        @test damping(sam_a) == 50.0
        @test stepped_velocity(other) == velocity
        @test damping(other) != 50.0
    end

    @testset "a winch's drum follows each model's settings" begin
        drum(sam) = (run_value(sam, :winches, :winch, :gear_ratio),
                     run_value(sam, :winches, :winch, :drum_radius))
        @test drum(sam_a) == (set.gear_ratio, set.drum_radius)
        @test drum(sam_c) == (other_set.gear_ratio, other_set.drum_radius)
    end

    @testset "a winch's dynamics are each model's own" begin
        epsilon(sys) = sys.winches[:winch].model.dynamics.friction_epsilon
        design_epsilon = epsilon(sys)
        sam_a.definition.winches[:winch].model.dynamics.friction_epsilon = 1.5
        @test epsilon(sam_a.definition) == 1.5
        @test epsilon(sam_b.definition) == design_epsilon
        @test epsilon(sys) == design_epsilon
    end

    @testset "replaying a log into one model leaves the shared ground wind alone" begin
        wind_set = Settings("system.yaml")
        wind_set.use_wind_vec = true
        wind_set.wind_vec = [3.0, 1.0, 0.0]
        replayed = SymbolicAWEModel(wind_set, sys; transforms)
        bystander = SymbolicAWEModel(wind_set, sys; transforms)
        logged = SysState(replayed; precision=Float64)
        logged.v_wind_gnd .= [12.0, -4.0, 0.0]
        update_from_sysstate!(replayed, logged)
        @test wind_set.wind_vec == [3.0, 1.0, 0.0]
        @test SysState(bystander; precision=Float64).v_wind_gnd == [3.0, 1.0, 0.0]
    end

    @testset "a wing's mass follows each model's settings" begin
        wing_points = [Point(; name=:left, pos_ENU=[0.0, 1.0, 10.0], body=:wing),
                       Point(; name=:right, pos_ENU=[0.0, -1.0, 10.0], body=:wing)]
        bodies = [Body(; name=:wing, pos_ENU=[0.0, 0.0, 10.0], extra_mass=0.0,
                       extra_inertia_KA=zeros(3, 3))]
        wings = [KiteGeometry.Wing(; name=:wing, pos_ENU=zeros(3), body=:wing,
                      model=WingModel(; aero_mode="AeroNone"))]
        wing_set, heavy_set = Settings("system.yaml"), Settings("system.yaml")
        wing_set.mass, heavy_set.mass = 4.0, 8.0
        wing_sys = system_definition("model_independence_wing", wing_set;
                                     points=wing_points, bodies, wings)
        @test isnothing(wing_points[1].extra_mass)
        @test isnothing(wing_sys.points[:left].extra_mass)
        point_mass(sam) = run_value(sam, :points, :left, :extra_mass)
        @test point_mass(SymbolicAWEModel(wing_set, wing_sys)) == 2.0
        @test point_mass(SymbolicAWEModel(heavy_set, wing_sys)) == 4.0
    end
end
nothing
