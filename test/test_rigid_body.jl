# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_rigid_body.jl - Standalone Body component tests.
#
# A Body shares the 6-DOF generator (rigid_body_eqs!) with rigid wings but
# carries no aero/tether/transform machinery. Tests:
# 1. Free fall: translational acc = g, no spurious rotation.
# 2. Spin-up under applied body-frame moment: α = τ / I.
# 3. COM-offset body-frame output: com_w = pos_w + R_b_to_w * com_offset_b.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, KiteGeometry
using KiteUtils
using LinearAlgebra

SETTINGS_YAML = """
system:
    log_file: "data/rigid_body_test"
    g_earth: 9.81
solver:
    solver: "FBDF"
    abs_tol: 0.0001
    rel_tol: 0.0001
kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "rigid_body_test"
    mass: 0.0
tether:
    cd_tether: 0.958
    unit_damping: 0.0
    unit_stiffness: 0.0
    rho_tether: 724.0
    e_tether: 5.5e10
winch:
    winch_model: "TorqueControlledMachine"
    drum_radius: 0.110
    gear_ratio: 1.0
    inertia_total: 0.024
    f_coulomb: 122.0
    c_vf: 30.6
environment:
    rho_0: 1.225
    v_wind: 0.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [0.0, 0.0, 0.0]
    profile_law: 0
"""

@testset "Body component" begin
    pkg_root = dirname(@__DIR__)
    src_data_path = joinpath(pkg_root, "data", "2plate_kite")
    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(src_data_path, data_path; force=true)
    write(joinpath(data_path, "settings.yaml"), SETTINGS_YAML)
    write(joinpath(data_path, "system.yaml"),
        "system:\n  sim_settings: settings.yaml\n")
    set_data_path(data_path)
    set = Settings("system.yaml")

    inertia = [0.1, 0.2, 0.3]
    body = Body(; name=:body1, pos_ENU=[0.0, 0.0, 10.0], extra_mass=2.0,
                extra_inertia_KA=Matrix(Diagonal(inertia)))
    sys = system_definition("rigid_body_test", set; bodies=[body])

    @testset "Model setup" begin
        @test length(sys.bodies) == 1
        @test sys.bodies[:body1].extra_mass ≈ 2.0
    end

    sam = SymbolicAWEModel(set, sys)
    test_init!(sam)

    @testset "Free fall acceleration = g" begin
        rb(quantity) = run_value(sam, :bodies, :body1, quantity)
        dt = 0.01
        for _ in 1:5
            next_step!(sam; dt, vsm_interval=0)
        end
        vel_before = rb(:vel_w)
        t_before = sam.integrator.t
        for _ in 1:10
            next_step!(sam; dt, vsm_interval=0)
        end
        elapsed = sam.integrator.t - t_before
        acc = (rb(:vel_w) - vel_before) / elapsed
        @test acc[3] ≈ -9.81 atol=0.1
        @test abs(acc[1]) < 0.1
        @test abs(acc[2]) < 0.1
        @test norm(rb(:ω_b)) < 1e-6   # no spurious rotation
    end

    @testset "Spin-up under applied moment" begin
        rb(quantity) = run_value(sam, :bodies, :body1, quantity)
        sam.definition.bodies[:body1].Q_KA2ENU = [1.0, 0.0, 0.0, 0.0]
        sam.definition.bodies[:body1].pos_ENU = [0.0, 0.0, 10.0]
        set_run_value!(sam, :bodies, :body1, :vel_w, zeros(3))
        set_run_value!(sam, :bodies, :body1, :ω_b, zeros(3))
        torque = 0.05
        place!(sam; reset_vel=false)
        test_init!(sam; prn=false)
        set_run_value!(sam, :bodies, :body1, :ext_moment_b, [torque, 0.0, 0.0])

        dt = 0.005
        t_before = sam.integrator.t
        ω_before = rb(:ω_b)
        for _ in 1:20
            next_step!(sam; dt, vsm_interval=0)
        end
        elapsed = sam.integrator.t - t_before
        α_measured = (rb(:ω_b)[1] - ω_before[1]) / elapsed
        @test α_measured ≈ torque / inertia[1] atol=0.02
        @test abs(rb(:ω_b)[2]) < 1e-3
        @test abs(rb(:ω_b)[3]) < 1e-3
        set_run_value!(sam, :bodies, :body1, :ext_moment_b, zeros(3))
    end

    @testset "COM-offset body-frame output" begin
        offset = [0.5, 0.0, 0.0]
        # identity orientation: the own-mass centre lies `offset` from the origin
        body2 = Body(; name=:body2, pos_ENU=[1.0, 2.0, 5.0] + offset, extra_mass=1.0,
                     extra_inertia_KA=Matrix(Diagonal(inertia)),
                     model=BodyModel(; com_offset_b=offset))
        sys2 = system_definition("rigid_body_test", set; bodies=[body2])
        sam2 = SymbolicAWEModel(set, sys2)
        test_init!(sam2)
        rb(quantity) = run_value(sam2, :bodies, :body2, quantity)
        @test rb(:com_w) ≈ [1.5, 2.0, 5.0] atol=1e-6
        t_before = sam2.integrator.t
        for _ in 1:10
            next_step!(sam2; dt=0.01, vsm_interval=0)
        end
        fall = 9.81 * (sam2.integrator.t - t_before)^2 / 2
        @test rb(:com_w) ≈ [1.5, 2.0, 5.0 - fall] atol=1e-4
        @test rb(:pos_w) ≈ [1.0, 2.0, 5.0 - fall] atol=1e-4
        @test norm(rb(:ω_b)) < 1e-6
    end

    # A transform must reposition AND reorient a rigid body, like a wing.
    # Tested at the SystemDefinition level (place!), no ODE compilation.
    @testset "Transform repositions and rotates a rigid body" begin
        ground = Point(; name=:ground, pos_ENU=[0.0, 0.0, 0.0], fixed=true)
        body3 = Body(; name=:body3, pos_ENU=[100.0, 0.0, 0.0], extra_mass=1.0,
                     extra_inertia_KA=Matrix(Diagonal(inertia)))
        tip = Point(; name=:tip, pos_ENU=[100.0, 0.0, 0.0], body=:body3,
                    model=PointModel(; anchor_b=[0.0, 0.0, 0.0]))
        sys3 = system_definition("rigid_body_transform_test", set;
            points=[ground, tip], bodies=[body3])
        tf = Transform(; name=:tf, elevation=deg2rad(45), azimuth=0.0, heading=0.0,
                       base_pos=[0.0, 0.0, 0.0], base_point=1, rot_point=[2 => 1.0],
                       body=1, points=[2], bodies=[1])

        place!(sys3, [tf])

        rb = sys3.bodies[:body3]
        origin(sys) = SymbolicAWEModels.origin_ENU(SymbolicAWEModel(nothing, sys), 1)
        r = 100.0 / sqrt(2)
        @test origin(sys3) ≈ KVec3(r, 0.0, r) atol=1e-6
        # body x-axis followed the radial from +x to the 45° elevation direction
        R_b_to_w = SymbolicAWEModels.quaternion_to_rotation_matrix(rb.Q_KA2ENU)
        @test R_b_to_w[:, 1] ≈ normalize(KVec3(1.0, 0.0, 1.0)) atol=1e-6
        # the body-anchored point rides the rotated body
        @test sys3.points[:tip].pos_ENU ≈ origin(sys3) atol=1e-6
        # idempotent across a second place!
        place!(sys3, [tf])
        @test origin(sys3) ≈ KVec3(r, 0.0, r) atol=1e-6
    end

    # A KCU-like point riding 1 m out moves the COM a third of the way to it, and
    # its weight acts there: the body falls at g without turning.
    @testset "A riding point's mass joins the body" begin
        carrier = Body(; name=:carrier, pos_ENU=[0.0, 0.0, 10.0], extra_mass=2.0,
                       extra_inertia_KA=Matrix(Diagonal(inertia)))
        kcu = Point(; name=:kcu, pos_ENU=[1.0, 0.0, 10.0], body=:carrier,
                    extra_mass=1.0)
        sys4 = system_definition("rigid_body_rider_test", set;
            points=[kcu], bodies=[carrier])
        start(quantity) =
            run_value(SymbolicAWEModel(nothing, sys4), :bodies, :carrier, quantity)
        @test start(:extra_mass) == 2.0
        @test start(:total_mass) ≈ 3.0
        @test start(:total_com_offset_b) ≈ [1/3, 0.0, 0.0] atol=1e-12
        @test start(:inertia_principal) ≈ inertia .+ [0.0, 2/3, 2/3] atol=1e-12

        sam4 = SymbolicAWEModel(set, sys4)
        test_init!(sam4)
        rb(quantity) = run_value(sam4, :bodies, :carrier, quantity)
        @test rb(:com_w) ≈ [1/3, 0.0, 10.0] atol=1e-6
        vel_before = rb(:com_vel)
        t_before = sam4.integrator.t
        for _ in 1:10
            next_step!(sam4; dt=0.01, vsm_interval=0)
        end
        acc = (rb(:com_vel) - vel_before) / (sam4.integrator.t - t_before)
        @test acc ≈ [0.0, 0.0, -9.81] atol=0.1
        @test norm(rb(:ω_b)) < 1e-6
    end

    @testset "a point's carrier is one body or one Timoshenko tube" begin
        carrier(name, x) = Body(; name, pos_ENU=[x, 0.0, 10.0], extra_mass=2.0,
                                extra_inertia_KA=Matrix(Diagonal(inertia)))
        both = Point(; name=:both, pos_ENU=[0.0, 0.0, 10.0], body=:root, fixed=true)
        fixed_rider = system_definition("fixed_rider", set; points=[both],
                                        bodies=[carrier(:root, 0.0)])
        @test_throws "Point both is fixed in the world and rides body" init!(
            SymbolicAWEModel(set, fixed_rider); prn=false)

        hinge = Tube(; name=:hinge, bodies=(:root, :tip), diameter=0.1, pressure=3e4,
            material=:breukels2011,
            model=ElasticTubeModel(; stiffness_axial=1.0, stiffness_shear=1.0,
                                   stiffness_torsion=1.0, stiffness_bending=1.0))
        materials = [Material(; name=:breukels2011, law="breukels2011",
            parameters=KiteGeometry.tube_law_parameters(:breukels2011))]
        rider = Point(; name=:rider, pos_ENU=[0.5, 0.0, 10.0], tube=:hinge)
        tube_rider = system_definition("tube_rider", set; points=[rider], materials,
            bodies=[carrier(:root, 0.0), carrier(:tip, 1.0)], tubes=[hinge])
        @test_throws "Point rider rides tube hinge" init!(
            SymbolicAWEModel(set, tube_rider); prn=false)
    end

    @testset "the mass of a riding point and of its body is the run's to set" begin
        carrier = Body(; name=:carrier, pos_ENU=[0.0, 0.0, 10.0], extra_mass=2.0,
                       extra_inertia_KA=Matrix(Diagonal(inertia)))
        rider = Point(; name=:rider, pos_ENU=[1.0, 0.0, 10.0], body=:carrier,
                      extra_mass=1.0)
        free = Point(; name=:free, pos_ENU=[5.0, 0.0, 10.0], extra_mass=1.0)
        mixed = SymbolicAWEModel(set, system_definition("rider_mass", set;
            points=[rider, free], bodies=[carrier]))
        test_init!(mixed; prn=false)
        carrier_value(quantity) = run_value(mixed, :bodies, :carrier, quantity)
        next_step!(mixed; dt=0.01, vsm_interval=0)
        pose, motion = carrier_value(:pos_w), carrier_value(:vel_w)
        set_run_value!(mixed, :points, :rider, :extra_mass, 3.0)
        @test carrier_value(:total_mass) ≈ 5.0
        @test carrier_value(:total_com_offset_b) ≈ [0.6, 0.0, 0.0]
        @test sort(carrier_value(:inertia_principal)) ≈
              sort(inertia .+ (2.0 * 3.0 / 5.0) .* [0.0, 1.0, 1.0])
        next_step!(mixed; dt=0.01, vsm_interval=0)
        # The frame neither jumps nor turns: carrier and rider fall together.
        fall = [0.0, 0.0, 9.81 * 0.01^2 / 2]
        @test carrier_value(:pos_w) ≈ pose + 0.01 * motion - fall atol=1e-5
        @test norm(carrier_value(:ω_b)) < 1e-6
        set_run_value!(mixed, :points, :free, :extra_mass, 3.0)
        @test run_value(mixed, :points, :free, :total_mass) ≈ 3.0

        push_up = 60.0
        set_run_value!(mixed, :bodies, :carrier, :total_mass, 6.0)
        set_run_value!(mixed, :bodies, :carrier, :ext_force_w, [0.0, 0.0, push_up])
        vel_before, t_before = carrier_value(:com_vel), mixed.integrator.t
        next_step!(mixed; dt=0.01, vsm_interval=0)
        @test (carrier_value(:com_vel) - vel_before)[3] / (mixed.integrator.t - t_before) ≈
              push_up / 6.0 - 9.81 atol=1e-3
        pose = carrier_value(:pos_w)
        set_run_value!(mixed, :bodies, :carrier, :total_com_offset_b, [0.5, 0.0, 0.0])
        next_step!(mixed; dt=1e-4, vsm_interval=0)
        @test carrier_value(:pos_w) ≈ pose atol=1e-3
        @test carrier_value(:com_w) - carrier_value(:pos_w) ≈
              carrier_value(:R_b_to_w) * [0.5, 0.0, 0.0]
    end

    rm(tmpdir; recursive=true)
end
nothing
