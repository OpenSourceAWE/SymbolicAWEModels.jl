# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_pulley.jl - Pulley constraint tests
#
# Tests pulley equilibrium and constraint enforcement with stiff tethers.
# Verifies:
# 1. YAML loading: pulley properties correctly parsed
# 2. Length constraint: l_left + l_right = constant (within elastic stretch)
# 3. Equilibrium finding: converges from off-center start
# 4. Analytical geometry: equilibrium position matches derivation
# 5. Tension balance: symmetric forces at equilibrium

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3
using KiteUtils
using LinearAlgebra

# ============================================================================
# YAML Configuration - V-shaped bridle with pulley at apex
# Geometry: Two attachment points at (±2, 0, 10), pulley starts at (0.5, 0, 5)
# Segment l0 = nothing -> auto-calculated from point positions
# The off-center start tests equilibrium finding capability
# ============================================================================
const PULLEY_TEST_YAML = """
##############################
## Pulley Test System ########
##############################

###########################
## Variables ##############
###########################
variables:
  dyneema:
    youngs_modulus: 55.0e9
    damping_per_stiffness: 0.00077
    density: 724.0

###########################
## Points #################
###########################
# V-shaped bridle: two attachment points at top, pulley point in middle, weight hanging below
# Pulley starts OFF-CENTER at x=0.5 to test equilibrium finding
points:
  headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
  data:
    - [attach_left, [-2.0, 0.0, 10.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [attach_right, [2.0, 0.0, 10.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [pulley_point, [0.5, 0.0, 5.0], DYNAMIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [weight, [0.0, 0.0, 0.0], DYNAMIC, nothing, nothing, 1.0, 0.0, 0.0, 0.0, 0.0]

###########################
## Segments ###############
###########################
# Dyneema tethers: very stiff (E=55 GPa) with low damping
# l0 = nothing -> auto-calculated from point positions
segments:
  headers: [name, point_i, point_j, l0, diameter_mm, youngs_modulus, damping_per_stiffness, density, compression_frac]
  data:
    - [left_leg, attach_left, pulley_point, nothing, 5.0, dyneema, 0.01]
    - [right_leg, attach_right, pulley_point, nothing, 5.0, dyneema, 0.01]
    - [main_tether, pulley_point, weight, nothing, 5.0, dyneema, 0.01]

###########################
## Pulleys ################
###########################
# Pulley constraint: left_leg + right_leg = constant
pulleys:
  headers: [name, segment_i, segment_j, type, efficiency, damping]
  data:
    - [main_pulley, left_leg, right_leg, DYNAMIC, 0.95, 0.0]
"""

# ============================================================================
# YAML Configuration - Symmetric starting position (at geometric equilibrium)
# Pulley at (0, 0, 4.34) gives equal leg lengths for both legs
# ============================================================================
const PULLEY_SYMMETRIC_YAML = """
##############################
## Pulley Test - Symmetric ###
##############################

###########################
## Variables ##############
###########################
variables:
  dyneema:
    youngs_modulus: 55.0e9
    damping_per_stiffness: 0.00077
    density: 724.0

###########################
## Points #################
###########################
# Symmetric V-bridle: pulley at x=0, z=4.34 (geometric equilibrium), weight hanging below
points:
  headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
  data:
    - [attach_left, [-2.0, 0.0, 10.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [attach_right, [2.0, 0.0, 10.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [pulley_point, [0.0, 0.0, 4.34], DYNAMIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [weight, [0.0, 0.0, 0.0], DYNAMIC, nothing, nothing, 1.0, 0.0, 0.0, 0.0, 0.0]

###########################
## Segments ###############
###########################
# l0 = nothing -> auto-calculated from point positions
segments:
  headers: [name, point_i, point_j, l0, diameter_mm, youngs_modulus, damping_per_stiffness, density, compression_frac]
  data:
    - [left_leg, attach_left, pulley_point, nothing, 5.0, dyneema, 0.01]
    - [right_leg, attach_right, pulley_point, nothing, 5.0, dyneema, 0.01]
    - [main_tether, pulley_point, weight, nothing, 5.0, dyneema, 0.01]

###########################
## Pulleys ################
###########################
pulleys:
  headers: [name, segment_i, segment_j, type, efficiency, damping]
  data:
    - [main_pulley, left_leg, right_leg, DYNAMIC, 0.95, 0.0]
"""

@testset "Pulley Tests" begin
    # Write YAML to temp files
    tmpdir = mktempdir()
    yaml_path = joinpath(tmpdir, "test_pulley_geometry.yaml")
    write(yaml_path, PULLEY_TEST_YAML)

    yaml_symmetric_path = joinpath(tmpdir, "test_pulley_symmetric.yaml")
    write(yaml_symmetric_path, PULLEY_SYMMETRIC_YAML)

    # Create minimal settings file
    settings_yaml = """
system:
    log_file: "data/pulley_test"
    g_earth:     9.81

solver:
    solver: "FBDF"
    abs_tol: 0.0001
    rel_tol: 0.0001
    relaxation: 0.6

kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "2plate"
    mass: 0.0

tether:
    cd_tether: 0.958
    unit_damping: 350.0
    unit_stiffness: 120000.0
    rho_tether: 724.0
    e_tether: 55000000000.0
    rel_damping: 0.00077
    d_tether: 5.0

winch:
    winch_model: "TorqueControlledMachine"
    max_force: 4000
    v_ro_max: 8.0
    drum_radius: 0.110
    gear_ratio: 1.0
    inertia_total: 0.024
    f_coulomb: 10.0
    c_vf: 5.0

environment:
    rho_0: 1.225
    v_wind: 0.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [0.0, 0.0, 0.0]
    h_ref: 6.0
    profile_law: 0
"""
    settings_path = joinpath(tmpdir, "settings.yaml")
    write(settings_path, settings_yaml)

    system_yaml = """
system:
  sim_settings: settings.yaml
"""
    system_path = joinpath(tmpdir, "system.yaml")
    write(system_path, system_yaml)

    # Set data path and load settings
    set_data_path(tmpdir)
    set = Settings("system.yaml")

    # Load system structure from YAML
    sys, _ = load_authoring(yaml_path; name="pulley_test", set=set)

    # ========================================================================
    # YAML Loading Verification
    # ========================================================================
    @testset "YAML Loading Verification" begin
        # Verify points were loaded correctly
        @test length(sys.points) == 4
        @test haskey(sys.points, :attach_left)
        @test haskey(sys.points, :attach_right)
        @test haskey(sys.points, :pulley_point)
        @test haskey(sys.points, :weight)

        # Verify attachment points are STATIC
        run = SymbolicAWEModel(nothing, sys)
        @test point_type(sys.points[:attach_left]) == SymbolicAWEModels.STATIC
        @test point_type(sys.points[:attach_right]) == SymbolicAWEModels.STATIC
        @test sys.points[:attach_left].pos_ENU == KVec3(-2.0, 0.0, 10.0)
        @test sys.points[:attach_right].pos_ENU == KVec3(2.0, 0.0, 10.0)

        # Verify pulley point is DYNAMIC with no extra mass
        pulley_point = sys.points[:pulley_point]
        @test point_type(pulley_point) == SymbolicAWEModels.DYNAMIC
        @test pulley_point.pos_ENU[1] == 0.5  # Off-center at x=0.5
        @test run_value(run, :points, :pulley_point, :extra_mass) == 0.0
        @test run_value(run, :points, :pulley_point, :body_frame_damping) == zeros(KVec3)

        # Verify weight is DYNAMIC with 1.0 kg mass
        @test point_type(sys.points[:weight]) == SymbolicAWEModels.DYNAMIC
        @test run_value(run, :points, :weight, :extra_mass) == 1.0

        # Verify segments
        @test length(sys.segments) == 3
        @test haskey(sys.segments, :left_leg)
        @test haskey(sys.segments, :right_leg)
        @test haskey(sys.segments, :main_tether)

        # Verify segment rest lengths are auto-calculated from point positions
        attach_left_pos = sys.points[:attach_left].pos_ENU
        attach_right_pos = sys.points[:attach_right].pos_ENU
        pulley_pos = sys.points[:pulley_point].pos_ENU
        weight_pos = sys.points[:weight].pos_ENU

        l0_left_expected = norm(pulley_pos - attach_left_pos)
        l0_right_expected = norm(pulley_pos - attach_right_pos)
        l0_main_expected = norm(weight_pos - pulley_pos)

        @test sys.segments[:left_leg].rest_length ≈ l0_left_expected atol=1e-10
        @test sys.segments[:right_leg].rest_length ≈ l0_right_expected atol=1e-10
        @test sys.segments[:main_tether].rest_length ≈ l0_main_expected atol=1e-10

        # Verify pulley was loaded
        @test length(sys.pulleys) == 1
        @test haskey(sys.pulleys, :main_pulley)

        @test pulley_type(sys.pulleys[:main_pulley]) == SymbolicAWEModels.DYNAMIC

        println("\n  ====== Loaded pulley system: $(length(sys.points)) points, $(length(sys.segments)) segments, $(length(sys.pulleys)) pulley ======\n")
    end

    # ========================================================================
    # Physics Test 1: Pulley length constraint verification
    # The sum of segment lengths through the pulley should remain constant
    # (within elastic stretch tolerance for stiff dyneema tethers)
    # ========================================================================
    @testset "Pulley length constraint" begin
        set.g_earth = 9.81
        set.v_wind = 0.0

        sys, transforms = load_authoring(yaml_path;
            name="pulley_test", set=set)
        sam = SymbolicAWEModel(set, sys; transforms)
        test_init!(sam)

        # Get initial total length of pulley segments
        initial_sum_len = run_value(sam, :pulleys, :main_pulley, :sum_len)

        # Expected sum_len = l0_left + l0_right (from point positions)
        attach_left_pos = sys.points[:attach_left].pos_ENU
        attach_right_pos = sys.points[:attach_right].pos_ENU
        pulley_pos = sys.points[:pulley_point].pos_ENU
        expected_sum_len = norm(pulley_pos - attach_left_pos) + norm(pulley_pos - attach_right_pos)
        @test initial_sum_len ≈ expected_sum_len atol=1e-10

        # Run simulation
        dt = 0.001
        n_steps = 1000  # 1 second

        sum_len_history = Float64[]

        for _ in 1:n_steps
            next_step!(sam; dt=dt, vsm_interval=0)

            # Calculate current lengths from point positions
            attach_left = run_value(sam, :points, :attach_left, :pos_w)
            attach_right = run_value(sam, :points, :attach_right, :pos_w)
            pulley_pos = run_value(sam, :points, :pulley_point, :pos_w)

            len_left = norm(pulley_pos - attach_left)
            len_right = norm(pulley_pos - attach_right)
            sum_len = len_left + len_right

            push!(sum_len_history, sum_len)
        end

        # Verify sum of lengths remains approximately constant
        # Note: With stiff tethers (dyneema), actual length may vary due to elasticity
        max_deviation = maximum(abs.(sum_len_history .- initial_sum_len))
        @test max_deviation < 0.1

        # The final sum should still be close to initial
        @test sum_len_history[end] ≈ initial_sum_len atol=0.1

        println("\n  ====== Length constraint: initial=$(round(initial_sum_len, digits=2))m, max_deviation=$(round(max_deviation*1000, digits=1))mm ======\n")
    end

    # ========================================================================
    # Physics Test 2: Equilibrium finding from off-center start
    # Starting at x=0.5, the pulley should find the symmetric x=0 equilibrium
    # ========================================================================
    @testset "Equilibrium finding" begin
        set.g_earth = 9.81
        set.v_wind = 0.0

        sys, transforms = load_authoring(yaml_path;
            name="pulley_test", set=set)
        sam = SymbolicAWEModel(set, sys; transforms)
        test_init!(sam)

        # Initial x position is off-center at 0.5
        initial_x = run_value(sam, :points, :pulley_point, :pos_w)[1]
        @test abs(initial_x) > 0.4  # Verify we start off-center

        # Run simulation until equilibrium
        dt = 0.1
        n_steps = 5000

        for _ in 1:n_steps
            next_step!(sam; dt=dt, vsm_interval=0)
        end

        # At equilibrium, pulley should find symmetric position (x ≈ 0)
        # due to equal tensions from symmetric attachment points
        final_x = run_value(sam, :points, :pulley_point, :pos_w)[1]

        # Should be close to x=0 (symmetric equilibrium)
        @test abs(final_x) < 0.001

        println("\n  ====== Equilibrium finding: initial_x=$(round(initial_x, digits=2))m, final_x=$(round(final_x, digits=3))m ======\n")
    end

    # ========================================================================
    # Physics Test 3: Analytical equilibrium position
    # For symmetric V-bridle, the initial position IS the geometric equilibrium
    # (both legs have equal length)
    # ========================================================================
    @testset "Analytical equilibrium position" begin
        set.g_earth = 9.81
        set.v_wind = 0.0

        # Load symmetric configuration (starting at equilibrium)
        sys, transforms = load_authoring(yaml_symmetric_path;
            name="pulley_symmetric", set=set)

        # Get positions from YAML
        attach_left_pos = sys.points[:attach_left].pos_ENU
        attach_right_pos = sys.points[:attach_right].pos_ENU
        pulley_pos = sys.points[:pulley_point].pos_ENU
        weight_pos = sys.points[:weight].pos_ENU

        # Calculate expected l0 from geometry
        l0_left_expected = norm(pulley_pos - attach_left_pos)
        l0_right_expected = norm(pulley_pos - attach_right_pos)
        l0_main_expected = norm(weight_pos - pulley_pos)

        # Verify auto-calculated l0 matches expected from geometry
        @test sys.segments[:left_leg].rest_length ≈ l0_left_expected atol=1e-10
        @test sys.segments[:right_leg].rest_length ≈ l0_right_expected atol=1e-10
        @test sys.segments[:main_tether].rest_length ≈ l0_main_expected atol=1e-10

        # For symmetric config, left and right should be equal
        @test l0_left_expected ≈ l0_right_expected atol=1e-10

        sam = SymbolicAWEModel(set, sys; transforms)
        test_init!(sam)

        # Run to settle at equilibrium
        dt = 0.001
        n_steps = 3000

        for _ in 1:n_steps
            next_step!(sam; dt=dt, vsm_interval=0)
        end

        final_pos = run_value(sam, :points, :pulley_point, :pos_w)
        final_x = final_pos[1]
        final_z = final_pos[3]
        initial_z = pulley_pos[3]

        # Verify equilibrium position
        @test abs(final_x) < 0.2  # Close to x=0
        @test final_z ≈ initial_z atol=0.001  # Close to initial z

        # Verify both legs have equal length at equilibrium
        attach_left = run_value(sam, :points, :attach_left, :pos_w)
        attach_right = run_value(sam, :points, :attach_right, :pos_w)

        len_left = norm(final_pos - attach_left)
        len_right = norm(final_pos - attach_right)

        @test len_left ≈ len_right atol=0.001  # Equal lengths = equal tensions

        println("\n  ====== Analytical equilibrium: z_expected=$(round(initial_z, digits=3))m, z_measured=$(round(final_z, digits=3))m")
        println("  ====== Leg lengths: left=$(round(len_left, digits=3))m, right=$(round(len_right, digits=3))m, rest_length=$(round(l0_left_expected, digits=3))m ======\n")
    end

    # ========================================================================
    # Physics Test 4: Tension balance at equilibrium
    # At symmetric equilibrium, horizontal force components should cancel
    # ========================================================================
    @testset "Tension balance at equilibrium" begin
        set.g_earth = 9.81
        set.v_wind = 0.0

        sys, transforms = load_authoring(yaml_symmetric_path;
            name="pulley_symmetric", set=set)
        sam = SymbolicAWEModel(set, sys; transforms)
        test_init!(sam)

        # Run to equilibrium
        dt = 0.001
        for _ in 1:3000
            next_step!(sam; dt=dt, vsm_interval=0)
        end

        # At equilibrium, both pulley point and weight should have near-zero velocity
        pulley_vel = run_value(sam, :points, :pulley_point, :vel_w)
        weight_vel = run_value(sam, :points, :weight, :vel_w)
        @test norm(pulley_vel) < 0.1  # Pulley velocity near zero
        @test norm(weight_vel) < 0.1  # Weight velocity near zero

        # The geometry should be symmetric
        pulley_pos = run_value(sam, :points, :pulley_point, :pos_w)
        weight_pos = run_value(sam, :points, :weight, :pos_w)
        attach_left = run_value(sam, :points, :attach_left, :pos_w)
        attach_right = run_value(sam, :points, :attach_right, :pos_w)

        # Weight should hang below pulley point
        @test weight_pos[3] < pulley_pos[3]  # Weight z < pulley z

        # Weight should be roughly centered (x ≈ 0) due to symmetric pulley
        @test abs(weight_pos[1]) < 0.5

        # Unit vectors from pulley to attachments
        vec_left = attach_left - pulley_pos
        vec_right = attach_right - pulley_pos

        len_left = norm(vec_left)
        len_right = norm(vec_right)

        # For equal tensions with symmetric geometry:
        # The horizontal components should cancel
        unit_left = vec_left / len_left
        unit_right = vec_right / len_right

        # If tensions are equal: T * (unit_left + unit_right) should have x ≈ 0
        combined_horizontal = unit_left[1] + unit_right[1]
        @test abs(combined_horizontal) < 0.1  # Horizontal forces balance

        println("\n  ====== Tension balance: pulley_vel=$(round(norm(pulley_vel)*1000, digits=1))mm/s, weight_vel=$(round(norm(weight_vel)*1000, digits=1))mm/s")
        println("  ====== Weight pos: z=$(round(weight_pos[3], digits=2))m (below pulley at z=$(round(pulley_pos[3], digits=2))m) ======\n")
    end

    # ========================================================================
    # Physics Test 5: Friction opposes rope travel and is read live
    # Both terms are parameters of the run, so setting one on a running pulley
    # changes the dynamics without rebuilding the model.
    # ========================================================================
    @testset "Friction opposes rope travel" begin
        set.g_earth = 9.81
        set.v_wind = 0.0

        sys, transforms = load_authoring(yaml_path;
            name="pulley_test", set=set)
        sam = SymbolicAWEModel(set, sys; transforms)
        test_init!(sam)
        pulley(quantity) = run_value(sam, :pulleys, :main_pulley, quantity)
        set_pulley!(quantity, value) =
            set_run_value!(sam, :pulleys, :main_pulley, quantity, value)

        """Peak rope speed over 0.5 s from the off-centre start, at this friction."""
        function peak_rope_speed(efficiency, damping, friction_epsilon)
            init!(sam; prn=false)
            set_pulley!(:efficiency, efficiency)
            set_pulley!(:damping, damping)
            set_pulley!(:friction_epsilon, friction_epsilon)
            peak = 0.0
            for _ in 1:500
                next_step!(sam; dt=0.001, vsm_interval=0)
                peak = max(peak, abs(pulley(:vel)))
            end
            return peak
        end

        free = peak_rope_speed(1.0, 0.0, 0.5)
        damped = peak_rope_speed(1.0, 5.0, 0.5)
        lossy = peak_rope_speed(0.9, 0.0, 0.5)

        @test free > 0.0
        @test damped < free
        @test lossy < free

        # A braked pulley holds its split, whatever the legs pull.
        init!(sam; prn=false)
        set_pulley!(:efficiency, 1.0)
        set_pulley!(:damping, 0.0)
        set_pulley!(:brake, true)
        held = pulley(:len)
        for _ in 1:500
            next_step!(sam; dt=0.001, vsm_interval=0)
        end
        @test pulley(:len) ≈ held atol=1e-9

        # A sheave passing on `efficiency` of the line tension loses the rest to it.
        sheave = (; efficiency = 0.95, damping = 0.0, friction_epsilon = 0.5)
        @test SymbolicAWEModels.pulley_friction_force(sheave, 0.3, 100.0) ≈
              5.0 * SymbolicAWEModels.smooth_sign(0.3, 0.5)
        # Friction opposes the motion, whichever way the rope runs.
        @test SymbolicAWEModels.pulley_friction_force(sheave, -0.3, 100.0) ≈
              -SymbolicAWEModels.pulley_friction_force(sheave, 0.3, 100.0)
        # Slack rope, no loss to take; and the loss is linear in the tension.
        @test SymbolicAWEModels.pulley_friction_force(sheave, 0.3, 0.0) ≈ 0.0
        @test SymbolicAWEModels.pulley_friction_force(sheave, 0.3, 200.0) ≈
              2 * SymbolicAWEModels.pulley_friction_force(sheave, 0.3, 100.0)
        # `damping` is artificial and adds on top, proportional to speed alone.
        @test SymbolicAWEModels.pulley_friction_force((; sheave..., damping = 5.0),
                                                      0.3, 0.0) ≈ 1.5

        # The same friction and brake authored on the model's own pulley row before
        # init! reach the run.
        row = sam.definition.pulleys[:main_pulley]
        authored(pulley_row) = (pulley_row.efficiency, pulley_row.damping,
                                pulley_row.friction_epsilon, pulley_row.brake)
        design = authored(sys.pulleys[:main_pulley])
        """Peak rope speed over 0.5 s from the off-centre start, at this friction
        authored on the row."""
        function authored_peak_rope_speed(efficiency, damping, friction_epsilon)
            row.efficiency, row.damping, row.friction_epsilon = efficiency, damping,
                                                                friction_epsilon
            init!(sam; prn=false)
            @test (pulley(:efficiency), pulley(:damping), pulley(:friction_epsilon)) ==
                  (efficiency, damping, friction_epsilon)
            peak = 0.0
            for _ in 1:500
                next_step!(sam; dt=0.001, vsm_interval=0)
                peak = max(peak, abs(pulley(:vel)))
            end
            return peak
        end
        authored_free = authored_peak_rope_speed(1.0, 0.0, 0.5)
        @test authored_free > 0.0
        @test authored_peak_rope_speed(1.0, 5.0, 0.5) < authored_free
        @test authored_peak_rope_speed(0.9, 0.0, 0.5) < authored_free
        row.efficiency, row.damping, row.brake = 1.0, 0.0, true
        init!(sam; prn=false)
        @test pulley(:brake) == true
        held = pulley(:len)
        for _ in 1:500
            next_step!(sam; dt=0.001, vsm_interval=0)
        end
        @test pulley(:len) ≈ held atol=1e-9
        @test authored(sys.pulleys[:main_pulley]) == design

        # A reset keeps the access to its problem's parameters, and it reaches the new
        # integrator: reading the definition's value, then taking a write.
        init!(sam; prn=false)
        path = (:pulleys, 1, :damping)
        set_pulley!(:damping, 3.0)
        access = SymbolicAWEModels.parameter_access(sam, path)
        SymbolicAWEModels.reinit!(sam, sam.integrator; prn=false)
        @test SymbolicAWEModels.parameter_access(sam, path) === access
        @test pulley(:damping) == row.damping
        set_pulley!(:damping, 7.0)
        @test pulley(:damping) == 7.0
    end

    # ========================================================================
    # Physics Test 6: A moving rest length is damped like a moving endpoint
    # The damper resists the rate of change of the extension `len - l0`, so
    # paying rope into a leg must relax it exactly as much as bringing its
    # endpoints together at the same speed does. Reading the endpoints alone
    # leaves the rope split undamped while still letting the legs' dampers
    # drive it, which is a damping that can inject energy rather than remove it.
    # ========================================================================
    @testset "Rest-length rate enters the damper" begin
        unit_stiffness, unit_damping, l0, len = 1000.0, 40.0, 10.0, 10.5
        src, dst = KVec3(0.0, 0.0, 0.0), KVec3(0.0, 0.0, len)
        still = KVec3(0.0, 0.0, 0.0)

        """Tension and damper speed at this endpoint separation and rest-length rate."""
        function leg(separation_speed, rest_len_rate)
            loads = SymbolicAWEModels.segment_load_terms(
                nothing, src, still, dst, KVec3(0.0, 0.0, separation_speed),
                unit_stiffness, unit_damping, 0.1, 1.0, l0, 0.005, 724.0,
                0.0, SymbolicAWEModels.PrescribedWindSource(still);
                with_drag=false, rest_len_rate)
            return loads.spring, loads.spring_vel
        end

        elastic, _ = leg(0.0, 0.0)
        @test elastic ≈ unit_stiffness / len * (len - l0)

        # `spring_vel` is the closing speed of the extension, not of the endpoints.
        @test leg(-0.4, 0.0)[2] ≈ 0.4
        @test leg(-0.4, 0.25)[2] ≈ 0.4 + 0.25

        # Paying rope in relaxes the segment exactly as approaching endpoints do,
        # and hauling it out strains it, symmetrically.
        @test leg(0.0, 0.3)[1] ≈ leg(-0.3, 0.0)[1]
        @test leg(0.0, 0.3)[1] ≈ elastic - unit_damping / len * 0.3
        @test leg(0.0, -0.3)[1] ≈ elastic + unit_damping / len * 0.3

        # A still segment at a fixed rest length is the untouched force law.
        @test leg(0.0, 0.0)[1] ≈ SymbolicAWEModels.segment_spring_force(
            len, l0, 0.0, unit_stiffness, unit_damping, 0.1)

        # A split running at `speed` pays rope into one leg and hauls it out of
        # the other, so the imbalance driving it opposes it with c_left + c_right.
        speed = 0.2
        imbalance = leg(0.0, speed)[1] - leg(0.0, -speed)[1]
        @test imbalance ≈ -2 * (unit_damping / len) * speed

        # The rate the segments see is the one the split integrates, brake included.
        @test SymbolicAWEModels.pulley_len_rate((; brake = false), 0.4) ≈ 0.4
        @test SymbolicAWEModels.pulley_len_rate((; brake = true), 0.4) ≈ 0.0
    end

    # ========================================================================
    # Physics Test 7: The legs' dampers are what settle the rope split
    # With a frictionless sheave, no artificial pulley damping and the point
    # and main tether dampers removed, the two legs carry the only damping the
    # split has. Its ring then decays only in proportion to their `unit_damping`,
    # and undamped legs leave it ringing on undiminished.
    # ========================================================================
    @testset "Leg damping settles the rope split" begin
        set.g_earth = 9.81
        set.v_wind = 0.0
        set.abs_tol = 1e-10
        set.rel_tol = 1e-10

        sys, transforms = load_authoring(yaml_path;
            name="pulley_test", set=set)
        sam = SymbolicAWEModel(set, sys; transforms)
        test_init!(sam)

        nominal = run_value(sam, :segments, :left_leg, :unit_damping)

        """Split speed over the first 30 ms of the transient, at this leg damping."""
        function transient(factor; dt=1e-5, n=3000)
            place!(sam)
            init!(sam; prn=false)
            set_run_value!(sam, :segments, :left_leg, :unit_damping, factor * nominal)
            set_run_value!(sam, :segments, :right_leg, :unit_damping, factor * nominal)
            set_run_value!(sam, :pulleys, :main_pulley, :efficiency, 1.0)
            set_run_value!(sam, :pulleys, :main_pulley, :damping, 0.0)
            set_run_value!(sam, :pulleys, :main_pulley, :brake, false)
            set_run_value!(sam, :segments, :main_tether, :unit_damping, 0.0)
            speeds = Float64[]
            for _ in 1:n
                next_step!(sam; dt, vsm_interval=0)
                push!(speeds, run_value(sam, :pulleys, :main_pulley, :vel))
            end
            return speeds
        end

        """Peak of the fast ripple: `x` minus a centred one-period moving average."""
        function ripple(x, half)
            out = 0.0
            for i in (half+1):(length(x)-half)
                mean = sum(@view x[i-half:i+half]) / (2half + 1)
                out = max(out, abs(x[i] - mean))
            end
            return out
        end

        half = 195  # half a period of the ~257 Hz split mode at dt = 1e-5
        late = map((0.0, 0.25, 1.0, 4.0)) do factor
            ripple(transient(factor)[2001:3000], half)
        end

        # More leg damping, less ring left after 20 ms — monotonically.
        @test issorted(late; rev=true)
        @test late[1] > 3 * late[4]
        # Undamped legs leave the split ringing at its starting amplitude.
        undamped = transient(0.0)
        @test ripple(undamped[2001:3000], half) > 0.8 * ripple(undamped[1:1000], half)

        println("\n  ====== Split ring left after 20 ms, by leg damping factor: " *
                join(("$(f)x=$(round(r, sigdigits=3))"
                      for (f, r) in zip((0.0, 0.25, 1.0, 4.0), late)), ", ") *
                " ======\n")
    end

    # Cleanup
    rm(tmpdir; recursive=true)
end
nothing
