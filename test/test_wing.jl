# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_wing.jl - Wing sanity tests
#
# Simple physics sanity checks for both PARTICLE_DYNAMICS and RIGID_DYNAMICS wings.
# Uses 2plate_kite configuration. All tests use winch brake engaged
# and loose tolerances to catch "crazy stuff" without being brittle.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, VortexStepMethod
using KiteUtils
using LinearAlgebra

"""
    reset_state!(sam, set)

Reset SAM to default state between tests. Restores gravity, wind,
transform, constraints, damping, and brake, places the structure and calls
`init!` to reinitialize the integrator.
"""
function reset_state!(sam, set)
    set.g_earth = 9.81
    set.v_wind = 15.0

    tf = sam.transforms[:main_transform]
    tf.elevation = deg2rad(60)
    tf.azimuth = 0.0
    tf.heading = 0.0
    tf.elevation_vel = 0.0
    tf.azimuth_vel = 0.0

    for point in sam.definition.points
        if point_type(point) == SymbolicAWEModels.DYNAMIC
            point.fix_sphere = false
            point.fix_static = false
        end
    end

    for wing in sam.definition.wings
        sam.definition.bodies[wing.body].fix_sphere = false
    end

    set_world_frame_damping(sam.definition, 0.0)

    sam.definition.winches[:main_winch].brake = true

    place!(sam)
    test_init!(sam; prn=false)
end

@testset "Wing Tests" begin
    # Copy 2plate_kite data to temp directory
    pkg_root = dirname(@__DIR__)
    src_data_path = joinpath(
        pkg_root, "data", "2plate_kite"
    )

    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(src_data_path, data_path; force=true)

    set_data_path(data_path)
    set = Settings("system.yaml")

    vsm_settings_path = joinpath(
        data_path, "vsm_settings.yaml"
    )
    vsm_set = VortexStepMethod.VSMSettings(
        vsm_settings_path; data_prefix=false
    )

    quat_yaml_path = joinpath(
        data_path, "rigid_structural_geometry.yaml"
    )
    refine_yaml_path = joinpath(
        data_path, "particle_structural_geometry.yaml"
    )

    # Build SAMs once (expensive symbolic compilation)
    quat_sys, quat_transforms = load_authoring(
        quat_yaml_path;
        name="wing_test_QUATERNION", set
    )
    quat_sam = SymbolicAWEModel(set, quat_sys; transforms=quat_transforms, vsm_set)
    test_init!(quat_sam)

    refine_sys, refine_transforms = load_authoring(
        refine_yaml_path;
        name="wing_test_REFINE", set
    )
    refine_sam = SymbolicAWEModel(set, refine_sys; transforms=refine_transforms, vsm_set)
    test_init!(refine_sam)

    sam_configs = [
        ("PARTICLE_DYNAMICS", refine_sam, SymbolicAWEModels.PARTICLE_DYNAMICS),
        ("RIGID_DYNAMICS", quat_sam, SymbolicAWEModels.RIGID_DYNAMICS),
    ]

    for (wtn, sam, expected_dynamics_type) in sam_configs
        is_linearized = expected_dynamics_type ==
            SymbolicAWEModels.RIGID_DYNAMICS
        dt = is_linearized ? 0.2 : 0.025
        n_steps = is_linearized ? 5 : 40

        @testset "$wtn Wing" begin
            # ========================================================
            # Test 0: YAML Loading Verification
            # ========================================================
            @testset "YAML loading" begin
                sys = sam.definition

                @test length(sys.wings) == 1
                @test haskey(sys.wings, :main_wing)
                @test body_dynamics_type(sam, SymbolicAWEModels.wing_body(sam, 1)) ==
                      expected_dynamics_type

                @test haskey(sys.points, :le_left)
                @test haskey(sys.points, :te_left)
                @test haskey(sys.points, :le_center)
                @test haskey(sys.points, :te_center)
                @test haskey(sys.points, :le_right)
                @test haskey(sys.points, :te_right)
                @test haskey(sys.points, :kcu)
                @test haskey(sys.points, :steering_left)
                @test haskey(sys.points, :steering_right)

                @test run_value(sam, :points, :le_left, :is_wing_node)

                @test length(sam.transforms) == 1
                @test haskey(sam.transforms, :main_transform)
            end

            # ========================================================
            # Test 1: No forces → barely moves
            # ========================================================
            @testset "No wind no gravity" begin
                reset_state!(sam, set)
                set.g_earth = 0.0
                set.v_wind = 0.0
                test_init!(sam; prn=false)
                @show sam.set.wind_vec
                @show run_value(sam, :wings, 1, :heading)

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                init_wing_pos = copy(wing(:pos_w))
                init_kcu_pos = run_value(sam, :points, :kcu, :pos_w)

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=0)
                end

                wing_drift = norm(wing(:pos_w) - init_wing_pos)
                kcu_drift = norm(
                    run_value(sam, :points, :kcu, :pos_w) - init_kcu_pos
                )
                wing_speed = norm(wing(:vel_w))

                @test wing_drift < 1.0
                @test kcu_drift < 1.0
                @test wing_speed < 2.0

                println("  [$wtn] No forces: " *
                    "wing_drift=$(round(wing_drift; digits=3))" *
                    "m, kcu_drift=" *
                    "$(round(kcu_drift; digits=3))m, " *
                    "speed=$(round(wing_speed; digits=3))m/s")
            end

            # ========================================================
            # Test 2: Gravity → falls
            # ========================================================
            @testset "Gravity no wind" begin
                reset_state!(sam, set)
                set.v_wind = 0.0
                test_init!(sam; prn=false)

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                initial_z = wing(:pos_w)[3]

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=0)
                end

                final_z = wing(:pos_w)[3]

                @test final_z < initial_z

                println("  [$wtn] Gravity: z: " *
                    "$(round(initial_z; digits=2)) → " *
                    "$(round(final_z; digits=2))m")
            end

            # ========================================================
            # Test 3: Wind+gravity → stable (doesn't blow up)
            # ========================================================
            @testset "Wind+gravity stable" begin
                reset_state!(sam, set)

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                initial_norm = norm(wing(:pos_w))

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=1)
                end

                final_norm = norm(wing(:pos_w))

                @test final_norm < 2 * initial_norm

                println("  [$wtn] Stable: norm: " *
                    "$(round(initial_norm; digits=1)) → " *
                    "$(round(final_norm; digits=1))m")
            end

            # ========================================================
            # Test 4: Wind → kite moves
            # ========================================================
            @testset "Kite moves" begin
                reset_state!(sam, set)

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                initial_pos = copy(wing(:pos_w))

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=1)
                end

                displacement = norm(wing(:pos_w) - initial_pos)
                speed = norm(wing(:vel_w))

                @test displacement > 0.05
                @test speed > 0.05

                println("  [$wtn] Moves: " *
                    "disp=$(round(displacement; digits=2))m," *
                    " speed=$(round(speed; digits=2))m/s")
            end

            # ========================================================
            # Test 5: Wind → kite rotates
            # ========================================================
            @testset "Kite rotates" begin
                reset_state!(sam, set)

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                initial_Q = copy(wing(:Q_b_to_w))

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=1)
                end

                q_diff = norm(wing(:Q_b_to_w) - initial_Q)
                q_norm = norm(wing(:Q_b_to_w))

                @test q_diff > 0.001
                @test q_norm ≈ 1.0 atol = 1e-4

                println("  [$wtn] Rotates: " *
                    "q_diff=$(round(q_diff; digits=4)), " *
                    "q_norm=$(round(q_norm; digits=4))")
            end

            # ========================================================
            # Test 6: fix_sphere → radial motion only
            # ========================================================
            @testset "fix_sphere, $(authored ? "authored" : "set on the run")" for
                    authored in (false, true)
                reset_state!(sam, set)
                set.v_wind = 0.0
                rigid = expected_dynamics_type == SymbolicAWEModels.RIGID_DYNAMICS
                dynamic = [i for (i, point) in enumerate(sam.definition.points)
                           if point_type(point) == SymbolicAWEModels.DYNAMIC]
                if authored
                    foreach(i -> sam.definition.points[i].fix_sphere = true, dynamic)
                    wing_row = sam.definition.bodies[sam.definition.wings[1].body]
                    rigid && (wing_row.fix_sphere = true)
                    test_init!(sam; prn=false)
                else
                    test_init!(sam; prn=false)
                    for i in dynamic
                        set_run_value!(sam, :points, i, :fix_sphere, true)
                    end
                    rigid && set_run_value!(sam, :wings, 1, :fix_sphere, true)
                end
                @test all(i -> run_value(sam, :points, i, :fix_sphere) == true, dynamic)
                @test !rigid || run_value(sam, :wings, 1, :fix_sphere) == true

                # RIGID_DYNAMICS: fix_sphere constrains com_w
                # (not kcu, which shifts with rotation).
                # PARTICLE_DYNAMICS: no separate COM, check kcu directly.
                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                if expected_dynamics_type ==
                        SymbolicAWEModels.RIGID_DYNAMICS
                    p0 = copy(wing(:com_w))
                else
                    p0 = copy(
                        run_value(sam, :points, :kcu, :pos_w)
                    )
                end
                r̂0 = normalize(p0)

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=0)
                end

                if expected_dynamics_type == SymbolicAWEModels.RIGID_DYNAMICS
                    p1 = copy(wing(:com_w))
                else
                    p1 = copy(run_value(sam, :points, :kcu, :pos_w))
                end

                Δp = p1 - p0
                tangential = norm(Δp - dot(Δp, r̂0) * r̂0)
                @test tangential < 9e-3

                println("  [$wtn] fix_sphere: " *
                    "tangential=" *
                    "$(round(tangential; digits=6))")
            end

            @testset "find_steady_state! settles and releases its holds" begin
                reset_state!(sam, set)
                set_run_value!(sam, :winches, :main_winch, :brake, false)
                find_steady_state!(sam; t=n_steps * dt, dt)
                @test run_value(sam, :winches, :main_winch, :brake) == false
                @test expected_dynamics_type == SymbolicAWEModels.PARTICLE_DYNAMICS ||
                    run_value(sam, :wings, :main_wing, :fix_sphere) == false
                @test all(isfinite, run_value(sam, :points, :kcu, :pos_w))
            end

            # ========================================================
            # Test 7: fix_static → DYNAMIC points frozen
            # ========================================================
            @testset "fix_static, $(authored ? "authored" : "set on the run")" for
                    authored in (false, true)
                reset_state!(sam, set)
                set.v_wind = 0.0
                dynamic = [i for (i, point) in enumerate(sam.definition.points)
                           if point_type(point) == SymbolicAWEModels.DYNAMIC]
                if authored
                    foreach(i -> sam.definition.points[i].fix_static = true, dynamic)
                    test_init!(sam; prn=false)
                else
                    test_init!(sam; prn=false)
                    for i in dynamic
                        set_run_value!(sam, :points, i, :fix_static, true)
                    end
                end
                @test all(i -> run_value(sam, :points, i, :fix_static) == true, dynamic)

                # RIGID_DYNAMICS: kcu rides the wing body (BODY_STATIC),
                # not a DYNAMIC point, so fix_static has no effect on it.
                check_names = if expected_dynamics_type ==
                        SymbolicAWEModels.RIGID_DYNAMICS
                    [:steering_left, :steering_right]
                else
                    [:kcu, :steering_left,
                        :steering_right]
                end
                initial_positions = Dict(
                    n => copy(run_value(sam, :points, n, :pos_w))
                    for n in check_names
                )

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=0)
                end

                for name in check_names
                    drift = norm(
                        run_value(sam, :points, name, :pos_w) -
                        initial_positions[name]
                    )
                    drift_tol = if expected_dynamics_type ==
                            SymbolicAWEModels.RIGID_DYNAMICS
                        # RIGID_DYNAMICS keeps wing points on the rigid body;
                        # cross-platform solver differences can cause
                        # millimeter-level residual drift in this test.
                        5e-2
                    else
                        1e-5
                    end
                    @test drift < drift_tol
                end

                println("  [$wtn] fix_static: frozen")
            end

            # ========================================================
            # Test 8: High damping → slow motion
            # ========================================================
            @testset "High damping" begin
                # Undamped run
                reset_state!(sam, set)
                set.v_wind = 0.0
                test_init!(sam; prn=false)

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                init_pos = wing(:pos_w)

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=0)
                end

                undamped_speed = norm(wing(:vel_w))
                undamped_drift = norm(wing(:pos_w) - init_pos)

                # Damped run
                reset_state!(sam, set)
                set.v_wind = 0.0
                set_world_frame_damping(
                    sam.definition, 1000.0
                )
                test_init!(sam; prn=false)

                init_pos = wing(:pos_w)

                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=0)
                end

                damped_speed = norm(wing(:vel_w))
                damped_drift = norm(wing(:pos_w) - init_pos)

                @test damped_speed < 0.5 * undamped_speed
                @test damped_drift < 0.5 * undamped_drift

                println("  [$wtn] Damping: " *
                    "speed $(round(undamped_speed; digits=2))" *
                    " → $(round(damped_speed; digits=2))m/s," *
                    " drift $(round(undamped_drift; digits=2))" *
                    " → $(round(damped_drift; digits=2))m")
            end

            # ========================================================
            # Test 9: Aero force matches VSM sol.force in
            #         both lift and drag directions
            # ========================================================
            @testset "Force vs sol.force conservation" begin
                reset_state!(sam, set)
                test_init!(sam; prn=false, remake_vsm=true)
                for _ in 1:n_steps
                    next_step!(sam; dt, vsm_interval=1)
                end

                wing(quantity) = run_value(sam, :wings, :main_wing, quantity)
                sol_force =
                    Vector(sam.aero[1].vsm_solver.sol.force)

                # PARTICLE_DYNAMICS: sum distributed point forces
                # (scaled by aero_scale_chord)
                # RIGID_DYNAMICS: use wing(:aero_force_b) from
                # the ODE (Jacobian-extrapolated)
                if expected_dynamics_type ==
                        SymbolicAWEModels.PARTICLE_DYNAMICS
                    scale = 1.0 + sam.aero[1].aero_scale_chord
                    sol_force .*= scale
                    total_force = zeros(3)
                    for i in wing_nodes(sam, 1)
                        total_force .+= run_value(sam, :points, i, :aero_force_b)
                    end
                else
                    total_force =
                        Vector(wing(:aero_force_b))
                end

                # Drag = along apparent wind
                va = wing(:va_b)
                drag_dir = normalize(va)

                # Lift = perpendicular to wind, in the
                # force plane
                lift_vec = sol_force -
                    dot(sol_force, drag_dir) * drag_dir
                lift_dir = normalize(lift_vec)

                drag_sol = dot(sol_force, drag_dir)
                drag_tot = dot(total_force, drag_dir)
                lift_sol = dot(sol_force, lift_dir)
                lift_tot = dot(total_force, lift_dir)

                println("  [$wtn] Force conservation:")
                println("    drag: sol=" *
                    "$(round(drag_sol; digits=2)), " *
                    "model=$(round(drag_tot; digits=2))")
                println("    lift: sol=" *
                    "$(round(lift_sol; digits=2)), " *
                    "model=$(round(lift_tot; digits=2))")

                @test isapprox(drag_tot, drag_sol;
                    rtol=0.1)
                @test isapprox(lift_tot, lift_sol;
                    rtol=0.1)
            end
        end
    end

    # Cleanup
    rm(tmpdir; recursive=true)
end
nothing
