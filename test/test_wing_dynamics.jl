# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_wing_dynamics.jl - Wing rigid body dynamics tests
#
# Tests quaternion dynamics with AERO_NONE (no aero forces):
# 1. Free fall: translational acc = g
# 2. Constant spin: ω about principal axis stays constant,
#    Q(t) matches analytical solution
# 3. Torque-free precession: transverse ω oscillates at
#    predicted frequency from linearized Euler equations

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, VortexStepMethod, KiteGeometry, MonolithBackend
using KiteUtils
using LinearAlgebra
using Statistics: mean

# ==================== YAML DEFINITIONS ==================== #

WING_FREEFALL_YAML = """
points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping,
            world_frame_damping, area, drag_coeff, body_idx]
  data:
    - [le_left,   [-0.5, 1.0, 2.0], BODY_STATIC, main_wing,
       ~, 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [te_left,   [0.5,  1.0, 2.2], BODY_STATIC, main_wing,
       ~, 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [le_center, [-0.5, 0.0, 2.5], BODY_STATIC, main_wing,
       ~, 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [te_center, [0.5,  0.0, 2.7], BODY_STATIC, main_wing,
       ~, 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [le_right,  [-0.5,-1.0, 2.0], BODY_STATIC, main_wing,
       ~, 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [te_right,  [0.5, -1.0, 2.2], BODY_STATIC, main_wing,
       ~, 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [ground,    [0.0, 0.0, 0.0],  STATIC, ~,
       ~, 0.0, 0.0, 0.0, 0.0, 0.0, ~]

stations:
  headers: [name, point_idxs, type, moment_frac, damping]
  data:
    - [left,   [le_left, te_left],     STATIC, 0.75, 50.0]
    - [center, [le_center, te_center], STATIC, 0.75, 50.0]
    - [right,  [le_right, te_right],   STATIC, 0.75, 50.0]

wings:
  data:
    - name: main_wing
      dynamics_type: RIGID_DYNAMICS
      aero_mode: AERO_NONE
      stations: [left, center, right]
      transform_idx: 0
      angular_damping: [0.0, 0.0, 0.0]
      aero_z_offset: 0.0
"""

# The wing of WING_FREEFALL_YAML with its mass on the body instead of the points,
# hung from a STATIC anchor by a heavy line to a hook above its COM.
WING_HANGING_YAML = replace(WING_FREEFALL_YAML,
    ", 0.5, 0.0, 0.0, 0.0, 0.0, main_wing]" => ", 0.0, 0.0, 0.0, 0.0, 0.0, main_wing]",
    """    - [ground,    [0.0, 0.0, 0.0],  STATIC, ~,
       ~, 0.0, 0.0, 0.0, 0.0, 0.0, ~]
""" => """    - [hook,      [0.0, 0.0, 2.5],  BODY_STATIC, main_wing,
       ~, 0.0, 0.0, 0.0, 0.0, 0.0, main_wing]
    - [anchor,    [0.0, 0.0, 6.0],  STATIC, ~,
       ~, 0.0, 0.0, 0.0, 0.0, 0.0, ~]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping,
            compression_frac, density]
  data:
    - [line, anchor, hook, nothing, 20.0, 100000.0, 5000.0, 0.1, 1000.0]
""",
    "      aero_z_offset: 0.0" => "      aero_z_offset: 0.0\n      extra_mass: 2.0\n" *
                               "      unit_inertia: [0.5, 0.5, 0.5, 0.0, 0.0, 0.0]")

SETTINGS_YAML = """
system:
    log_file: "data/wing_test"
    g_earth: 9.81

solver:
    solver: "FBDF"
    abs_tol: 0.0001
    rel_tol: 0.0001

kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "wing_test"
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

# ==================== HELPERS ==================== #

"""Hamilton product of quaternions [w, x, y, z]."""
function quat_multiply(p, q)
    return [
        p[1]*q[1] - p[2]*q[2] - p[3]*q[3] - p[4]*q[4],
        p[1]*q[2] + p[2]*q[1] + p[3]*q[4] - p[4]*q[3],
        p[1]*q[3] - p[2]*q[4] + p[3]*q[1] + p[4]*q[2],
        p[1]*q[4] + p[2]*q[3] - p[3]*q[2] + p[4]*q[1],
    ]
end

"""
Analytical quaternion for constant body-frame spin.

For dQ/dt = 0.5 * Omega(omega) * Q with constant omega,
the solution is Q(t) = Q0 * q_rot(|omega|*t, omega/|omega|).
"""
function analytical_quat_spin(Q0, omega, t)
    omega_mag = norm(omega)
    theta = omega_mag * t / 2
    n = omega / omega_mag
    q_rot = [cos(theta); sin(theta) .* n]
    return quat_multiply(Q0, q_rot)
end

"""
Linearized Euler equation coefficients for torque-free
precession about spin axis `k`.

Returns (p, q, C_pq, C_qp, Omega) where p, q are
transverse axis indices and the linearized dynamics are:
    d omega_p/dt = C_pq * omega_q
    d omega_q/dt = C_qp * omega_p
with precession frequency Omega = sqrt(-C_pq * C_qp).
"""
function precession_coeffs(I_b, k, omega0)
    p, q = sort(collect(setdiff(1:3, k)))
    if k == 1
        # d omega_2/dt = (I3-I1)*omega0/I2 * omega_3
        # d omega_3/dt = (I1-I2)*omega0/I3 * omega_2
        C_pq = (I_b[3] - I_b[1]) * omega0 / I_b[2]
        C_qp = (I_b[1] - I_b[2]) * omega0 / I_b[3]
    elseif k == 2
        # d omega_1/dt = (I2-I3)*omega0/I1 * omega_3
        # d omega_3/dt = (I1-I2)*omega0/I3 * omega_1
        C_pq = (I_b[2] - I_b[3]) * omega0 / I_b[1]
        C_qp = (I_b[1] - I_b[2]) * omega0 / I_b[3]
    else  # k == 3
        # d omega_1/dt = (I2-I3)*omega0/I1 * omega_2
        # d omega_2/dt = (I3-I1)*omega0/I2 * omega_1
        C_pq = (I_b[2] - I_b[3]) * omega0 / I_b[1]
        C_qp = (I_b[3] - I_b[1]) * omega0 / I_b[2]
    end
    @assert C_pq * C_qp < 0 "Rotation about axis $k " *
        "is unstable (intermediate inertia axis)"
    Omega = sqrt(-C_pq * C_qp)
    return (; p, q, C_pq, C_qp, Omega)
end

# ==================== TESTS ==================== #

"""
    winged_mass(set; fixed, kwargs...) -> SymbolicAWEModel

A free mass beside a wing without aerodynamics on the second of two bodies, `fixed` in the
world or free; `kwargs` go to the model.
"""
function winged_mass(set; fixed, kwargs...)
    body(name, x; kwargs...) = Body(; name, pos_ENU=[x, 0.0, 10.0], extra_mass=1.0,
                                    extra_inertia_KA=Matrix(1.0I, 3, 3), kwargs...)
    wing = KiteGeometry.Wing(; name=:wing, pos_ENU=[5.0, 0.0, 10.0], body=:winged,
        model=WingModel(; aero_mode="AeroNone", dynamics_type="RIGID_DYNAMICS"))
    sys = system_definition("winged_mass", set; wings=[wing],
        points=[Point(; name=:mass, pos_ENU=[0.0, 5.0, 10.0], extra_mass=1.0)],
        bodies=[body(:spare, 0.0), body(:winged, 5.0; fixed)])
    return SymbolicAWEModel(set, sys; kwargs...)
end

@testset "Wing Dynamics" begin
    pkg_root = dirname(@__DIR__)
    src_data_path = joinpath(
        pkg_root, "data", "2plate_kite")

    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(src_data_path, data_path; force=true)

    settings_path = joinpath(data_path, "settings.yaml")
    write(settings_path, SETTINGS_YAML)
    system_path = joinpath(data_path, "system.yaml")
    write(system_path,
        "system:\n  sim_settings: settings.yaml\n")

    set_data_path(data_path)
    set = Settings("system.yaml")

    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml");
        data_prefix=false
    )

    yaml_path = joinpath(data_path, "wing_freefall.yaml")
    write(yaml_path, WING_FREEFALL_YAML)

    sys, transforms = load_authoring(
        yaml_path;
        name="wing_freefall",
        set
    )
    aero = Dict(wing.name => AeroNone() for wing in sys.wings)

    @testset "Model setup" begin
        @test length(sys.bodies) == 1
        setup_sam = SymbolicAWEModel(nothing, sys; aero)
        body_idx = KiteGeometry.row_index(sys.bodies, :main_wing)
        setup_wing(quantity) = run_value(setup_sam, :bodies, body_idx, quantity)
        @test body_dynamics_type(setup_sam, body_idx) == SymbolicAWEModels.RIGID_DYNAMICS
        @test setup_sam.aero[SymbolicAWEModels.body_wing(setup_sam, body_idx)] isa AeroNone
        @test setup_wing(:extra_mass) == 0
        @test setup_wing(:total_mass) ≈ 3.0  # 6 points * 0.5 kg
        @test length(sys.segments) == 0
        # No ref points: body frame = world orientation, not principal.
        @test SymbolicAWEModels.initial_rotation(sys.bodies[body_idx]) ≈ I(3) atol=1e-12
        # This wing has a nonzero xz inertia product, so body ≠ principal.
        @test !isapprox(setup_wing(:R_b_to_p), I(3); atol=0.01)
    end

    sam = SymbolicAWEModel(set, sys; transforms, vsm_set, aero)
    test_init!(sam)
    wing(quantity) = run_value(sam, :bodies, :main_wing, quantity)
    set_wing!(quantity, value) = set_run_value!(sam, :bodies, :main_wing, quantity, value)

    # ================ Free fall ================ #

    @testset "Free fall acceleration = g" begin
        dt = 0.01
        for _ in 1:5
            next_step!(sam; dt, vsm_interval=0)
        end
        vel_before = wing(:vel_w)
        t_before = sam.integrator.t
        for _ in 1:10
            next_step!(sam; dt, vsm_interval=0)
        end
        vel_after = wing(:vel_w)
        elapsed = sam.integrator.t - t_before
        acc = (vel_after - vel_before) / elapsed

        @test acc[3] ≈ -9.81 atol=0.1
        @test abs(acc[1]) < 0.1
        @test abs(acc[2]) < 0.1
        @test norm(acc) ≈ 9.81 atol=0.15
    end

    # ============= Constant spin ============= #
    # Free-floating wing with initial omega about a
    # principal axis. No torque (AERO_NONE, no tethers)
    # so omega stays constant and Q(t) evolves
    # analytically as Q0 * q_rot(omega*t).

    @testset "Constant spin about principal axis" begin
        I_b = collect(wing(:inertia_principal))
        k = argmax(I_b)  # max I axis: always stable

        omega0 = 3.0  # rad/s
        omega_principal = zeros(3)
        omega_principal[k] = omega0
        # Body frame ≠ principal: express the principal-axis spin in body coords.
        omega_init = collect(wing(:R_b_to_p)' * omega_principal)
        set_wing!(:ω_b, omega_init)
        set_wing!(:vel_w, zeros(3))
        place!(sam; reset_vel=false)
        test_init!(sam; prn=false)

        Q0 = wing(:Q_b_to_w)
        println("  I_b = $(round.(I_b; digits=4))")
        println("  Spin axis = $k, omega0 = $omega0")
        println("  Q0 = $(round.(Q0; digits=4))")
        println("  ω_b after init = $(wing(:ω_b))")

        dt = 0.005
        T_rot = 2pi / omega0
        n_steps = round(Int, 3 * T_rot / dt)
        max_omega_err = 0.0
        max_q_err = 0.0
        max_norm_err = 0.0

        for _ in 1:n_steps
            next_step!(sam; dt, vsm_interval=0)
            t = sam.integrator.t

            # omega should stay constant
            omega_err = norm(wing(:ω_b) - omega_init)
            max_omega_err = max(max_omega_err, omega_err)

            # Q should match analytical solution
            Q_exp = analytical_quat_spin(Q0, omega_init, t)
            # Q and -Q represent the same rotation
            q_err = min(
                norm(wing(:Q_b_to_w) - Q_exp),
                norm(wing(:Q_b_to_w) + Q_exp))
            max_q_err = max(max_q_err, q_err)

            # Quaternion norm should be preserved
            norm_err = abs(norm(wing(:Q_b_to_w)) - 1.0)
            max_norm_err = max(max_norm_err, norm_err)
        end

        println("  Max |omega - omega0|: $max_omega_err")
        println("  Max |Q - Q_analytical|: $max_q_err")
        println("  Max ||Q| - 1|: $max_norm_err")

        @test max_omega_err < 1e-4
        @test max_q_err < 0.01
        @test max_norm_err < 1e-4
    end

    @testset "find_steady_state! leaves a fixed wing body alone" begin
        held = winged_mass(set; fixed=true)
        test_init!(held; prn=false)
        start = run_value(held, :wings, 1, :pos_w)
        find_steady_state!(held; t=0.3, dt=0.1)
        @test held.integrator.t ≈ 0.3
        @test run_value(held, :wings, 1, :pos_w) == start
    end

    @testset "a linear model's yaw rate is logged from the wing's own body" begin
        free = winged_mass(set; fixed=false, backend=MonolithBackend())
        test_init!(free; prn=false)
        logged = SysState(free)
        free.outputs = [free.prob.sys.body_ω_b[3, 2]]
        update_sys_state!(logged, [0.7], free, 0.0)
        @test logged.turn_rates[3] ≈ 0.7
    end

    # ========== init! takes the structure as placed ========== #

    @testset "init! keeps set velocities, place! zeros them" begin
        vel_set = [1.5, -0.7, 2.3]
        omega_set = collect(wing(:R_b_to_p)' * [0.0, 0.0, 4.0])

        set_wing!(:vel_w, vel_set)
        set_wing!(:ω_b, omega_set)
        test_init!(sam; prn=false)
        @test wing(:vel_w) ≈ vel_set atol=1e-10
        @test wing(:ω_b) ≈ omega_set atol=1e-10
        @test norm(wing(:com_vel)) > 1e-6
        @test norm(wing(:ω_p)) > 1e-6

        set_wing!(:vel_w, vel_set)
        set_wing!(:ω_b, omega_set)
        place!(sam)
        test_init!(sam; prn=false)
        @test norm(wing(:vel_w)) < 1e-10
        @test norm(wing(:ω_b)) < 1e-10
        @test norm(wing(:com_vel)) < 1e-10
        @test norm(wing(:ω_p)) < 1e-10
    end

    # ========== Torque-free precession ========== #
    # Spin about max-I axis with small perturbation on
    # a transverse axis. Linearized Euler equations
    # predict oscillation at frequency:
    #   Omega = omega0 * sqrt(|(I_b-I_k)(I_a-I_k)|
    #                         / (I_a * I_b))

    @testset "Torque-free precession" begin
        I_b = collect(wing(:inertia_principal))
        k = argmax(I_b)  # stable spin axis

        omega0 = 5.0
        eps = 0.05  # small perturbation (eps/omega0 = 1%)
        omega_init = zeros(3)
        omega_init[k] = omega0

        pc = precession_coeffs(I_b, k, omega0)
        omega_init[pc.p] = eps

        # omega_init is a principal-frame vector; ω_b is body frame.
        set_wing!(:ω_b, wing(:R_b_to_p)' * omega_init)
        set_wing!(:vel_w, zeros(3))
        place!(sam; reset_vel=false)
        test_init!(sam; prn=false)

        T_prec = 2pi / pc.Omega
        amp_q = abs(eps * pc.Omega / pc.C_pq)
        println("  I_b = $(round.(I_b; digits=4))")
        println("  Spin axis: $k, transverse: " *
            "($(pc.p), $(pc.q))")
        println("  Omega_predicted = " *
            "$(round(pc.Omega; digits=3)) rad/s")
        println("  T_prec = " *
            "$(round(T_prec; digits=3)) s")
        println("  Expected amp[$(pc.q)] = " *
            "$(round(amp_q; digits=5))")

        dt = 0.002
        t_total = 5 * T_prec
        n_steps = round(Int, t_total / dt)
        times = Float64[]
        omega_p_vals = Float64[]
        omega_q_vals = Float64[]
        omega_k_vals = Float64[]
        max_qp_norm_dev = 0.0

        for _ in 1:n_steps
            next_step!(sam; dt, vsm_interval=0)
            omega_principal = wing(:R_b_to_p) * wing(:ω_b)
            push!(times, sam.integrator.t)
            push!(omega_p_vals, omega_principal[pc.p])
            push!(omega_q_vals, omega_principal[pc.q])
            push!(omega_k_vals, omega_principal[k])
            max_qp_norm_dev = max(max_qp_norm_dev,
                abs(norm(wing(:Q_p_to_w)) - 1.0))
        end

        # Spin-axis omega stays constant
        omega_k_drift = maximum(abs.(omega_k_vals .- omega0))
        println("  Max spin-axis drift: $omega_k_drift")
        @test omega_k_drift < 0.01

        # Measure precession period from zero crossings
        # of omega_p (which oscillates around 0)
        crossings = Int[]
        for i in 2:lastindex(omega_p_vals)
            if omega_p_vals[i-1] * omega_p_vals[i] < 0
                push!(crossings, i)
            end
        end
        @test length(crossings) >= 4  # at least 2 full periods
        half_periods = [
            times[crossings[i+1]] - times[crossings[i]]
            for i in 1:(length(crossings)-1)]
        T_measured = 2 * mean(half_periods)
        println("  T_measured = " *
            "$(round(T_measured; digits=3)) s " *
            "(predicted: $(round(T_prec; digits=3)))")
        @test T_measured ≈ T_prec rtol=0.05

        # Rotational kinetic energy conservation:
        # E = 0.5 * sum(I_i * omega_i^2) (principal frame)
        E_initial = 0.5 * sum(I_b .* omega_init .^ 2)
        omega_final = collect(wing(:R_b_to_p) * wing(:ω_b))
        E_final = 0.5 * sum(I_b .* omega_final .^ 2)
        println("  E_initial = $(round(E_initial; digits=4))" *
            ", E_final = $(round(E_final; digits=4))")
        @test E_final ≈ E_initial rtol=0.01

        # Quaternion norm preserved. Q_b_to_w is derived (rot→quat, always
        # unit); Q_p_to_w is the integrated state that would drift without the
        # Baumgarte normalisation term in rigid_body_eqs.
        println("  Max ||Q_p| - 1|: $max_qp_norm_dev")
        @test norm(wing(:Q_b_to_w)) ≈ 1.0 atol=1e-4
        @test max_qp_norm_dev < 1e-4
    end

    # ====== Weight of a hanging wing ====== #
    # At rest the line carries the wing's own 2 kg and the half of the line that
    # hangs on its hook, and nothing else.

    @testset "Hanging wing weighs its total_mass" begin
        hanging_path = joinpath(data_path, "wing_hanging.yaml")
        write(hanging_path, WING_HANGING_YAML)
        hanging, hanging_transforms = load_authoring(hanging_path;
            name="wing_hanging", set)
        hanging_aero = Dict(wing.name => AeroNone() for wing in hanging.wings)
        hanging_sam = SymbolicAWEModel(set, hanging; transforms=hanging_transforms,
            vsm_set, aero=hanging_aero)
        hanging_wing(quantity) = run_value(hanging_sam, :bodies, :main_wing, quantity)
        line(quantity) = run_value(hanging_sam, :segments, :line, quantity)
        half_line = SymbolicAWEModels.segment_half_mass(
            line(:rest_length), line(:diameter), line(:density))
        @test hanging_wing(:extra_mass) == 2.0
        @test hanging_wing(:total_mass) ≈ 2.0 + half_line

        test_init!(hanging_sam)
        for _ in 1:100
            next_step!(hanging_sam; dt=0.01, vsm_interval=0)
        end
        @test norm(hanging_wing(:com_vel)) < 1e-3
        @test line(:force) ≈
            set.g_earth * (2.0 + half_line) rtol=1e-3
    end

    rm(tmpdir; recursive=true)
end
nothing
