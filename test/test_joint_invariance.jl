# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_joint_invariance.jl - A joint may only resist *deformation*. Rigid motion
# of the connected pair must produce no wrench at all. Every joint type runs
# through the same invariants, so a new type inherits the check by being added to
# `joint_cases`.
#
# The corotational argument (Yaw, "2D Corotational Beam Formulation", Walla Walla
# University, 2009): with respect to the co-rotating frame "the rigid body
# rotations and translations are zero and only local strain producing
# deformations remain" (§2). Eq. (16) gives the axial deformation as the e₁
# projection of the relative nodal movement, δuₗ = e₁ᵀδd₂₁, while eq. (18) gives
# the *frame rotation* as the transverse projection, δα = (1/L)e₂ᵀδd₂₁. So the
# transverse part of the relative nodal velocity is rigid frame spin carrying no
# strain: damping it brakes the assembly. Eq. (21), δθₗ = δθ − δα, is the same
# subtraction for the nodal rotations.
#
# Rayleigh damping (Alipour & Zareian, "Study Rayleigh Damping in Structures;
# Uncertainties and Treatments", 14th WCEE 2008): C = αM + βK, eq. (1.4), with β
# in seconds; the modal ratio is ζₙ = (α/2)(1/ωₙ) + (β/2)ωₙ, eq. (2.1). The βK
# half inherits K's rigid-body null space, so invariance is structural. The mass
# term αM is deliberately unavailable — it damps absolute velocity, which for an
# internal joint is exactly the defect these tests exist to catch.
#
# 1. Rigid motion (common translation + spin) conserves linear and angular
#    momentum, for every joint type.
# 2. Logarithmic decrement: one full damped period of a free oscillation decays
#    the velocity by exp(−2πζ/√(1−ζ²)) with ζ = βω/2 from eq. (2.1). Run on the
#    axial and torsional modes, this is what pins β to K rather than to anything
#    else with the right units.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry
using KiteUtils
using LinearAlgebra

INVARIANCE_SETTINGS_YAML = """
system:
    log_file: "data/joint_invariance_test"
    g_earth: 0.0
solver:
    solver: "FBDF"
    abs_tol: 1.0e-10
    rel_tol: 1.0e-10
kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "joint_invariance_test"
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

"""
    set_rigid_motion!(sam, omega, vel, ref)

Put every body of `sam` on one rigid-body motion: velocity `vel` at `ref`, spinning
at `omega`. Body frames start axis-aligned, so `ω_b == omega`.
"""
function set_rigid_motion!(sam, omega, vel, ref)
    for body_idx in eachindex(sam.definition.bodies)
        com_w = run_value(sam, :bodies, body_idx, :com_w)
        set_run_value!(sam, :bodies, body_idx, :vel_w, vel .+ omega × (com_w .- ref))
        set_run_value!(sam, :bodies, body_idx, :ω_b, omega)
    end
    return nothing
end

"""
    pair_momenta(sam, ref) -> (; linear, angular)

Linear momentum and angular momentum about `ref` of every body of `sam`.
"""
function pair_momenta(sam, ref)
    linear = zeros(3)
    angular = zeros(3)
    for body_idx in eachindex(sam.definition.bodies)
        body(quantity) = run_value(sam, :bodies, body_idx, quantity)
        vel = body(:vel_w)
        R_b_to_w = SymbolicAWEModels.quaternion_to_rotation_matrix(body(:Q_b_to_w))
        linear .+= body(:total_mass) .* vel
        angular .+= body(:total_mass) .* ((body(:com_w) .- ref) × vel) .+
                    R_b_to_w * (body(:inertia_principal) .* body(:ω_b))
    end
    return (; linear, angular)
end

"""
    log_decrement(zeta)

Velocity ratio across one full damped period of a free oscillation started from
rest at zero deflection: `exp(−2πζ/√(1−ζ²))`.
"""
log_decrement(zeta) = exp(-2π * zeta / sqrt(1 - zeta^2))

@testset "Joint rigid-motion invariance" begin
    pkg_root = dirname(@__DIR__)
    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(joinpath(pkg_root, "data", "2plate_kite"), data_path; force=true)
    write(joinpath(data_path, "settings.yaml"), INVARIANCE_SETTINGS_YAML)
    write(joinpath(data_path, "system.yaml"),
        "system:\n  sim_settings: settings.yaml\n")
    set_data_path(data_path)
    set = Settings("system.yaml")

    beam_length = 1.0
    body_mass = 1.5
    inertia = [0.02, 0.02, 0.02]
    EA = 1.0e4
    GJ = 50.0
    axial_stiffness = 500.0
    materials = [Material(; name=:breukels2011, law="breukels2011",
                          parameters=KiteGeometry.tube_law_parameters(:breukels2011))]

    """Two bodies `beam_length` apart, node A optionally clamped."""
    function pair_bodies(type_a=DYNAMIC)
        return (Body(; name=:nodeA, pos_ENU=[0.0, 0.0, 0.0], extra_mass=body_mass,
                     extra_inertia_KA=Matrix(Diagonal(inertia)), fixed=type_a == STATIC),
                Body(; name=:nodeB, pos_ENU=[beam_length, 0.0, 0.0], extra_mass=body_mass,
                     extra_inertia_KA=Matrix(Diagonal(inertia))))
    end

    """Two bodies joined by one Timoshenko element of `formulation`."""
    function timoshenko_pair(; damping=0.0, type_a=DYNAMIC, formulation=ForceLaws)
        node_a, node_b = pair_bodies(type_a)
        tube = Tube(; name=:tube, bodies=(:nodeA, :nodeB), diameter=0.1, pressure=3e4,
            material=:breukels2011,
            model=TimoshenkoTubeModel{formulation}(; EA, GA=1500.0, GJ, EIy=100.0,
                                                   EIz=100.0, shear_coeff=5 / 6, damping))
        return system_definition("joint_invariance_test", set; materials,
            bodies=[node_a, node_b], tubes=[tube])
    end

    """Two bodies joined by one lumped 6-DOF elastic tube of `formulation` with separated
    anchors."""
    function elastic_pair(; damping=0.0, type_a=DYNAMIC, formulation=ForceLaws)
        node_a, node_b = pair_bodies(type_a)
        # Anchors deliberately separated; coincident ones make Δv vanish anyway,
        # and only separated ones exercise the transport couple on body A.
        tube = Tube(; name=:tube, bodies=(:nodeA, :nodeB), diameter=0.1, pressure=3e4,
            material=:breukels2011,
            model=ElasticTubeModel{formulation}(; stiffness_axial=axial_stiffness,
                stiffness_shear=axial_stiffness, stiffness_torsion=20.0,
                stiffness_bending=20.0, damping,
                anchor_a=[0.25, 0.0, 0.0], anchor_b=[-0.25, 0.0, 0.0]))
        return system_definition("joint_invariance_test", set; materials,
            bodies=[node_a, node_b], tubes=[tube])
    end

    # Add a tube model here and it inherits the rigid-motion invariants.
    joint_cases = [
        ("Timoshenko tube, undamped", () -> timoshenko_pair()),
        ("Timoshenko tube, Rayleigh", () -> timoshenko_pair(; damping=0.02)),
        ("Elastic tube, undamped", () -> elastic_pair()),
        ("Elastic tube, Rayleigh", () -> elastic_pair(; damping=0.02)),
        ("Timoshenko tube from its energy, Rayleigh",
         () -> timoshenko_pair(; damping=0.02, formulation=StrainEnergy)),
        ("Elastic tube from its energy, Rayleigh",
         () -> elastic_pair(; damping=0.02, formulation=StrainEnergy)),
    ]

    for (label, build) in joint_cases
        @testset "$label: rigid motion produces no wrench" begin
            sam = SymbolicAWEModel(set, build())
            ref = [beam_length / 2, 0.0, 0.0]
            # Off-axis spin so every damping direction is exercised at once.
            omega = 0.7 .* normalize([1.0, 2.0, -3.0])
            vel = [0.3, -0.2, 0.5]
            set_rigid_motion!(sam, omega, vel, ref)
            place!(sam; reset_vel=false)
            test_init!(sam; prn=false)
            before = pair_momenta(sam, ref)
            spin_before = norm(run_value(sam, :bodies, :nodeB, :ω_b))
            elapsed = 1.0
            for _ in 1:200
                next_step!(sam; dt=elapsed / 200, vsm_interval=0)
            end
            after = pair_momenta(sam, ref .+ vel .* elapsed)
            spin_after = norm(run_value(sam, :bodies, :nodeB, :ω_b))
            @info "$label: rigid spin must not be damped." spin_before spin_after
            @test after.linear ≈ before.linear rtol=1e-4
            @test after.angular ≈ before.angular rtol=1e-4
            # |ω| itself is not conserved: the pair needs centripetal force, so it
            # stretches slightly and slows. A dashpot on the transverse relative
            # velocity gives τ = I/(c_t·|d|²) ≈ 4 ms, which wipes the spin out.
            @test spin_after > 0.97 * spin_before
        end
    end

    @testset "Timoshenko: axial logarithmic decrement" begin
        omega_n = sqrt(EA / (beam_length * body_mass))
        zeta = 0.05
        sam = SymbolicAWEModel(set,
            timoshenko_pair(; damping=2 * zeta / omega_n, type_a=STATIC))
        node_b(quantity) = run_value(sam, :bodies, :nodeB, quantity)
        speed = 0.2
        set_run_value!(sam, :bodies, :nodeB, :vel_w, [speed, 0.0, 0.0])
        set_run_value!(sam, :bodies, :nodeB, :ω_b, zeros(3))
        place!(sam; reset_vel=false)
        test_init!(sam; prn=false)
        period = 2π / (omega_n * sqrt(1 - zeta^2))
        for _ in 1:2000
            next_step!(sam; dt=period / 2000, vsm_interval=0)
        end
        expected = speed * log_decrement(zeta)
        @info "Axial: ζ = βω/2, δ = 2πζ/√(1−ζ²)." measured=node_b(:vel_w)[1] expected
        @test node_b(:vel_w)[1] ≈ expected rtol=5e-3
    end

    @testset "Timoshenko: torsional logarithmic decrement" begin
        omega_n = sqrt(GJ / (beam_length * inertia[1]))
        zeta = 0.05
        sam = SymbolicAWEModel(set,
            timoshenko_pair(; damping=2 * zeta / omega_n, type_a=STATIC))
        node_b(quantity) = run_value(sam, :bodies, :nodeB, quantity)
        spin = 0.2
        set_run_value!(sam, :bodies, :nodeB, :vel_w, zeros(3))
        set_run_value!(sam, :bodies, :nodeB, :ω_b, [spin, 0.0, 0.0])
        place!(sam; reset_vel=false)
        test_init!(sam; prn=false)
        period = 2π / (omega_n * sqrt(1 - zeta^2))
        for _ in 1:2000
            next_step!(sam; dt=period / 2000, vsm_interval=0)
        end
        expected = spin * log_decrement(zeta)
        @info "Torsion: ζ = βω/2 on GJ." measured=node_b(:ω_b)[1] expected
        @test node_b(:ω_b)[1] ≈ expected rtol=5e-3
    end

    @testset "Elastic tube: axial logarithmic decrement" begin
        omega_n = sqrt(axial_stiffness / body_mass)
        zeta = 0.05
        sam = SymbolicAWEModel(set,
            elastic_pair(; damping=2 * zeta / omega_n, type_a=STATIC))
        node_b(quantity) = run_value(sam, :bodies, :nodeB, quantity)
        speed = 0.2
        set_run_value!(sam, :bodies, :nodeB, :vel_w, [speed, 0.0, 0.0])
        set_run_value!(sam, :bodies, :nodeB, :ω_b, zeros(3))
        place!(sam; reset_vel=false)
        test_init!(sam; prn=false)
        period = 2π / (omega_n * sqrt(1 - zeta^2))
        for _ in 1:2000
            next_step!(sam; dt=period / 2000, vsm_interval=0)
        end
        expected = speed * log_decrement(zeta)
        @info "Elastic tube axial: ζ = βω/2." measured=node_b(:vel_w)[1] expected
        @test node_b(:vel_w)[1] ≈ expected rtol=1e-2
    end

    @testset "$label: analytic Jacobian matches forward mode" for (label, build) in
            joint_cases
        sam = SymbolicAWEModel(set, build())
        test_init!(sam; prn=false)
        integ = sam.integrator
        isnothing(integ.f.jac) && continue
        u = copy(integ.u); p = integ.p; t = integ.t
        analytic = dense_jacobian(integ.f, u, p, t)
        rhs = SymbolicAWEModels.SciMLBase.unwrapped_f(integ.f.f)
        forward = SymbolicAWEModels.ForwardDiff.jacobian(
            (du, x) -> rhs(du, x, p, t), similar(u), u)
        scale = max(maximum(abs, forward), eps())
        @info "$label: Jacobian" maxdiff=maximum(abs, analytic .- forward) scale
        @test maximum(abs, analytic .- forward) < 1e-6 * scale
    end

    # The damping terms are the ones that carry velocity into the Jacobian, so a
    # rigidity law with a slope discontinuity shows up here and nowhere else. Each
    # bending law is checked where its moment bends hardest: the Comer-Levy knee and
    # the Breukels curvature scale M_c/EI0.
    @testset "$label bending law is C1" for (label, law, curvature) in (
            ("Comer-Levy", comer_levy_bending_law(0.06, 0.3e5, 5.0e5), :knee),
            ("Breukels saturating", tube_saturating_bending_law(0.06, 0.3), :scale))
        bend = curvature === :knee ? law.curvature_knee : law.moment_collapse / law.EI0
        step = 1e-7 * max(bend, 1.0)
        below = (law(bend - step) - law(bend - 2step)) / step
        above = (law(bend + 2step) - law(bend + step)) / step
        # dEI/dκ runs on EI0/κ, so a kink is a finite fraction of that and the
        # law's own curvature over the offset step is many orders below it.
        scale = law.EI0 / bend
        @test isapprox(law(bend - step), law(bend + step); rtol=1e-4)  # C0
        @test isapprox(below, above; atol=1e-3 * scale)
    end

    rm(tmpdir; recursive=true)
end
nothing
