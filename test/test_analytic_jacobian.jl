# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_analytic_jacobian.jl - the KernelBackend's composed Jacobian
#
# The Jacobian the solver is handed is composed from per-kernel local Jacobians
# and the constant wiring rather than differentiated globally, so it has to be
# checked against a global differentiation of the same right-hand side.
# Verifies:
# 1. It matches forward mode entry for entry
# 2. Every entry it writes is inside the declared sparsity pattern
# 3. It refreshes: a second state gives a different, still correct, matrix
# 4. `analytic_jacobian=false` leaves the solver to differentiate itself, in chunks of
#    the width its right-hand side is wrapped for
# 5. It stays finite on a `ContinuousAero` wing, whose `aero_panel` kernel is the
#    widest one the composition differentiates
# 6. A plan that is not finite errors instead of reaching the solver
# 7. The solver gets the right-hand side behind a function wrapper, and a Jacobian
#    that matches forward mode
# 8. Two models with different polars hand the solver the same problem, function and
#    parameter types, so its compiled code serves both

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KernelBackend, ForwardDiff, SciMLBase, VortexStepMethod,
    check_jacobian_finite
using KiteUtils
using LinearAlgebra

# ============================================================================
# YAML Configuration - a pulley bridle carrying a mass, which gives the wiring
# every shape the composition has to handle: several producers feeding one
# input, a weighted sum, and a component whose derivatives read an input its
# outputs ignore.
# ============================================================================
JACOBIAN_TEST_YAML = """
##################################
## Analytical Jacobian Test ######
##################################

variables:
  dyneema:
    youngs_modulus: 55.0e9
    damping_per_stiffness: 0.00077
    density: 724.0

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
  data:
    - [attach_left, [-2.0, 0.0, 10.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [attach_right, [2.0, 0.0, 10.0], STATIC, nothing, nothing, 0.0, 0.0, 0.0, 0.0, 0.0]
    - [pulley_point, [0.5, 0.0, 5.0], DYNAMIC, nothing, nothing, 0.0, 0.0, 0.0, 0.2, 0.9]
    - [weight, [0.0, 0.0, 0.0], DYNAMIC, nothing, nothing, 1.0, 0.0, 0.0, 0.3, 0.9]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, youngs_modulus, damping_per_stiffness, density, compression_frac]
  data:
    - [left_leg, attach_left, pulley_point, nothing, 5.0, dyneema, 0.01]
    - [right_leg, attach_right, pulley_point, nothing, 5.0, dyneema, 0.01]
    - [main_tether, pulley_point, weight, nothing, 5.0, dyneema, 0.01]

pulleys:
  headers: [name, segment_i, segment_j, type]
  data:
    - [main_pulley, left_leg, right_leg, DYNAMIC]
"""

JACOBIAN_SETTINGS_YAML = """
system:
    log_file: "data/jacobian_test"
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
    v_wind: 8.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [0.0, 0.0, 0.0]
    h_ref: 6.0
    profile_law: 1
"""

"""
    jacobian_test_model(; analytic_jacobian)

The bridle model on the [`KernelBackend`](@ref), initialised and stepped once.

The step is required, not cosmetic. `init!` sets each segment's rest length from its
point positions, so an unstepped model sits exactly where a segment's force changes
between slack and taut and the derivative does not exist there. Two differentiations
of the same right-hand side are then free to pick different one-sided slopes, and
they disagree by `1/compression_frac` — which looks exactly like a broken Jacobian
and is not one.
"""
function jacobian_test_model(; analytic_jacobian)
    tmpdir = mktempdir()
    write(joinpath(tmpdir, "jacobian_geometry.yaml"), JACOBIAN_TEST_YAML)
    write(joinpath(tmpdir, "settings.yaml"), JACOBIAN_SETTINGS_YAML)
    write(joinpath(tmpdir, "system.yaml"), "system:\n  sim_settings: settings.yaml\n")
    set_data_path(tmpdir)
    set = Settings("system.yaml")
    sys, transforms = load_authoring(joinpath(tmpdir, "jacobian_geometry.yaml");
                                                name="jacobian_test", set=set)
    sam = SymbolicAWEModel(set, sys; transforms, backend=KernelBackend())
    init!(sam; prn=false, remake=true, analytic_jacobian)
    next_step!(sam; dt=0.05)
    return sam
end

"""
    continuous_wing_model()

The 2plate particle wing under `ContinuousAero` on the [`KernelBackend`](@ref),
initialised with the analytical Jacobian and stepped once. Its `aero_panel`
kernel carries the widest input block the composition differentiates, and the
polars it calls have no symbolic derivative.
"""
function continuous_wing_model()
    data_path = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path; force=true)
    set_data_path(data_path)
    set = Settings("system.yaml")
    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml"); data_prefix=false)
    for vsm_wing_settings in vsm_set.wings
        vsm_wing_settings.spanwise_panel_distribution = VortexStepMethod.BILLOWING
    end
    sys, transforms = load_authoring(
        joinpath(data_path, "particle_structural_geometry.yaml");
        name="continuous_test", set)
    aero = Dict(wing.name => ContinuousAero() for wing in sys.wings)
    sam = SymbolicAWEModel(set, sys; transforms, backend=KernelBackend(), vsm_set, aero)
    init!(sam; prn=false, analytic_jacobian=true)
    next_step!(sam; dt=0.05)
    return sam
end

"""The argument types a solver's function wrapper `f` is compiled for."""
wrapped_signatures(f) =
    [wrapper.parameters[2] for wrapper in fieldtype(typeof(f), 1).parameters]

"""The forward-mode choice inside the solver's `autodiff`, sparse or not."""
solver_forward_mode(autodiff) =
    hasproperty(autodiff, :dense_ad) ? autodiff.dense_ad : autodiff

"""
The Jacobian the solver of `integrator` computes for itself at its last state, as
`calc_J` in OrdinaryDiffEqDifferentiation builds it for the Newton iteration.
"""
function solver_jacobian(integrator)
    differentiation = only(m for m in values(Base.loaded_modules)
                           if nameof(m) == :OrdinaryDiffEqDifferentiation)
    return differentiation.calc_J(integrator, integrator.cache.nlsolver.cache)
end

"""The global forward-mode Jacobian of the right-hand side `rhs` at the state `u`."""
forward_jacobian(rhs, u, p, t) =
    ForwardDiff.jacobian((du, x) -> rhs(du, x, p, t), similar(u), copy(u))

"""The composed Jacobian `sam`'s problem holds, out of its function wrapper."""
composed_jacobian(sam) = SciMLBase.unwrapped_f(sam.prob.prob.f.jac)

"""
The Jacobian `f` holds, the composed problem's by default, and a global forward-mode
one, at the state.
"""
function jacobian_pair(sam, f = sam.prob.prob.f)
    rhs = composed_jacobian(sam).rhs
    integrator = sam.integrator
    u, p, t = copy(integrator.u), integrator.p, integrator.t
    composed = dense_jacobian(f, u, p, t)
    return composed, forward_jacobian(rhs, u, p, t), rhs
end

@testset "Analytical Jacobian" begin
    data_path_before = get_data_path()
    sam = jacobian_test_model(; analytic_jacobian=true)
    wing = continuous_wing_model()
    plain = jacobian_test_model(; analytic_jacobian=false)

    @testset "Matches global forward mode" begin
        composed, reference, _ = jacobian_pair(sam)
        scale = maximum(abs, reference)
        @test scale > 1.0
        @test maximum(abs, composed .- reference) < 1e-8 * scale
        @test count(!iszero, composed) == count(!iszero, reference)
    end

    @testset "Stays inside the declared sparsity pattern" begin
        composed, _, rhs = jacobian_pair(sam)
        pattern = rhs.system.sparsity
        @test all(iszero(composed[i, j]) || pattern[i, j]
                  for i in axes(composed, 1), j in axes(composed, 2))
    end

    @testset "Refreshes with the state" begin
        composed, _, rhs = jacobian_pair(sam)
        integrator = sam.integrator
        moved = copy(integrator.u)
        moved .+= 0.05 .* (1:length(moved))
        again = zeros(length(moved), length(moved))
        composed_jacobian(sam)(again, moved, integrator.p, integrator.t)
        @test again != composed
        reference = forward_jacobian(rhs, moved, integrator.p, integrator.t)
        @test maximum(abs, again .- reference) < 1e-8 * maximum(abs, reference)
    end

    @testset "Stays finite through a ContinuousAero wing's panels" begin
        @test wing.integrator.t > 0.0
        composed, reference, _ = jacobian_pair(wing)
        @test all(isfinite, composed)
        scale = maximum(abs, reference)
        @test scale > 1.0
        @test maximum(abs, composed .- reference) < 1e-8 * scale
    end

    @testset "Can be turned off" begin
        @test isnothing(plain.prob.prob.f.jac)
        @test plain.integrator.t > 0.0
    end

    forward = solver_forward_mode(plain.integrator.alg.autodiff)
    chunk = typeof(forward).parameters[1]
    dual = ForwardDiff.Dual{typeof(forward.tag), Float64, chunk}
    signature = Tuple{Vector{dual}, Vector{dual}, Vector{Float64}, Float64}

    @testset "Left to the solver, is differentiated in chunks its wrapper takes" begin
        @test chunk == SymbolicAWEModels.KERNEL_JACOBIAN_CHUNK > 1
        @test signature in wrapped_signatures(plain.integrator.f.f)
    end

    @testset "Keeps the solver's chunked wrapper through a remake" begin
        remade = SciMLBase.remake(plain.prob.prob; u0 = copy(plain.prob.prob.u0))
        @test signature in wrapped_signatures(remade.f.f)
    end

    @testset "Left to the solver, its coloured Jacobian matches forward mode" begin
        integrator = plain.integrator
        rhs = SciMLBase.unwrapped_f(plain.prob.prob.f.f)
        reference = forward_jacobian(rhs, integrator.uprev, integrator.p, integrator.t)
        coloured = solver_jacobian(integrator)
        @test maximum(abs, coloured .- reference) < 1e-8 * maximum(abs, reference)
    end

    @testset "Reaches the solver behind a wrapper, with its Jacobian" begin
        handed = sam.integrator.f
        @test handed.f isa SciMLBase.FunctionWrappersWrappers.FunctionWrappersWrapper
        composed, reference, _ = jacobian_pair(sam, handed)
        @test maximum(abs, composed .- reference) < 1e-8 * maximum(abs, reference)
    end

    @testset "Hands the solver one problem type for every model" begin
        @test typeof(wing.prob.prob) == typeof(sam.prob.prob)
        @test typeof(wing.integrator.p) == typeof(sam.integrator.p)
        @test typeof(wing.integrator.f) == typeof(sam.integrator.f)
    end

    @testset "Errors on a plan that is not finite" begin
        jacobian = composed_jacobian(sam)
        integrator = sam.integrator
        @test isnothing(check_jacobian_finite(jacobian, integrator.u, integrator.p))
        broken = fill(NaN, length(integrator.u))
        @test_throws "not finite at the initial state" check_jacobian_finite(
            jacobian, broken, integrator.p)
    end

    set_data_path(data_path_before)
end
