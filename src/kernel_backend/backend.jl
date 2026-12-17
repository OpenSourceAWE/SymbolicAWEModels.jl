# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The two hooks the package's `init!`/`next_step!` path needs from a backend.

"""
    build_prob!(::KernelBackend, sam; sparse=false, analytic_jacobian=true, prn=true)

Assemble the run `sam` into a [`KernelModel`](@ref) and wrap its right-hand side as an
`ODEProblem`, dropping the integrator of any earlier problem. The problem's parameter
object is our own flat numeric buffer and the right-hand side holds the callable store,
so `sync_params!` writes the run's values straight into both and the parameter's type is
the same for every model. `sparse`
hands the solver [`state_sparsity`](@ref) as the Jacobian prototype; without it the
Jacobian is dense, as the monolith's is. `analytic_jacobian` hands it a
[`KernelJacobian`](@ref) rather than leaving it to differentiate the right-hand side
numerically, unless [`build_jacobian`](@ref) declines to plan one; the plan is
evaluated once at the synchronised initial state and has to be finite there
([`check_jacobian_finite`](@ref)). The right-hand side and the Jacobian go into the
problem behind function wrappers, so the problem's type is the same for every model.
"""
function build_prob!(::KernelBackend, sam; sparse = false, analytic_jacobian = true,
                     prn = true)
    time = @elapsed model = assemble(sam; verbose = prn)
    if prn
        println("\tAssembled $(length(model.system.kernels)) kernels over " *
                "$(length(model.system.instances)) instances in $time seconds.")
        print_kernel_times(model.system)
    end
    rhs = KernelRHS(model.system, model.callables)
    step = SimFloat(1 / sam.set.sample_freq)
    prototype = sparse ? SimFloat.(model.system.sparsity) : nothing
    jacobian = nothing
    if analytic_jacobian
        time = @elapsed jacobian = build_jacobian(rhs; prn)
        prn && println("\tPlanned the analytical Jacobian in $time seconds.")
    end
    arguments = (model.u0, model.u0, model.params, zero(step))
    problem = ODEProblem(
        ODEFunction{true, SciMLBase.FunctionWrapperSpecialize}(
            SciMLBase.wrapfun_iip(rhs, arguments);
            mass_matrix = model.system.mass_matrix, jac_prototype = prototype,
            jac = wrap_jacobian(jacobian, prototype, arguments)),
        model.u0, (zero(step), step), model.params)
    sync_run_params!(model.param_sync, problem, sam)
    sam.callables = callable_types((reader for group in model.param_sync.callable_groups
                                    for reader in group.readers), sam)
    isnothing(jacobian) || check_jacobian_finite(jacobian, problem.u0, problem.p)
    sam.prob = ProbWithAttributes(; prob = problem,
        param_sync = model.param_sync, initial_sync = KernelInitialSync(model),
        set_set_values = KernelControlSetter(model, sam),
        get_set_values = nothing,
        get_all_state = KernelStateGetter(model, rhs, sam),
        lag_slots = [kernel_lag_slots(model, rhs, sam, wing_idx)
                     for wing_idx in eachindex(sam.definition.wings)])
    return true
end

"""
    wrap_jacobian(jacobian, prototype, (du, u, p, t))

`jacobian` behind a function wrapper taking `prototype`'s matrix type, or a dense
matrix where `prototype` is `nothing`, with the right-hand side's `u`, `p` and `t`.
`nothing` where `jacobian` is.
"""
wrap_jacobian(::Nothing, prototype, arguments) = nothing
function wrap_jacobian(jacobian, prototype, (du, u, p, t))
    matrix = isnothing(prototype) ? Matrix{eltype(u)} : typeof(prototype)
    return SciMLBase.FunctionWrappersWrappers.FunctionWrappersWrapper(
        SciMLBase.Void(jacobian), (Tuple{matrix, typeof(u), typeof(p), typeof(t)},),
        (Nothing,))
end

"""
    print_kernel_times(system)

List what each kernel cost to compile, dearest first, with how many instances share
it. Compilation is per kernel, so this is where a slow build has to be read: a large
model with few kernel types is cheap, a small one with many types is not.
"""
function print_kernel_times(system::KernelSystem)
    counts = zeros(Int, length(system.kernels))
    for instance in system.instances
        counts[instance.kernel] += 1
    end
    order = sortperm(system.compile_seconds; rev = true)
    for k in order
        @printf("\t  %-28s %7.2f s  ×%d\n", system.kernels[k].name,
                system.compile_seconds[k], counts[k])
    end
    return nothing
end

"""
    init_backend!(::KernelBackend, sam, solver; kwargs...)

Full `init!` path for the [`KernelBackend`](@ref): refresh the run's aero and wind,
assemble the problem from the run, and build the integrator with [`reinit!`](@ref),
dropping one of a problem no longer in use. The assembled problem is serialized to
`get_model_name`'s bin and read back on the next `init!` of the same structure,
exactly as the monolith's is — the kernels' `mtkcompile` is the slow part and it is
what the bin saves. `remake` forces a rebuild, `reload` re-reads the bin over an
in-memory build. The run's positions and rest lengths are pushed onto a reused
problem by [`KernelInitialSync`](@ref), so a bin stays valid across them; a parameter
no registry reader syncs keeps the value the run had when the bin was built, as on
the monolith.
"""
function init_backend!(::KernelBackend, sam, solver;
        adaptive = true, prn = true, reset_integrator = true, vsm_min_wind = 0.5,
        lin_vsm = true, sparse = false, analytic_jacobian = true, remake = false,
        reload = false)
    key = model_key(sam; sparse, analytic_jacobian)
    model_name = get_model_name(sam, key)
    model_path = joinpath(KiteUtils.get_data_path(), model_name)
    prn && @info "Model bin name: $model_name"
    loaded = load_serialized_model!(sam, model_path, key; remake, reload, prn)
    init_wind!(sam)
    if loaded && !isnothing(sam.prob)
        prn && @info "Reusing the assembled model, so no kernel is compiled here."
    else
        prn && @info "No model to reuse; assembling and compiling the kernels."
        build_prob!(KernelBackend(), sam; sparse, analytic_jacobian, prn)
        write_time = @elapsed serialize(model_path, sam.serialized_model)
        size = @sprintf("%.2f s, %.1f MB", write_time,
                        filesize(model_path) / 2^20)
        prn && @info "Wrote the assembled model ($size) to: \n\t$model_path"
    end
    integrator, _ = reinit!(sam, sam.prob, solver;
                            adaptive, reset_integrator, lin_vsm, vsm_min_wind, prn)
    return integrator
end

"""
    kernel_lag_slots(model, rhs, sam, wing_idx) -> LagSlots

The [`LagSlots`](@ref) of wing `wing_idx` of `sam` in the [`KernelModel`](@ref) `model`,
from the slots its whole-wing aero instance ([`ParticleWingAero`](@ref)) gives the lag
states; `rhs` evaluates the angles of attack they lag.
"""
function kernel_lag_slots(model::KernelModel, rhs, sam, wing_idx)
    mode = sam.aero[wing_idx]
    instance = get(model.aero_instances, wing_idx, 0)
    states(name) = buffer_slots(model.system, instance, :states, name)
    observables(name) = buffer_slots(model.system, instance, :observables, name)
    reader(name) = KernelObservedReader(rhs, observables(name))
    separation = separation_enabled(mode) ? states(Symbol("aero₊separation")) : Int[]
    delayed_alpha, stall_alpha = stall_delay_enabled(mode) ?
        (states(Symbol("aero₊delayed_alpha")), reader(Symbol("aero₊stall_alpha"))) :
        (Int[], nothing)
    wagner, wagner_alpha = wagner_enabled(mode) ?
        (permutedims(hcat(states(Symbol("aero₊wagner_state_1")),
                          states(Symbol("aero₊wagner_state_2")))),
         reader(Symbol("aero₊wagner_alpha"))) : (zeros(Int, 2, 0), nothing)
    delayed_motion, plate_motion = noncirculatory_enabled(mode) ?
        ([states(Symbol("aero₊delayed_normal_speed"));
          states(Symbol("aero₊delayed_pitch_rate"))],
         KernelObservedReader(rhs, [observables(Symbol("aero₊normal_speed"));
                                    observables(Symbol("aero₊pitch_rate"))])) :
        (Int[], nothing)
    return LagSlots(separation, delayed_alpha, stall_alpha, wagner, wagner_alpha,
                    delayed_motion, plate_motion)
end

"""
    KernelObservedReader(rhs, slots)

Callable `(target)` that evaluates the kernel right-hand side `rhs` at an ODE problem's
initial state or an integrator's current one and returns its observables at `slots`.
"""
struct KernelObservedReader{R}
    rhs::R
    slots::Vector{Int}
end

function (reader::KernelObservedReader)(target)
    scratch = refresh_outputs!(reader.rhs, state_values(target), parameter_values(target),
                               current_time(target))
    return scratch.observable[reader.slots]
end
