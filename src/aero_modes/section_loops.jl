# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
    SectionLagModel

A two-dimensional section with the polars of a VortexStepMethod panel and the unsteady
lags of an [`UnsteadyAero`](@ref), pitching in a steady stream at unit chord and speed;
built by [`section_lag_model`](@ref), run by [`section_lift_loop`](@ref).
"""
struct SectionLagModel{P, A, C}
    problem::P
    alpha::A
    cl::C
end

"""
    section_lag_model(panel, unsteady) -> SectionLagModel

The section of [`SectionLagModel`](@ref) with the polars of `panel`, through the lags
`unsteady` switches on, in the equations one lag unit of a wing emits
([`wagner_lag_eqs`](@ref), [`separation_lag_eqs`](@ref), [`stall_delay_eqs`](@ref)).
"""
function section_lag_model(panel, unsteady::UnsteadyAero)
    unsteady.separation == NO_LAG || isfinite(panel.lift_slope) || error(
        "The panel's lift polar never rises through zero lift, so it has no attached " *
        "lift for the separation lag.")
    @parameters alpha_mean = 0.0 amplitude = 0.0 omega = 1.0
    @parameters separation_chords = unsteady.separation_chords
    @parameters stall_delay_chords = unsteady.stall_delay_chords
    @variables alpha_geo(t) alpha_eff(t) cl(t)
    eqs = Equation[alpha_geo ~ alpha_mean + amplitude * sin(omega * t)]
    initial = Dict()
    if unsteady.wagner == NO_LAG
        push!(eqs, alpha_eff ~ alpha_geo)
    else
        va_ref = [cos(alpha_geo), 0, sin(alpha_geo)]
        wagner, _, deficiency, steady = wagner_lag_eqs(unsteady.wagner_gains,
            unsteady.wagner_rates, [va_ref], [([1.0, 0, 0], [0, 0, 1.0], 1.0)])
        append!(eqs, wagner)
        push!(eqs, alpha_eff ~ alpha_geo - deficiency[1])
        merge!(initial, steady)
    end
    static_cl = make_callable_param(:static_cl,
                                    alpha -> VortexStepMethod.calculate_cl(panel, alpha))
    if unsteady.separation == NO_LAG
        push!(eqs, cl ~ static_cl(alpha_eff))
    else
        static = make_callable_param(:static_separation,
            alpha -> VortexStepMethod.static_separation(panel, alpha))
        attached = make_callable_param(:attached_cl,
            alpha -> VortexStepMethod.attached_cl(panel, alpha))
        separated = make_callable_param(:separated_cl,
            alpha -> VortexStepMethod.separated_cl(panel, alpha))
        @variables separation(t)[1:1]
        stall_shift = 0.0
        if unsteady.stall_delay
            delay, delay_vars, steady = stall_delay_eqs(stall_delay_chords, [alpha_eff],
                                                        [1.0], [1.0])
            append!(eqs, delay)
            stall_shift = last(delay_vars)[1]
            merge!(initial, steady)
        end
        lag, start = separation_lag_eqs(separation_chords, unsteady.separation_start,
            separation, [static(alpha_eff - stall_shift)], [1.0], [1.0])
        append!(eqs, lag)
        push!(eqs, cl ~ panel_lift(static_cl, alpha_eff, nothing,
                                   (separation[1], attached, separated)))
        merge!(initial, start)
    end
    @named section = System(eqs, t)
    system = mtkcompile(section)
    problem = ODEProblem(system, initial, (0.0, 1.0))
    return SectionLagModel(problem, system.alpha_geo, system.cl)
end

"""
    section_lift_loop(model, case; cycles=6, phases=range(0, 2π; length=129)[1:128],
                      constants...) -> (; alpha, cl)

The lift loop of `model` ([`SectionLagModel`](@ref)) pitching as
`α = alpha_mean + amplitude·sin(ω·t)` from `case = (; alpha_mean, amplitude,
reduced_frequency)`, angles in [rad] and `reduced_frequency = ω·c/(2V)`: `alpha` [rad]
and `cl` in the last of `cycles` periods, at each of `phases` `ω·t` [rad] in it.
`constants` replaces the `separation_chords` or `stall_delay_chords` [chords] the model was
built with, without a rebuild.
"""
function section_lift_loop(model::SectionLagModel, case; cycles=6,
                           phases=range(0, 2π; length=129)[1:128], constants...)
    omega = 2 * case.reduced_frequency
    period = 2π / omega
    times = (cycles - 1) * period .+ mod2pi.(phases) ./ omega
    problem = model.problem
    system = problem.f.sys
    parameters = [system.alpha_mean => case.alpha_mean,
                  system.amplitude => case.amplitude, system.omega => omega]
    append!(parameters, getproperty(system, name) => value for (name, value) in constants)
    run = remake(problem; tspan=(0.0, maximum(times)), p=parameters)
    solution = SciMLBase.solve(run, FBDF(); abstol=1e-9, reltol=1e-7)
    return (; alpha=solution(times; idxs=model.alpha).u,
            cl=solution(times; idxs=model.cl).u)
end
