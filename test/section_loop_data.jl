# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Helpers of test_section_loops.jl and scripts/section_loop_figures.jl: the NACA 0012 pitch
# oscillations of the University of Glasgow dynamic stall database (Green & Giuni 2017,
# doi:10.5525/gla.researchdata.464) and the section model run at their angles.

using DelimitedFiles
using SymbolicAWEModels
using VortexStepMethod

const GLASGOW_DIR = joinpath(@__DIR__, "data", "glasgow_naca0012")

"""
    GLASGOW_RUNS

The Glasgow NACA 0012 sine pitch runs: mean angle [deg], reduced frequency `ωc/(2V)`
from each run's header. Amplitude 8°, Reynolds number 1.4–1.5·10⁶, Mach 0.12.
"""
const GLASGOW_RUNS = [
    "11011982" => (10, 0.0097507), "11012072" => (10, 0.050294),
    "11012152" => (10, 0.098965), "11012232" => (10, 0.14881),
    "11013011" => (15, 0.0099886), "11013321" => (15, 0.050529),
    "11013631" => (15, 0.10015), "11013941" => (15, 0.14892)]

"""
    glasgow_run(run) -> NamedTuple

The measured `alpha` [rad] and lift `cl` of the Glasgow run `run`, one phase-averaged
cycle.
"""
function glasgow_run(run)
    table = readdlm(joinpath(GLASGOW_DIR, "$run.csv"), ',', Float64; skipstart=1)
    return (alpha=deg2rad.(table[:, 1]), cl=table[:, 4])
end

"""
    section_panel(alpha, cl) -> panel

The panel of a one-panel unit-chord VortexStepMethod wing carrying the lift polar `cl` at
`alpha` [rad], with no drag or moment.
"""
function section_panel(alpha, cl)
    polar = (collect(alpha), collect(cl), zero(cl), zero(cl))
    wing = VortexStepMethod.Wing(1)
    for y in (0.5, -0.5)
        add_section!(wing, [0.0, y, 0.0], [1.0, y, 0.0], POLAR_VECTORS, polar)
    end
    refine!(wing)
    return BodyAerodynamics([wing]).panels[1]
end

"""
    glasgow_static_panel(; upstroke=true) -> panel

[`section_panel`](@ref) on one stroke of the Glasgow static NACA 0012 sweep, the upstroke
or the downstroke.
"""
function glasgow_static_panel(; upstroke=true)
    static = glasgow_run("11000011")
    top = argmax(static.alpha)
    stroke = upstroke ? (1:top) : (length(static.alpha):-1:(top + 1))
    return section_panel(static.alpha[stroke], static.cl[stroke])
end

"""
    pitch_fit(alpha) -> (; alpha_mean, amplitude, phases)

The sine `alpha_mean + amplitude·sin(phase)` through one sampled cycle `alpha`, and the
phase of each sample.
"""
function pitch_fit(alpha)
    n = length(alpha)
    phase = 2π .* (0:(n - 1)) ./ n
    sine = 2 / n * sum(alpha .* sin.(phase))
    cosine = 2 / n * sum(alpha .* cos.(phase))
    return (alpha_mean=sum(alpha) / n, amplitude=hypot(sine, cosine),
            phases=phase .+ atan(cosine, sine))
end

"""
    rms_error(model, measured)

Root mean square of `model - measured`.
"""
rms_error(model, measured) = sqrt(sum(abs2, model .- measured) / length(model))

"""
    glasgow_loop_errors(model; separation_chords=nothing) -> (errors, loops)

The root mean square lift error of [`section_lift_loop`](@ref) of `model` against each of
[`GLASGOW_RUNS`](@ref), and the loops themselves.
"""
function glasgow_loop_errors(model; separation_chords=nothing)
    measured = [glasgow_run(run) for (run, _) in GLASGOW_RUNS]
    loops = map(zip(GLASGOW_RUNS, measured)) do ((_, (_, k)), run)
        fit = pitch_fit(run.alpha)
        case = (; fit.alpha_mean, fit.amplitude, reduced_frequency=k)
        section_lift_loop(model, case; phases=fit.phases, separation_chords)
    end
    errors = [rms_error(loop.cl, run.cl) for (loop, run) in zip(loops, measured)]
    return errors, loops
end

"The separation time constants [chords] tried by [`separation_chords_fit`](@ref)."
const FIT_CHORDS = [1:20; 25:5:60]

"""
    separation_chords_fit(model) -> (; errors, each, shared)

The separation time constants of [`FIT_CHORDS`](@ref) with the least lift error on
[`GLASGOW_RUNS`](@ref): `errors[run, i]` at `FIT_CHORDS[i]`, the index `each[run]` of the
best for that run alone, and the index `shared` of the best for all runs together, weighted
equally.
"""
function separation_chords_fit(model)
    errors = stack(glasgow_loop_errors(model; separation_chords)[1]
                   for separation_chords in FIT_CHORDS)
    return (; errors, each=[argmin(row) for row in eachrow(errors)],
            shared=argmin(vec(sum(abs2, errors; dims=1))))
end

"""
    free_separation_errors(panel)

The root mean square lift error left on each of [`GLASGOW_RUNS`](@ref) when the separation
takes, at every sample, the value in `[0, 1]` that brings the lift of `panel` closest to the
measured one.
"""
free_separation_errors(panel) = map(GLASGOW_RUNS) do (run, _)
    measured = glasgow_run(run)
    separated = VortexStepMethod.separated_cl.(Ref(panel), measured.alpha)
    attached = VortexStepMethod.attached_cl.(Ref(panel), measured.alpha)
    rms_error(clamp.(measured.cl, separated, attached), measured.cl)
end

"""
    static_loop_errors()

The root mean square lift error on each of [`GLASGOW_RUNS`](@ref) of the Glasgow static
sweep without lags, read on its upstroke while the section pitches up and on its downstroke
while it pitches down.
"""
function static_loop_errors()
    up, down = glasgow_static_panel(), glasgow_static_panel(; upstroke=false)
    return map(GLASGOW_RUNS) do (run, _)
        measured = glasgow_run(run)
        rising = cos.(pitch_fit(measured.alpha).phases) .> 0
        cl = VortexStepMethod.calculate_cl.(ifelse.(rising, Ref(up), Ref(down)),
                                            measured.alpha)
        rms_error(cl, measured.cl)
    end
end

"""
    excess_lift_share(loop, measured)

The share of the squared lift error of `loop` from samples where the lift `measured` is
above it.
"""
function excess_lift_share(loop, measured)
    missing_lift = measured.cl .- loop.cl
    return sum(abs2, max.(missing_lift, 0)) / sum(abs2, missing_lift)
end

"""
    first_harmonic(signal, phases, amplitude) -> ComplexF64

The response `signal` to a pitch `amplitude·sin(phase)`, divided by it: real part in
phase, imaginary part a quarter period ahead.
"""
first_harmonic(signal, phases, amplitude) =
    complex(2 * sum(signal .* sin.(phases)), 2 * sum(signal .* cos.(phases))) /
    (length(signal) * amplitude)

"""
    THEODORSEN

Theodorsen's function `C(k) = F + iG` at reduced frequencies `k = ωc/(2V)`, evaluated from
the Bessel-function form in Theodorsen (1935), NACA Report 496, p. 8.
"""
const THEODORSEN = [0.05 => 0.9090 - 0.1306im, 0.1 => 0.8319 - 0.1723im,
                    0.2 => 0.7276 - 0.1886im, 0.5 => 0.5979 - 0.1507im]

"Jones's two-term approximation of Theodorsen's function at reduced frequency `k`."
jones(unsteady, k) = 1 - sum(unsteady.wagner_gains[i] * im * k /
                             (im * k + unsteady.wagner_rates[i]) for i in 1:2)

"""
    linear_panel()

[`section_panel`](@ref) with the thin-aerofoil lift `2π·α` from -30° to 30°.
"""
linear_panel() = section_panel(deg2rad.(-30:30), 2π .* deg2rad.(-30:30))

"""
    wagner_response(model, k) -> ComplexF64

The frequency response at reduced frequency `k` of the section `model` on
[`linear_panel`](@ref): its lift's first harmonic under a 1° pitch, over the lift of that
pitch.
"""
function wagner_response(model, k)
    phases = range(0, 2π; length=129)[1:128]
    case = (; alpha_mean=0.0, amplitude=deg2rad(1), reduced_frequency=k)
    loop = section_lift_loop(model, case; cycles=ceil(Int, 60k) + 6, phases)
    return first_harmonic(loop.cl ./ 2π, phases, deg2rad(1))
end
