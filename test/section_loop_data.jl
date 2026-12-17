# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Helpers of test_section_loops.jl and scripts/section_loop_figures.jl: published lift loops
# of sections pitching through stall, and the section model run at their angles.

using DelimitedFiles
using SymbolicAWEModels
using VortexStepMethod

"""
    LOOP_SETS

The measured lift loops, one entry per section and tunnel. `runs` gives each file of
`test/data/<directory>` its reduced frequency `ωc/(2V)` and `static` the files of the static
lift, each with the angles [deg] it is read between. `glasgow_naca0012` is the set the
constants are fitted on; the others only judge them.

- `glasgow_*`: Green & Giuni (2017), doi:10.5525/gla.researchdata.464; 10° ± 8° then
  15° ± 8°, Reynolds number 1.5·10⁶, Mach 0.12.
- `ames_slow`, `ames_fast`: NACA 0012 of McAlister, Pucci, McCroskey & Carr (1982), NASA
  TM-84245, read off its plots: Mach 0.07–0.18 and 0.22–0.30, Reynolds number
  1–2.5·10⁶ and 3–3.9·10⁶.
- `piziali_naca0015`: the two-dimensional model of Piziali (1994), NASA TM-4632, tripped,
  read off its plots, mean of the stations 0.263, 0.5 and 0.842 of the tunnel width; 13° and
  15° ± 4°, Reynolds number 1.95·10⁶, Mach 0.29.
- `osu_s809`: Ramsay, Hoffman & Gregorek (1995), NREL/TP-442-7817, from
  doi:10.5281/zenodo.1135424; three mean angles at ± 5.5° then ± 10°, Reynolds number 10⁶.
"""
const LOOP_SETS = (;
    glasgow_naca0012=(; label="NACA 0012, Glasgow", directory="glasgow_naca0012",
        static=["11000011" => (-Inf, Inf)],
        runs=["11011982" => 0.0097507, "11012072" => 0.050294, "11012152" => 0.098965,
              "11012232" => 0.14881, "11013011" => 0.0099886, "11013321" => 0.050529,
              "11013631" => 0.10015, "11013941" => 0.14892]),
    glasgow_naca0015=(; label="NACA 0015, Glasgow", directory="glasgow_naca0015",
        static=["05000051" => (-Inf, Inf)],
        runs=["05012021" => 0.0106, "05012101" => 0.0524, "05012181" => 0.1041,
              "05012261" => 0.1562, "05012481" => 0.0103, "05012761" => 0.0508,
              "05013041" => 0.1023, "05013321" => 0.1544]),
    ames_slow=(; label="NACA 0012, Ames, Mach ≤ 0.18", directory="mcalister_naca0012",
        static=["12102" => (-Inf, 11), "12020" => (11, Inf)],
        runs=["9112" => 0.050, "8114" => 0.099, "8116" => 0.149, "8214" => 0.100,
              "8220" => 0.099, "8222" => 0.149]),
    ames_fast=(; label="NACA 0012, Ames, Mach ≥ 0.22", directory="mcalister_naca0012",
        static=["12102" => (-Inf, 11), "12020" => (11, Inf)],
        runs=["9202" => 0.098, "9203" => 0.098, "9222" => 0.0241, "9223" => 0.0481,
              "9307" => 0.1447, "10022" => 0.0976, "9214" => 0.0488, "9217" => 0.0983,
              "9218" => 0.1509, "10118" => 0.1020, "10208" => 0.0990]),
    piziali_naca0015=(; label="NACA 0015, Piziali, Mach 0.29", directory="piziali_naca0015",
        static=["static_2d" => (-Inf, Inf)],
        runs=["R0802" => 0.096, "R0805" => 0.038, "R0806" => 0.096, "R0807" => 0.134]),
    glasgow_naca0021=(; label="NACA 0021, Glasgow", directory="glasgow_naca0021",
        static=["07000051" => (-Inf, Inf)],
        runs=["07012021" => 0.0104, "07012101" => 0.0521, "07012181" => 0.1047,
              "07012261" => 0.1562, "07012481" => 0.0101, "07012761" => 0.0511,
              "07013041" => 0.1008, "07013321" => 0.1475]),
    osu_s809=(; label="S809, Ohio State", directory="osu_s809",
        static=["static" => (-Inf, Inf)],
        runs=["C$(amplitude)$(speed)_$mean" => k for (amplitude, frequencies) in
                  ((5, (0.026, 0.050, 0.077)), (10, (0.026, 0.052, 0.078)))
              for mean in (8, 14, 20) for (speed, k) in zip("lmh", frequencies)]))

"""
    read_lift(set, file) -> (; alpha, cl, phases)

The angle of attack [rad] and lift in `file` of the [`LOOP_SETS`](@ref) entry `set`, and
the pitch phase [rad] of each sample: the file's own, or one cycle in even steps.
"""
function read_lift(set, file)
    table, header = readdlm(joinpath(@__DIR__, "data", set.directory, "$file.csv"), ',',
                            Float64; header=true)
    column(name) = table[:, findfirst(==(name), vec(header))]
    n = size(table, 1)
    phases = "phase_deg" in header ? deg2rad.(column("phase_deg")) : 2π .* (0:(n - 1)) ./ n
    return (; alpha=deg2rad.(column("alpha_deg")), cl=column("Cl"), phases)
end

"""
    measured_loops(set) -> Vector

Each run of the [`LOOP_SETS`](@ref) entry `set`: its samples `alpha` [rad] and `cl`, the
pitch `case` [`section_lift_loop`](@ref) takes and the `phases` of the samples in it.
"""
measured_loops(set) = map(set.runs) do (file, reduced_frequency)
    run = read_lift(set, file)
    fit = pitch_fit(run.alpha, run.phases)
    return (; run.alpha, run.cl, fit.phases,
            case=(; fit.alpha_mean, fit.amplitude, reduced_frequency))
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
    static_panel(set; upstroke=true) -> panel

[`section_panel`](@ref) on one stroke of the static lift of the [`LOOP_SETS`](@ref) entry
`set`, the upstroke or the downstroke.
"""
function static_panel(set; upstroke=true)
    alpha, cl = Float64[], Float64[]
    for (file, (low, high)) in set.static
        sweep = read_lift(set, file)
        top = argmax(sweep.alpha)
        stroke = upstroke ? (1:top) : (length(sweep.alpha):-1:(top + 1))
        kept = filter(i -> low <= rad2deg(sweep.alpha[i]) < high, stroke)
        append!(alpha, sweep.alpha[kept])
        append!(cl, sweep.cl[kept])
    end
    return section_panel(alpha, cl)
end

"""
    static_hysteresis(set) -> (; alpha, excess)

How much more lift the static sweep of the [`LOOP_SETS`](@ref) entry `set` gives on its
upstroke than on its downstroke, at every quarter degree `alpha` [deg] from 8° to 23°.
"""
function static_hysteresis(set)
    up, down = static_panel(set), static_panel(set; upstroke=false)
    alpha = 8:0.25:23
    cl(panel) = VortexStepMethod.calculate_cl.(Ref(panel), deg2rad.(alpha))
    return (; alpha, excess=cl(up) .- cl(down))
end

"""
    pitch_fit(alpha, phases) -> (; alpha_mean, amplitude, phases)

The sine `alpha_mean + amplitude·sin(phase)` closest to the samples `alpha` at `phases`
[rad], and the phase of each sample in it.
"""
function pitch_fit(alpha, phases)
    alpha_mean, sine, cosine = [ones(length(alpha)) sin.(phases) cos.(phases)] \ alpha
    return (; alpha_mean, amplitude=hypot(sine, cosine),
            phases=phases .+ atan(cosine, sine))
end

"""
    rms_error(model, measured)

Root mean square of `model - measured`.
"""
rms_error(model, measured) = sqrt(sum(abs2, model .- measured) / length(model))

"""
    loop_errors(model, set; constants...) -> (errors, loops)

The root mean square lift error of [`section_lift_loop`](@ref) of `model` against each run
of the [`LOOP_SETS`](@ref) entry `set`, and the loops themselves.
"""
function loop_errors(model, set; constants...)
    measured = measured_loops(set)
    loops = [section_lift_loop(model, run.case; run.phases, constants...)
             for run in measured]
    return [rms_error(loop.cl, run.cl) for (loop, run) in zip(loops, measured)], loops
end

"The root mean square of `errors`, which weights every run equally."
shared_error(errors) = sqrt(sum(abs2, errors) / length(errors))

"The separation time constants [chords] tried by [`separation_chords_fit`](@ref)."
const FIT_CHORDS = [1:20; 25:5:60]

"""
    separation_chords_fit(model, set) -> (; errors, each, shared)

The separation time constants of [`FIT_CHORDS`](@ref) with the least lift error on the
[`LOOP_SETS`](@ref) entry `set`: `errors[run, i]` at `FIT_CHORDS[i]`, the index `each[run]` of the
best for that run alone, and the index `shared` of the best for all runs together, weighted
equally.
"""
function separation_chords_fit(model, set)
    errors = stack(loop_errors(model, set; separation_chords)[1]
                   for separation_chords in FIT_CHORDS)
    return (; errors, each=[argmin(row) for row in eachrow(errors)],
            shared=argmin(vec(sum(abs2, errors; dims=1))))
end

"""
    free_separation_errors(panel, set)

The root mean square lift error left on each run of the [`LOOP_SETS`](@ref) entry `set` when
the separation takes, at every sample, the value in `[0, 1]` that brings the lift of `panel`
closest to the measured one.
"""
free_separation_errors(panel, set) = map(measured_loops(set)) do measured
    separated = VortexStepMethod.separated_cl.(Ref(panel), measured.alpha)
    attached = VortexStepMethod.attached_cl.(Ref(panel), measured.alpha)
    rms_error(clamp.(measured.cl, separated, attached), measured.cl)
end

"""
    static_loop_errors(set)

The root mean square lift error on each run of the [`LOOP_SETS`](@ref) entry `set` of its
static sweep without lags, read on its upstroke while the section pitches up and on its downstroke
while it pitches down.
"""
function static_loop_errors(set)
    up, down = static_panel(set), static_panel(set; upstroke=false)
    return map(measured_loops(set)) do measured
        rising = cos.(measured.phases) .> 0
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
                    0.2 => 0.7276 - 0.1886im, 0.3 => 0.6650 - 0.1793im,
                    0.5 => 0.5979 - 0.1507im, 0.8 => 0.5541 - 0.1165im,
                    1.0 => 0.5394 - 0.1003im]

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
