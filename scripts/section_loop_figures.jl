# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Draws the section-loop validation figures of docs/src/unsteady_aero.md: the lift loops
# of the Glasgow NACA 0012 pitch oscillations against the section model without lags, with
# both and with the stall delay, the lift error against the separation time constant, a loop
# of every other section, the loops along a finite wing, and the Wagner lag's frequency
# response against Jones and Theodorsen.
#
# Usage: julia --project=scripts scripts/section_loop_figures.jl

using CairoMakie
using SymbolicAWEModels
using VortexStepMethod

include(joinpath(dirname(@__DIR__), "test", "pitching_wing.jl"))

assets = joinpath(dirname(@__DIR__), "docs", "src", "assets")
colors = Makie.wong_colors()

lags = (; wagner=WING_LAG, separation=WING_LAG)
choices = ["static polar" => UnsteadyAero(), "both lags" => UnsteadyAero(; lags...),
           "both lags, stall delay" => UnsteadyAero(; lags..., stall_delay=true)]
closed(values) = [values; values[1]]

"""
    run_title(run) -> String

The pitch of a measured `run` of [`measured_loops`](@ref), for an axis title.
"""
function run_title(run)
    mean, amplitude = round.(rad2deg.((run.case.alpha_mean, run.case.amplitude)); digits=1)
    return "$(mean)° ± $(amplitude)°, k = $(round(run.case.reduced_frequency; digits=3))"
end

fitted = LOOP_SETS.glasgow_naca0012
panel = static_panel(fitted)
shown = [name => loop_errors(section_lag_model(panel, unsteady), fitted)
         for (name, unsteady) in choices]
figure = Figure(size=(1100, 600), fontsize=13)
for (index, run) in enumerate(measured_loops(fitted))
    row, column = fldmod1(index, 4)
    rms = join((round(errors[index]; digits=2) for (_, (errors, _)) in shown), " / ")
    axis = Axis(figure[row, column]; title=run_title(run), subtitle="rms $rms",
                xlabel=row == 2 ? "α [°]" : "", ylabel=column == 1 ? "cl" : "")
    for (color, (name, (_, loops))) in zip(colors, shown)
        loop = loops[index]
        lines!(axis, rad2deg.(closed(loop.alpha)), closed(loop.cl); color, label=name)
    end
    lines!(axis, rad2deg.(closed(run.alpha)), closed(run.cl); color=:black,
           label="measured")
end
Legend(figure[3, 1:4], figure.content[1]; orientation=:horizontal, framevisible=false)
save(joinpath(assets, "section_loops_glasgow.png"), figure)

others = [:glasgow_naca0015 => "05013041", :ames_slow => "8220", :ames_fast => "9217",
          :piziali_naca0015 => "R0806", :glasgow_naca0021 => "07013041",
          :osu_s809 => "C10h_14"]
figure = Figure(size=(1000, 640), fontsize=13)
for (position, (name, file)) in enumerate(others)
    row, column = fldmod1(position, 3)
    set = LOOP_SETS[name]
    index = findfirst(==(file), first.(set.runs))
    run = measured_loops(set)[index]
    results = [loop_errors(section_lag_model(static_panel(set), unsteady), set)
               for (_, unsteady) in choices]
    rms = join((round(errors[index]; digits=2) for (errors, _) in results), " / ")
    axis = Axis(figure[row, column]; title=set.label,
                subtitle="$(run_title(run)), rms $rms", subtitlesize=11,
                xlabel=row == 2 ? "α [°]" : "", ylabel=column == 1 ? "cl" : "")
    for (color, (label, _), (_, loops)) in zip(colors, choices, results)
        order = sortperm(mod2pi.(run.phases))
        lines!(axis, rad2deg.(closed(loops[index].alpha[order])),
               closed(loops[index].cl[order]); color, label)
    end
    if name == :osu_s809
        scatter!(axis, rad2deg.(run.alpha), run.cl; color=:black, markersize=5)
    else
        lines!(axis, rad2deg.(closed(run.alpha)), closed(run.cl); color=:black,
               label="measured")
    end
end
Legend(figure[3, 1:3], figure.content[1]; orientation=:horizontal, framevisible=false)
save(joinpath(assets, "section_loops_others.png"), figure)

wing_choices = ["both lags per section" => UnsteadyAero(; wagner=SECTION_LAG,
                                                        separation=SECTION_LAG),
                "both lags, stall delay" => UnsteadyAero(; wagner=SECTION_LAG,
                                                         separation=SECTION_LAG,
                                                         stall_delay=true)]
wings = [wing_loop_errors(pitching_wing_model(mktempdir(), unsteady))
         for (_, unsteady) in wing_choices]
figure = Figure(size=(1100, 560), fontsize=13)
for (row, index) in enumerate((1, 4)), (column, station) in enumerate(1:5)
    file, k = WING_RUNS[index]
    measured = measured_wing_loop(file)
    rms = join((round(errors[index, station]; digits=2) for (errors, _) in wings), " / ")
    mean = round(Int, rad2deg(measured.case.alpha_mean))
    axis = Axis(figure[row, column]; title="y/Y = $(WING_STATIONS[station])",
                subtitle="$(mean)° ± 4°, k = $k, rms $rms", subtitlesize=11,
                xlabel=row == 2 ? "α [°]" : "", ylabel=column == 1 ? "cl" : "",
                limits=(nothing, (0.3, 1.55)))
    for (color, (label, _), (_, loops)) in zip(colors[2:3], wing_choices, wings)
        alpha = measured.case.alpha_mean .+
                measured.case.amplitude .* sin.(loops[index].phases)
        lines!(axis, rad2deg.(closed(alpha)), closed(loops[index].cl[:, station]); color,
               label)
    end
    lines!(axis, rad2deg.(closed(measured.alpha)), closed(measured.cl[:, station]);
           color=:black, label="measured")
end
Legend(figure[3, 1:5], figure.content[1]; orientation=:horizontal, framevisible=false)
save(joinpath(assets, "section_loops_wing.png"), figure)

lagged = section_lag_model(panel, UnsteadyAero(; lags...))
fit = separation_chords_fit(lagged, fitted)
fitted_chords = FIT_CHORDS[fit.shared]
figure = Figure(size=(900, 380), fontsize=13)
for (column, alpha_mean) in enumerate((10, 15))
    axis = Axis(figure[1, column]; title="$(alpha_mean)° ± 8°", xscale=log10,
                xlabel="time constant T [chords]", xticks=[1, 2, 4, 8, 16, 32, 60],
                ylabel=column == 1 ? "rms lift error" : "", limits=(nothing, (0, 0.85)))
    vlines!(axis, 4; color=:gray, linestyle=:dash, label="default, T = 4")
    vlines!(axis, fitted_chords; color=:gray, label="one T for all, T = $fitted_chords")
    runs = findall(run -> abs(rad2deg(run.case.alpha_mean) - alpha_mean) < 1,
                   measured_loops(fitted))
    for (color, index) in zip(colors, runs)
        _, k = fitted.runs[index]
        lines!(axis, FIT_CHORDS, fit.errors[index, :]; color,
               label="k ≈ $(round(k; digits=2))")
        best = fit.each[index]
        scatter!(axis, FIT_CHORDS[best], fit.errors[index, best]; color, markersize=11)
    end
end
Legend(figure[1, 3], figure.content[1]; framevisible=false)
save(joinpath(assets, "section_loops_fit.png"), figure)

unsteady = UnsteadyAero(; wagner=WING_LAG)
model = section_lag_model(linear_panel(), unsteady)
responses = [wagner_response(model, k) for k in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]]
jones_curve = [jones(unsteady, k) for k in exp.(range(log(0.005), log(5); length=200))]
theodorsen = last.(THEODORSEN)
figure = Figure(size=(820, 340), fontsize=13)
axis = Axis(figure[1, 1]; xlabel="Re C(k)", ylabel="Im C(k)",
            title="Circulatory lift lag at k = ωc/(2V)")
lines!(axis, real.(jones_curve), imag.(jones_curve); color=colors[1], label="Jones")
scatter!(axis, real.(theodorsen), imag.(theodorsen); color=:black, marker=:xcross,
         markersize=12, label="Theodorsen, k = 0.05, 0.1, 0.2, 0.5")
scatter!(axis, real.(responses), imag.(responses); color=colors[2],
         label="section model, k = 0.02 … 0.8")
Legend(figure[1, 2], axis; framevisible=false)
save(joinpath(assets, "section_loops_wagner.png"), figure)
nothing
