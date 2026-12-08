# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Draws the section-loop validation figures of docs/src/unsteady_aero.md: the lift loops
# of the Glasgow NACA 0012 pitch oscillations against the section model with each lag
# setting, and the Wagner lag's frequency response against Jones and Theodorsen.
#
# Usage: julia --project=scripts scripts/section_loop_figures.jl

using CairoMakie
using SymbolicAWEModels
using VortexStepMethod

include(joinpath(dirname(@__DIR__), "test", "section_loop_data.jl"))

assets = joinpath(dirname(@__DIR__), "docs", "src", "assets")
settings = ["static polar" => UnsteadyAero(),
            "Wagner" => UnsteadyAero(; wagner=WING_LAG),
            "separation" => UnsteadyAero(; separation=WING_LAG),
            "Wagner and separation" => UnsteadyAero(; wagner=WING_LAG,
                                                    separation=WING_LAG)]
colors = Makie.wong_colors()

panel = glasgow_static_panel()
results = [name => glasgow_loop_errors(panel, unsteady) for (name, unsteady) in settings]
shown = results[[1, 4]]
closed(values) = [values; values[1]]
figure = Figure(size=(1100, 600), fontsize=13)
for (index, (run, (alpha_mean, k))) in enumerate(GLASGOW_RUNS)
    row, column = fldmod1(index, 4)
    rms = join((round(errors[index]; digits=2) for (_, (errors, _)) in shown), " / ")
    axis = Axis(figure[row, column]; title="$(alpha_mean)° ± 8°, k = $(round(k; digits=3))",
                subtitle="rms $rms", xlabel=row == 2 ? "α [°]" : "",
                ylabel=column == 1 ? "cl" : "")
    for (color, (name, (_, loops))) in zip(colors, shown)
        loop = loops[index]
        lines!(axis, rad2deg.(closed(loop.alpha)), closed(loop.cl); color, label=name)
    end
    measured = glasgow_run(run)
    lines!(axis, rad2deg.(closed(measured.alpha)), closed(measured.cl); color=:black,
           label="Glasgow, measured")
end
Legend(figure[3, 1:4], figure.content[1]; orientation=:horizontal, framevisible=false)
save(joinpath(assets, "section_loops_glasgow.png"), figure)

unsteady = UnsteadyAero(; wagner=WING_LAG)
alphas = deg2rad.(-30:30)
model = section_lag_model(section_panel(alphas, 2π .* alphas), unsteady)
phases = range(0, 2π; length=129)[1:128]
frequencies = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8]
responses = map(frequencies) do k
    case = (; alpha_mean=0.0, amplitude=deg2rad(1), reduced_frequency=k)
    loop = section_lift_loop(model, case; cycles=ceil(Int, 60k) + 6, phases)
    first_harmonic(loop.cl ./ 2π, phases, deg2rad(1))
end
jones_curve = [1 - sum(unsteady.wagner_gains[i] * im * k / (im * k + unsteady.wagner_rates[i])
                       for i in 1:2) for k in exp.(range(log(0.005), log(5); length=200))]
theodorsen = [0.9090 - 0.1306im, 0.8319 - 0.1723im, 0.7276 - 0.1886im, 0.5979 - 0.1507im]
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
