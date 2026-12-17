# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Find the wind speed at which a beam wing flutters. The wing is Goland's cantilever
# (`goland_wing.jl`). The sweep follows its bending and torsion oscillations through the
# eigenvalues of `state_jacobian`, with and without the unsteady corrections, and checks the
# predicted flutter speed in time: a kicked wing swings down just below it and up just above
# it. Prints the flutter points and saves `flutter_boundary.png`.

using Pkg
if Base.active_project() != joinpath(@__DIR__, "Project.toml")
    Pkg.activate(@__DIR__)
end

using CairoMakie
using KiteUtils: next_step!

include("goland_wing.jl")

speeds = 20.0:10.0:180.0  # [m/s]
n_tubes = 6

"""
    plot_sweep!(growth_axis, frequency_axis, sam, label, color) -> Float64

Draw the growth rate and frequency of the two slowest oscillations of the wing `sam` over
`speeds`, print its flutter point under `label` and return its flutter speed [m/s].
"""
function plot_sweep!(growth_axis, frequency_axis, sam, label, color)
    modes = reduce(hcat, [wing_modes(sam, speed)[1:2] for speed in speeds])
    for mode in eachrow(modes)
        scatterlines!(growth_axis, speeds, real.(mode); label, color)
        scatterlines!(frequency_axis, speeds, imag.(mode) ./ 2π; label, color)
    end
    flutter_speed, frequency = flutter_point(sam, speeds)
    println("$label: flutter at $(round(flutter_speed; digits=1)) m/s and ",
            "$(round(frequency / 2π; digits=2)) Hz")
    return flutter_speed
end

"""
    kicked_tip(sam, speed; force=500.0, kick=0.02, duration=1.0, dt=1e-3)

Times [s] and heights of the wing tip's centre of mass [m] in wind of `speed` [m/s], after
a `force` [N] upwards on it for the first `kick` seconds.
"""
function kicked_tip(sam, speed; force=500.0, kick=0.02, duration=1.0, dt=1e-3)
    start_in_wind!(sam, speed)
    tip = Symbol(:node_, n_tubes)
    times = dt:dt:duration
    set_run_value!(sam, :bodies, tip, :ext_force_w, [0, 0, force])
    heights = zeros(length(times))
    for (step, time) in enumerate(times)
        time > kick && set_run_value!(sam, :bodies, tip, :ext_force_w, zeros(3))
        next_step!(sam; dt, vsm_interval=0)
        heights[step] = run_value(sam, :bodies, tip, :pos_w)[3]
    end
    return times, heights
end

figure = Figure(; size=(1000, 700))
growth_axis = Axis(figure[1, 1]; ylabel="growth rate [1/s]", limits=(nothing, (-30, 30)),
                   title="Two slowest oscillations of Goland's wing")
frequency_axis = Axis(figure[2, 1]; xlabel="wind speed [m/s]", ylabel="frequency [Hz]")
time_axis = Axis(figure[1:2, 2]; xlabel="time [s]", ylabel="tip height [mm]",
                 title="Tip after a kick, with lag and non-circulatory loads",
                 limits=(nothing, (-16, 16)))
hlines!(growth_axis, 0; color=:gray, linestyle=:dash)

steady_wing = goland_wing(UnsteadyAero(); n_tubes)
plot_sweep!(growth_axis, frequency_axis, steady_wing, "steady polars", Cycled(1))
unsteady_wing = goland_wing(UnsteadyAero(; wagner=SECTION_LAG, noncirculatory=true); n_tubes)
flutter_speed = plot_sweep!(growth_axis, frequency_axis, unsteady_wing,
                            "lag and non-circulatory loads", Cycled(2))
for factor in (0.95, 1.05)
    times, heights = kicked_tip(unsteady_wing, factor * flutter_speed)
    lines!(time_axis, times, 1e3 .* heights;
           label="$(round(Int, 100factor)) % of the flutter speed")
end
Legend(figure[3, 1], growth_axis; merge=true, orientation=:horizontal)
Legend(figure[3, 2], time_axis; orientation=:horizontal)
save("flutter_boundary.png", figure)
