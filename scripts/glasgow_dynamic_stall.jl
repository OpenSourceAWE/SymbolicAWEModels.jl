# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Writes test/data/glasgow_naca0012/<run>.csv from the University of Glasgow dynamic stall
# database (Green & Giuni 2017, doi:10.5525/gla.researchdata.464, CC BY 4.0): the
# phase-averaged pressures of the NACA 0012 runs the separation lag is validated against,
# integrated over the section into normal force, lift and quarter-chord moment.
#
# Usage: julia --project=scripts scripts/glasgow_dynamic_stall.jl <GU_dynamic_stall dir>

const RUNS = ["11000011",                                      # static, -5° to 25° and back
              "11011982", "11012072", "11012152", "11012232",  # 10° ± 8°
              "11013011", "11013321", "11013631", "11013941"]  # 15° ± 8°
const NACA0012 = 11
const THICKNESS = 0.12

"Half thickness of a NACA 00xx section of `thickness` at chord fraction `x`."
naca_half_thickness(x, thickness) =
    5thickness * (0.2969sqrt(x) - 0.126x - 0.3516x^2 + 0.2843x^3 - 0.1015x^4)

"""
    tap_points(database) -> Vector{NTuple{2,Float64}}

Chord-wise and normal coordinates of the NACA 0012 pressure taps, from the upper trailing
edge round the leading edge to the lower trailing edge.
"""
function tap_points(database)
    lines = readlines(joinpath(database, "TransducerLocations.dat"))
    xs = parse.(Float64, split(lines[1 + NACA0012]))
    leading_edge = argmin(xs)
    return [(x, (i <= leading_edge ? 1 : -1) * naca_half_thickness(x, THICKNESS))
            for (i, x) in enumerate(xs)]
end

"""
    run_samples(database, run) -> Vector{Vector{Float64}}

The phase-averaged samples of `run`, each the dynamic pressure, the tap pressure
coefficients and the angle of attack [deg].
"""
function run_samples(database, run)
    values = parse.(Float64, split(read(joinpath(database, "CorrectedFiles", "$run.dat"),
                                        String)))
    header = values[1:32]
    Int(header[30]) == NACA0012 || error("run $run is not on the NACA 0012 model")
    width = 30 + 2
    data = values[33:end]
    return [data[i:(i + width - 1)] for i in 1:width:(length(data) - width + 1)]
end

"""
    section_loads(points, cp, alpha_deg) -> (cn, cm, cl)

Normal force, quarter-chord moment (nose up positive) and lift coefficients of the
pressure coefficients `cp` at the taps `points`, integrated by the trapezoidal rule.
"""
function section_loads(points, cp, alpha_deg)
    cn = tangential = cm = 0.0
    for i in 1:(length(points) - 1)
        (x0, y0), (x1, y1) = points[i], points[i + 1]
        pressure = (cp[i] + cp[i + 1]) / 2
        cn += pressure * (x1 - x0)
        tangential += pressure * (y1 - y0)
        cm -= ((x0 + x1) / 2 - 0.25) * pressure * (x1 - x0) +
              (y0 + y1) / 2 * pressure * (y1 - y0)
    end
    alpha = deg2rad(alpha_deg)
    return cn, cm, cn * cos(alpha) + tangential * sin(alpha)
end

function main(database)
    points = tap_points(database)
    out = joinpath(dirname(@__DIR__), "test", "data", "glasgow_naca0012")
    mkpath(out)
    for run in RUNS
        open(joinpath(out, "$run.csv"), "w") do io
            println(io, "alpha_deg,Cn,Cm,Cl")
            for sample in run_samples(database, run)
                alpha = sample[end]
                cn, cm, cl = section_loads(points, sample[2:31], alpha)
                println(io, join(round.((alpha, cn, cm, cl); digits=5), ','))
            end
        end
    end
end

main(only(ARGS))
