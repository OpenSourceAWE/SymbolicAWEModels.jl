# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
What loading a package costs the first model built after it.

Loading a package can discard compiled code of the packages loaded with it, which
the first build and solve then compiles again. Each case loads its packages in
a fresh process and runs one workload there. The table gives the CPU time of the
loading and of the workload, each the median of three rounds through all cases, and
how many times slower the workload ran than in the first case that has it.

- `tether`: a tether of 10 masses in plain ModelingToolkit, built and solved
- `kite`: the 2-plate kite of this package, built, initialised and stepped once.
  It needs this package's own compiled code, which `precompile_workload = false` in
  `examples/LocalPreferences.toml` leaves out: remove that line first.

`INVALIDATION_WORKLOADS=tether,kite` runs both; without it only the tether runs.
"""

using Pkg
if Base.active_project() != joinpath(@__DIR__, "Project.toml")
    Pkg.activate(@__DIR__)
end

using Printf, Statistics

CASES = [
    "tether" => String[],
    "tether" => ["Colors"],
    "tether" => ["GLMakie"],
    "tether" => ["MakieControlPlots"],
    "tether" => ["SymbolicAWEModels"],
    "kite" => ["SymbolicAWEModels"],
    "kite" => ["GLMakie", "SymbolicAWEModels"],
    "kite" => ["MakieControlPlots", "SymbolicAWEModels"],
]

"""CPU time this process has used [s], which a busy machine distorts less than wall time."""
function cpu_seconds()
    usage = zeros(Int64, 18)
    ccall(:uv_getrusage, Cint, (Ptr{Int64},), usage)
    return usage[1] + usage[3] + 1e-6 * (usage[2] + usage[4])
end

loading_start = cpu_seconds()
for package in ARGS[2:end]
    @eval using $(Symbol(package))
end
using ModelingToolkit, OrdinaryDiffEqBDF
using ModelingToolkit: t_nounits as t, D_nounits as D
loading_seconds = cpu_seconds() - loading_start

"""The pull of a spring of unit rest length on its end at `pos`, from `anchor`."""
function spring_pull(pos, anchor, stiffness)
    offset = anchor .- pos
    len = sqrt(sum(abs2, offset))
    return stiffness * (len - 1) / len .* offset
end

"""Build and solve a tether of `count` unit masses hanging from the origin."""
function run_tether(count = 10)
    @variables pos(t)[1:3, 1:count] vel(t)[1:3, 1:count]
    @parameters stiffness = 1e3 damping = 1.0 gravity = 9.81
    mass(i) = [pos[axis, i] for axis in 1:3]
    equations = Equation[]
    for i in 1:count
        force = spring_pull(mass(i), i == 1 ? zeros(3) : mass(i - 1), stiffness)
        i < count && (force = force .+ spring_pull(mass(i), mass(i + 1), stiffness))
        for axis in 1:3
            weight = axis == 3 ? gravity : 0
            push!(equations, D(pos[axis, i]) ~ vel[axis, i])
            push!(equations, D(vel[axis, i]) ~
                             force[axis] - damping * vel[axis, i] - weight)
        end
    end
    @named tether = System(equations, t)
    start = [pos[axis, i] => (0.01i, 0.0, -1.01i)[axis] for axis in 1:3 for i in 1:count]
    rest = [vel[axis, i] => 0.0 for axis in 1:3 for i in 1:count]
    problem = ODEProblem(mtkcompile(tether), [start; rest], (0.0, 1.0))
    return solve(problem, FBDF())
end

"""Build, initialise and step the 2-plate kite once on the kernel backend."""
function run_kite()
    set_data_path(SymbolicAWEModels.workload_fixture())
    kite = SymbolicAWEModels.workload_model("particle_structural_geometry.yaml",
                                            "invalidation_benchmark", KernelBackend())
    SymbolicAWEModels.init!(kite; prn = false)
    return SymbolicAWEModels.next_step!(kite; dt = 0.05)
end

"""Run this process's own `workload` and print its loading and run time [s]."""
function report_case(workload)
    run_start = cpu_seconds()
    Base.invokelatest(workload == "kite" ? run_kite : run_tether)
    println(loading_seconds, " ", cpu_seconds() - run_start)
end

"""Loading and run time [s] of `workload` in a fresh process that loads `packages` first."""
function measure_case(workload, packages)
    julia = `$(Base.julia_cmd()) --startup-file=no --project=$(@__DIR__)`
    output = readchomp(`$julia $(@__FILE__) $workload $packages`)
    return parse.(Float64, split(last(split(output, '\n'))))
end

"""Whether this package is built with its precompile workload, and so has code to lose."""
function has_compiled_workload()
    package = Base.identify_package("SymbolicAWEModels")
    return get(Base.get_preferences(package.uuid), "precompile_workload", true)
end

"""Measure every case of `workloads` in three rounds and print the median of each."""
function report_all(workloads)
    unknown = setdiff(workloads, first.(CASES))
    isempty(unknown) || error("unknown workload: ", join(unknown, ", "))
    "kite" in workloads && !has_compiled_workload() &&
        error("the kite needs `precompile_workload = true` for SymbolicAWEModels")
    cases = filter(case -> first(case) in workloads, CASES)
    rounds = [[measure_case(case...) for case in cases] for _ in 1:3]
    @printf("%-8s %-38s %9s %8s %7s\n", "workload", "loaded first", "using [s]",
            "run [s]", "slower")
    undisturbed = Dict{String, Float64}()
    for (i, (workload, packages)) in enumerate(cases)
        loading, seconds = (median(round[i][k] for round in rounds) for k in 1:2)
        slowdown = seconds / get!(undisturbed, workload, seconds)
        @printf("%-8s %-38s %9.1f %8.1f %6.1fx\n", workload, join(packages, " + "),
                loading, seconds, slowdown)
    end
end

if isempty(ARGS)
    report_all(split(get(ENV, "INVALIDATION_WORKLOADS", "tether"), ","))
else
    report_case(first(ARGS))
end
