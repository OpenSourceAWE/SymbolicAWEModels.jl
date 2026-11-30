# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# A run resumed from a logged `SysState` continues from the circulation the log carries,
# on one wing and on two, and steps on as the run that was never interrupted.

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry, VortexStepMethod
using KiteUtils
using LinearAlgebra

"""The authoring document at `path` of one kite with a second kite beside it: every row
again, each name it holds suffixed `_b`, its transform turned `azimuth` [deg] from the
first's."""
function two_kites(path; azimuth=30.0)
    authored = KiteGeometry.YAML.load_file(path)
    only(authored["wings"]["data"])["transform_idx"] =
        only(authored["transforms"]["data"])["name"]
    names = Set{String}()
    for (block, table) in authored, row in get(table, "data", [])
        block == "variables" && continue
        push!(names, row isa AbstractDict ? row["name"] : first(row))
    end
    for (block, table) in authored
        block == "variables" && continue
        rows = table["data"]
        append!(rows, [renamed(row, names) for row in rows])
    end
    authored["transforms"]["data"][end]["azimuth"] = azimuth
    return authored
end

"""`value` of an authoring document with each of `names` in it suffixed `_b`."""
renamed(value::String, names) = value in names ? value * "_b" : value
renamed(value::AbstractVector, names) = [renamed(item, names) for item in value]
renamed(value::AbstractDict, names) =
    Dict(key => renamed(item, names) for (key, item) in value)
renamed(value, names) = value

"""The position of every point of `sam` [m], one column per point."""
positions(sam) = reduce(hcat, [run_value(sam, :points, i, :pos_w)
                               for i in eachindex(sam.definition.points)])

@testset "A resumed run continues from its logged circulation" begin
    data_path = joinpath(mktempdir(), "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path)
    set_data_path(data_path)
    vsm_set = VortexStepMethod.VSMSettings(joinpath(data_path, "vsm_settings.yaml");
                                           data_prefix=false)
    rigid = joinpath(data_path, "rigid_structural_geometry.yaml")
    systems = ("one wing" => (rigid, "resume_one_wing"),
               "two wings" => (two_kites(rigid), "resume_two_wings"))

    for (label, (authored, name)) in systems
        function build(; remake)
            set = Settings("system.yaml")
            set.abs_tol, set.rel_tol = 1e-7, 1e-7
            sys, transforms = load_authoring(authored; name, set)
            # A braked winch keeps its tether's length, and with it the mass a run
            # resumed later takes at init!.
            foreach(winch -> winch.brake = true, sys.winches)
            sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
            init!(sam; remake, prn=false)
            return sam
        end

        @testset "$label" begin
            uninterrupted = build(; remake=true)
            @test length(uninterrupted.definition.wings) == (label == "one wing" ? 1 : 2)
            for _ in 1:10
                next_step!(uninterrupted; dt=0.05)
            end
            logged = SysState(uninterrupted; precision=Float64)
            @test all(eachindex(uninterrupted.aero)) do wing_idx
                maximum(abs, SymbolicAWEModels.circulation(uninterrupted, wing_idx)) > 1
            end

            resumed = build(; remake=false)
            update_from_sysstate!(resumed, logged)
            # From the logged circulation the first solve converges at once; from the
            # solver's initial distribution it needs hundreds of iterations.
            solvers = [mode.vsm_solver for mode in resumed.aero]
            iterations = [solver.max_iterations for solver in solvers]
            foreach(solver -> solver.max_iterations = 3, solvers)
            init!(resumed; remake=false, prn=false)
            foreach((solver, n) -> solver.max_iterations = n, solvers, iterations)
            @test isapprox(resumed.sysstate.gamma_distribution, logged.gamma_distribution;
                           rtol=1e-6)

            for _ in 1:10
                next_step!(uninterrupted; dt=0.05)
                next_step!(resumed; dt=0.05)
            end
            # The resumed integrator restarts its step history: ~1e-4 m in 10 steps.
            @test maximum(abs, positions(resumed) .- positions(uninterrupted)) < 1e-3
            @test resumed.sysstate.gamma_distribution ≈
                  uninterrupted.sysstate.gamma_distribution rtol=1e-4
        end
    end
end
nothing
