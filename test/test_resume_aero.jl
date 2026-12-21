# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# A run resumed from a logged `SysState` continues from the circulation the log carries,
# on one wing and on two, and steps on as the run that was never interrupted. The flight
# ends before the unsteered kites stall, after 0.7 s: tumbling, they part on rounding.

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
    one_wing = (rigid, "resume_one_wing")
    cases = ("one wing" => (one_wing..., true, true),
             "two wings" => (two_kites(rigid), "resume_two_wings", true, true),
             "one wing, reeling out" => (one_wing..., false, true),
             "one wing, aerodynamics not solved at init!" => (one_wing..., true, false))
    built = Set{String}()

    for (label, (authored, name, brake, lin_vsm)) in cases
        function build()
            set = Settings("system.yaml")
            set.abs_tol, set.rel_tol = 1e-7, 1e-7
            sys, transforms = load_authoring(authored; name, set)
            foreach(winch -> winch.brake = brake, sys.winches)
            sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
            init!(sam; remake=!(name in built), prn=false)
            push!(built, name)
            return sam
        end

        @testset "$label" begin
            uninterrupted = build()
            @test length(uninterrupted.definition.wings) == (label == "two wings" ? 2 : 1)
            start_length = run_value(uninterrupted, :tethers, 1, :len)
            for _ in 1:10
                next_step!(uninterrupted; dt=0.025)
            end
            logged = SysState(uninterrupted; precision=Float64)
            @test all(eachindex(uninterrupted.aero)) do wing_idx
                maximum(abs, SymbolicAWEModels.circulation(uninterrupted, wing_idx)) > 1
            end
            brake || @test logged.l_tether[1] > start_length + 0.01

            resumed = build()
            update_from_sysstate!(resumed, logged)
            # From the logged circulation the first solve converges at once; from the
            # solver's initial distribution it needs hundreds of iterations.
            solvers = [mode.vsm_solver for mode in resumed.aero]
            iterations = [solver.max_iterations for solver in solvers]
            foreach(solver -> solver.max_iterations = 3, solvers)
            init!(resumed; remake=false, lin_vsm, prn=false)
            foreach((solver, n) -> solver.max_iterations = n, solvers, iterations)
            @test isapprox(resumed.sysstate.gamma_distribution, logged.gamma_distribution;
                           rtol=1e-6)

            # A log holds no linearisation or held twist moments, so only a solve from the
            # logged circulation takes the run on as it was.
            if lin_vsm
                for _ in 1:10
                    next_step!(uninterrupted; dt=0.025)
                    next_step!(resumed; dt=0.025)
                end
                # The resumed integrator restarts its step history: ~1e-4 m in 10 steps.
                @test maximum(abs, positions(resumed) .- positions(uninterrupted)) < 1e-3
                @test resumed.sysstate.gamma_distribution ≈
                      uninterrupted.sysstate.gamma_distribution rtol=1e-4
            end
        end
    end
end
nothing
