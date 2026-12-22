# SPDX-FileCopyrightText: 2026 Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

# The `prestretch` key of the saddle YAML files, as `load_saddle` of
# examples/saddle_form.jl reads it. The example runs its simulation and opens a
# GLMakie window at top level, so only its `PRESTRETCH` constant and its
# `load_saddle` function are taken from the file, into a module of their own.

using Test
using SymbolicAWEModels
using LinearAlgebra
using YAML

"""
    saddle_loader() -> Module

A module holding `PRESTRETCH` and `load_saddle`, parsed from
examples/saddle_form.jl as the example defines them.
"""
function saddle_loader()
    file = joinpath(dirname(@__DIR__), "examples", "saddle_form.jl")
    mod = Module(:SaddleLoader)
    Core.eval(mod, :(using SymbolicAWEModels, LinearAlgebra, YAML))
    Core.eval(mod, :(import SymbolicAWEModels: Point))
    wanted(ex) = ex isa Expr && (
        (ex.head == :const && ex.args[1].args[1] == :PRESTRETCH) ||
        (ex.head == :function && ex.args[1].args[1] == :load_saddle) ||
        (ex.head == :macrocall && any(wanted, ex.args)))  # with its docstring
    defs = filter(wanted, Meta.parseall(read(file, String); filename=file).args)
    length(defs) == 2 ||
        error("$file: expected PRESTRETCH and load_saddle, found $(length(defs))")
    foreach(ex -> Core.eval(mod, ex), defs)
    return mod
end

@testset "saddle_form prestretch" begin
    loader = saddle_loader()
    @test loader.PRESTRETCH == 0.98

    old_path = get_data_path()
    tmpdir = mktempdir()
    data_dir = joinpath(tmpdir, "saddle_form")
    cp(joinpath(dirname(@__DIR__), "data", "saddle_form"), data_dir)
    try
        set_data_path(data_dir)
        set = Settings("system.yaml")
        src = joinpath(data_dir, "saddle_gridsize3.yaml")
        text = read(src, String)
        @test occursin(r"^  prestretch: false"m, text)
        data = YAML.load_file(src)
        rest_length = Float64(data["params"]["rest_length"])
        offset = get(data, "one_based", true) ? 0 : 1
        pos = [Float64[n["x"], n["y"], n["z"]] for n in data["nodes"]]
        start_lengths = [norm(pos[c["j"] + offset] - pos[c["i"] + offset])
                         for c in data["connections"]]
        # rest_length must differ from every start length times PRESTRETCH,
        # or the two cases below could not tell each other apart
        @test all(l -> !isapprox(0.98l, rest_length), start_lengths)

        for prestretch in (false, true)
            yaml_file = joinpath(data_dir, "saddle_prestretch_$prestretch.yaml")
            write(yaml_file, replace(text, r"^  prestretch: false"m =>
                                           "  prestretch: $prestretch"))
            points, segments, params = loader.load_saddle(yaml_file, set)
            @test params["prestretch"] === prestretch
            @test length(segments) == length(start_lengths)
            @testset "prestretch: $prestretch" begin
                for (seg, l_start) in zip(segments, start_lengths)
                    if prestretch
                        @test seg.rest_length ≈ 0.98 * l_start
                    else
                        @test seg.rest_length == rest_length
                    end
                end
            end
        end

        # anything else than true or false is refused
        bad = joinpath(data_dir, "saddle_prestretch_bad.yaml")
        write(bad, replace(text, r"^  prestretch: false"m => "  prestretch: 1"))
        @test_throws ErrorException loader.load_saddle(bad, set)
    finally
        set_data_path(old_path)
    end
end
