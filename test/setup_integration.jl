# SPDX-FileCopyrightText: 2026 Bart van de Lint
#
# SPDX-License-Identifier: LGPL-3.0-only

# Integration test for end-user setup.
# Run from the repo root: julia test/setup_integration.jl
#
# This runs everything in a single Julia session to avoid repeated
# startup/compilation overhead.
#
# README examples are extracted and executed directly from README.md
# so the test always stays in sync with the documentation.

using Test

const REPO_ROOT = dirname(@__DIR__)

# Create a temporary directory simulating a fresh user project
const USER_DIR = mktempdir()
println("  tmpdir: $USER_DIR")
cd(USER_DIR)

# Activate the temp project and dev-install SymbolicAWEModels
using Pkg
Pkg.activate(".")
Pkg.develop(path=REPO_ROOT)

using SymbolicAWEModels

"""
    extract_readme_code(heading_pattern) -> String

Extract the first Julia code block following a heading that
matches `heading_pattern` in README.md. Lines containing
`Pkg`, `pkg"`, `plot(`, and `plot!(` lines are filtered
out since the project is already activated and plotting
requires a display.
"""
function extract_readme_code(heading_pattern)
    readme = read(joinpath(REPO_ROOT, "README.md"), String)
    lines = split(readme, '\n')
    found_heading = false
    in_block = false
    code_lines = String[]
    skip_patterns = [
        r"using Pkg", r"^pkg\"", r"plot[!]?\(", r"sleep\("]
    for line in lines
        if !found_heading
            if occursin(heading_pattern, line)
                found_heading = true
            end
            continue
        end
        if !in_block
            if startswith(line, "```julia")
                in_block = true
            end
            continue
        end
        if startswith(line, "```")
            break
        end
        if !any(p -> occursin(p, line), skip_patterns)
            push!(code_lines, line)
        end
    end
    isempty(code_lines) && error(
        "No code block found after heading " *
        "matching: $heading_pattern")
    return join(code_lines, '\n')
end

@testset "End-user setup" begin
    @testset "the data and the examples are copied" begin
        init_module(; add_pkg=false)
        @test isdir("data/2plate_kite")
        @test isfile("examples/menu.jl")
    end

    @testset "every example runs" begin
        Pkg.activate("examples")
        Pkg.develop(path=REPO_ROOT)
        Pkg.instantiate()
        for file in filter(endswith(".jl"), readdir("examples"; join=true))
            basename(file) == "menu.jl" && continue
            @testset "$(basename(file))" begin
                Base.include(Module(Symbol(basename(file))), abspath(file))
            end
        end
    end

    @testset "README pendulum example" begin
        println("  Running README pendulum example...")
        code = extract_readme_code(r"^### .*pendulum"i)
        eval(Meta.parseall(code))
    end

    @testset "README 2plate kite example" begin
        println("  Running README 2plate kite example...")
        code = extract_readme_code(r"^### .*2-Plate Kite"i)
        eval(Meta.parseall(code))
    end
end
nothing
