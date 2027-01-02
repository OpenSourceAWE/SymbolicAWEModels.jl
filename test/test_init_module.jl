# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

using SymbolicAWEModels, Test

"""The files under a `folder`, by their paths in it."""
files_under(folder) = sort([relpath(joinpath(root, file), folder)
                            for (root, _, files) in walkdir(folder) for file in files])

@testset "data and examples are copied whole, and not over what is there" begin
    folder = mktempdir()
    cd(folder) do
        mkpath("examples")
        write(joinpath("examples", "menu.jl"), "mine")
        redirect_stdout(() -> init_module(; add_pkg=false), devnull)
    end
    @test files_under(joinpath(folder, "data")) == files_under(joinpath(REPO, "data"))
    @test files_under(joinpath(folder, "examples")) ==
          files_under(joinpath(REPO, "examples"))
    @test read(joinpath(folder, "examples", "menu.jl"), String) == "mine"
end
