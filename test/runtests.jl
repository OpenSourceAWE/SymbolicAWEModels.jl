# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

using Test

const REPO = dirname(@__DIR__)
const TEST_FILES = filter(file -> startswith(file, "test_") && endswith(file, ".jl"),
                          readdir(@__DIR__))

"""Whether the test arguments ask for `file`: none, or its name without `.jl`."""
asked_for(file) = isempty(ARGS) || first(splitext(file)) in ARGS

@testset "SymbolicAWEModels" begin
    foreach(include, filter(asked_for, TEST_FILES))
end
