# Copyright (c) 2022-2025
# SPDX-License-Identifier: MIT

using Pkg
Base.active_project() == joinpath(@__DIR__, "Project.toml") || Pkg.activate(@__DIR__)

using REPL.TerminalMenus

"""Ask which example to run, until `q` or `quit`."""
function example_menu()
    examples = filter(file -> endswith(file, ".jl") && file != "menu.jl", readdir(@__DIR__))
    options = [examples; "quit"]
    while true
        choice = request("\nChoose example to run or `q` to quit: ", RadioMenu(options))
        choice in eachindex(examples) || break
        Base.include(Main, joinpath(@__DIR__, examples[choice]))
    end
    println("Left menu. Press <ctrl><d> to quit Julia!")
    return nothing
end

example_menu()
