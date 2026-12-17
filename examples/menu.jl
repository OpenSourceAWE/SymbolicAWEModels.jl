# Copyright (c) 2022-2025
# SPDX-License-Identifier: MIT

using Pkg
if Base.active_project() != joinpath(@__DIR__, "Project.toml")
    Pkg.activate(@__DIR__)
end

using GLMakie
using MakieControlPlots
using SymbolicAWEModels
using REPL.TerminalMenus

options = [
    "hanging_mass = include(\"hanging_mass.jl\")",
    "catenary_line = include(\"catenary_line.jl\")",
    "pulley = include(\"pulley.jl\")",
    "saddle_form = include(\"saddle_form.jl\")",
    "airbag = include(\"airbag.jl\")",
    "inflated_beam_fit = include(\"inflated_beam_fit.jl\")",
    "tube_formulations = include(\"tube_formulations.jl\")",
    "flutter_boundary = include(\"flutter_boundary.jl\")",
    "coupled_2plate_kite = include(\"coupled_2plate_kite.jl\")",
    "coupled_2plate_kite_linear_vsm = include(\"coupled_2plate_kite_linear_vsm.jl\")",
    "coupled_tether_deflection = include(\"coupled_tether_deflection.jl\")",
    "coupled_linearize = include(\"coupled_linearize.jl\")",
    "cosine_steering_trajectory = include(\"cosine_steering_trajectory.jl\")",
    "heading_gate = include(\"heading_gate.jl\")",
    "vsm_linearization = include(\"vsm_linearization.jl\")",
    "sam_tutorial = include(\"sam_tutorial.jl\")",
    "custom_tape_winch = include(\"custom_tape_winch.jl\")",
    "quit",
]

function example_menu()
    active = true
    while active
        menu = RadioMenu(options, pagesize=16)
        choice = request(
            "\nChoose example to run or `q` to quit: ",
            menu)
        if choice != -1 && choice != length(options)
            eval(Meta.parse(options[choice]))
        else
            println("Left menu. Press <ctrl><d> to quit Julia!")
            active = false
        end
    end
end

example_menu()
