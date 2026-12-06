# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_makie_static_figure.jl - A model of a SystemDefinition drawn into a CairoMakie
# Axis3 and saved as a vector PDF, the route docs/src/exported_functions.md documents.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test

# CI drops MakieControlPlots, which needs GLMakie, where there is no OpenGL.
if Base.find_package("MakieControlPlots") === nothing
    @testset "Makie static figure" begin
        @test true skip=true  # MakieControlPlots unavailable
    end
else

using SymbolicAWEModels
import CairoMakie
import MakieControlPlots

@testset "plot! draws a system into a CairoMakie Axis3 that saves as a vector PDF" begin
    sys, _ = load_2plate_sys("2plate_segment_role")

    role_colors = (wing=:black, free=:steelblue, unwinched_tether=:seagreen,
                   winched_tether=:darkorange)
    role_color(segment) = role_colors[segment_role(sys, segment)]
    fig = CairoMakie.Figure(size=(600, 500))
    ax = CairoMakie.Axis3(fig[1, 1]; aspect=:data,
        xlabel="x [m]", ylabel="y [m]", zlabel="z [m]")
    plots = CairoMakie.plot!(ax, SymbolicAWEModel(nothing, sys); segment_color=role_color,
        show_orient=false, show_wing_frame=false)
    legend = CairoMakie.Legend(fig[1, 2],
        [CairoMakie.LineElement(color=color) for color in values(role_colors)],
        [string(role) for role in keys(role_colors)])
    pdf_path = joinpath(mktempdir(), "kite.pdf")
    CairoMakie.save(pdf_path, fig; backend=CairoMakie)

    @test plots[:segments] in ax.scene.plots
    @test plots[:segment_colors_obs][] == CairoMakie.to_color.(role_color.(sys.segments))
    @test [entry.label[] for entry in only(legend.entrygroups[])[2]] ==
        ["wing", "free", "unwinched_tether", "winched_tether"]
    pdf = read(pdf_path, String)
    @test startswith(pdf, "%PDF")
    @test !occursin("/Subtype /Image", pdf)
end

@testset "plot! draws each membrane triangle of a canopy at its corners" begin
    sys, _ = load_2plate_sys("2plate_membrane"; geometry = membrane_geometry())
    sam = SymbolicAWEModel(nothing, sys)
    ax = CairoMakie.Axis3(CairoMakie.Figure()[1, 1]; aspect=:data)
    plots = CairoMakie.plot!(ax, sam; show_orient=false, show_wing_frame=false)

    membranes = plots[:membranes]
    @test membranes in ax.scene.plots
    triangles = CairoMakie.GeometryBasics.faces(membranes.mesh[])
    corners = CairoMakie.GeometryBasics.coordinates(membranes.mesh[])
    @test length(triangles) == length(sam.topology.membranes) == 4
    @test [corners[i] for i in triangles[1]] ≈
        [sys.points[i].pos_ENU for i in sys.canopy_faces[sam.topology.membranes[1]].points]
    @test !haskey(CairoMakie.plot!(ax, sam; show_membranes=false), :membranes)
end

end
nothing
