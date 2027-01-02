# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# A net of springs in a frame whose corners lie alternately high and low: let go from a flat
# start, it draws itself into a saddle. Its nodes and springs are read into rows from a file
# of another format.

using Pkg
Base.active_project() == joinpath(@__DIR__, "Project.toml") || Pkg.activate(@__DIR__)

using GLMakie, LinearAlgebra, MakieControlPlots, SymbolicAWEModels, YAML
using KiteGeometry: KiteGeometry, line_segment
using KiteUtils: Settings

const PRESTRETCH = 0.98  # rest length over length at the start

project = joinpath(@__DIR__, "..", "data", "saddle_form", "system.yaml")
set = Settings(abspath(project))
mesh = YAML.load_file(project_file(project, "structural_geometry"))
params = mesh["params"]

model = PointModel(; world_frame_damping=params["world_frame_damping"])
points = map(enumerate(mesh["nodes"])) do (i, node)
    KiteGeometry.Point(; name=Symbol(i), pos_ENU=Float64[node["x"], node["y"], node["z"]],
                       fixed=get(node, "fixed", false),
                       extra_mass=Float64(get(node, "mass", params["mass"])), model)
end
segments = map(enumerate(mesh["connections"])) do (i, connection)
    joined = (connection["i"], connection["j"])
    distance = norm(points[joined[2]].pos_ENU - points[joined[1]].pos_ENU)
    rest_length = params["prestretch"] ? PRESTRETCH * distance : params["rest_length"]
    line_segment(Symbol(i), joined, set; rest_length,
                 diameter=Float64(params["diameter"]),
                 unit_stiffness=Float64(params["unit_stiffness"]),
                 model=SegmentSpring(; unit_damping=params["unit_damping"],
                                     compression_frac=params["compression_frac"]))
end

system = build_system(system_definition("saddle_form", set; points, segments),
                      project_file(project, "sim_settings"))
system.environment.g = params["g_earth"]
system.environment.wind_ground = [params["v_wind"], 0, 0]
flown = Model(system)
start = state(flown)
states = simulate!(flown, start, nothing, zeros(0, params["n_steps"]))

moved = norm.(eachcol(part(flown, states[:, end], "x.pos") - part(flown, start, "x.pos")))
println("the free nodes moved $(round(maximum(moved); digits=4)) m at most, ",
        "$(round(sum(moved) / length(moved); digits=4)) m in the mean")
figure = replay(flown, states)
display(figure)
