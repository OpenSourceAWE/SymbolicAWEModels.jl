# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# From a tether to a kite in four steps, each with more rows than the one before: a tether
# with a mass at its end, a winch that reels it, a pulley beyond its end, and a rigid wing
# whose circulation is solved.

using Pkg
Base.active_project() == joinpath(@__DIR__, "Project.toml") || Pkg.activate(@__DIR__)

using LinearAlgebra, SymbolicAWEModels
using KiteGeometry: KiteGeometry, Body, Point, Pulley, SpanwiseStation, Tether, Winch, Wing,
                    line_segment
using KiteUtils: Settings

project = joinpath(@__DIR__, "..", "data", "2plate_kite", "system.yaml")
settings = project_file(project, "sim_settings")
set = Settings(abspath(project))

n_segments = 20
step_length = 50 / n_segments                                     # [m]
along(distance) = distance .* [cosd(80), 0.0, -sind(80)]          # from the anchor [m]
dyneema(name, ends) = line_segment(name, ends, set; diameter=0.004, unit_stiffness=614600.0,
                                   model=SegmentSpring(; unit_damping=473.0))

# 1. A tether of twenty segments swings down from 80 degrees below the horizon.
points = [Point(; name=:anchor, pos_ENU=zeros(3), fixed=true)]
segments = KiteGeometry.Segment[]
for i in 1:n_segments
    push!(points, Point(; name=Symbol(:p, i), pos_ENU=along(i * step_length),
                        extra_mass=i == n_segments ? 1.0 : 0.0))
    push!(segments, dyneema(Symbol(:s, i), (i, i + 1)))
end
tether = Model(build_system(system_definition("tether", set; points, segments), settings))
swing = simulate!(tether, nothing, nothing, zeros(0, 80))

# 2. A winch reels it in with 2 N m more than holds it.
tethers = [Tether(; name=:main, segments=[segment.name for segment in segments])]
winches = [Winch(; name=:winch, tethers=[:main], winch_point=:anchor)]
winch = Model(build_system(system_definition("winch", set; points, segments, tethers,
                                             winches), settings))
reeled = simulate!(winch, nothing, nothing, fill(-2.0, 1, 80))

# 3. A rope runs from the mass over a pulley at the tether's end to a point that is held.
push!(points, Point(; name=:hung, pos_ENU=along(55), extra_mass=0.1),
      Point(; name=:held, pos_ENU=along(55) + [1, 0, 0], fixed=true))
push!(segments, dyneema(:to_hung, (:p20, :hung)), dyneema(:to_held, (:p20, :held)))
pulleys = [Pulley(; name=:pulley, segments=(:to_hung, :to_held))]
pulley = Model(build_system(system_definition("pulley", set; points, segments, tethers,
                                              winches, pulleys), settings))
hoisted = simulate!(pulley, nothing, nothing, fill(-1.0, 1, 80))

# 4. A rigid wing of three stations takes its panels and polars from the files of the kite
#    of two plates.
middle = along(56)
stations = SpanwiseStation[]
for (name, y) in ((:left, 1.0), (:center, 0.0), (:right, -1.0))
    edges = (Symbol(:le_, name), Symbol(:te_, name))
    for (edge, x) in zip(edges, (-0.5, 0.5))
        push!(points, Point(; name=edge, pos_ENU=middle + [x, y, 0], body=:wing,
                            extra_mass=0.1))
    end
    push!(stations, SpanwiseStation(; name, wing=:wing, points=collect(edges),
                                    model=StationModel(; type="DYNAMIC", moment_frac=0.25)))
end
wings = [Wing(; name=:wing, pos_ENU=middle, body=:wing, model=WingModel())]
bodies = [Body(; name=:wing, pos_ENU=middle, extra_inertia_KA=Matrix(1.0I, 3, 3))]
system = build_system(system_definition("wing", set; points, segments, tethers, winches,
                                        pulleys, spanwise_stations=stations, wings, bodies),
                      settings; aero_geometry=project_file(project, "aero_geometry"),
                      vsm_settings=project_file(project, "vsm_settings"))
wing = Model(system; vortex=VortexSettings(system))
println("the model of the wing has $(wing.n_states) states")
