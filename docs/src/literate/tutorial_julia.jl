# Copyright (c) 2025 Bart van de Lint, Jelle Poland
# SPDX-License-Identifier: LGPL-3.0-only

# # Building a system using Julia
#
# A system is built from rows of KiteGeometry: points, the segments between them, tethers, winches, pulleys, bodies and wings. This page starts with a tether and adds a winch, then hangs a weight on a pulley.
#
# ## A tether
#
# Twenty segments join a fixed point to a mass of 1 kg, 50 m away. What a row does not say comes from a settings file of KiteUtils.

using SymbolicAWEModels, CairoMakie, MakieControlPlots
using KiteGeometry: KiteGeometry, Point, Tether, Winch, Pulley, line_segment
using KiteUtils: Settings

data = joinpath(pkgdir(SymbolicAWEModels), "data", "base")
set = Settings(joinpath(data, "system.yaml"))
settings = joinpath(data, "settings.yaml")

n_segments = 20
step_length = 50 / n_segments  # [m]
points = [Point(; name=:anchor, pos_ENU=zeros(3), fixed=true)]
for i in 1:n_segments
    extra_mass = i == n_segments ? 1.0 : 0.0  # [kg]
    push!(points, Point(; name=Symbol(:p, i), pos_ENU=[0, 0, i * step_length], extra_mass))
end

# A segment has its diameter [m] and its stiffness [N] times a metre. What the engine reads beyond KiteGeometry's own columns, such as a damping, goes in the `model` of a row, here a [`SegmentSpring`](@ref).

dyneema(name, ends) = line_segment(name, ends, set; diameter=0.002, unit_stiffness=614600.0,
                                   model=SegmentSpring(; unit_damping=473.0))
segments = [dyneema(Symbol(:s, i), (i, i + 1)) for i in 1:n_segments]

# [`system_definition`](@ref) puts the rows together, [`build_system`](@ref) hands them to the engine, and `place!` turns the system: here the tether hangs 80 degrees below its anchor.

definition = system_definition("tether", set; points, segments)
system = build_system(definition, settings)
place!(system, (; elevation=-80, azimuth=0, heading=0, base_point="anchor",
                base_pos=[0, 0, 50], rot_point="p20"))
plot_geometry(system)

# A [`Model`](@ref) of the system is flown with [`simulate!`](@ref), which gives the state after each step, a column each.

model = Model(system)
states = simulate!(model, nothing, nothing, zeros(0, 200), 0.05)
plot_flight(model, states; point="p20", outputs=["tension" => ["s1", "s20"]], dt=0.05)

# ## A winch
#
# The segments become a tether and a winch reels it. Its motor and its friction go in a [`WinchModel`](@ref).

tethers = [Tether(; name=:main, segments=[segment.name for segment in segments])]
winches = [Winch(; name=:winch, tethers=[:main], winch_point=:anchor, gear_ratio=1.0,
                 drum_radius=0.11,
                 model=WinchModel(; coulomb_friction=122.0, viscous_coefficient=30.6,
                                  inertia_total=0.024))]
definition = system_definition("winch", set; points, segments, tethers, winches)
system = build_system(definition, settings)
place!(system, (; elevation=-80, azimuth=0, heading=0, base_point="anchor",
                base_pos=[0, 0, 50], rot_point="p20"))
model = Model(system)

# The torques [N m] given to `simulate!` come on top of the torque that holds the winch. This one reels the tether in:

states = simulate!(model, nothing, nothing, fill(-2.0, 1, 100), 0.05)
plot_flight(model, states; outputs=["x.tether_len", "winch_force"], point="p20", dt=0.05)

# ## A pulley
#
# A rope runs from one fixed point to another over a pulley with a weight below it. The two segments of the pulley share their length: as one gets shorter the other gets longer.

points = [Point(; name=:left, pos_ENU=[0.0, 0.0, 2.0], fixed=true),
          Point(; name=:right, pos_ENU=[2.0, 0.0, 2.0], fixed=true),
          Point(; name=:pulley, pos_ENU=[0.1, 0.0, 1.0]),
          Point(; name=:weight, pos_ENU=[0.1, 0.0, 0.0], extra_mass=0.1)]
segments = [dyneema(:to_left, (:pulley, :left)), dyneema(:to_right, (:pulley, :right)),
            dyneema(:hanging, (:pulley, :weight))]
pulleys = [Pulley(; name=:pulley, segments=(:to_left, :to_right))]
system = build_system(system_definition("pulley", set; points, segments, pulleys), settings)
model = Model(system)
states = simulate!(model, nothing, nothing, zeros(0, 200), 0.05)
plot_geometry(model, states[:, end]; tension=true)

# ## Wings
#
# A wing is a `Wing` row with the `Body` it is or the points it has, and a `SpanwiseStation` for each of its sections, with a [`WingModel`](@ref), a [`BodyModel`](@ref) and [`StationModel`](@ref)s. Its panels and polars come from files, which [`build_system`](@ref) takes as `aero_geometry` and `vsm_settings`. That many rows are easier to keep in a file: [Building a system using YAML](tutorial_yaml.md) flies a kite from one.
