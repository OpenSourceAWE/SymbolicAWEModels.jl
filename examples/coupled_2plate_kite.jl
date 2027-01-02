# Copyright (c) 2025 2-Plate Kite Coupled Simulation
# SPDX-License-Identifier: LGPL-3.0-only

# A kite of two plates, built from its authoring file: a wing of points whose circulation is
# solved at every step, steered into a turn by shortening one steering line and lengthening
# the other.

using Pkg
Base.active_project() == joinpath(@__DIR__, "Project.toml") || Pkg.activate(@__DIR__)

using GLMakie, MakieControlPlots, SymbolicAWEModels

sim_time = 10.0           # [s]
ramp_time = 2.0           # [s]
steering_magnitude = 0.1  # [m]
dt = 0.05                 # [s]

system = build_system(joinpath(@__DIR__, "..", "data", "2plate_kite", "system.yaml"))
system.environment.g = 0.0
system.winches["main_winch"].brake = true
model = Model(system; vortex=VortexSettings(system))
left = model.system.segments["kcu_steering_left"]
right = model.system.segments["kcu_steering_right"]
rest_left, rest_right = left.rest_length, right.rest_length

state_now = find_steady_state(model, nothing, nothing; dt)
states = zeros(model.n_states, round(Int, sim_time / dt))
for step in axes(states, 2)
    steering = steering_magnitude * clamp(step * dt / ramp_time, 0, 1)
    left.rest_length = rest_left - steering
    right.rest_length = rest_right + steering
    global state_now = vec(simulate!(model, state_now, nothing, zeros(1, 1), dt))
    states[:, step] = state_now
end
heading = [only(evaluate(model, state, nothing, "heading")["heading"])
           for state in eachcol(states)]
figure = replay(model, states)
display(figure)
