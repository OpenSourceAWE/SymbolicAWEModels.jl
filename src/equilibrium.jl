# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
    EquilibriumLayout

The coordinates [`find_equilibrium!`](@ref) moves, as slots of the ODE state, and the
inertia that turns each one's acceleration into the force on it.
"""
struct EquilibriumLayout
    "index of each free point, in the order of the translational coordinates"
    points::Vector{Int}
    "state slots of each translational coordinate: free points, then body centres of mass"
    position::Vector{Int}
    "state slots of the matching velocities"
    velocity::Vector{Int}
    "mass of each translational coordinate, apparent mass included [kg]"
    mass::Vector{Float64}
    "whether each translational coordinate belongs to the kite rather than a tether"
    on_kite::Vector{Bool}
    "output slot of the aerodynamic force on each translational coordinate, 0 for none"
    aero::Vector{Int}
    "state slots of each dynamic body's principal-frame quaternion, one column per body"
    quaternion::Matrix{Int}
    "state slots of each dynamic body's principal-frame angular velocity"
    spin::Matrix{Int}
    "principal moments of inertia of each dynamic body, one column per body [kg m²]"
    inertia::Matrix{Float64}
    "state slots of each scalar coordinate: free pulley rope splits, then station twists"
    scalar::Vector{Int}
    "state slots of the matching rates"
    scalar_rate::Vector{Int}
    "inertia of each scalar coordinate [kg, kg m²]"
    scalar_inertia::Vector{Float64}
end

"""
    state_slots(model, instance, name) -> Vector{Int}

The ODE state slots of the variable `name` of the kernel `instance` of `model`.
"""
state_slots(model, instance, name) =
    collect(buffer_slots(model.system, instance, :states, name))

"""
    tether_points(definition) -> Set{Int}

The indices of the points the tether segments of `definition` join.
"""
tether_points(definition) = Set(Int(point) for tether in definition.tethers
                                for idx in tether.segments
                                for point in definition.segments[idx].points)

"""
    inertial_mass(sam, collection, idx) -> Float64

The mass item `idx` of `collection` of `sam` accelerates with: its own plus the air it
drags along [kg].
"""
inertial_mass(sam::SymbolicAWEModel, collection, idx) =
    run_value(sam, collection, idx, :total_mass) +
    run_value(sam, collection, idx, :apparent_mass)

"""
    twist_inertia(sam, model, idx) -> Float64

The inertia of station `idx`'s twist about its hinge [kg m²], as the model's
[`station_dynamics`](@ref) has it at the current state.
"""
function twist_inertia(sam::SymbolicAWEModel, model, idx)
    (; u, p, t) = sam.integrator
    inputs = refresh_outputs!(sam.prob.get_all_state.rhs, u, p, t).input
    node_mass = inputs[only(buffer_slots(model.system, model.twist_instances[idx],
                                         :inputs, :node_mass_in))]
    body_mass = run_value(sam, :spanwise_stations, idx, :body_mass)
    chord = collect(run_value(sam, :spanwise_stations, idx, :chord))
    return station_dynamics(; free_angle = 0.0, twist_vel = 0.0, aero_moment = 0.0,
                            node_moment = 0.0, mass = node_mass + body_mass, chord,
                            damping = 0.0, stiffness = 0.0).inertia
end

"""
    EquilibriumLayout(sam)

The coordinates of `sam`, read off its kernel model and weighed with the masses its
run holds.
"""
function EquilibriumLayout(sam::SymbolicAWEModel)
    sam.backend isa KernelBackend ||
        error("find_equilibrium! needs a model built with the KernelBackend.")
    isnothing(sam.integrator.f.jac) &&
        error("find_equilibrium! needs the model's Jacobian: `init!` it with " *
              "`analytic_jacobian = true`.")
    (; bodies, spanwise_stations) = sam.definition
    model = sam.prob.initial_sync.model
    free_points = [idx for (idx, role) in enumerate(model.point_roles)
                   if role.kind in (:particle, :wing_node, :pulley)]
    free_bodies = [idx for idx in eachindex(bodies) if body_type(sam, idx) == DYNAMIC]
    free_pulleys = [(idx, role) for (idx, role) in enumerate(model.point_roles)
                    if role.kind === :pulley &&
                       run_value(sam, :pulleys, role.pulley_idx, :brake) <= 0.5]
    twists = [idx for idx in eachindex(spanwise_stations)
              if station_type(spanwise_stations[idx]) == DYNAMIC]
    parts = [[(model.point_instances[idx], :pos, :vel) for idx in free_points];
             [(model.body_instances[idx], :com_w, :com_vel) for idx in free_bodies]]
    scalars = [[(model.point_instances[idx], :pulley_len, :pulley_vel)
                for (idx, _) in free_pulleys];
               [(model.twist_instances[idx], :free_twist_angle, :twist_omega)
                for idx in twists]]
    tether = tether_points(sam.definition)
    return EquilibriumLayout(
        free_points,
        reduce(vcat, [state_slots(model, instance, pos) for (instance, pos, _) in parts];
               init = Int[]),
        reduce(vcat, [state_slots(model, instance, vel) for (instance, _, vel) in parts];
               init = Int[]),
        repeat([[inertial_mass(sam, :points, idx) for idx in free_points];
                [inertial_mass(sam, :bodies, idx) for idx in free_bodies]]; inner = 3),
        repeat([[!(idx in tether) for idx in free_points]; trues(length(free_bodies))];
               inner = 3),
        [reduce(vcat, [aero_output(model, idx) for idx in free_points]; init = Int[]);
         zeros(Int, 3length(free_bodies))],
        reduce(hcat, [state_slots(model, model.body_instances[idx], :Q)
                      for idx in free_bodies]; init = zeros(Int, 4, 0)),
        reduce(hcat, [state_slots(model, model.body_instances[idx], :omega_p)
                      for idx in free_bodies]; init = zeros(Int, 3, 0)),
        reduce(hcat, [collect(run_value(sam, :bodies, idx, :inertia_principal))
                      for idx in free_bodies]; init = zeros(3, 0)),
        [only(state_slots(model, instance, len)) for (instance, len, _) in scalars],
        [only(state_slots(model, instance, rate)) for (instance, _, rate) in scalars],
        [[pulley_rope_mass(sam, role.pulley_idx, role.segment_idx)
          for (_, role) in free_pulleys];
         [twist_inertia(sam, model, idx) for idx in twists]])
end

"""
    aero_output(model, idx) -> Vector{Int}

The three output slots of the world aerodynamic force on point `idx` of the kernel
`model`, zeros where the point carries none.
"""
function aero_output(model, idx)
    slots = aero_force_slots(model, idx)
    return isempty(slots) ? zeros(Int, 3) : collect(slots)
end

"""
    pulley_rope_mass(sam::SymbolicAWEModel, pulley_idx, segment_idx) -> Float64

The [`rope_mass`](@ref) driving pulley `pulley_idx`'s split in the run `sam` [kg], of
its `sum_len` and segment `segment_idx`'s material.
"""
pulley_rope_mass(sam::SymbolicAWEModel, pulley_idx, segment_idx) =
    rope_mass(run_value(sam, :pulleys, pulley_idx, :sum_len),
                     run_value(sam, :segments, segment_idx, :density),
                     run_value(sam, :segments, segment_idx, :diameter))

"""Hamilton product of two scalar-first quaternions."""
quaternion_product(q, p) = [q[1] * p[1] - dot(q[2:4], p[2:4]);
                            q[1] .* p[2:4] .+ p[1] .* q[2:4] .+ cross(q[2:4], p[2:4])]

"""
    quaternion_turn(q) -> Matrix

How the scalar-first quaternion `q` changes per small rotation about each of its own
axes [rad]: the 4×3 matrix `dq/dθ`.
"""
quaternion_turn(q) =
    reduce(hcat, [quaternion_product(q, [0.0; 0.5 .* axis]) for axis in eachcol(I(3))])

"""
    coordinate_ranges(layout) -> (; translation, rotation, scalar)

Where the translational, rotational and scalar coordinates of `layout` sit in a
coordinate vector.
"""
function coordinate_ranges(layout::EquilibriumLayout)
    n_translation = length(layout.position)
    n_rotation = 3size(layout.quaternion, 2)
    return (; translation = 1:n_translation,
            rotation = n_translation + 1:n_translation + n_rotation,
            scalar = n_translation + n_rotation + 1:
                     n_translation + n_rotation + length(layout.scalar))
end

"""The consecutive triples of `range`, one per vector coordinate."""
triples(range) = (range[i:i+2] for i in 1:3:length(range))

"""The largest norm among the vectors of `vector` at the triples of `range`."""
largest_norm(vector, range) =
    maximum((norm(vector[slots]) for slots in triples(range)); init = 0.0)

"""
    EquilibriumProblem(sam; flying=false, turn_rate=0.0, branch=nothing)

The equilibrium of `sam` at its current pose, held about the base of its first transform:
at rest, or `flying` at the elevation and azimuth rates that balance it while it turns
about its tether at `turn_rate` [rad/s]. With a `branch`, each aerodynamic solve starts
from that branch's circulation ([`branch_circulation`](@ref)), which leaves the model's
aerodynamics to be solved again; without, from the circulation the model holds.
"""
struct EquilibriumProblem{S}
    "the model whose right-hand side and Jacobian give the forces"
    sam::S
    "where the coordinates sit in the ODE state"
    layout::EquilibriumLayout
    "inertia of each coordinate, in the order of the generalized force"
    inertia::Vector{Float64}
    "rows of the ODE state whose rates are the accelerations"
    rows::Vector{Int}
    "ground-station position the pose turns about [m]"
    base::Vector{Float64}
    "whether the kite's elevation and azimuth rates are found rather than held at zero"
    flying::Bool
    "rate the kite turns about its tether [rad/s], zero on a great circle"
    turn_rate::Float64
    "unit vector from the base along the held elevation and azimuth"
    radial::Vector{Float64}
    "two unit vectors across the radial one, the axes the tangential force is read on"
    tangents::Matrix{Float64}
    "distance from the base to the kite's centre of mass at the start [m]"
    distance::Float64
    "ODE state the pose is held at"
    start::Vector{Float64}
    "circulation every aerodynamic solve starts from, per unit apparent wind [m], empty
    to start each from the last"
    circulation::Vector{Float64}
end

function EquilibriumProblem(sam::SymbolicAWEModel; flying = false, turn_rate = 0.0,
                            branch = nothing)
    layout = EquilibriumLayout(sam)
    (; transforms) = sam
    base = collect(KiteGeometry.base_position(KiteGeometry.Pose(sam), transforms,
                                              first(transforms)))
    rows = [layout.velocity; vec(layout.spin); layout.scalar_rate]
    inertia = [layout.mass; vec(layout.inertia); layout.scalar_inertia]
    radial = collect(KiteGeometry.radial_direction(first(transforms)))
    start = copy(sam.integrator.u)
    gamma = isnothing(branch) ? Float64[] : branch_circulation(sam, branch)
    return EquilibriumProblem(sam, layout, inertia, rows, base, flying, turn_rate, radial,
                              nullspace(radial'), norm(kite_mean(layout, start) .- base),
                              start, gamma)
end

"""Angle of attack [rad] of the apparent wind the circulation of each aerodynamic `branch`
is solved at: a normal one for the attached branch, one past stall for the stalled."""
const BRANCH_ANGLE = (attached = deg2rad(5), stalled = deg2rad(20))

"""
    branch_circulation(sam, branch) -> Vector{Float64}

The circulation of every VSM panel of `sam`'s wings per unit apparent wind [m], solved on
each wing's undeformed geometry at the angle of attack of `branch`, `:attached` or
`:stalled` ([`BRANCH_ANGLE`](@ref)). Every aerodynamic solve of a search starts from it,
scaled to its wing's apparent wind, so the state found does not depend on the path the
search took. A rigid wing's geometry is its VSM geometry as it stands. Leaves each wing's
VSM geometry, apparent wind and circulation at this solve.
"""
function branch_circulation(sam, branch)
    haskey(BRANCH_ANGLE, branch) ||
        error("find_equilibrium!: `branch` is :attached or :stalled, not $(repr(branch)).")
    alpha = BRANCH_ANGLE[branch]
    for (wing_idx, mode) in enumerate(sam.aero)
        mode isa AbstractVSMAero || continue
        body_dynamics_type(sam, wing_body(sam, wing_idx)) == PARTICLE_DYNAMICS &&
            update_vsm_wing_from_structure!(mode, sam, wing_idx; undeformed = true)
        VortexStepMethod.set_va!(mode.vsm_aero, [cos(alpha), 0.0, sin(alpha)])
        safe_vsm_solve!(mode.vsm_solver, mode.vsm_aero, nothing)
        circulation(sam, wing_idx) .= mode.vsm_solver.sol.gamma_distribution
    end
    return Vector{Float64}(sam.sysstate.gamma_distribution)
end

"""Start the next aerodynamic solve of every VSM wing of `problem`'s model from the
problem's circulation, scaled to the wing's apparent wind; from the last without one."""
function start_circulation!(problem::EquilibriumProblem)
    (; sam) = problem
    isempty(problem.circulation) && return nothing
    for (wing_idx, mode) in enumerate(sam.aero)
        mode isa AbstractVSMAero || continue
        gamma = circulation(sam, wing_idx)
        gamma .= norm(wing_apparent_wind(sam, wing_idx)) .*
                 view(problem.circulation, only(parentindices(gamma)))
    end
    return nothing
end

"""The kite's mass, tethers left out [kg]."""
kite_mass(layout::EquilibriumLayout) = sum(layout.mass .* layout.on_kite) / 3

"""
    kite_mean(layout, u, slots=layout.position) -> Vector

The mass-weighted mean over the kite's translational coordinates of the vectors at
`slots` of `u`, tethers left out: the centre of mass, or with the velocity slots its
velocity.
"""
kite_mean(layout::EquilibriumLayout, u, slots = layout.position) =
    vec(sum(reshape(u[slots] .* layout.mass .* layout.on_kite, 3, :); dims = 2)) ./
    kite_mass(layout)

"""
    fly!(problem, rates) -> Vector

Give the first transform of `problem`'s model the elevation and azimuth `rates` [rad/s]
and the turn rate that, with them, turns the kite about its tether at
`problem.turn_rate`; return the rotation about the base they make [rad/s, world frame].
At rest, the transform keeps its rates and the rotation is zero.
"""
function fly!(problem::EquilibriumProblem, rates)
    problem.flying || return zeros(3)
    transform = first(problem.sam.transforms)
    transform.elevation_vel, transform.azimuth_vel = rates
    transform.turn_rate = problem.turn_rate - rates[2] * sin(transform.elevation)
    return collect(KiteGeometry.spherical_spin(transform))
end

"""
    pose_rows(problem, u) -> Matrix

The 3×n map from a coordinate step at `u` to the mass-weighted rotation it gives the
kite about the base, the angular momentum a unit-rate step would carry [kg m²]. Tethers
are left out.
"""
function pose_rows(problem::EquilibriumProblem, u)
    (; layout, base) = problem
    translational = [layout.mass[first(slots)] * layout.on_kite[first(slots)] .*
                     cross_matrix(u[layout.position[slots]] .- base)
                     for slots in triples(coordinate_ranges(layout).translation)]
    rotational = [quaternion_to_rotation_matrix(u[quat]) * Diagonal(inertia)
                  for (quat, inertia) in zip(eachcol(layout.quaternion),
                                             eachcol(layout.inertia))]
    return [reduce(hcat, translational; init = zeros(3, 0)) reduce(hcat, rotational;
            init = zeros(3, 0)) zeros(3, length(layout.scalar))]
end

"""
    pose_turn(problem, u) -> Vector

The mass-weighted rotation [kg m²] that takes the kite from `problem.start`, moved along
its tether to the distance it has at `u`, to `u`: zero where the pose is held.
"""
function pose_turn(problem::EquilibriumProblem, u)
    (; layout, start) = problem
    change = coordinate_change(problem, start, u)
    change[coordinate_ranges(layout).translation] .*=
        kite_distance(problem, u) / kite_distance(problem, start)
    return pose_rows(problem, start) * change
end

"""
    kite_distance(problem, u) -> Float64

The mass-weighted distance of the kite from the base at `u` [√kg m], tethers left out.
"""
kite_distance(problem::EquilibriumProblem, u) =
    norm(sqrt.(problem.layout.mass .* problem.layout.on_kite) .*
         vec(reshape(u[problem.layout.position], 3, :) .- problem.base))

"""
    hold_pose(problem, u) -> Vector

`u` turned back towards the pose held at `problem.start` by the smallest step, weighted
by each coordinate's inertia, that cancels its [`pose_turn`](@ref) to first order.
"""
function hold_pose(problem::EquilibriumProblem, u)
    pose = pose_rows(problem, u)
    mobility = pose' ./ problem.inertia
    return move(problem, u, -mobility * ((pose * mobility) \ pose_turn(problem, u)))
end

"""
    in_motion(problem, u, spin) -> Vector

`u` with every coordinate moving rigidly with the rotation `spin` about the base
[rad/s, world frame]: points and centres of mass at `spin × (x - base)`, bodies spinning
at `spin`, scalar coordinates still. A zero `spin` puts every coordinate at rest.
"""
function in_motion(problem::EquilibriumProblem, u, spin)
    (; layout, base) = problem
    moving = copy(u)
    for (position, velocity) in zip(triples(layout.position), triples(layout.velocity))
        moving[velocity] .= cross(spin, u[position] .- base)
    end
    for (quat, body_spin) in zip(eachcol(layout.quaternion), eachcol(layout.spin))
        moving[body_spin] .= quaternion_to_rotation_matrix(u[quat])' * spin
    end
    moving[layout.scalar_rate] .= 0
    return moving
end

"""
    generalized_force(problem, u, spin=zeros(3), aero=nothing) -> Vector

The force on each coordinate at `u` moving rigidly with `spin` [N, N m]: the coordinate's
inertia times how far the model's own acceleration falls short of the steady rotation's,
the centripetal `spin × (spin × (x - base))` on a point. Rigid motion stretches no
damper, so only world-frame damping, which [`find_equilibrium!`](@ref) switches off,
could shift it. Given `aero`, the points carry those aerodynamic forces [N], held fixed,
in place of the [`aero_load`](@ref) of `u`.
"""
function generalized_force(problem::EquilibriumProblem, u, spin = zeros(3),
                           aero = nothing)
    (; layout, base) = problem
    integrator = problem.sam.integrator
    moving = in_motion(problem, u, spin)
    du = similar(u)
    integrator.f(du, moving, integrator.p, integrator.t)
    acceleration = du[problem.rows]
    for (slots, position) in zip(triples(coordinate_ranges(layout).translation),
                                 triples(layout.position))
        acceleration[slots] .-= cross(spin, cross(spin, u[position] .- base))
    end
    force = problem.inertia .* acceleration
    isnothing(aero) || (force .+= aero .- aero_load(problem, moving))
    return force
end

"""
    aero_load(problem, moving) -> Vector

The aerodynamic force [N, world frame] the model puts on each point at the state
`moving`, velocities included, on the coordinates of the generalized force; zero on
every other coordinate.
"""
function aero_load(problem::EquilibriumProblem, moving)
    (; aero) = problem.layout
    load = zeros(length(problem.inertia))
    any(>(0), aero) || return load
    (; sam) = problem
    (; p, t) = sam.integrator
    output = refresh_outputs!(sam.prob.get_all_state.rhs, moving, p, t).output
    for (coordinate, slot) in enumerate(aero)
        slot > 0 && (load[coordinate] = output[slot])
    end
    return load
end

"""
    dense_jacobian(f, u, p, t)

The Jacobian `f.jac` writes at `(u, p, t)`, filled into `f`'s Jacobian prototype, or a
dense matrix where it has none, and returned dense.
"""
function dense_jacobian(f, u, p, t)
    prototype = f.jac_prototype
    filled = isnothing(prototype) ? zeros(length(u), length(u)) :
             fill!(similar(prototype), 0)
    f.jac(filled, u, p, t)
    return Matrix(filled)
end

"""
    stiffness(problem, u, spin) -> Matrix

Minus the derivative of [`generalized_force`](@ref) with respect to the coordinates, each
moving rigidly with `spin`, with the aerodynamic forces on the points held fixed: the
tangent stiffness, from the model's own Jacobian, the velocities and centripetal load
that follow the coordinates, and [`aero_stiffness`](@ref).
"""
function stiffness(problem::EquilibriumProblem, u, spin)
    (; layout, rows, inertia) = problem
    integrator = problem.sam.integrator
    moving = in_motion(problem, u, spin)
    rates = dense_jacobian(integrator.f, moving, integrator.p, integrator.t)[rows, :]
    circling = kron(I(length(layout.position) ÷ 3), cross_matrix(spin))
    translations = rates[:, layout.position] .+ rates[:, layout.velocity] * circling
    translations[1:length(layout.position), :] .-= circling * circling
    turns = [rates[:, quat] * quaternion_turn(moving[quat]) .+
             rates[:, body_spin] * cross_matrix(moving[body_spin])
             for (quat, body_spin) in zip(eachcol(layout.quaternion),
                                          eachcol(layout.spin))]
    bodies = reduce(hcat, turns; init = zeros(length(rows), 0))
    return -inertia .* [translations bodies rates[:, layout.scalar]] .+
           aero_stiffness(problem, u, spin)
end

"""
    aero_stiffness(problem, u, spin; step=1e-6) -> Matrix

The derivative of the [`aero_load`](@ref) of `u` moving with `spin` with respect to the
coordinates, by forward differences of `step` [m, rad].
"""
function aero_stiffness(problem::EquilibriumProblem, u, spin; step = 1e-6)
    n = length(problem.inertia)
    derivative = zeros(n, n)
    any(>(0), problem.layout.aero) || return derivative
    start = aero_load(problem, in_motion(problem, u, spin))
    for j in 1:n
        nudged = move(problem, u, step .* (1:n .== j))
        derivative[:, j] .= (aero_load(problem, in_motion(problem, nudged, spin)) .-
                             start) ./ step
    end
    return derivative
end

"""
    move(problem, u, step) -> Vector

`u` with the coordinates moved by `step`: translations and scalar coordinates added,
bodies turned about their own axes.
"""
function move(problem::EquilibriumProblem, u, step)
    (; layout) = problem
    ranges = coordinate_ranges(layout)
    moved = copy(u)
    moved[layout.position] .+= step[ranges.translation]
    for (quat, turn) in zip(eachcol(layout.quaternion), triples(ranges.rotation))
        turned = quaternion_product(u[quat], [1.0; 0.5 .* step[turn]])
        moved[quat] .= turned ./ norm(turned)
    end
    moved[layout.scalar] .+= step[ranges.scalar]
    return moved
end

"""
    pose_moment(problem, u, force) -> Vector

The moment about the base of the generalized `force` at `u` [N m]: what has to hold the
pose against the loads.
"""
function pose_moment(problem::EquilibriumProblem, u, force)
    (; layout, base) = problem
    ranges = coordinate_ranges(layout)
    moment = zeros(3)
    for slots in triples(ranges.translation)
        moment .+= cross(u[layout.position[slots]] .- base, force[slots])
    end
    for (quat, turn) in zip(eachcol(layout.quaternion), triples(ranges.rotation))
        moment .+= quaternion_to_rotation_matrix(u[quat]) * force[turn]
    end
    return moment
end

"""
    unbalanced(problem, u, force) -> Vector

The part of the generalized `force` at `u` that holding the pose does not take, in the
least squares sense: what still deforms the structure.
"""
function unbalanced(problem::EquilibriumProblem, u, force)
    pose = pose_rows(problem, u)
    return force .- pose' * ((pose * pose') \ (pose * force))
end

"""
    largest_load(problem, force) -> Float64

The largest force [N] or moment [N m] among the coordinates of `force`.
"""
function largest_load(problem::EquilibriumProblem, force)
    ranges = coordinate_ranges(problem.layout)
    return max(largest_norm(force, ranges.translation),
               largest_norm(force, ranges.rotation),
               maximum(abs, force[ranges.scalar]; init = 0.0))
end

"""
    newton_step(problem, u, tangent, force, damping) -> Vector

The step from `u` that zeroes `force` on a linear structure of stiffness `tangent` with
the pose held, `damping` [1/s²] times each coordinate's inertia added to the stiffness;
`NaN` where that structure has no unique step.
"""
function newton_step(problem::EquilibriumProblem, u, tangent, force, damping)
    (; inertia) = problem
    pose = pose_rows(problem, u)
    factors = lu([tangent + damping * Diagonal(inertia) pose'; pose zeros(3, 3)];
                 check = false)
    issuccess(factors) || return fill(NaN, length(force))
    return (factors \ [force; zeros(3)])[1:length(force)]
end

"""
    energy_slope(problem, u, spin, aero, step, α) -> Float64

The rate of change of the potential energy along `step` at `u` moved by `α` of it, moving
with `spin` under the aerodynamic forces `aero` held fixed: minus the work the
generalized force does on it.
"""
energy_slope(problem::EquilibriumProblem, u, spin, aero, step, α) =
    -dot(generalized_force(problem, move(problem, u, α .* step), spin, aero), step)

"""
    line_search(problem, u, spin, aero, step, slope) -> Float64

The fraction of `step` to take: all of it while the energy still falls at its end,
otherwise one where the energy's `slope` has shrunk to half its size at `u`.
"""
function line_search(problem::EquilibriumProblem, u, spin, aero, step, slope;
                     max_evaluations = 8)
    low, high = 0.0, 1.0
    slope_low, slope_high = slope, energy_slope(problem, u, spin, aero, step, 1.0)
    slope_high <= 0 && return 1.0
    α = high
    for _ in 1:max_evaluations
        α = low + (high - low) * slope_low / (slope_low - slope_high)
        slope_α = energy_slope(problem, u, spin, aero, step, α)
        abs(slope_α) <= 0.5abs(slope) && return α
        slope_α < 0 ? (low, slope_low = α, slope_α) : (high, slope_high = α, slope_α)
    end
    return α
end

"""
    limit_step(problem, step, move_limit, turn_limit) -> Vector

`step` scaled down so no point moves further than `move_limit` [m] and no body turns
further than `turn_limit` [rad].
"""
function limit_step(problem::EquilibriumProblem, step, move_limit, turn_limit)
    ranges = coordinate_ranges(problem.layout)
    return step .* min(1.0, move_limit / largest_norm(step, ranges.translation),
                       turn_limit / largest_norm(step, ranges.rotation))
end

"""
    find_equilibrium!(sam; flying=false, turn_rate=0.0, branch=:stalled, rtol=1e-4,
                      max_rounds=80, max_iterations=100, move_limit=0.25,
                      turn_limit=0.2) -> NamedTuple

Move `sam` to its quasi-steady state with the elevation, azimuth and heading of its first
transform held about the base: the structure at the minimum of its potential energy under
the aerodynamics solved on its own shape. At rest by default. `flying`, the kite also
finds the elevation and azimuth rates at which holding elevation and azimuth takes no
force, while it turns about its tether at `turn_rate` [rad/s], zero on a great circle:
the search starts from the transform's rates and leaves the ones found there. Its
apparent wind and the inertial loads of that steady motion enter every round, and
world-frame damping is switched off while it searches.

Near the top of a wing's polar the aerodynamics can have two solutions on one shape and
wind, attached or with some panels stalled, depending on the circulation the solve starts
from. `branch`, `:stalled` or `:attached`, chooses: every aerodynamic solve of the search
starts from the circulation of the undeformed wing past stall or at a normal angle of
attack ([`branch_circulation`](@ref)), never from the solve before. Stalled by default,
the branch the V3 kite's wind tunnel follows.

Each round settles the structure under the aerodynamics of the current shape as dead
loads, in at most `max_iterations` Newton steps of no more than `move_limit` [m] per
point and `turn_limit` [rad] per body, solves the aerodynamics on the settled shape and,
flying, trims the rates on it; the next round starts from the shape and rates
[`next_input`](@ref) predicts from the last five. Stops once no coordinate carries more
than `rtol` times the kite's weight plus its aerodynamic force, in [N] or [N m], or after
`max_rounds` rounds. Needs the `KernelBackend`, the model's Jacobian and every winch
braked. Leaves `sam` at the state found, moving.

Returns `(; converged, rounds, iterations, residual, moment, velocity, steering_moment,
sideslip)`: the rounds and Newton steps taken, the largest unbalanced load left [N], the
moment about the base [N m, world frame] that holding the pose takes, the velocity of the
kite's centre of mass [m/s, world frame], the moment about the tether that steering has
to supply in its place [N m, see [`steer!`](@ref)], and the [`sideslip`](@ref), `NaN` at
rest.
"""
function find_equilibrium!(sam::SymbolicAWEModel; flying = false, turn_rate = 0.0,
                           branch = :stalled, rtol = 1e-4, max_rounds = 80,
                           max_iterations = 100, move_limit = 0.25, turn_limit = 0.2)
    flying || iszero(turn_rate) || error("find_equilibrium!: a turn needs `flying`.")
    problem = EquilibriumProblem(sam; flying, turn_rate, branch)
    all(idx -> run_value(sam, :winches, idx, :brake) > 0.5,
        eachindex(sam.definition.winches)) ||
        error("find_equilibrium! holds the tether lengths: brake every winch first.")
    (; start) = problem
    transform = first(sam.transforms)
    rates = flying ? [transform.elevation_vel, transform.azimuth_vel] : zeros(2)
    return while_searching(sam) do
        u, loads = start, loads_at!(problem, start, rates, rtol)
        inputs, outputs = Vector{Float64}[], Vector{Float64}[]
        rounds, iterations = 0, 0
        while true
            rounds += 1
            push!(inputs, [coordinate_change(problem, start, u);
                           problem.distance .* rates])
            settled = settle_structure(problem, u, loads.spin, loads.force,
                                       loads.tolerance; max_iterations, move_limit,
                                       turn_limit)
            iterations += settled.iterations
            u = settled.u
            rates, loads = trim(problem, u, rates, rtol)
            (unsettled(loads) <= loads.tolerance || rounds == max_rounds) && break
            push!(outputs, [coordinate_change(problem, start, u);
                            problem.distance .* rates])
            length(inputs) > 5 && (popfirst!(inputs); popfirst!(outputs))
            prediction = next_input(inputs, outputs)
            u = hold_pose(problem, move(problem, start, prediction[1:end-2]))
            rates = prediction[end-1:end] ./ problem.distance
            loads = loads_at!(problem, u, rates, rtol)
        end
        moment = pose_moment(problem, u, loads.force)
        settle!(sam, in_motion(problem, u, loads.spin))
        return (; converged = unsettled(loads) <= loads.tolerance, rounds, iterations,
                residual = unsettled(loads), moment,
                velocity = cross(loads.spin, kite_mean(problem.layout, u) .- problem.base),
                steering_moment = -dot(moment, problem.radial),
                sideslip = flying ? sideslip(sam) : NaN)
    end
end

"""
    while_searching(f, sam)

`f()` with the world-frame damping of `sam`'s points and bodies at zero where the model
reads it as a parameter, and every VSM solver of `sam` starting from the circulation it
is given (`use_gamma_prev`), both restored after.
"""
function while_searching(f, sam::SymbolicAWEModel)
    components = [(collection, idx) for collection in (:points, :bodies)
                  for idx in eachindex(getproperty(sam.definition, collection))
                  if !isnothing(parameter_access(sam, (collection, idx,
                                                       :world_frame_damping)))]
    damping = [copy(run_value(sam, collection, idx, :world_frame_damping))
               for (collection, idx) in components]
    solvers = [mode.vsm_solver for mode in sam.aero if mode isa AbstractVSMAero]
    warm = [solver.use_gamma_prev for solver in solvers]
    try
        for (collection, idx) in components
            set_run_value!(sam, collection, idx, :world_frame_damping, zeros(3))
        end
        foreach(solver -> solver.use_gamma_prev = true, solvers)
        return f()
    finally
        for ((collection, idx), value) in zip(components, damping)
            set_run_value!(sam, collection, idx, :world_frame_damping, value)
        end
        foreach((solver, value) -> solver.use_gamma_prev = value, solvers, warm)
    end
end

"""
    steer!(sam, moment)

Apply `moment` [N m] about the line from the base of `sam`'s first transform through its
kite's centre of mass, as world-frame external forces on the kite's free points shared as
[`find_equilibrium!`](@ref) shares holding the heading: each point's mass times its
distance from that line. Applying a flying state's `steering_moment`, and again as the
kite moves, flies it along that state's path.
"""
function steer!(sam::SymbolicAWEModel, moment)
    layout = EquilibriumLayout(sam)
    isempty(layout.quaternion) ||
        error("steer!: a kite with dynamic bodies is not supported.")
    (; transforms) = sam
    base = KiteGeometry.base_position(KiteGeometry.Pose(sam), transforms, first(transforms))
    u = sam.integrator.u
    axis = normalize(kite_mean(layout, u) .- base)
    levers = [cross(axis, u[slots] .- base) for slots in triples(layout.position)]
    masses = layout.mass[1:3:end] .* layout.on_kite[1:3:end]
    rate = moment / sum(masses .* dot.(levers, levers))
    for (point, mass, lever) in zip(layout.points, masses, levers)
        set_run_value!(sam, :points, point, :ext_force_w, mass * rate .* lever)
    end
    return nothing
end

"""
    sideslip(sam) -> Float64

The angle from the direction the first wing's nose points to its course [rad], in
`(-π, π]`. Its heading follows the wing's x axis, from leading to trailing edge.
"""
sideslip(sam::SymbolicAWEModel) =
    rem2pi(run_value(sam, :wings, 1, :course) - run_value(sam, :wings, 1, :heading) - π,
           RoundNearest)

"""
    loads_at!(problem, u, rates, rtol) -> (; spin, force, residual, drive, tolerance)

Put the model at `u`, flying with the elevation and azimuth `rates` [rad/s] through
[`fly!`](@ref), solve its aerodynamics there and return the rotation about the base it
flies with, the generalized force, its largest unbalanced load, the tangential force on
the held kite [N, on `problem.tangents`], zero at rest, and the residual each must fall
below [N, N m].
"""
function loads_at!(problem::EquilibriumProblem, u, rates, rtol)
    (; sam) = problem
    spin = fly!(problem, rates)
    settle!(sam, in_motion(problem, u, spin))
    if has_vsm_wing(sam)
        start_circulation!(problem)
        refresh_aero!(sam; vsm_warn_on_fail = true)
        sync_aero_params!(sam.prob.param_sync, sam.integrator, sam)
    end
    force = generalized_force(problem, u, spin)
    return (; spin, force, residual = largest_load(problem, unbalanced(problem, u, force)),
            drive = problem.flying ?
                    problem.tangents' * tangential_force(problem, u, force) : zeros(2),
            tolerance = rtol * kite_load(sam))
end

"""
    unsettled(loads) -> Float64

The largest load [`loads_at!`](@ref) found left over: unbalanced on a coordinate, or
driving the kite along the sphere.
"""
unsettled(loads) = max(loads.residual, norm(loads.drive))

"""
    tangential_force(problem, u, force) -> Vector

The net force [N, world frame] of the part of `force` that holding the kite's elevation
and azimuth takes: zero where the kite would not speed up along the sphere.
"""
function tangential_force(problem::EquilibriumProblem, u, force)
    (; layout, base, radial) = problem
    pose = pose_rows(problem, u)
    angular = (pose * pose') \ (pose * force)
    across = angular .- dot(angular, radial) .* radial
    return kite_mass(layout) .* cross(across, kite_mean(layout, u) .- base)
end

"""
    trim(problem, u, rates, rtol; max_steps=10) -> (rates, loads)

The elevation and azimuth rates [rad/s] at which the kite at shape `u` takes no
tangential force, by Newton steps from `rates` on finite differences, halved while they
do not lower it, and the [`loads_at!`](@ref) there. At rest, `rates` as given.
"""
function trim(problem::EquilibriumProblem, u, rates, rtol; max_steps = 10)
    loads = loads_at!(problem, u, rates, rtol)
    problem.flying || return rates, loads
    for _ in 1:max_steps
        norm(loads.drive) <= loads.tolerance && break
        δ = 1e-3 * max(norm(rates), 1 / problem.distance)
        slope = reduce(hcat, [(loads_at!(problem, u, rates .+ δ .* axis, rtol).drive .-
                               loads.drive) ./ δ for axis in eachcol(I(2))])
        step = -(slope \ loads.drive)
        for _ in 1:5
            trial = loads_at!(problem, u, rates .+ step, rtol)
            if norm(trial.drive) < norm(loads.drive)
                rates, loads = rates .+ step, trial
                break
            end
            step ./= 2
        end
    end
    return rates, loads
end

"""
    settle_structure(problem, u, spin, force, tolerance; max_iterations, move_limit,
                     turn_limit) -> (; u, iterations)

The minimum of the structure's potential energy from `u` moving with `spin`, where it
carries `force`, under the loads the model holds now and the aerodynamic forces on its
points at `u` held fixed: damped Newton steps until no coordinate carries more than
`tolerance`.
"""
function settle_structure(problem::EquilibriumProblem, u, spin, force, tolerance;
                          max_iterations, move_limit, turn_limit)
    aero = aero_load(problem, in_motion(problem, u, spin))
    residual = largest_load(problem, unbalanced(problem, u, force))
    damping, iterations = 0.0, 0
    while residual > tolerance && iterations < max_iterations
        iterations += 1
        (; step, damping, smallest) = descent_step(problem, u, spin, force, damping)
        step = limit_step(problem, step, move_limit, turn_limit)
        α = line_search(problem, u, spin, aero, step, -dot(force, step))
        u = hold_pose(problem, move(problem, u, α .* step))
        force = generalized_force(problem, u, spin, aero)
        residual = largest_load(problem, unbalanced(problem, u, force))
        damping = α < 0.25 ? max(4damping, smallest) : α == 1 ? damping / 2 : damping
    end
    return (; u, iterations)
end

"""
    coordinate_change(problem, u, target) -> Vector

The step that [`move`](@ref) takes from `u` to `target`.
"""
function coordinate_change(problem::EquilibriumProblem, u, target)
    (; layout) = problem
    ranges = coordinate_ranges(layout)
    change = zeros(length(problem.inertia))
    change[ranges.translation] .= target[layout.position] .- u[layout.position]
    for (quat, turn) in zip(eachcol(layout.quaternion), triples(ranges.rotation))
        relative = quaternion_product([u[quat[1]]; -u[quat[2:4]]], target[quat])
        change[turn] .= 2 .* relative[2:4] ./ relative[1]
    end
    change[ranges.scalar] .= target[layout.scalar] .- u[layout.scalar]
    return change
end

"""
    next_input(inputs, outputs; relaxation=0.1) -> Vector

The next input of the fixed point that maps each of `inputs` to the matching one of
`outputs`, by interface quasi-Newton with least squares (IQN-ILS): the latest output
corrected by how outputs and their residuals changed between rounds, or the first input
moved `relaxation` of the way to its output where there is one round.
"""
function next_input(inputs, outputs; relaxation = 0.1)
    residuals = outputs .- inputs
    n = length(inputs)
    n == 1 && return inputs[1] .+ relaxation .* residuals[1]
    residual_changes = reduce(hcat, [residuals[n] .- residuals[i] for i in 1:(n - 1)])
    output_changes = reduce(hcat, [outputs[n] .- outputs[i] for i in 1:(n - 1)])
    return outputs[n] .+ output_changes * (residual_changes \ -residuals[n])
end

"""
    descent_step(problem, u, spin, force, damping) -> (; step, damping, smallest)

A [`newton_step`](@ref) along which the potential energy falls, raising `damping` from
its given value until it does, and the `smallest` damping worth trying: a millionth of
the stiffest coordinate's stiffness per inertia.
"""
function descent_step(problem::EquilibriumProblem, u, spin, force, damping)
    tangent = stiffness(problem, u, spin)
    smallest = 1e-6 * maximum(abs.(diag(tangent)) ./ problem.inertia)
    for _ in 1:30
        step = newton_step(problem, u, tangent, force, damping)
        all(isfinite, step) && dot(force, step) > 0 && return (; step, damping, smallest)
        damping = max(10damping, smallest)
    end
    error("find_equilibrium!: no step lowers the potential energy.")
end

"""
    kite_load(sam) -> Float64

The kite's weight plus the size of its wings' aerodynamic force [N], the scale a force
residual is judged against.
"""
kite_load(sam::SymbolicAWEModel) =
    sam.set.g_earth * carried_mass(sam) +
    sum(idx -> norm(run_value(sam, :wings, idx, :aero_force_b)),
        eachindex(sam.definition.wings); init = 0.0)

"""The mass [kg] of every point of `sam` that no body carries and of every body its
points do not make up."""
carried_mass(sam::SymbolicAWEModel) =
    sum(idx -> run_value(sam, :points, idx, :total_mass),
        (idx for idx in eachindex(sam.definition.points)
         if carrier_body_idx(sam, idx) == 0); init = 0.0) +
    sum(idx -> run_value(sam, :bodies, idx, :total_mass),
        (idx for idx in eachindex(sam.definition.bodies)
         if body_type(sam, idx) != KINEMATIC); init = 0.0)

"""
    settle!(sam, u)

Put `sam`'s integrator and run state at `u`, its next step starting from there, with no
end time left behind it.
"""
function settle!(sam::SymbolicAWEModel, u)
    SciMLBase.reinit!(sam.integrator, copy(u); t0 = sam.integrator.t, tf = Inf)
    update_run_state!(sam.prob, sam.integrator, sam)
    return sam
end
