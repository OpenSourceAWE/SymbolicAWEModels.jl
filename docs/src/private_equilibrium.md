```@meta
CurrentModule = SymbolicAWEModels
```

# Private API — equilibrium solver

The internals of [`find_equilibrium!`](@ref): the coordinates it moves, the forces and stiffness it reads off the model, the damped Newton search on them, the quasi-Newton loop that couples it to the aerodynamics, and the trim that finds a flying kite's velocity. Not part of the public API.

```@docs
SymbolicAWEModels.EquilibriumLayout
SymbolicAWEModels.state_slots
SymbolicAWEModels.tether_points
SymbolicAWEModels.inertial_mass
SymbolicAWEModels.twist_inertia
SymbolicAWEModels.aero_output
SymbolicAWEModels.quaternion_product
SymbolicAWEModels.quaternion_turn
SymbolicAWEModels.coordinate_ranges
SymbolicAWEModels.triples
SymbolicAWEModels.largest_norm
SymbolicAWEModels.EquilibriumProblem
SymbolicAWEModels.pose_rows
SymbolicAWEModels.pose_turn
SymbolicAWEModels.kite_distance
SymbolicAWEModels.hold_pose
SymbolicAWEModels.kite_mass
SymbolicAWEModels.kite_mean
SymbolicAWEModels.fly!
SymbolicAWEModels.in_motion
SymbolicAWEModels.generalized_force
SymbolicAWEModels.aero_load
SymbolicAWEModels.dense_jacobian
SymbolicAWEModels.stiffness
SymbolicAWEModels.aero_stiffness
SymbolicAWEModels.move
SymbolicAWEModels.pose_moment
SymbolicAWEModels.unbalanced
SymbolicAWEModels.largest_load
SymbolicAWEModels.newton_step
SymbolicAWEModels.energy_slope
SymbolicAWEModels.line_search
SymbolicAWEModels.limit_step
SymbolicAWEModels.descent_step
SymbolicAWEModels.while_searching
SymbolicAWEModels.sideslip
SymbolicAWEModels.BRANCH_ANGLE
SymbolicAWEModels.branch_circulation
SymbolicAWEModels.start_circulation!
SymbolicAWEModels.loads_at!
SymbolicAWEModels.unsettled
SymbolicAWEModels.tangential_force
SymbolicAWEModels.trim
SymbolicAWEModels.settle_structure
SymbolicAWEModels.coordinate_change
SymbolicAWEModels.next_input
SymbolicAWEModels.kite_load
SymbolicAWEModels.carried_mass
SymbolicAWEModels.settle!
```
