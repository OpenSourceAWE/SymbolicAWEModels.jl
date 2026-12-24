### Added

- `find_equilibrium!(sam)` moves a `KernelBackend` model to its quasi-steady state at rest at its current pose: it solves the aerodynamics on the current shape, settles the structure under them and repeats, each round starting from a quasi-Newton prediction (IQN-ILS), until the forces balance. It returns whether it converged, the rounds and Newton steps it took, the largest load left unbalanced and the moment about the base that holding the pose takes.
- `find_equilibrium!(sam; flying = true, turn_rate)` finds a kite's quasi-steady state in crosswind flight: with elevation, azimuth and heading held, it finds the speed and course at which holding them takes no tangential force, on a great circle or turning about the tether at `turn_rate`, the apparent wind and inertial loads of that motion included. It starts from, and leaves the result in, the first transform's `elevation_vel` and `azimuth_vel`, and also returns the kite's velocity, the steering moment the state needs and the sideslip, the angle from the nose to the course.
- `find_equilibrium!(sam; branch = :attached)` chooses the aerodynamic branch near stall: every aerodynamic solve of the search starts from the circulation of the undeformed wing at a normal angle of attack (`:attached`) or past stall (`:stalled`, the default), never from the solve before, so the state found does not depend on the path the search took.
- `steer!(sam, moment)` applies a steering moment about the tether as external forces on the kite's points, shared as `find_equilibrium!` shares holding the heading, so a simulation started from a flying state flies on along its path when given the state's `steering_moment`.

### Fixed

- On the `KernelBackend`, a free point now takes its `ext_force_w`, as on the monolith backend; setting it errored before.
