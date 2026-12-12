### Added

- `init!` refuses a point that is both fixed in the world and on a body, and one riding a tube that is no Timoshenko tube.

### Fixed

- A rigid wing under `AeroDirect` twists its stations by the aerodynamic moment in N·m; it used the moment coefficient itself, so its sections barely twisted.
- With `vsm_warn_on_fail=true`, a failed VSM solve leaves a rigid wing's operating point, coefficients and Jacobian as the last converged solve left them.
- `init!(sam; remake_vsm=true)` errors when the settings give another number of VSM panels than the model was built with.
- A change to the settings' `profile_law` between steps reaches the next step.
- On the `KernelBackend` a fitted wing's acceleration counts the apparent mass of its points, as on the monolith.
- A wing's twist offset is read from its own middle stations when its stations are not numbered consecutively.
- `find_steady_state!` takes every step of `t / dt`; it could stop one short. `sim_reposition!` steps after each reposition with `prn=false` too.
- In the log plots, `turn_radius_ylims` sets the limits of the turn-radius panel, the cone-angle panel uses the wind of each sample, and the panels that need a wing stay off for a kite without one.

### Changed

- A station that names a wing is one of its sections, a flap station included; give a flap that spans several pairs of leading and trailing edge points one station per pair.
- The exported name `animate`, which had no method, is gone.
