### Added

- Set a parameter of a model by setting a field of its item: `sam.segments[:spring].unit_stiffness = 5e4`, `sam.winches[1].brake = true`, `sam.points[:kite].extra_mass = 2.0`. It goes into the running simulation, which uses it from its next step, and into the model's own `sam.definition`, so it is still there after `init!` or a fresh `reinit!`. `sam.points`, `sam.segments`, `sam.spanwise_stations`, `sam.pulleys`, `sam.tethers`, `sam.winches`, `sam.bodies`, `sam.wings` and `sam.tubes` give the items by index or name, before and after `init!`.
- State set the same way is the run's alone and survives `init!` and a fresh `reinit!`: positions, velocities, a twist, a tether's `len`, a winch's `set_value`, a `wind_vec`. `place!` goes back to the design.
- What a model computes cannot be set, and has no replacement: `force`, `drag_force` and `aero_force` of a point, `force` of a segment, `acc`, `friction` and `force` of a winch, `acc_w` of a body, and the angles, `turn_acc`, `aero_force_b` and `aero_moment_b` of a wing. To pull on a point or body, set its `ext_force_w`. The `total_mass`, inertia and centre of mass of a body follow from its `extra_mass`, `extra_inertia_KA` and the points it carries; set those. The `rest_length` of a segment in a tether or over a pulley follows from the tether's `len` or the pulley's `len` and `sum_len`.
- Arrays are set whole, `body.ext_force_w = [0.0, 0.0, 5.0]`; `body.ext_force_w .= ...` errors.
- A segment whose `unit_stiffness` or `density` is set gets a material of its own, so other segments of the same material keep theirs. Its `unit_damping` follows the stiffness where its row does not set one.
- On the `KernelBackend` a point that sets no `body_frame_damping` has no such term compiled, so setting one after `init!` is refused; give it a value, zero if need be, before `init!`. A wing's `group_points_moment` there, and a station's `flap_axis` on both backends, are compiled in and are set before `init!` too.
- Columns for a point's `ext_force_w` [N] and a body's `wind_disturb` [m/s] and `drag_frac`.

### Changed

- A change to a value a compiled model holds as a parameter, such as a brake or a stiffness set where there was none, no longer recompiles it at the next `init!`. Every cached model recompiles once.

### Fixed

- The `apparent_mass` authored on a wing node or the body carrying it adds to the air its wing entrains; each aerodynamic refresh replaced it. The entrained air is a run value of its own, `sam.points[i].entrained_mass`.
