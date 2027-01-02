# CHANGELOG

## Unreleased

### Changed

- BREAKING: [SymAWECasADi](https://github.com/1-Bart-1/symawe-casadi) calculates the motion and the aerodynamics, and its functions are exported under their own names. Nothing is compiled per kite any more. ModelingToolkit, both backends, the model cache and the system image are gone. Authoring files and KiteGeometry rows stay. The documentation has a page with the new name of every function; the main ones are:

  | 0.21 | Now |
  |---|---|
  | `load_authoring`, `SymbolicAWEModel(set, sys; transforms, vsm_set)` | `build_system(project)`, `Model(system; vortex=VortexSettings(system))` |
  | `init!`, `next_step!`, `sim!` | `start!`, `step!`, `simulate!` |
  | `find_equilibrium!`, `find_steady_state!`, `linearize!` | `find_equilibrium`, `find_steady_state`, `linearize` |
  | `run_value`, `set_run_value!` | `evaluate`, and the fields of `model.system` |
  | `TimoshenkoTubeModel`, `ElasticTubeModel` | `TubeModel{:timoshenko}`, `TubeModel{:elastic}` |

- BREAKING: winch and aerodynamic models written in Julia are not supported. A law compiled from CasADi can be loaded with `load_laws`.
- BREAKING: a wing that names no `aero_mode` is `continuous`. It was `AeroDirect` for a wing of points and `AeroLinearized` for a rigid one.
- BREAKING: the stations of a wing are refused unless they are listed from +y to -y.
- KiteUtils 0.15 is allowed beside 0.14.

### Fixed

- A wing's `course`, in a run and in the `SysState`, is 0° for a kite flying towards zenith and +90° for one flying to the right as seen from the ground station, as KiteUtils 0.15 defines it (0.14 has +90° to the left) and as `heading` already was. It was half a turn off, so code that adds π to the course itself should stop doing so; the course in a log written before this keeps the old zero.

## SymbolicAWEModels v0.21.0 2026-12-30

### Added

- `sam.points[:kite].pos_w` reads a value of a run: each item of a model has its values as fields. `run_value(sam, :points, :kite, :pos_w)` is the same read with the names given as symbols.
- Each KiteGeometry row carries SymbolicAWEModels' model of its columns (`PointModel`, `SegmentSpring`, `StationModel`, `PulleyModel`, `WinchModel`, `WingModel`, `BodyModel`, `TimoshenkoTubeModel` or `ElasticTubeModel`), registered with KiteGeometry, so an authoring YAML and a structure document carry the columns only SymbolicAWEModels reads. A point's `body_frame_damping` and `world_frame_damping` columns are per unit mass, in `1/s`; a document giving them in `N*s/m` is refused.
- A tube's `model` column picks `timoshenko` (the default) or `elastic`.
- Several models can be built on one definition and one settings object: each holds rows, row models, winch dynamics and transforms of its own. A winch that sets no `gear_ratio`, `drum_radius`, `coulomb_friction`, `viscous_coefficient` or `inertia_total` takes its model's settings' (`gear_ratio`, `drum_radius`, `f_coulomb`, `c_vf`, `inertia_total`).
- `register_winch_dynamics!(T)` lets a structure document hold custom winch dynamics of type `T`; writing an unregistered one errors.
- `plot(SymbolicAWEModel(nothing, sys))` draws a definition at the pose a run of it starts from.
- A log carries each VSM panel's circulation, in the `SysState`'s `gamma_distribution`, and `update_from_sysstate!` restores it, so a run resumed from a logged state gets the same aerodynamics.
- The Breukels functions take their constants as an optional last argument, `breukels_constants(parameters)`, by default KiteGeometry's.
- The Architecture page of the docs shows, in diagrams, what a model holds, how it is built and cached, what one step does, how the two backends differ and how a run value is read and set.
- `init!` refuses a point that is both fixed in the world and on a body, and one riding a tube that is no Timoshenko tube.
- Docs: `plot!(ax, sys)` into a CairoMakie `Axis3` is the documented route to a static figure with labelled axes, or a vector PDF, of a `SystemDefinition`.
- KiteGeometry's `load_authoring` and `load_structure` read SymbolicAWEModels' own point, station, wing, pulley and body columns, such as a point's `type`, `body_frame_damping` and `drag_coeff`, a station's `moment_frac` or a wing's `aero_z_offset`.
- The 2-plate kite's structural YAMLs give the wing's canopy faces.
- `find_equilibrium!(sam)` moves a `KernelBackend` model to its quasi-steady state at rest at its current pose: it solves the aerodynamics on the current shape, settles the structure under them and repeats, each round starting from a quasi-Newton prediction (IQN-ILS), until the forces balance. It returns whether it converged, the rounds and Newton steps it took, the largest load left unbalanced and the moment about the base that holding the pose takes.
- Tubes can take their forces from a strain energy: the row models `timoshenko_energy` and `elastic_energy`, or `TimoshenkoTubeModel{StrainEnergy}` and `ElasticTubeModel{StrainEnergy}` in Julia, apply minus the gradient of the element's energy at finite rotations, as awegroup/Billow does. The default formulation (`ForceLaws`, the row models `timoshenko` and `elastic`) keeps its forces and results.
- `tube_saturating_bending_law`: Breukels' tip-force curve itself as a bending law, `M = M_c·(1 − exp(−EI0·κ/M_c))`, beside the fit `tube_bending_law`. Every `TubeRigidityLaw` is defined by its energy (`strain_energy`), and its moment is the energy's derivative.
- Example `tube_formulations.jl` and a docs page comparing the two formulations on an inflated cantilever.
- The free points of a wing's tether, bridle and KCU chain that set a `body_frame_damping` damp it against the small-earth frame their wing's nodes damp against, turn at the kite's heading rate and radial stretch included, on the wing's axes. Each point keeps its own coefficient. A free point belongs to a wing when the segments it hangs on lead, past no winch or fixed point, to that wing and no other.
- A `tethers` row takes a `body_frame_damping` column [1/s], a `TetherModel` field, which every inner point of that tether that sets none of its own takes as its own.
- Julia 1.14 support: the compat entry allows it, `bin/install` installs it (`+1.14`, `--version 1.14` or its menu), `bin/update_default_manifests` updates its manifest, `Manifest-v1.14.toml.default` seeds it, and CI tests it on Ubuntu with its release candidate until 1.14.0 is out.
- `bin/install` takes a juliaup channel with a suffix, such as `+1.14+opt`: Julia runs from that channel, and the manifests and system image are those of its version, 1.14. Its menu offers 1.13, 1.14 and 1.14+opt, and takes the current juliaup channel as the default, or the plain channel of its version, or 1.13; it labels the default "current" only when it is the current channel.
- `bin/install` asked for a plain version such as 1.14 that juliaup has not installed runs from its `+opt` channel, `1.14+opt`, if that one is installed, instead of installing a second build of the same version. This also holds for `bin/update_default_manifests`.
- Set a parameter of a model by setting a field of its item: `sam.segments[:spring].unit_stiffness = 5e4`, `sam.winches[1].brake = true`, `sam.points[:kite].extra_mass = 2.0`. It goes into the running simulation, which uses it from its next step, and into the model's own `sam.definition`, so it is still there after `init!` or a fresh `reinit!`. `sam.points`, `sam.segments`, `sam.spanwise_stations`, `sam.pulleys`, `sam.tethers`, `sam.winches`, `sam.bodies`, `sam.wings` and `sam.tubes` give the items by index or name, before and after `init!`.
- State set the same way is the run's alone and survives `init!` and a fresh `reinit!`: positions, velocities, a twist, a tether's `len`, a winch's `set_value`, a `wind_vec`. `place!` goes back to the design.
- What a model computes cannot be set: `force`, `drag_force` and `aero_force` of a point, `force` of a segment, `acc`, `friction` and `force` of a winch, `acc_w` of a body, and the angles, `turn_acc`, `aero_force_b` and `aero_moment_b` of a wing. To pull on a point or body, set its `ext_force_w`. The `total_mass`, inertia and centre of mass of a body follow from its `extra_mass`, `extra_inertia_KA` and the points it carries; set those. The `rest_length` of a segment in a tether or over a pulley follows from the tether's `len` or the pulley's `len` and `sum_len`.
- Arrays are set whole, `body.ext_force_w = [0.0, 0.0, 5.0]`; `body.ext_force_w .= ...` errors.
- A segment whose `unit_stiffness` or `density` is set gets a material of its own, so other segments of the same material keep theirs. Its `unit_damping` follows the stiffness where its row does not set one.
- On the `KernelBackend` a point that sets no `body_frame_damping` has no such term compiled, so setting one after `init!` is refused; give it a value, zero if need be, before `init!`. A wing's `group_points_moment` there, and a station's `flap_axis` on both backends, are compiled in and are set before `init!` too.
- Columns for a point's `ext_force_w` [N] and a body's `wind_disturb` [m/s] and `drag_frac`.

### Fixed

- `SysState.turn_rates` holds the wing's angular velocity in its body frame, as KiteUtils defines it, instead of in the view frame; the `plot_turn_rates` panel and the heading-rate panel's yaw rate are labelled `ω_b`.
- On the `KernelBackend`, a pulley point that names a wing, rigid or fitted, is damped against that wing's frame by its `body_frame_damping`, as on the monolith; it was damped only in the world frame.
- `reposition!(sam)` turns each point and body velocity with the pose, so a re-posed run keeps its motion; it left them pointing where they did before. Runs that reposition, such as `sim_reposition!`, give different results.
- `sim_reposition!` holds each winch with its own drum radius, gear ratio and friction; it used the settings' drum radius for every winch.
- A structure document holds a winch's `dynamics`, a table of its model's name and fields, so a winch written and read keeps its motor and its settings; it read back default fields, and a `CascadedLengthWinch` not at all.
- A body's `angular_damping` acts about its body axes, as documented; it acted about its principal axes, so a wing's `principal_frame_method` changed how its roll and yaw were damped.
- `update_from_sysstate!` restores every `SysState` column a run quantity is held in, on every wing: point forces, drag and wind, body accelerations, `turn_acc` and the winches' acceleration and friction came back stale, zero or `NaN`, and a run with several wings got none of its wing angles back. A column the log lacks reads zero.
- A cached compiled model is reused only for a run compiled from the same inputs. It was reused, and the run went wrong or failed, after a change to a winch's dynamics model, a wing's `aero_scale_chord`, polars or `group_points_moment`, a point's damping, the VSM engine (`init!(sam; remake_vsm=true)`), or the `sparse` or `analytic_jacobian` option of a second `init!`.
- A model loaded from a cache file written by `init!(sam; create_prob=false)` runs with its own parameters and initial state; it ran with those of the model that wrote the file.
- `update_from_sysstate!` no longer writes the log's ground wind into `set.wind_vec`, so replaying a log leaves the ground wind of every model on the same settings as it was. A run resumed from a log flies in its settings' ground wind.
- A rigid wing under `AeroDirect` twists its stations by the aerodynamic moment in N·m; it used the moment coefficient itself, so its sections barely twisted.
- With `vsm_warn_on_fail=true`, a failed VSM solve leaves a rigid wing's operating point, coefficients and Jacobian as the last converged solve left them.
- `init!(sam; remake_vsm=true)` errors when the settings give another number of VSM panels than the model was built with.
- On the `KernelBackend` a fitted wing's acceleration counts the apparent mass of its points, as on the monolith.
- A wing's twist offset is read from its own middle stations when its stations are not numbered consecutively.
- `find_steady_state!` takes every step of `t / dt`; it could stop one short. `sim_reposition!` steps after each reposition with `prn=false` too.
- With live polars (`AeroPressure(; live_polars=true)`), a wing that has not solved yet, or whose solve fails or lands past the sampled range, first finds the angle of attack of each panel on polars sampled over ±45°. The first solve was sampled about each panel's geometric angle, which leaves out the flow the wing itself induces, and a solve that failed or landed past the range was not repeated.
- In the log plots, `turn_radius_ylims` sets the limits of the turn-radius panel, the cone-angle panel uses the wind of each sample, and the panels that need a wing stay off for a kite without one.
- With several logs, the `plot_turn_rates` panel names the log of each trace; it gave the traces of every log the same labels. The setpoint of the winch-force panel is labelled `F_winch ref` instead of `F_winch ref ref`.
- A linear segment pulls `unit_stiffness · (len - rest_length) / rest_length` and damps by `unit_damping / rest_length`, Hooke's law on the rest length as in KiteModels; both divided by the current length, so a segment's force could never exceed `unit_stiffness`. Tensions rise by the strain: by 0.2 % in a segment stretched by 0.2 %, and to double in one stretched to twice its rest length. A nonlinear segment's damping divides by the rest length too, and a tether's `init_tether_force` sets its rest length by the same law.
- Angular damping and body-frame damping no longer brake a kite's flight over the sphere about its tether's base point, its turns about the tether, or its reel-out. Both damp motion relative to the kite's small-earth frame: `z` from the base point to the kite, `y` the kite's span made orthogonal to `z`, stretching radially with the tether. `angular_damping` damps a body's spin relative to that frame's rotation, so a yaw coefficient no longer acts on a turn about the tether. `body_frame_damping` of a wing's nodes and of a body with a parent wing damps their velocity relative to the frame's velocity at their position. A kite flying across the sphere therefore trims differently than before. A kite flown without steering can turn away about its tether where the damping held its heading before. A body that no transform moves damps its absolute spin as before.
- On the kernel backend a fitted (particle) wing had zero spin, so points riding on it did not turn with it. It now spins as its fitted frame turns.
- A spinning rigid wing (`AeroDirect`, `AeroLinearized`) lost a few percent of its aerodynamic force. Its coefficients were scaled by the panel inflow, which includes the spin, and turned back into force with the wing's apparent wind alone. At a 0.1 rad/s pitch rate the force was 2.6% low.
- BREAKING: An elastic tube whose two bodies are turned against each other at rest restores its rotation about the rest-rotated axes, not about the first body's axes. A tube without that rest turn is unchanged.
- `init!(sam; sparse=false)` steps on the `KernelBackend`: it factorized the dense Jacobian with KLU and stopped on the first implicit step with `type Nothing has no field nzval`. `default_linsolve` takes `sparse` as its second argument.
- A tube's rigidity or a segment's stiffness given as a law can be set to another law of any Julia type between steps, on both backends.
- The `apparent_mass` authored on a wing node or the body carrying it adds to the air its wing entrains; each aerodynamic refresh replaced it. The entrained air is a run value of its own, `sam.points[i].entrained_mass`.
- The saddle example measures the displacement before the replay; measured after it, the example reported 0.0016 m instead of 0.1956 m.
- `bin/run_julia` (the `jl` alias) no longer exits silently, with no Julia started, when `bin/setup_env` finds no libglib artifact. An empty entry in `JULIA_DEPOT_PATH` now means `~/.julia`, as it does for Julia.
- The inertia of an `.obj` mesh, which a rigid wing whose row gives no `com` or `unit_inertia` takes, is the exact one of its triangles; each triangle's area was put at its corners, which overstated the inertia of a coarse mesh.
- A rigid wing's `aero_z_offset` moves its aerodynamic panels alone, as documented; it also moved the point each spanwise station twists about. On RamAirKite's kite, which sets 1 m, that changed the bridle geometry and so the line forces and the steering response.

### Changed

- BREAKING: A structure is KiteGeometry's `SystemDefinition`, and `Point`, `Segment`, `Pulley`, `Tether`, `Winch`, `Body`, `Tube` and `Wing` are KiteGeometry's rows; SymbolicAWEModels' own structure types are gone. `using SymbolicAWEModels` re-exports KiteGeometry, of which it requires 0.8.5. A reference field holds the index KiteGeometry resolved it to, `nothing` for none.
  | v0.20.0 | now |
  | --- | --- |
  | `SystemStructure` | `SystemDefinition` |
  | `SystemStructure(name, set; …)` | `system_definition(name, set; points, segments, …)`, which completes the wings, collects the materials its segments, tubes and canopies carry, and places the definition |
  | `load_sys_struct_from_yaml(path; system_name, set)` | `load_authoring(path; name, set)`, which returns the definition and its transforms |
  | `sys_struct_from_document(document)` | `SystemDefinition(document)` |
  | `save_structure_document` | `to_yaml`, `to_json` |
  | `load_structure_document` | `from_yaml`, `from_json`, `load_structure` |
  | `NamedCollection` | KiteGeometry's row collections |
  | `WeightedRefPoints` | `WeightedRefs` |
  | `AbstractWing`, `RigidWing`, `ParticleWing`, `VSMWing`, `PlateWing` | `Wing` with `model=WingModel(; …)` |
  | `Station` | `SpanwiseStation` |
  | `TimoshenkoTube`, `ElasticTube` | `TimoshenkoTubeModel`, `ElasticTubeModel` |
  | `tube_law_rigidities(law, diameter, pressure)` | `tube_law_rigidities(material, diameter, pressure)`, with a KiteGeometry tube material |
  | `apply_tether_init_stretched_lens!`, `update_segment_lengths!`, `apply_tether_init_forces!`, `init_pulley_lengths!`, `relax_segments!` | `place!` |
  | `init_sys_struct!`, `update_mass_properties!`, `init_rest_geometry!`, `init_derived_properties!` | none: what they filled in is computed when read |
  | `AbstractTubeModel`, `SegmentType` (`POWER_LINE`, `STEERING_LINE`, `BRIDLE`) | none |
  | `ObjAdapter.unit_inertia_from_obj(path)` | `unit_inertia_from_obj(path)`, the mesh's centre and its per-unit-mass inertia tensor |
  | `ObjAdapter.center_of_mass`, `ObjAdapter.calculate_inertia_tensor` | `unit_inertia_from_obj(path)`, which returns both |
  | `ObjAdapter.unit_inertia_matrix`, `ObjAdapter.unit_inertia_vector` | none: a wing's `unit_inertia` takes `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` or the three rows of its matrix |
  | `sam.sys_struct` | `sam.definition`, which stepping never writes |
  | `sys.stations` | `sys.spanwise_stations` |
  | `sys.name` | `sys.metadata.name` |
  | a row's `idx` | `KiteGeometry.row_index(row)` |
  | a row's `type`, `dynamics_type` | `point_type(p)`, `body_type(b)`, `station_type(s)`, `pulley_type(p)`, `body_dynamics_type(w)` |
  | `point_idxs`, `segment_idxs`, `tether_idxs`, `winch_point_idx` | `points`, `segments`, `tethers`, `winch_point` |
  | a tether's `start_point_idx`, `end_point_idx` | `start_point`, `end_point` |
  | a tube's `body_a_idx`, `body_b_idx`; `law` | `bodies`; `material` |
  | a point's `body_idx`, `tube_idx` | `body`, `tube` |
  | a station's `wing_idx`; `x_airf` | `wing`; `chord` |
  | a point's `wing_idx` | the run value `owning_wing` |
  | a segment's `l0` | `rest_length` |
  | a tether's `init_stretched_len` | `init_stretched_length` |
  | `Q_KA_to_ENU` | `Q_KA2ENU` |
  | a point's `disturb` | `ext_force_w` |
  | a point's `pos_b` | none |
- BREAKING: Rows are built with KiteGeometry's keyword constructors. A station's and a pulley's `type` is required, a segment that gives no diameter errors, and `Point` takes no `vel_w`, nor `Body` `vel` or `ω_b`: a run's starting velocities come from its transforms' rates.
  - `Point(name, pos, type; …)` is `Point(; name, pos_ENU, fixed, body, tube, extra_mass, model=PointModel(; …))`.
  - `Station(name, points, type, moment_frac; …)` is `SpanwiseStation(; name, wing, points, model=StationModel(; type, moment_frac, …))`.
  - `Segment(name, p_i, p_j, …)` and `Segment(name, set, p_i, p_j; …)` are `line_segment(name, (p_i, p_j), set; diameter, unit_stiffness, …, model=SegmentSpring(; …))`.
  - `Pulley(name, s_i, s_j, type; …)` is `Pulley(; name, segments, model=PulleyModel(; type, …))`.
  - `Tether(name, segments, length; …)` is `Tether(; name, segments, init_stretched_length, …)`; a tether by segment count is KiteGeometry's `expand_tether!`.
  - `Winch(name, set, tethers; …)` is `Winch(; name, tethers, winch_point, model=WinchModel(; …))`.
  - `Body(name; pos, inertia_principal, …)` is `Body(; name, pos_ENU, extra_inertia_KA, fixed, model=BodyModel(; …))`.
  - `Tube(name, a, b; law, model=TimoshenkoTube(…), anchor_a, …)` is `Tube(; name, bodies, diameter, pressure, material, model=TimoshenkoTubeModel(; …, anchor_a, …))`.
  - `Wing(…)` and the wing types are `Wing(; name, pos_ENU, body, model=WingModel(; aero_mode, dynamics_type, origin_idx, z_ref_points, y_ref_points, …))` beside the `Body` it flies as.
- BREAKING: A structure document is KiteGeometry's awesIO 0.1.0 document, with no `description` or `note`. The YAML loader no longer reads saved velocities, station twist rates, a pulley's `sum_len`, a station's `twist`, a tether's `len`, a wing's `Q_b_to_w`, `wing_type`, `REFINE` or `QUATERNION`.
- BREAKING: The model is the run: `SymbolicAWEModel(set, sys; transforms, vsm_set, aero, wind_mode)` starts a run of `sys` at its placed pose and compiles nothing until `init!`. A run's values are read and set through the fields of its items, those with a `SysState` column are in `sam.sysstate`, and `update_from_sysstate!`, `set_unstretched_length!`, `plot`, `plot!`, `update_plot_observables!`, `replay`, `record`, `plot_body_frame` and `plot_aoa` take a model, not a definition.
- BREAKING: `place!(sam; reset_vel=true)` places the model's own rows, a copy of the definition it was built from, and starts its run there; the definition and other models built on it stay where they were. Placing a definition is KiteGeometry's `place!(sys, transforms; ignore_l0)`, which takes no `prn`, logs nothing, and refuses a tether that gives both `init_tether_force` and `init_stretch_frac`.
- BREAKING: A body's `pos_ENU` is the centre of its own mass, which placing moves; its frame's origin is `origin_ENU(sam, body)`, and a tube's anchors are measured from each body's frame origin.
- BREAKING: Each wing's aero mode and VSM engine are the model's, `sam.aero[wing_idx]`, and so is `vsm_set`, which defaults to the project's `vsm_settings`; a definition holds no VSM object or settings. The `aero` keyword of the wing constructors is gone: a wing's mode is its row's `aero_mode`, or `SymbolicAWEModel(set, sys; aero=Dict(:wing => mode))` for a mode with options of its own. `aero_mode_tag` and `aero_hash_id` are gone: a custom aero mode needs neither, as every field of a mode enters the model's key.
- BREAKING: `azimuth`, `azimuth_vel` and `azimuth_acc` turn anti-clockwise, east towards north, in and out (KiteUtils 0.14): a non-zero azimuth now places the kite mirrored about the east axis.
- BREAKING: A `SysState` has one position slot and one orientation frame per body, and `position_slots` has no `wings` group: a wing's pose is logged at its body's slot and frame `b` (was a wing slot and frame `w`, bodies after the wings). A log written before reads back wrong.
- BREAKING: A `SysState` holds the first wing's `AoA`, `elevation`, `azimuth`, `heading`, `course`, `aero_force_KA` and `aero_moment_KA` as the run holds them, as for every other wing. Its `AoA` is the equations' angle of attack; it was `calc_aoa`'s value for the wing's aero mode, and `NaN` below 1e-6 m/s apparent wind.
- BREAKING: A wing's `unit_inertia` is `[Ixx, Iyy, Izz, Ixy, Ixz, Iyz]` or the three rows of its matrix; a Julia `Matrix`, which a structure document cannot write, is refused.
- BREAKING: `sim!` returns its `SysLog` alone, as `sim_reposition!` does, not a tuple: `log = sim!(sam, set_values)`. Its `lin_model` and `y_op` keywords, and the `update_sys_state!(sys_state, y, sam, t)` method that logged a linear model's outputs, are gone.
- BREAKING: `init!` has no `create_control_func` keyword and a model no `control_functions`. ModelingToolkit's `generate_control_function(sam.full_sys, sam.inputs)` generates them from a model on the `MonolithBackend`; `linearize!` is unchanged.
- ControlSystemsBase is no longer a dependency; a script that builds a state-space model from `linearize!`'s matrices adds it to its own project.
- `init!` rebuilds the aero engines only with `remake_vsm=true`. Every VSM solve starts from the circulation the run holds, unless its solver sets `use_gamma_prev: false`, and leaves its converged circulation there; a new run and `place!(sam)` start with none.
- A segment's stiffness and density come from its material through KiteGeometry, and its `unit_damping` is resolved when a run is built: from `unit_damping`, else `damping_per_stiffness`, else `set.rel_damping`.
- A wing's twist offset is taken at the middle of its span: with an odd number of stations, from its middle station, where it averaged that station with the one before.
- An elastic tube with an unset stiffness errors, naming the tube and the column.
- The `KernelBackend`'s `ODEProblem` is the same type for every model, so a model the precompile workload has not built reuses the solver code compiled for the workload, in `init!` and on the first step. Called directly, `prob.f` and `prob.f.jac` accept only the solver's argument types; `SciMLBase.unwrapped_f` gives the raw functions.
- A cache file is named by the model's key, `model_v<version>_jl<julia>_<name>_<key>.bin`, and holds no value of the run that wrote it; existing cache files are not read, so every model rebuilds once.
- `examples/kps4_comparison.jl` is gone.
- A station that names a wing is one of its sections, a flap station included; give a flap that spans several pairs of leading and trailing edge points one station per pair.
- The exported name `animate`, which had no method, is gone.
- BREAKING: The log plots no longer take `compact_labels`, `plot_old_heading` and `plot_kiteutils_course`; the heading panel shows the logged heading and course.
- BREAKING: Transforms are KiteGeometry's `Transform` and are held by the model, as `sam.transforms`, not by the structure: `Point`, `Body` and the wing constructors take no `transform`, and `system_definition` places with none.
- `reposition!(sam)` turns a running state with KiteGeometry's `turn!`.
- A Julia-built transform names its base point, turned point or body, and the points and bodies it moves, by index (a tether's inner points included).
- BREAKING: The run's settings are the model's, read as `sam.set`, `sam.am` and `sam.wind_mode`, so one structure serves models with different settings. A structure holds none of them, and `wind_mode` is given to `SymbolicAWEModel`, not to the structure or its loader.
- BREAKING: A free point of no wing that sets a non-zero `body_frame_damping`, which was ignored, now stops the model build with an error. A free point of a wing's chain that sets one, also ignored before, is now damped.
- A system built in Julia names no materials unless it has its own. A segment from KiteGeometry's `line_segment` or `expand_tether!` carries its own material, and `system_definition` lists each distinct one in the definition's `materials`. A tube or segment may also be given its `Material` itself, and `materials=` holds only rows a system names by name.
- `bin/install` checks the Julia version before `juliaup add`, so an unsupported channel is no longer installed before the error.
- CI runs its coverage jobs on Julia 1.13.
- The saddle example (`examples/saddle_form.jl`) reads all its parameters from the `params` block of `data/saddle_form/saddle_gridsize<g>.yaml`: the springs, the rest length, the node mass and damping, gravity, wind, tether length and number of steps. It takes the file from `structural_geometry` in `data/saddle_form/system.yaml`. With `prestretch: true` in `params`, each spring's rest length is 0.98 times its length at the start, instead of `rest_length`. The YAML files and `data/saddle_form/settings.yaml` keep only the values that are read.

### Removed

- Julia 1.12 is no longer supported: the compat entry is `julia = "1.13, 1.14"`, `bin/install` refuses 1.12, `bin/update_default_manifests` no longer updates it, `Manifest-v1.12.toml.default` is removed, and CI no longer tests it.

## SymbolicAWEModels v0.20.0 2026-10-08

### Added

- `system.yaml` is the project file: besides `sim_settings:` it names a model's
  `structural_geometry:`, `aero_geometry:` and `vsm_settings:`, the layout
  `V3Kite.jl` already uses. `project_file(entry)` resolves one against the data
  path and throws an `ArgumentError` naming the entry where the project names
  none, so examples ask the project for a model's files instead of spelling their
  names. A project that names only `sim_settings:` keeps working.
- A `SystemStructure` writes and reads as a *structure document* conforming to
  awesIO's `structure_schema.yml`: `structure_document` renders one, and
  `save_structure_document` / `load_structure_document` write and read it as YAML
  or JSON by file extension, both through the one `sys_struct_from_document`
  loader. The document is the resolved structure — points, segments, stations,
  pulleys, tethers, winches, bodies and joints, every reference by name — without
  the transforms that place it in the world.
- `save_log(logger, sys, name)` saves a log that carries the structure document of
  `sys` as JSON under the metadata key `topology`, uncompressed so that arrow-js can
  read it in a browser. `load_log` returns the document in `SysLog.metadata`.
- `place!(sys_struct)` puts a structure in the world by its transforms and makes
  where it lands its initial pose. The `SystemStructure` constructor runs it.
- `init_sys_struct!(sys_struct, set; remake_vsm)` brings a placed structure to the
  start of a run: mass properties and rest geometry derived from the initial pose
  (`init_derived_properties!`), principal-frame state, aero engines and wind.
  `init!` runs it, so a run restarted from a logged state keeps its rest shape.
- `segment_color` in `plot`, `plot!` and `replay` also takes a vector with one colour per
  segment, or a function `segment -> colour`.
- `segment_role(sys, segment)` names a segment `:winched_tether`, `:unwinched_tether`,
  `:wing` or `:free`, to colour a plot by role.

### Changed

- A wing's aero geometry is the project file's `aero_geometry:` where the project
  names one, so the file is named in one place instead of also being the
  `geometry_file:` of every wing in `vsm_settings.yaml`. A `VSMSettings` built
  outside the project still flies its own `geometry_file:`.
- The `kite.struc_geometry_path` and `kite.aero_geometry_path` fields of
  `settings.yaml` are gone from the shipped models and from the documented
  schema. Nothing ever read them; `structural_geometry:` and `aero_geometry:` in
  the project file take their place.
- Requires VortexStepMethod 6.1, whose panel mapping breaks a tie between two
  sections outboard, so a mirror-symmetric wing maps mirror panels to mirror sections.
- BREAKING: `SystemStructure` carries `tubes::Vector{Tube}` in place of
  `elastic_joints` and `timoshenko_joints`. A `Tube` names its two bodies, diameter,
  pressure and law, and its `model` is a `TimoshenkoTube` or an `ElasticTube`, whose
  rigidities come from the law unless given. The authoring YAML's two joint tables
  are one `tubes` table, with `model` and its parameters as extra columns.
- BREAKING: `init!` no longer places the structure; it starts from `sam.sys_struct`
  as it stands. After changing a transform, call `place!(sam.sys_struct)` before
  `init!`. `reinit!(sys_struct, set)` is `place!(sys_struct)`, and `init!` drops
  `reinit_sys`, `reset_vel`, `ignore_l0` and `apply_tether_lengths`. `init!` always
  sets the wind from `set.wind_vec`; `remake_vsm=false` keeps a hand-edited aero.
- BREAKING: `Point` and `Body` hold their initial pose in the world frame,
  `pos_ENU` and (bodies) the quaternion `Q_KA_to_ENU`, in place of the CAD frame
  `pos_cad`, `R_b_to_c` and `R_p_to_c`; the `Wing` constructor takes
  `Q_KA_to_ENU, pos_ENU`, and `VSMWing` the keywords of those names. `reset_to_cad!` is `reset_to_initial_pose!`. The
  authoring YAML keeps its `pos_cad` column.
- BREAKING: a structure document is written and read against awesIO
  `structure_schema.yml` 1.0.0: the system in its initial pose, every position in
  ENU, bodies with `Q_KA_to_ENU` and an `extra_inertia_KA` tensor about their own
  mass centre, a `units` row per table, a `wings` block and one `tubes` table. A
  0.1.0 document is refused. Reading a document with wings is not supported yet
  (#396).
- BREAKING: the positional `VSMWing(name, vsm_aero, vsm_wing, vsm_solver, stations,
  R_b_to_c, pos_cad)` and the `Wing` method taking the same arguments are removed;
  build a VSM wing with `VSMWing(name, set, stations, vsm_set; Q_KA_to_ENU, pos_ENU)`.
  A wing with an `.obj` mesh that was built positionally used point-mass inertia;
  the keyword constructor gives it the mesh inertia tensor, so its dynamics change.

### Fixed

- A structure document is read in the initial pose it gives, without `place!`, so a
  pre-tensioned tether keeps the `l0` the document holds (`SystemStructure(...;
  placed=true)`).
- Placing a structure hung on several tethers with `init_stretched_length` moves it
  straight away from their mean anchor until their mean length is the mean target,
  so tethers that already have their lengths stay and placing again moves nothing.
- `init_pulley_lengths!` sets the two pulley segments' `l0` to the split it writes
  into the pulley, as the model uses them, so the mass of their points matches it.

## SymbolicAWEModels v0.19.0 2026-09-24

### Added
- `update_mass_properties!(sys_struct)` sets each body's `total_mass`, COM and
  principal inertia from its own and its points' masses. `reinit!` runs it after the
  segment lengths are set.

### Changed
- BREAKING: `roll`, `pitch` and `yaw` are no longer written to `SysState`, which
  dropped the three fields in KiteUtils 0.13. They were computed here with a NED
  Euler formula applied to `Q_b_to_w`, which is ENU, so they were not the angles
  any sensor reports — yaw was out by 90 degrees at zenith.
  `KiteUtils.euler_KS(ss.orient)` reports them correctly.
- BREAKING: the aerodynamic wrench goes to the `SysState` columns `aero_force_KA`
  and `aero_moment_KA`, which KiteUtils 0.13 renamed from `aero_force_b` and
  `aero_moment_b` so that the name says which body frame the components are in.
  `load_log` still reads the old column, so older logs keep loading.
- `[compat]` on KiteUtils is raised to `0.13`, and on AtmosphericModels to `0.3.11`,
  the first release that accepts KiteUtils 0.13.
- BREAKING: requires VortexStepMethod v6, whose settings name the apparent wind speed
  `va` (`condition.wind_speed` in `vsm_settings.yaml` now errors) and drop the
  artificial damping keys.
- BREAKING: a body's and a wing's own mass is `extra_mass`, like a point's: the `Body`
  and `VSMWing` keyword, the `Body` field and the `wings`/`bodies` YAML column, which
  were `mass`. A YAML row still carrying `mass` errors.
- A rigid body — a `RIGID_DYNAMICS` wing or a plain `Body` — weighs and turns with
  the points it carries: its new `total_mass` is its `extra_mass` plus the
  `total_mass` of its `BODY_STATIC` riders and wing nodes, segment halves included,
  and its COM and inertia include them at their anchors. Setting both `extra_mass`
  and point masses counts both.
- A `DYNAMIC` station twists with the `total_mass` of its points, segment halves
  included, where it counted only their `extra_mass`; a station with bridles on its
  points turns more slowly.
- A rigid body's `inertia_principal`, `R_b_to_p` and `com_offset_b` are derived on
  every `reinit!`, from `l0` as it leaves it, so a `Body`'s `R_b_to_p` can differ
  from the one passed; change a built body through `extra_inertia_b` and
  `extra_com_offset_b`.
- A particle wing's `total_mass` sums its free member points and section bodies,
  segment halves included; points riding a body count in that body. Its "gravity
  is counted twice" warning is gone.
- BREAKING: `sys_struct.total_mass` is removed; each body reports its `total_mass`.

### Fixed
- A `PARTICLE_DYNAMICS` wing whose stations differ in number from its aero geometry's
  sections gets a VSM solver sized for the stations it is re-sectioned onto, so
  VortexStepMethod's size check no longer throws a `DimensionMismatch` on its first
  solve.

## SymbolicAWEModels v0.18.1 2026-09-21

### Added
- `set_unstretched_length!(sys_struct, tether, len)` sets a tether's unstretched
  length [m] and shares it over its segments' `l0`, leaving point positions, body
  poses, joint rest geometry and station flap references alone. `reinit!` still
  derives `len` from the placed geometry, so a length set this way holds until the
  next `reinit!`.
- The steps of `reinit!(sys_struct, set)` are exported functions of their own:
  `reset_to_cad!`, `apply_tether_init_stretched_lens!`, `update_segment_lengths!`,
  `apply_tether_init_forces!`, `init_pulley_lengths!`, `remake_wing_aero!`,
  `init_wind!`, `relax_segments!` and `init_rest_geometry!`. Run the ones wanted
  on `sam.sys_struct`, then `init!(sam; reinit_sys=false)`, to adjust part of a
  structure without placing all of it again.
- A transform's `turn_rate` places the rotation it names: a structure comes out of
  `reinit!` or `reposition!` already turning about the radial axis through the
  transform's base, at the rate its heading then advances at. The field has been
  read from the YAML in degrees per second since it was added, but `reinit!`
  warned that it was ignored and placed the structure at rest.

### Changed
- Julia 1.11 is no longer supported: the package installs on Julia 1.12 and 1.13,
  the two versions CI tests.

### Fixed
- A live polar's control points are measured in the panel's own `panel_axes`
  frame over its corners, which is the frame its contour nodes are lofted along.
  The hand-built frame they used before measured along the unleaned mid-chord
  axis over `norm(chord_vec)`, so on a swept or tapered panel the chord fraction
  and the camber offset were on a different scale from the nodes they are
  matched against.
- A wing whose aerodynamic sections, or the structural stations they are matched
  to, run from -y to +y errors when its aero is set up or refreshed, instead of
  running on aero that order does not support. The only supported order is
  VortexStepMethod's, +y to -y.
- A station's twist moment is summed over the VSM panels nearest the station, not over
  the sections it owns. Without refinement VSM files each panel under its left-edge
  section, so the last section never had a panel and the centre panel went to the +y
  station. A 41-section ram-air wing with 4 stations gave its stations 10/11/10/9 panels
  and twisted asymmetrically at rest. `Station.panel_idxs` holds the panels.
- A station's twist inertia counts its share of the wing mass that sits on no point, by
  the area of its panels (`Station.body_mass`). A rigid wing given `mass` with zero point
  masses had stations with zero inertia, and the model failed at t = 0.
- `sys_struct.total_mass` counts a rigid wing's `mass`. The points riding the wing body
  are counted once through it, so a wing given `mass` with zero point masses no longer
  reads 0.
- `plot(..., plot_gk=true)` no longer throws `UndefVarError: cs_over_us_vec`. The
  panel plotted the steering gain of the V3 four-line kite, which lives in
  V3Kite.jl, and had been broken since the `plot_cs` panel it read was removed in
  v0.12.0, so it is gone rather than repaired — with it the sibling `plot_us`
  panel, the `gk_ylims` keyword, and the `SysState.depower` and
  `SysState.steering` writes in `update_sys_state!` that were the two panels' only
  source. `scripts/extrapolate_polars.jl`, which reads a `data/v3/` directory this
  repo does not carry, and the never-called `parse_segment_type` parser for the
  removed `SegmentType` YAML column go with them.

## SymbolicAWEModels v0.18.0 2026-09-15

### Added
- A "Spring force" checkbox in the replay viewer colours the tether and bridle
  segments green-to-red by their spring force, and takes the colouring off again.
  `replay(log, sys; force_color=true)` starts with it ticked.

### Fixed
- A point that belongs to no wing no longer crashes model generation with a
  `BoundsError` on index 0. `wing_idx` now means one thing — the wing the point
  belongs to, `0` for none — and a point that names no wing gets `0` instead of
  silently defaulting to wing 1. The monolith asked whether the *system* had a
  wing rather than whether the point did, and every non-wing point's `va_b` fell
  back to the first wing's frame; both are gone, so a point is damped and has
  its apparent wind expressed in the frame of the wing it names, or in the world
  frame alone. A point that never named a wing therefore loses a body-frame
  damping term it was taking from an arbitrary wing, a station member that names
  no wing is rejected at load since a wing's structural node must belong to a
  wing, and a `wing_idx` naming a wing that does not exist errors at load
  instead of failing later.
- `update_from_sysstate!` restores each segment's spring force from the log
  instead of leaving whatever the last live simulation step wrote, so a replayed
  frame shows the forces of that frame. A log written before the `spring_force`
  column existed leaves the force `NaN`.
- `precompile_workload = false` now switches off the Makie extension's workload as
  well as the package's, so precompiling `SymbolicAWEModelsMakieExt` no longer
  builds four models and loading it no longer replaces the package's own
  precompiled copies of the model pipeline.
- `sam_tutorial.jl` and `kps4_comparison.jl` build their wing points again. Both
  still passed the `WING` `DynamicsType` that v0.13.0 removed, so the tutorial
  died with `UndefVarError: WING` on the step that adds the kite. A rigid wing's
  structural nodes are now `BODY_STATIC` riding its body and a particle wing's
  are `DYNAMIC`; the tutorial's wing is rigid, so it also declares the three
  stations that the removal of `auto_create_twist_surfaces!` requires.

### Changed
- BREAKING: `Body.tether_force`, `Body.tether_moment` and the Makie extension's
  `plot_tether_moment` panel are gone. Neither backend's readout ever wrote the
  two fields, so they held the zeros their constructor gave them; the two
  `SysState` columns they were copied into, `tether_induced_force` and
  `tether_induced_moment`, are removed in KiteUtils 0.13. The panel plotted the
  moment column, which was that same constant. A wing's tether-induced wrench
  has no source in this package, so there is nothing to plot in its place.
- Julia 1.13 takes the place of 1.11 in the development setup. CI's third cell
  runs 1.13, `bin/install` and `bin/update_default_manifests` offer 1.12 and
  1.13, and the tracked default manifest resolved under 1.11 is replaced by one
  resolved under 1.13. `[compat]` gains `1.13` without dropping an entry, so the
  package still admits 1.11 — it is only no longer the version the repo's own
  tooling installs. `SHA` compat now reads `"0.7.0, 1"`, 1 being the version the
  stdlib has on 1.13.
- `wagner_reference_frame` builds the wing's mean chordwise direction and normal
  with `VortexStepMethod.panel_axes` instead of its own cross product, so the frame
  the Wagner lag measures its one angle of attack in is the frame of the panels that
  lag shifts. It averages over the frozen VSM mesh at the chord blend weight VSM
  gives each panel rather than at the 0.5 midpoint, so a wing whose panels differ in
  width is measured on the frame its panels are built on.

## SymbolicAWEModels v0.17.0 2026-09-12

### Added
- A station can read its flap deflection δ off three of its own chord points
  instead of two flap bodies: `flap_points: [fore, hinge, aft]` on a `KINEMATIC`
  station, and δ is the angle the aft segment makes with the fore one about the
  wing-frame hinge axis, referenced to the CAD pose. A chord that bends over
  several beam elements needs no hinge bodies to read a deflection off, and the
  angle is read from the same points the aerodynamics is built on. Both backends
  emit it; `flap_bodies` keeps working, and a station given both reads the points.
- `bin/install -y` (`--yes`) installs without a terminal: it takes the Julia
  already active instead of asking, and leaves `juliaup` and the shell startup
  file untouched. Without it the script waits on a menu prompt.
- `next_step!(sam; vsm_warn_on_fail=true)` warns instead of erroring when a VSM
  solve does not converge. The wing keeps the circulation, the angles of attack and
  the frozen forces of its last converged solve, and `vsm_interval` is untouched, so
  the next scheduled update solves again.

### Fixed
- The `KernelBackend` evaluates its analytical Jacobian once before handing it to
  the solver, and errors when it is not finite, naming the kernels whose dual
  pass came back non-finite, instead of failing on the first implicit step with
  `dt` driven below floating-point epsilon. `analytic_jacobian=false` runs such a
  model on the solver's own Jacobian.

- `AeroPressure` no longer writes one copy of a panel's live load per contour
  node. The symbolic component summed a separate `surface_node_forces` expression
  for each of the 210 nodes, so the panel's force residual and its pitching couple
  were spelled out a few hundred times where the kernel backend already reduced
  the same pattern to two scalar weights per (panel, point). Both backends now
  walk one `scatter_node_weights`, and the couple is bound to a variable instead
  of being inlined. The model is unchanged; it interns 29% fewer symbolic terms.
- The cached-model hash now covers a station's flap wiring, so changing which
  bodies or points carry δ rebuilds the model instead of silently reusing one
  whose deflection equations read the old ones. Every cached model bin is
  invalidated once by the change.
- A panel's drag direction no longer re-derives its lift direction inside itself.
  `drag_cross` inlined `lift_cross / |lift_cross|` where the `dir_lift` variable
  already holds exactly that, so normalising `dir_drag` squared and summed three
  copies of it: one panel's drag direction reached 199k expression nodes and a
  wing's system 3.4M. Reading the variable halves the system the monolith backend
  compiles, and leaves the value unchanged.
- Building a wing model no longer constructs the per-section flow curvature rate
  when the wing's solver has the term switched off, which is the default. The
  symbolic inflow reconstruction built it for every refined section and dropped
  it one line later, while the kernel backend already gated the same gather.
- A transform's `elevation_vel` and `azimuth_vel` now place the velocity they
  describe. Both terms were wrong: the elevation term was never rotated by the
  azimuth, so off the `azimuth = 0` meridian it pointed out of the sphere, and
  the azimuth term had the sign the position convention does not have and was
  missing its `cos(elevation)`, which at 70° elevation is a factor of three. The
  field was also a per-component approximation — every component took the wing's
  own spherical velocity scaled by its radius, so the structure was not moving
  rigidly — and it was written before the heading step rotated the positions it
  was measured against, so a placed heading left position and velocity
  disagreeing by metres per second. It is now one rigid rotation about the base,
  `spherical_spin(transform)` crossed into `pos_w - base_pos`, applied after the
  heading; a rigid body takes the matching `ω_b` where it used to be zeroed.
- `reposition!` takes `update_vel` (`false` as before), so a state can be moved
  onto a pose and released already flying on it. Nothing applied the transform
  velocity except `reinit!`, which resets from CAD.
- A panel's aerodynamic load is shared between the two stations it lies between
  rather than rounded onto the nearer one. Rounding is a discontinuity, and two
  panels mirroring each other across the wing land on spanwise places that agree
  to within a few ulps but not exactly, so the nearer station could be a
  different one for each and a whole panel's load moved a station across the
  span. A symmetric wing at a symmetric pose carried yaw and roll that nothing
  cancelled; both are now identically zero. A panel straddling a station also
  took the mean of two weights measured against different station pairs, which
  means nothing averaged.
- `AeroPressure` now places each panel's pitching moment, not only its force.
  The scatter anchored the force to the VSM panel force and left the moment to
  whatever the frozen `Cp` pattern happened to integrate to, so the polar's `Cm`
  never reached the structure; the couple it did place was the flow-curvature
  increment alone. `pressure_couple` now places the deficit between the moment
  the pattern already carries — its own, plus the residual's on its
  share-weighted arm — and the moment `ContinuousAero` would place for the same
  panel, its force at the quarter chord plus `panel_couple`. Both the force and
  the moment now come out exact rather than approximate. The divisor carries the
  airfoil frame's own triple product, the axes not being quite orthogonal on a
  billowed panel.
- `next_step!` no longer costs `FBDF` its multistep history. SciMLBase 3.53
  treats every parameter write through an integrator as a derivative
  discontinuity, and OrdinaryDiffEqCore 4.17 acts on that on every step rather
  than only the first, so the parameters `next_step!` syncs each step restarted
  the solver at order 1 with an empty history and the dynamics went unstable
  within a few steps. `next_step!` clears the flag before it steps.
- BREAKING: a wing's `twist_surface` is now a `station`, in the code and in the
  structural geometry YAML: the `twist_surfaces:` key and the per-wing
  `twist_surfaces: [...]` list are both `stations:`. The entity is the
  structural points lying in one chordwise plane, and twist is one of the things
  it carries, alongside the spanwise stations the aero load and the live polars
  are read on. It had grown three names — `twist_surface`, `station` and `strut`
  — which is how the load path and the deformation path came to compute the same
  blend twice without anyone noticing they were the same quantity.
  `TwistSurface` is `Station`, `station_control_points` says what it returns,
  and the file is `station_eqs.jl`.
- `SymbolicUtils` 4.46.3 or newer is required. It carries the fix for
  JuliaSymbolics/SymbolicUtils.jl#1049, where `isequal` on two equal but
  distinct expressions is exponential in nesting depth: a second model build in
  one session spent 320 s in `ODEProblem` against 2 s for the first.
- `check_live_polar(mode, wing; panel_idx)` runs one XFoil solve against the
  live polar a panel is flying, on the state the model is in now. It defaults to
  the panel NeuralFoil is least confident about.
  `Live polar off the trained shape range` says the network is extrapolating;
  this says whether the extrapolation is any good, which a confidence cannot.
- `AeroPressure(; live_polars=true)`: instead of reading a tabulated `(α, δ)`
  polar, every panel's polar is regenerated from its deformed shape at each VSM
  solve. The structural points a panel already scatters its load onto are read
  as control points, their offset off the deformed chord line deforms the
  panel's Kulfan fit analytically, NeuralFoil is evaluated on a grid of angles
  about the panel's own α, and those values are written into the panel's own
  polar table. This is for a chord that bends into a shape no single hinge angle
  stands for — the flap angle δ then carries nothing, so it is dropped from the
  generated equations entirely and only α stays live in the RHS. Requires
  VortexStepMethod 4.3.

  The surface traction pattern is regenerated from the same deformed shapes once
  the solve has converged: the contour offset by the deformation's own camber
  increment, `Cp` from one batched NeuralFoil pass at the converged α, and skin
  friction from the flat-plate closure at each panel's own Reynolds. Force and
  placement therefore both follow the deformation — previously a deformation
  changed how hard a panel pulled but not where it pulled, and every traction
  normal was the reference section's. The contour's chord fractions and its
  nodes' assignment to structural points do not move, so the scatter stays
  continuous.

  A live polar spans only the angles it was sampled over and holds its last
  value past them, so bring-up still wants damping enough to keep the solve
  inside that range — on the SK100, `start_world_damping` 300 rather than 20,
  which is what the placed geometry needs before the wing reaches 20 m/s in 10
  ms and slews α 20° in a single step. Past the range the answer is stale rather
  than wrong-signed. Settled at 12 m/s the two agree; at 20 m/s the live polars
  settle to a peak tube bending margin of 1.02 against the tabulated 4.71, with
  3 of 49 joints past the collapse knee rather than 10.
- The continuous VSM modes carry VortexStepMethod's `flow_curvature` moment
  increment, the thin-airfoil `Δcm = -(π/4)·q̂` of a section rotating about its
  own spanwise axis. They re-derive the panel force symbolically instead of
  reading `solve!`'s output, so the term was absent from them while `AeroDirect`
  and `AeroLinearized` had it, and enabling the solver flag silently meant two
  different models. Each panel's rate comes from its sections' own trailing
  minus leading edge apparent wind, so a deforming wing gets the true
  per-section rate — twist and flapping included — rather than a projection of
  one body rate. Off by default, and read from the wing's solver, so no mode can
  have the term while another does not.
- Unsteady aerodynamics on the particle VSM modes, carried by the wing's new
  `UnsteadyAero` (`wing.unsteady`) and off by default. `unsteady_aero(wing)`
  reads a wing's settings back and `apply_apparent_mass!` puts the entrained air
  on the structure. See the "Unsteady aerodynamics" docs page.
  - `apparent_mass` gives the wing's nodes the air they entrain, the thin-plate
    `ρ·π·c²/4` per unit span, spread over them by the weights that carry each
    panel's force. It sits in a new `Point`/`Body` field rather than
    `extra_mass`, because entrained air resists acceleration but has no weight,
    and it lands on whatever integrates the node's translation — the node
    itself, the body that places it, or the two beam bodies its joint spans. It
    is a scale, `1` being the thin-plate value, translational and isotropic.
  - `wagner` adds the two-state Wagner lift lag: circulation reaches its steady
    value over `φ(s) = 1 - A₁·exp(-b₁·s) - A₂·exp(-b₂·s)` semi-chords rather
    than at once. Two states serve the whole wing, driven by its mean apparent
    wind, and the one deficiency shifts every panel's angle of attack before the
    polars are read. `wagner_gains` and `wagner_rates` are registered
    parameters, so retuning a lag syncs instead of rebuilding; only the on/off
    switch is structural.
- A failed VSM solve leaves the last converged solve's circulation in
  `solver.sol.gamma_distribution` and its angles of attack in `solver.lr.alpha_dist`
  and `solver.sol.alpha_dist`, rather than zeroing the circulation and keeping the
  diverged angles. The next solve keeps its warm start, and a live polar keeps
  re-centring its knots on a finite angle. The failure itself is
  `VortexStepMethod.SolveFailure`, raised by `solve!` under `throw_on_fail`, so the
  minimum VortexStepMethod is now v5.1.0.

### Changed
- `panel_force_eqs` no longer restates the VSM panel aerodynamics symbolically.
  It traces VortexStepMethod's panel kernel (`panel_axes`, `panel_inflow`,
  `panel_force_directions`, `panel_loads`) with symbolic arguments, so the
  equations both backends compile are the ones the numeric solver evaluates and
  the two packages cannot drift apart. All this function still decides is where
  to tear the expression graph. `smooth_norm`, `panel_span_signs` and
  `store_chord_weights!` go through the same kernel. Requires VortexStepMethod
  4.2.
- The SciML stack moves a generation on: `DataInterpolations` 9 and 10,
  `LinearSolve` 5 and a `SymbolicUtils` floor of 4.46.3 are allowed, and both
  default manifests are regenerated onto them.
- Live polars are sampled at the settings their tables were generated with. A
  wing's `airfoil:` block in `vsm_settings.yaml` says which NeuralFoil network and
  what transition criticality a section is solved on, and `build_live_polars!`
  now reads it instead of taking the package defaults — which were a different
  network size and a different `n_crit` than any tabulated dataset uses, so a
  deformed section was re-solved against a curve its undeformed self was never
  on. `setup_aero!` takes the model's `vsm_set` to reach it. The block is
  VortexStepMethod's own, so the minimum is now v5.0.0.

## SymbolicAWEModels v0.16.0 2026-09-06

### Added
- Wind can be set per point. A `SystemStructure` now carries a `wind_mode`: the
  default `ProfileWind()` is the height profile `set.profile_law` as before, and
  `PerPointWind()` makes every `point.wind_vec` a parameter, settable between steps
  (`load_sys_struct_from_yaml(path; wind_mode=PerPointWind())`, or the
  `SystemStructure` keyword of the same name). Point drag and apparent wind read
  their point's vector, a segment's tether drag the mean of its two endpoints, and a
  wing its own `wing.wind_vec`; VSM panels keep interpolating their inflow from the
  points, so a per-point wind reaches them unchanged. `init!` seeds every point and
  wing with `set.wind_vec`, so a model that is never written to flies in a uniform
  wind. `set.profile_law` keeps its `AtmosphericModels` meaning and is unused in this
  mode. Only `PerPointWind` enters the model-cache hash, so existing models keep
  their cached builds.

### Changed
- BREAKING: a wing's wind vector is `wing.wind_vec`, renamed from `wing.v_wind` to
  match `point.wind_vec` and to stop reading as the scalar `set.v_wind`.

## SymbolicAWEModels v0.15.2 2026-08-22

### Added
- `reinit!(sam, integrator; solver=integrator.alg, kwargs...)`, which defaults the
  solver to the one the integrator was built with. The three-argument method takes
  it as a required argument, and a caller passing a bare `FBDF()` made the monolith
  backend compile its whole right-hand side again at `ForwardDiff.Dual`.

### Fixed
- `sim_reposition!` reinitializes with the solver `init!` built, rather than
  rebuilding one and dropping its `linsolve`.
- Every wing node's `aero_force_b`, and the `aero_force_x/y/z` log channels with it,
  stayed zero under the modes that scatter panel loads (`AeroPressure`,
  `ContinuousAero`), so `plot` drew no aero arrows on such a wing. Both backends now
  read the load back out of the model, where it already existed.
- `update_from_sysstate!` set the wing's aero and tether loads to `NaN` to keep them
  unplotted, but `plot` skips a load only with `iszero`, so one `NaN` blanked every
  aero arrow in a replay through the shared adaptive scale. All four loads and the
  per-point forces are restored from the log instead.
- `plot` drops non-finite loads before scaling the rest.

### Changed
- `point.aero_force_b` is the one place a per-point aerodynamic load is read from,
  filled by refresh (`AeroDirect`) or read back out of the model. The private
  `aero_point_forces` and `stores_point_force` are removed.

## SymbolicAWEModels v0.15.1 2026-08-22

### Changed
- The `KernelBackend` now defaults to a sparse Jacobian and a `KLUFactorization`,
  through the new `default_sparse` and `default_linsolve` dispatches; `init!` takes
  `sparse=nothing` and a `linsolve` keyword to override either. On a 392-point beam
  the Jacobian is 1301 states square and 5.15% dense, so the dense factorization was
  most of a step: 35.5 ms against 50.2 ms, and 62.1 steps/s against 4.8 with eight
  models stepping at once, because a dense factorization opens a BLAS thread pool per
  worker over the same cores. `sparse` is part of the model bin's name, so a kernel
  model builds once more. The `MonolithBackend` keeps a dense Jacobian and
  LinearSolve's own choice.
- Changing `g_earth`, `wind_vec` or `cd_tether` no longer misses the model cache
  and rebuilds. `get_set_hash` drops the three: each enters the equations as a flat
  parameter that `sync_params!` refreshes from `set`, not as a literal, so one build
  serves a sweep over them.

### Fixed
- `sync_params!` no longer allocates, and is 22.13 ms -> 0.41 ms a call on SK100.
  It ran twice a step and was ~90% of it. Its readers were held in a `Vector{Any}`,
  so each of the 22756 parameters cost a dynamic dispatch, and `PathReader` walked
  its path as values, so a field name was never a compile-time constant and every
  step of the walk boxed both its argument and its result. Readers are now grouped
  by concrete type behind a function barrier (`ReaderGroup`) and `PathReader`
  carries its field names in the type, keeping container indices as values so
  components of one kind still share a compiled reader. The remaining allocation is
  the MTK `setp` setter and the `Any` buffers of the monolith's array and callable
  kinds, a fixed 256 B that does not grow with the model.
- `SystemStructure.wings` is a stored field instead of a `getproperty` that ran
  `filter(is_wing, bodies)` and rebuilt a `NamedCollection` on every access. Same
  objects as `bodies`, not copies.
- `test_getter_allocations.jl` covers both backends and asserts `sync_params!`
  against `SYNC_ALLOC_BUDGET`. It previously ran only the default backend, so the
  `KernelBackend` sync paths had no allocation coverage at all.
- `reinit!` cold-starts the initial VSM solve, through a `cold_start` keyword on
  `refresh_aero!` and the refresh chain below it. `VortexStepMethod.solve!`
  warm-starts from the circulation left in `solver.sol`, and past stall the
  iteration has more than one fixed point, so the frozen aero after a state
  restore depended on what had run on that model before: restoring one `.arrow`
  twice with a run in between moved the effective sectional α by 0.29° and the
  frozen panel traction by 84 N. Per-step refreshes still warm-start, so
  stepping costs the same.
- `KernelBackend` reads a fitted (`KINEMATIC`) wing's pose back from the weighted
  blend of its reference points, as `MonolithBackend` does. The read-back kept
  only the first point of each `WeightedRefPoints`, so a wing whose `origin_idx`,
  `z_ref_points` or `y_ref_points` name several points reported the wrong
  `pos_w`/`vel_w`/`R_b_to_w` — and the apparent wind and reported scalars derived
  from them. The dynamics were already correct; only the struct read-back was not.
- The `KernelBackend` reads each point's `va_b` out of its `AeroInflowPoint`
  rather than refitting it in `wing_kinematics_from_points!`. The compiled model
  already computed the apparent wind the aero is solved on; the refit overwrote it
  from `set.wind_vec` and a frame fitted from the reference points, and disagreed:
  on the parked V3 it gave `va_b` of 19.26 m/s against the monolith's 16.44, an
  AoA of −0.25° against +5.64°, and an L/D of 70-or-`NaN` against 9.5. The refit
  stays as the fallback for a wing with no aero instance.
- A `RIGID_DYNAMICS` wing gets its reported scalars on the `KernelBackend`:
  `heading`, `elevation`, `azimuth`, `course`, `aoa`, `turn_rate` and `turn_acc`
  were only filled for a fitted wing, so on a rigid one they held whatever the
  struct was built with. Read from the body's `frame` output and its angular
  acceleration `alpha_b`, now observed by every body kernel, through the same
  `wing_scalar_kinematics` the monolith's equations use.
- Every anchored (`BODY_STATIC`) point on the `KernelBackend` reports the wind at
  its own height and its net force. `ride_wrench_variables` declared only
  `total_drag`, where `point_eqs!` writes all three for every point, so on a
  `RIGID_DYNAMICS` wing every structural node read back a zero `wind_vec` — the
  full 15.5 m/s of the test case — and a `force` left at whatever the struct was
  built with. Bound once in `ride_wrench_eqs`, so `RideWrench`, `HermiteRideWrench`
  and `TwistNodeWrench` all report them; the last of these had `ride_load`'s body
  inlined and now shares it.
- The `KernelBackend` fills the read-backs a fitted (`KINEMATIC`) wing and its
  points were missing, so both backends scatter the same `SystemStructure` out of
  a solved model: `acc_w` and the `elevation_acc`/`azimuth_acc`/`distance_acc`
  that follow from it — a fitted body reports no acceleration of its own, so it is
  blended from the origin reference points, as `wing_eqs!` blends it — `Q_p_to_w`
  and `ω_p`, aliased to the body frame the same way `wing_eqs!` binds them, each
  point's `total_mass` as its segments' rest lengths move, and `va_b` for the
  points off the wing. `test_backend_parity.jl` diffs every real-valued field of
  every component across the two backends, at `init!` and after stepping, so a
  read-back added to one and not the other fails there.
- The live aero modes (`ContinuousAero`, `AeroPressure`) take a panel's chord
  direction between the two bounding sections blended by panel spacing, as
  `VortexStepMethod` does, instead of at their midpoint. On a non-uniformly
  panelled wing that midpoint tilted the whole airfoil frame: the angle of attack
  was off by 1.9e-4 rad and the per-panel force by 0.1%, a systematic bias that
  partly cancels spanwise and so never showed up in the wing total. Every
  per-panel quantity now matches VSM to machine precision. The weights are
  refreshed with the frozen circulation, so they follow the deforming mesh. They
  are a new parameter, so a model cached before this needs `remake=true` once.
- `set.g_earth` reaches a `PARTICLE_DYNAMICS` wing's points. `WingNodePoint` called
  `point_acceleration` without it, so the default keyword baked 9.81 into the
  generated equations while the parameter it registered went unread: gravity was
  frozen at whatever the model was built with. `g_earth` is now a positional
  argument of `point_acceleration` and `point_net_force`, so a caller that omits it
  is a `MethodError` at build. It was only reachable once gravity left the set hash;
  before that a changed `g_earth` rebuilt the model and re-baked the literal.
- `test_continuous_modes.jl` checks the per-panel equations by evaluating
  `panel_force_eqs` on the panel's own geometry and inflow, instead of reading
  `aero_N.chord`/`.alpha`/`.panel_force` out of the compiled system. Only the
  `MonolithBackend` builds one, so the testset was skipped on the `KernelBackend`,
  and the names it reached for were codegen artefacts a rename would break.

## SymbolicAWEModels v0.15.0 2026-08-21

### Added
- `Body.fix_static` freezes a body where it is, like a `Point`'s. A parameter,
  not a `type`, so it can be toggled on a built model. Also a `fix_static` column
  of the `bodies` YAML table.
- `TimoshenkoJoint` and `ElasticJoint` take `damping`, the Rayleigh
  stiffness-proportional coefficient β in seconds (`C = βK`), giving modal ratio
  `ζ = βω/2` per mode. Being built from `K` it inherits the rigid-body null
  space, so it damps every deformation mode — axial, shear, bending, torsion —
  and rigid motion by construction not at all.
- `test_joint_invariance.jl` runs every joint type through the same invariants:
  rigid motion conserves linear and angular momentum, and the logarithmic
  decrement `exp(−2πζ/√(1−ζ²))` pins β to `K`. New joint types inherit the
  check by being added to `joint_cases`.
- `Body` takes `world_frame_damping` and `body_frame_damping`, per-mass [1/s]
  translational damping of the COM velocity resolved on the world and body axes,
  next to the angular `damping` it already had. A beam wing carries most of its
  mass in bodies, and nothing else damps their rigid motion; a per-axis body-frame
  coefficient such as `[0, 0, 20]` resists flapping normal to the wing without
  slowing flight along it. Settable from the `bodies` YAML table.
- `set_world_frame_damping` and `set_body_frame_damping` take a component vector,
  so `set_body_frame_damping(sys.bodies, damping)` reaches the bodies. The
  `SystemStructure` methods still mean the points.
- `Body` takes `wing`, resolved to `wing_idx`/`wing_ref` like a `Point`'s, naming
  the parent wing its `body_frame_damping` resolves against. A body without one
  damps its own velocity on its own axes, as before.
- `set_angular_damping(bodies, damping)` sets the per-axis spin damping the
  `Body` already carried but nothing exposed: `dω/dt -= c .* ω` on the body's own
  axes, so `[0, 20, 0]` resists rotation about `y` alone. It damps *absolute*
  spin, unlike the joints' Rayleigh `damping`, which has no rigid-body effect.
  Its docstring said N·m·s; the coefficient is applied to angular acceleration,
  so the unit is 1/s.

### Changed
- BREAKING: `plot(::SystemStructure, ...)` now extends `MakieControlPlots.plot`,
  which is the `plot` exported into your session and shadows Makie's, so bare
  `plot(sys_struct)` works instead of erroring. Replace qualified
  `Makie.plot`/`GLMakie.plot` calls with `MakieControlPlots.plot`, or use
  `import GLMakie` instead of `using GLMakie`. `plot!` is unchanged.
- BREAKING: `Body.damping` is now `Body.angular_damping`, as its `Wing`
  constructor kwarg already called it, and the `bodies` YAML key follows. A body
  carries three damping fields and the bare name said nothing about which one it
  was; the other two are `world_frame_damping` and `body_frame_damping`, and the
  joints' Rayleigh β keeps the name `damping`.
- BREAKING: the wing constructors (`Wing`, `VSMWing`, `PlateWing`) and the
  `wings` YAML block drop `y_damping`; `angular_damping` is now the whole
  per-axis vector and defaults to `[0, 150, 0]`, which is what the pair used to
  produce. It was assembled as `[a, a + y_damping, a]`, so one axis was special
  cased and the two knobs summed on it. A scalar is still broadcast to all three.
- BREAKING: `TimoshenkoJoint` and `ElasticJoint` no longer accept
  `damping_trans`/`damping_rot`; use `damping` (Rayleigh β, seconds). A dashpot
  on relative node velocity has no rigid-body null space, which is what made the
  bug below possible. YAML `timoshenko_joints`/`elastic_joints` tables must
  rename those two columns to a single `damping`.
- `SystemStructure`'s `diff_vars` property is now `state_vars`, and covers
  every component regardless of `DynamicsType` rather than only the ones
  the ODE integrates. Whether a field is integrated, torn as an iteration
  variable or eliminated is the compiler's choice and has changed across
  stacks, so a `DynamicsType` filter was a standing bet on that choice. It is
  what `validate_sysstate_roundtrip` scrambles, and the bet losing is what let
  the `KINEMATIC` restore below go unnoticed.

### Fixed
- A tether with no winch takes its rest length from `params.tethers[i].len`
  instead of an integrated `tether_len` whose derivative is zero, so writing
  `tether.len` retrims a running simulation and no longer needs a `reinit!` to
  take effect. `MonolithBackend` only: `KernelBackend` already read it as a
  parameter, so the two backends disagreed on whether a mid-run rest-length
  change did anything.
- The Comer-Levy `TubeRigidityLaw` bending branch is C1 across its knee. Knee and
  tail were fitted independently, so `dEI/dκ` jumped from 0 to 29% of `EI0/κ_knee`
  there and the beam Jacobian was discontinuous. The post-knee deficit now leaves
  the knee at the slope the linear branch sets, and its exponent is fitted on
  relative moment error rather than the log deficit (rms 1.15% → 1.10%). The
  Breukels fit is unchanged — its knee is a fitting anchor, not a tangency.
- A `Body`'s `body_frame_damping` damps its velocity *relative to its parent
  wing*, resolved on the wing's axes, through the same `body_frame_damp_accel` a
  wing node uses — so it damps deformation and leaves rigid flight alone, and it
  means on a body what it already meant on a point. It damped absolute velocity
  on the body's own axes, which for an isotropic coefficient is the same operator
  as `world_frame_damping`. Both backends reach it through the one
  `body_integration`, the kernel declaring `wing_frame`/`wing_velocity` inputs
  for a parented body.
- `store_induced_velocity!` reads `BodyAerodynamics.AIC` as `(panel, panel,
  component)`, the layout VortexStepMethod uses so each `AIC[:, :, k]` slice is
  a contiguous BLAS matrix. It still indexed the old `(component, panel, panel)`
  order, so every continuous VSM mode threw a `BoundsError` on the first aero
  refresh.
- The continuous VSM modes sample each section's inflow at the 3/4-chord
  collocation point of thin-airfoil theory instead of at mid-chord. The
  mid-chord average kept a chord twist rate almost entirely out of `alpha`, so
  the aero gave no pitch damping to a chord pivoting near mid-chord and damping
  of the wrong sign to one pivoting between mid- and 3/4-chord. A wing whose
  chord is structurally flexible had no aerodynamic resistance to flapping.
  Inert in steady flight: with no twist rate the LE and TE stations share a
  velocity, so every chordwise fraction gives the same inflow.
- `setproperty!(::Body, ...)` converts to the field type, as Julia's default
  does. Its custom method called `setfield!` raw, so assigning an `SVector` to
  any `KVec3` field of a body threw a `TypeError` where the same assignment on a
  `Point` worked.
- `TimoshenkoJoint` no longer brakes rigid rotation of the bodies it connects.
  Damping resisted the raw relative node velocity `Δv`, whose transverse part is
  by construction the corotational frame's own spin and carries no strain, so a
  chain of elements assembled a spurious rotational damping tensor
  `Σ c_t(|d|²I − ddᵀ)`. On the V3 beam kite that was 15332 N·m·s/rad about yaw,
  giving the wing a 6 ms rotational decay constant and cutting steering
  authority by three orders of magnitude.
- `elastic_joint_wrench` differentiated its deformation measure in the wrong
  frame: the spring uses `Ra'(x_b − x_a)` but the damper used `Ra'(v_b − v_a)`,
  missing the transport term `ω_a × (x_b − x_a)`, so a rigid rotation registered
  as relative anchor velocity whenever the anchors were separated.
- `elastic_joint_wrench`'s wrench pair was not self-equilibrated with separated
  anchors — it injected a net torque `(x_b − x_a) × F`, so angular momentum was
  not conserved. Body A now also carries the transport couple of the
  transmitted force.
- `update_from_sysstate!` now rebuilds the principal-frame state of every body,
  where it skipped `KINEMATIC` ones. Their `com_w`/`com_vel` are not logged, but
  the wing origin point's position alias-eliminates onto `com_w`, so restoring a
  state left that one point at the geometry-file position while every other
  point moved to the logged one. The body frame fitted from those points came
  out tens of degrees off and `init!` then failed DAE initialization
  (`your u0 did not satisfy the initialization requirements`) — on the V3 at
  250 m tether the origin was stranded 148 m from the rest of the kite.

## SymbolicAWEModels v0.14.0 2026-08-13

### Added
- `Pulley` gains `efficiency`, the fraction of line tension its sheave passes
  on. Friction is `(1 − efficiency) · line_tension`, carrying the sign of the
  motion, smoothed over `friction_epsilon` [m/s], with `line_tension` the mean
  of the two leg tensions — so the default is the textbook `T_out = 0.95·T_in`.
  It replaces the hidden `pulley_damp`, fixed at 5.0 and neither readable nor
  settable from the `SystemStructure`. A sheave's losses scale with load, not
  speed, and `pulley_damp` scaled with rope travel and rope mass, so no fixed
  coefficient reproduces it — expect to retune models that leaned on it to
  settle. 0.95 is a sealed ball bearing (published 0.94–0.97; 0.88–0.92 for a
  bronze bushing); 1.0 is ideal. A slack pulley is now frictionless and coasts,
  but has no tension driving its split either.
- `Pulley` also takes `damping` [N·s/m] and `brake`, both off by default and
  neither a sheave property: `damping` settles a ringing split while debugging,
  `brake` freezes the split to isolate whether a problem comes from the rope
  redistributing at all. Constructor keywords and YAML columns.
- `Segment(...; compression_damping_frac)` scales the damping term the way
  `compression_frac` scales the stiffness, live in the right-hand side. The
  default `1.0` is the previous behaviour: damping unaffected by compression
  and the force continuous at `len == l0`, but the damping ratio jumping by
  `1/sqrt(compression_frac)` as the segment goes slack. Set it equal to
  `compression_frac` for one damping ratio on both branches;
  `compression_damping_frac = compression_frac = 0` makes a slack segment carry
  no force at all, at the cost of a force step of `unit_damping / l0 ·
  spring_vel` at the crossing. Also a `segments` YAML column.
- `Tether(...; compression_frac, compression_damping_frac)` hands both to every
  segment a Route 2 tether generates, so an auto-generated line is no longer
  stuck at the `Segment` default of 0.1. Also `tethers` YAML columns. A tether
  without a winch holds its length fixed, so this is how to split one line into
  several segments without writing out every segment and intermediate point.
- `youngs_modulus` [Pa] and `damping_per_stiffness` [s] are ordinary `Segment`
  and `Tether` inputs (YAML columns and constructor keywords) — the
  diameter-independent forms of `unit_stiffness` and `unit_damping`, so one
  material can be shared across diameters: `unit_stiffness = youngs_modulus ·
  pi · (diameter_mm/2000)^2`, `unit_damping = damping_per_stiffness ·
  unit_stiffness`. Giving both forms of the same quantity is an error.
- New top-level YAML block `variables`: named values reused across the file. A
  variable name in any column is replaced by its value (numbers, strings,
  lists), and variables may be defined in terms of each other:
  ```yaml
  variables:
    bridle_comp: 0.01
    dyneema: {youngs_modulus: 55.0e9, damping_per_stiffness: 0.00077,
              density: 724.0}
  ```
  A variable holding a mapping is a *multi-variable*: it fills the columns it
  names at once, so the row carries one entry for the group
  (`- [bridle, le_left, kcu, nothing, 1.0, dyneema, bridle_comp]`). Its fields
  must match the columns at that position; in a dict row they are merged in
  without overriding the row. Naming a variable after a component is an error.
- A `SysLog` now carries the whole differential state, so a simulation can be
  restarted from any logged step. `update_sys_state!` writes point velocities,
  per-frame body turn rates, twist-surface twist and rate, and pulley length and
  rate alongside what it already wrote; `update_from_sysstate!` reads them back,
  rebuilding the body rates into the principal frame the ODE integrates. It no
  longer zeroes point velocities or caps twist surfaces at four. Pass
  `precision=Float64` to `SysState(sam)` or `Logger(sam, steps)` for a state
  that reproduces `integrator.u`; the default stays `Float32` so telemetry logs
  keep their size. Restart with `init!(sam; remake=false, reinit_sys=false)`,
  which seeds the integrator from the structure instead of the CAD frame.
- The YAML loader reads back state that previously had no column: point `vel_w`
  (zeroed unconditionally, discarding the column it already accepted), pulley
  `sum_len`/`len`/`vel`, twist-surface `twist`/`twist_vel`, tether `len`, winch
  `vel`/`set_value`, and body `vel`/`Q_b_to_w`/`omega_b`.
- `init!(sam; analytic_jacobian)` gives the solver a Jacobian instead of
  differentiating the right-hand side numerically. On by default on the
  `KernelBackend`, where each kernel is differentiated once at its own width and
  composed through the constant wiring, rather than differentiating the whole
  model `n_states / chunk` times. Off by default on the `MonolithBackend`, where
  it selects MTK's symbolic `jac=true` — expensive to build, and with no
  derivative for a registered numerical leaf such as the wind profile.
  `nothing` (the default) takes the backend's `default_analytic_jacobian`. The
  choice is part of the serialized model's name, so the builds cache apart.
- `test_init!` round-trips every model the suite builds through a `SysLog` on
  disk and checks `integrator.u` is unchanged, covering the `DynamicsType`
  combinations that decide whether a component is part of the state at all.

### Fixed
- A segment's damper resists the rate of change of its extension `len - l0`,
  not the rate its endpoints separate. The two agree wherever `l0` is a fixed
  parameter, so an ordinary segment is unchanged — but a pulley leg and a
  winched tether member carry `l0` as a state, and the difference is that
  state's own rate. A pulley's rope split therefore appeared in no damper at
  all while the legs' dampers still drove it: a one-way velocity coupling that
  could feed the split rather than settle it, growing with
  `damping_per_stiffness`, so raising the damping could make a model *less*
  stable. The split now carries `c_left + c_right`. Reeling likewise no longer
  charges a tether a damper force proportional to reel speed, so a reel-out
  loop is genuinely less damped than the old model made it look — expect
  controllers tuned against it to need retuning.
- A segment whose `unit_damping` is missing or `nothing` takes the `Segment`
  constructor default (derived from the settings) instead of being silently
  forced to zero by the loader.
- Air density is clamped at ground level on every path. A rigid wing read
  `calc_rho` at its raw world `z`, extrapolating the atmospheric model backwards
  below `z = 0` while points and segments clamped. The clamp now lives in
  `air_density`, which every consumer in both backends reads through.
- `init_stretched_length` placement carries a beam wing. A `BODY_STATIC` point
  riding a Timoshenko element has `body_idx == 0` and holds its association in
  `joint_idx`, so collecting bodies by `body_idx` alone left every beam body
  behind while the tether's free end moved; the ride constraint then snapped the
  points back, and the only symptom was a non-converged VSM solve much later.
  Bodies reachable through the beam graph now translate too — including bodies
  carrying no point of their own — stopping at `STATIC` bodies, since a beam
  with a clamped end deforms rather than translates.
- The Breukels inflated-tube correlations error instead of quietly returning a
  negative rigidity outside the range they were fitted in. The bending slope
  changes sign below roughly 38 mm radius at 0.25 bar (a 20 mm tube at 0.1 bar
  gave `EI0 = -94 N·m²` and a negative `EA`), and the torsion factor `c2`
  changes sign for a fat tube above 1 bar. Non-positive radius or pressure is
  rejected too.
- `set.g_earth` is settable after construction on the `KernelBackend` too. A
  particle point baked the value in while a rigid body and a ride point read the
  registered parameter, so changing gravity moved the bodies and left the tether
  points falling at the old rate.
- An aero panel that maps to no twist surface reads a zero deflection on both
  backends; the monolith indexed `twist_surface_delta` at `0`. Unreachable
  today, since every panel is assigned a nearest flap whenever a wing has one,
  but live for any mode that emits a partially-zero map.
- `plot` handles a system with fewer than three winches. The reel-out,
  winch-force and set-torque panels pulled three channels out of every logged
  sample no matter how many the log held, so a one-winch log threw a
  `BoundsError` before the figure was drawn. Each panel now takes its channel
  count from the log.

### Changed
- BREAKING: the `materials`, `elements` and `segment_properties` YAML blocks
  are removed, and loading a file with one errors. A material is now a
  multi-variable listing `youngs_modulus`, `damping_per_stiffness` and
  `density`, all ordinary columns.
- BREAKING: `Winch.f_coulomb` and `Winch.c_vf` are renamed to
  `Winch.coulomb_friction` and `Winch.viscous_coefficient`, matching the
  `Pulley` fields and saying which is a force [N] and which a coefficient
  [N·s/m]. The `settings.yaml` keys are owned by `KiteUtils` and keep their old
  names.
- The monolith and the `KernelBackend` evaluate one shared definition of every
  equation instead of a copy each. Points, segments, pulleys, rigid bodies,
  ref-point wing frames, twist deformation, the ground wind fallback and the
  aero wiring route through the helpers in `src/components/`, which previously
  had the `KernelBackend` as their only caller. A backend still chooses how
  equations are assembled; it no longer chooses what they are.
- `compression_frac` defaults to 0.1 in both `Segment` constructors. They
  disagreed — 0.0 from the settings-based one, 0.1 from the direct one — which
  was an oversight. 0.1 lets a rope push back with a tenth of its tensile
  stiffness and is what models were built against; 0.0 leaves a slack segment
  with damping but no stiffness, which a pulley model does not survive.
- Nine segment observables (`stiffness`, `damping`, `segment_height`,
  `segment_vel`, `segment_rho`, `wind_vel`, `va`, `area`, `app_perp_vel`) are
  gone and the point observable `point_drag_force` is renamed `point_aero_drag`,
  where it shadowed the shared function of that name. They were intermediates of
  the monolith's own copy of the force law, which no longer exists. Nothing in
  the package, examples or docs reads them and no exported accessor returns a
  symbolic variable by name, so only code indexing the generated system directly
  is affected. `len`, `spring_force`, `spring_force_vec`, `spring_vel`,
  `unit_vec`, `segment_vec`, `rel_vel`, `l0` and `total_drag` are unchanged.
- The aero tests are layered, so a new mode inherits its contracts by being
  added to a table rather than by someone remembering to write tests.
  `test_aero_modes.jl` holds what every mode owes and now enrolls
  `AeroPressure`; the new `test_continuous_modes.jl` holds what the continuous
  modes owe — including that per-section inflow is gathered per section and
  never as a wing-wide mean; `test_continuous_aero.jl` and
  `test_pressure_aero.jl` keep only what is specific to one mode.

## SymbolicAWEModels v0.13.0 2026-08-06

### Added
- New aero mode `ContinuousAero` (`PARTICLE_DYNAMICS`, YAML
  `aero_mode: continuous`): frozen-circulation VSM with the full force
  assembly in the symbolic RHS. The low-frequency refresh runs only the
  circulation solve (`solve_base!`) and freezes each refined panel's induced
  velocity (`AIC·γ`); every RHS step re-derives panel geometry from the live
  strut points (frozen mesh-interpolation weights), effective angle of
  attack, polar coefficients (registered `Dual`-safe lookups on the panel
  polars), lift/drag directions, and forces. Forces therefore respond to
  wing motion between VSM updates — aerodynamic damping through the changing
  angle of attack — unlike `AeroDirect`'s piecewise-constant forces. All
  per-panel quantities (`alpha`, `cl`, `q_dyn`, `panel_force`, …) are
  observable component variables. The mesh weights enter the model-cache
  hash via `aero_hash_id`.
- New aero mode `AeroPressure` (YAML `aero_mode: pressure`): like
  `ContinuousAero`, the VSM solve stays discrete (every `vsm_interval`) but
  the per-panel force is re-derived symbolically each RHS step from the
  frozen circulation, then *scattered onto arbitrary `BODY_STATIC` surface
  points* via a build-time station→point map. Gives aero damping between
  refreshes.
- Deflecting flap for `AeroPressure`: a live flap deflection `δ` (the signed
  angle between two structural bodies about a hinge, relative to rest) feeds
  the `(α, δ)` polars each RHS step. Modeled by extending `TwistSurface` with
  a `KINEMATIC` twist source and flap fields (`flap_body_idxs`, `flap_axis`,
  `flap_chord_refs`, `flap_rest_delta`) — no new component. Needs
  VortexStepMethod's 3-arg `calculate_cl/cd/cm(panel, α, δ)`.
- Structural `Body` / beam subsystem: a rigid `Body` type with new
  `BODY_STATIC` and `KINEMATIC` `DynamicsType`s, `ElasticJoint`, and
  `TimoshenkoJoint` (a 2-node corotational Timoshenko beam element between
  two `Body`s — the distributed-stiffness counterpart of `ElasticJoint`;
  chains form a beam, closed-form validated for bending with the `PL/kGA`
  shear term, axial and torsion, with nonlinear-stiffness dropoff).
- Beam-anchored points: a `BODY_STATIC` point rides a body rigidly, or a
  joint's corotational-Hermite deformed centerline (`joint_idx`,
  `beam_frac`, `beam_offset_b`, splitting its load to both nodes). A
  body-anchored point's body-frame offset is auto-derived from its
  `pos_cad`, so riding a body needs only `body=`/`joint=` plus a CAD
  position.
- Per-segment material `density` [kg/m³]: each `Segment` and `Tether` carries
  its own `density` (from the YAML `materials` table), replacing the single
  global `set.rho_tether` in mass calculations. Falls back to `set.rho_tether`
  when unset.
- Twist-surface restoring `stiffness` [N·m/rad] for the twist DOF; the
  number of unrefined VSM sections can be read from the YAML.
- `SymbolicAWEModels.ObjAdapter`: mesh mass properties (`center_of_mass`,
  `calculate_inertia_tensor`, `unit_inertia_from_obj`) computed in this
  package instead of VortexStepMethod, plus per-wing `mass`, `com` and
  `unit_inertia` (symmetric per-unit-mass 6-vector `[Ixx,Iyy,Izz,Ixy,Ixz,Iyz]`
  in [m²], scaled by `wing.mass`) as YAML columns and `VSMWing` kwargs. When
  omitted they auto-compute from an `.obj` if one is supplied, else fall back
  to point-mass inertia. `create_vsm_wing` generates the aero YAML from an
  `.obj` at panel resolution and caches it under `<model_dir>/obj_geometry`.
- `PrincipalFrameMethod` (`EIGEN_DECOMP`, `Y_ROTATION`) is exported, selecting
  how a wing's inertia tensor is diagonalized.
- `position_slots(sys_struct)` is exported: the index layout of a `SysState`'s
  `X/Y/Z` arrays (`points`, `panel_corners`, `wings`, `bodies`, `total`), so a
  log consumer no longer has to reconstruct the packing by hand.
- Replay camera pan and zoom controls (#250).
- Makie plotting: beam elements are drawn as instanced see-through tubes
  (`show_beams`), every layer can be toggled from the replay window, and an
  `aero_mapping=true` overlay draws the `AeroPressure` station→point scatter
  map (`m` toggles it live).
- `examples/inflated_beam_fit.jl`: fits a per-joint nonlinear bending law of a
  pressurised tube from the Comer-Levy wrinkled-section theory and validates the
  resulting `Body`/`ElasticJoint` chain as a cantilever.

### Changed
- BREAKING: winch motor dynamics are a type, not a builder function.
  `Winch.model` is now an `AbstractWinchModel` (`TorqueWinch`, the default, or
  `CascadedLengthWinch`) instead of a `Function`, and the builder hook is
  `winch_component(model, sys_struct, winch_idx; name, params)` rather than
  `default_winch_component`. *How to migrate:* wrap a custom builder in a new
  `AbstractWinchModel` subtype with a `winch_component` method; a custom model
  also wants `is_builtin_winch` left at its `false` default so `init!`
  rebuilds the cached model.
- BREAKING: `Wing` and `RigidBody` are one `Body{A, D}` type. A wing is a
  `Body` that carries aero, so `sys.wings` is a filtered view of `sys.bodies`.
  The exported concrete types are `RigidWing{A} = Body{A, RigidDynamics}`
  (6-DOF pose) and `ParticleWing{A} = Body{A, ParticleDynamics}` (pose fitted
  from structural points), replacing direct use of the old wing struct.
- The dependency stack was widened to the newer MTK/Symbolics generation
  (Symbolics 7→8, SymbolicUtils 4→5, SymbolicIndexingInterface 0.3→0.4,
  OrdinaryDiffEqBDF 1→2/3, OrdinaryDiffEqCore 3→4, NonlinearSolve 4→5/6,
  SteadyStateDiffEq 2.5→3/4; `ADTypes` added as a direct dependency).
  `VortexStepMethod` compat is raised to `4` and `KiteUtils` to `0.11.9`.
  `mtkcompile` now keeps body-frame outputs (`body_pos_w`, `body_vel_w`,
  `body_R_b_to_w`) and pulley `l0` in the torn-out state set. Not breaking:
  the package version is part of the `.bin` cache filename, so upgrading
  auto-invalidates stale model caches.
- RHS performance: model parameters are flattened for faster evaluation
  (#234). Rigid-body / beam element handling improved with aero separated
  into its own component (#236); `winch.speed_controlled` restored after the
  winch refactor dropped it.
- BREAKING: the Makie extension is triggered by `MakieControlPlots` instead of
  `Makie`, so `using GLMakie` alone no longer enables `plot`/`replay`/`record`.
  *How to migrate:* add `using MakieControlPlots` next to your Makie backend.

### Fixed
- Rigid-body pose drift: the principal quaternion ODE had no norm constraint, so
  `|Q_p|` drifted (~0.999) and `quaternion_to_rotation_matrix`, which assumes a
  unit quaternion, produced a non-orthonormal `R_b_to_w` (`det = |Q|^6`). Points
  were placed with that skewed `R` while the getters re-orthonormalised, giving a
  ~0.02 pose mismatch under twist. `rigid_body_eqs.jl` now carries a Baumgarte
  term `k(1 − ‖Q‖²)Q` that holds `|Q_p|` on the unit sphere.
- `AeroLinearized`'s refresh writes the operating-point force via
  `apply_direct_forces!` (as `AeroDirect` does), so `wing.aero_force_b` tracks
  the VSM solve without a second state sync.
- `quaternion_to_rotation_matrix` now normalizes internally, dividing each
  product by `sum(abs2, q)` so the result is orthonormal for any nonzero `q`
  (no `sqrt`, no measurable cost). The integrated attitude quaternion only
  meets its unit-norm constraint to solver tolerance — the Baumgarte term in
  `rigid_body_eqs.jl` bounds the drift but, with a time constant of
  `1/(2*quat_norm_gain) = 0.05 s`, cannot remove it within a step. At the
  default `abs_tol = rel_tol = 0.01` this left `R_b_to_w` off orthonormal by
  up to 3e-4 during fast transients, a scale error in every body-to-world
  transform feeding `moment_p`, `wing_pos`, `wing_vel` and `wing_acc`.
  Orthonormality error is now at machine precision (9e-16 worst case over a
  steering ramp, from 3.3e-4). Regenerates the model equations, so cached
  `model_*.bin` files from earlier commits must be rebuilt (`remake=true`).
- Wing body frame no longer inherits the principal frame (#245). A wing that
  declares no `origin`/`z_ref_points`/`y_ref_points` used to get
  `R_b_to_c = R_p_to_c`, so the eigendecomposition's ambiguous axis assignment
  for near-equal principal moments leaked into the *body* frame and flipped it
  ~90° relative to the VSM/CAD frame, causing growing lift/drag oscillation and
  eventual VSM non-convergence during reel-out. The fallback now keeps the CAD
  orientation (`R_b_to_c = I`, origin at the COM), leaving the principal choice
  a pure gauge — asserted by `test_principal_frame_invariance.jl`. For wings
  symmetric about the XZ-plane, `principal_frame_method=Y_ROTATION` selects the
  unique closed-form diagonalization instead of the permutation search.
- Transform placement (`apply_azimuth_elevation!`) is now roll-free and
  zenith/nadir-safe: the current radial is rotated onto the target with a
  minimal rotation (no dependence on the source frame, undefined at the
  zenith), with roll set solely by the heading step and a warning at the
  zenith/nadir where azimuth and heading are undefined. Placement of existing
  models shifts slightly.

### Removed
- BREAKING: the `WING`, `QUASI_STATIC` and `FIXED` `DynamicsType`s.
  `DynamicsType` is now `{DYNAMIC, STATIC, BODY_STATIC, KINEMATIC}`.
  *How to migrate:* a `WING` point becomes `DYNAMIC` on a particle wing, or
  `BODY_STATIC` on a rigid/beam wing (riding a body via `body=`/`wing=`, or a
  beam element via `joint=`); `QUASI_STATIC` becomes `DYNAMIC`; a `FIXED`
  twist surface becomes `STATIC` (`KINEMATIC` is the new geometry-prescribed
  twist source, e.g. a flap hinge). Wing↔point membership is no longer a
  point type: it is carried by `twist_surface.point_idxs`, exposed as
  `point.is_wing_node`, and queried with `wing_frame_member(point, wing_idx)`.
- BREAKING: `auto_create_twist_surfaces!`. A section-coupled (VSM) RIGID
  wing that declared no `twist_surfaces` used to have one `DYNAMIC`
  `TwistSurface` invented per LE/TE section; this silent black box is gone
  and the case now raises a clear error. *How to migrate:* declare explicit
  `twist_surfaces` covering the wing's LE/TE structural sections (see
  `data/2plate_kite/rigid_structural_geometry.yaml`). `AeroNone` wings are
  unaffected (they never coupled to sections).
- The redundant wing-side `point_idxs` list in YAML (non-breaking: the loader
  never read it — wing↔point membership is the point row's `wing_idx`
  column). Drop it from your wing definitions.
- BREAKING: `update_segment_forces!`. Segment forces are written by
  `update_sys_struct!` every step, so the separate refresh call had no
  remaining caller.
- `src/tether_properties.jl` and its `calc_spring_props` / `calc_tether_props`
  / `in_percent_band` helpers (unexported, unused — the one-segment equivalent
  spring fit went away with `copy_to_simple!` in v0.6.0).

## SymbolicAWEModels v0.12.0 2026-06-12

### Added
- Winch interface (#210): each `Winch` carries a `model` builder
  (`model(sys_struct, winch_idx; name) -> System`, default
  `default_winch_component`) so custom winch dynamics plug in as subsystems;
  contract checked by `validate_winch_component`. New `speed_controlled` flag
  prescribes reel-out speed directly. See `examples/custom_tape_winch.jl`.
- Swappable per-wing aero modes (#221 and follow-ups): each `Wing` carries an
  `aero::AbstractAeroModel` selecting its aerodynamics by dispatch. Built-ins
  `AeroLinearized` (default for `RIGID_DYNAMICS`), `AeroDirect` (default for
  `PARTICLE_DYNAMICS`), `AeroPlate`, and `AeroNone`, one file each under
  `src/aero_modes/`; chosen via the `aero` kwarg or the YAML `aero_mode`
  column. The mode's `aero_component(mode, sys_struct, wing_idx; name)`
  returns a subsystem wired at a fixed body-frame connector contract per
  `dynamics_type` (RIGID: `va`, `rho`, `R_b_w`, `omega`, `twist`, `twist_vel`
  → `force`, `moment`, `twist_moment`; PARTICLE: per-point `pos`/`vel`/`va`/
  `rho` → `point_force`), validated by `validate_aero_component`. The
  generated RHS stays allocation-free (`test_bench.jl`).
- A custom aero mode needs exactly two methods: `aero_component` and
  `aero_mode_tag` (cache tag). Everything else is an optional hook with a
  working default, dispatched on the mode — lifecycle (`setup_aero!`,
  `remake_aero!`, `validate_aero_structure`, `resize_aero_state!`,
  `init_aero_state!`), low-frequency refresh (`refresh_rigid_aero!`,
  `refresh_particle_aero!`, orchestrated by `refresh_aero!`), diagnostics
  (`calc_aoa`, `normalized_inertia`),
  log-point visualization (`n_aero_log_points`, `write_aero_log_points!`,
  `read_aero_log_points!`, `restore_aero_twist!`), and live Makie rendering
  (`plot_wing_aero!` / `update_wing_aero_plot!`, with methods in the Makie
  extension). There are no `isa`/`is_vsm` branches anywhere in the
  pipeline, so a custom mode is never excluded from a code path it cannot
  extend. VSM state (solver, geometry, linearization buffers) lives in a
  `VSMEngine` carried by `AbstractVSMAero` modes; subtyping it inherits the
  VSM implementation of every hook.
- `normalized_inertia` returns per-unit-mass inertia [m²] for every mode —
  the VSM `ObjWing` mesh tensor is already normalized and is now passed
  through as-is, the default normalizes the WING-point point-mass inertia
  (`normalized_point_inertia`), and the single scaling by `wing.mass`
  happens in `setup_wing_frame!`.
- `has_custom_component(sys_struct)`: `init!` defaults `remake` to rebuild
  automatically when a custom winch/aero component is present (their
  equations are not captured by the model hash). Structural mode fields enter
  the cache key via `aero_hash_id`; the mode tag enters the cache filename.
- Flat-plate wings log a display quad per section (4 corners, square of side
  `sqrt(area)`, structural point at quarter chord) via the log-point hooks,
  so plate geometry shows up in `SysState` logs like VSM panels do.
- New `FIXED` `DynamicsType`: a twist surface whose twist is a prescribed
  control input (no differential state). Flat-plate surfaces use it.

### Changed
- BREAKING: `Group` is renamed to `TwistSurface` throughout (type, YAML
  section, and fields, e.g. `wing.group_idxs` → `wing.twist_surface_idxs`).
  Flat-plate surfaces are now 1-point `FIXED` `TwistSurface`s instead of a
  separate plate type.
- BREAKING: the wing types are merged into one `Wing` struct. `VSMWing` and
  `PlateWing` remain as constructor functions; the polar lookups and drag
  correction of a flat-plate wing live on its `AeroPlate` mode. The
  `wing_type` keyword is deprecated in favour of `dynamics_type`.
- `AeroNone` carries no VSM engine and needs no VSM geometry or `vsm_set`, so
  a pure rigid-body wing builds without any VSM setup (`VSMWing` accepts
  `vsm_set=nothing` for engine-less modes).
- The symbolic aero generation was restructured: `vsm_eqs.jl`, `plate_eqs.jl`
  and `linearize.jl` are replaced by a thin mode-agnostic wiring layer
  (`aero_eqs.jl`), the per-mode files under `src/aero_modes/`, and
  `twist_surface_eqs.jl` (formerly `group_eqs.jl`). `SystemStructure`
  construction is split into `setup_wing_frame!` (mass/inertia/body frame,
  aero-independent) and the mode-dispatched `setup_aero!`.
- The Makie extension is aero-mode agnostic: wing rendering dispatches on
  the aero mode via `plot_wing_aero!(ax, sys, wing, mode)` (and the per-frame
  `update_wing_aero_plot!`), with methods living in the extension so a custom
  mode draws with full Makie access. Flat-plate wings now render their
  section quads in `plot` and `replay` in the VSM panel style (red mesh,
  black borders).
- The transform pipeline (`apply_heading!`, `finalize_transforms!`) no longer
  filters wings by aero mode; flat-plate wings now get heading and frame
  finalization like every other wing.
- Internal renames for readability: leading-underscore function names and
  short abbreviations were removed throughout.

### Removed
- BREAKING: the exported `PlateSurface` type and the `AeroMode` enum with its
  `AERO_NONE`/`AERO_DIRECT`/`AERO_LINEARIZED`/`AERO_PLATE` values, along with
  the `BaseWing` type. Use the `AbstractAeroModel` mode structs and the single
  `Wing` type instead.
- BREAKING: `VSMWing` and `PlateWing` are now constructor functions, not types,
  so `wing isa VSMWing` / `isa PlateWing` errors. Use the exported
  `wing.aero isa AbstractVSMAero` / `wing.aero isa AeroPlate` if you need the
  check, or better, dispatch on the aero mode.
- The dead `SystemStructure` fields `y`, `x`, `jac` (legacy linearization
  buffers; the per-wing state lives in each mode's `VSMEngine`).
- The `exposes_aero_input` trait: the `aero_input` connector is detected by
  name on the built subsystem instead.
- The V3-kite-specific analysis code in the Makie extension:
  `compute_ekf_yaw_and_rate`, `compute_ekf_yaw_and_rate_tension`,
  `calculate_cs`, `calc_ref_area`, `middle_le_to_kcu_dir` and their helpers,
  along with the `plot_cs`, `plot_yaw_rate_paper` and `plot_gk_paper` panels
  (the last hardcoded a V3 segment index). V3Kite carries its own copies.
- The `tape_lengths` kwarg of the multi-panel plot and the hardcoded
  steering reconstruction from `segments[87]`: the `plot_us` and `plot_gk`
  panels now read the logged `syslog.steering` directly (so `steering` must
  be written into the `SysState` before `log!` for these panels to show
  data).
- `set_depower_steering!`, `min_chord_len`, and the
  `SymbolicAWEModel.set_tether_len` field (3-line-kite-specific set-point
  logic with hardcoded tether indices). `calc_side_slip` no longer
  dispatches on the aero mode — it is the same apparent-wind formula for
  every mode and takes just the wing.

### Fixed
- A `DYNAMIC` twist surface without aero sections left
  `twist_surface_aero_moment` unbound and broke `mtkcompile`; the wiring now
  binds the aero component's `twist_moment` for every non-`FIXED`-empty
  surface.
- Makie extension: `wing isa VSMWing` checks in the panel plotting and the
  log-slot lookup threw at runtime (`VSMWing` is a constructor function since
  the wing merge, not a type).

### Compatibility notes
- Plate logs recorded before the quad logging have a different point count
  and will not replay.

## SymbolicAWEModels v0.11.1 2026-06-06

### Added
- `init_stretch_frac` (YAML column and `Tether(...; stretch_frac)` kwarg),
  mutually exclusive with `init_tether_force`: `reinit!` derives the
  unstretched `len` as `len = stretch_frac·stretched`. Setting one input
  clears the other. `init_stretch_frac` must be positive: `<1` pre-stretch,
  `1` neutral, `>1` slack.
- `test_twist_alignment.jl`: under group twist the structural strut
  trailing-edge points stay aligned with the deformed VSM panel trailing
  edges for a `RIGID_DYNAMICS` wing.

### Changed
- `VortexStepMethod` compat raised to `3.3.5`.

### Fixed
- Per-group unrefined moment uses the VSM solver field
  `moment_coeff_unrefined_dist`.
- Body-frame camera tracking across animation frames (Makie ext):
  `update_cam!` with explicit up-vector and `PLOT_BODY_PREV_WING_POS`
  to eliminate view drift.

## SymbolicAWEModels v0.11.0 2026-06-02

### Breaking
- Tether `init_unstretched_length` (YAML) removed; specifying it errors.
  The unstretched rest length is now *derived*: placement is driven by
  `init_stretched_length` (the standoff / placed point geometry,
  default = geometric) and `init_tether_force` (default 0), and
  `len = stretched·(1 − force/unit_stiffness)`.
- `Tether.init_stretched_len`/`init_unstretched_len` are now
  `Union{SimFloat,Nothing}` (`init_unstretched_len` is derived); `Tether`
  gained `init_tether_force`; the positional length constructor arg
  (now the stretched length) is optional. Serialized models must be
  rebuilt.
- `VSMWing` `origin_idx`/`origin_ref` replaced by
  `origin::WeightedRefPoints` (weighted body-frame origin).
- `update_yaml_from_sys_struct!` and `update_sys_struct_from_yaml!`
  removed (unreliable line-based YAML round-tripping, no longer used).

### Added
- `init_tether_force` (YAML / `Tether(...; tether_force)`, default 0):
  `reinit!` derives every tether's unstretched `len` from the placed
  stretched length, `len = stretched·(1 − force/unit_stiffness)`;
  force 0 gives zero tension.
- `init!`/`reinit!` `apply_tether_lengths` kwarg to skip placement.
- `WeightedRefPoints(::AbstractString)`; `yaml_parse_origin` for
  weighted origin specs.
- Helpers: `apply_tether_init_forces!`, `tether_unit_stiffness`,
  `tether_anchor_free`, `rigid_point_siblings`, `parse_tether_init`,
  `tether_ordered_point_idxs`, `tether_downstream_idxs`,
  `group_tethers_by_overlap`, `apply_cluster_init_stretched_len!`,
  `_wing_log_pos`; `test_tether_init.jl`.

### Changed
- Tether placement honored only on *root* tethers (one endpoint on a
  `STATIC`/winch boundary — the fixed anchor, either end); a tether
  with neither endpoint anchored is an error. Tethers sharing a
  `RIGID_DYNAMICS` wing are treated as one cluster (rigid-body
  connectivity). Multi-root clusters placed by the mean displacement of
  all roots (length + direction), logging `@info` (gated on `prn`).
- Wing position stored in dedicated `SysState` slots; reads via
  `update_from_sysstate!` / `_wing_log_pos` / Makie body-frame arrows
  use `wing.pos_w` directly.
- `build_point_to_vsm_point_mapping` takes a `VSMWing`, using
  body-frame closest-point distances.

### Fixed
- Makie zoom/pan world-camera save/restore (no view drift); body-frame
  zoom distance preserved across mode switches.
- `vsm_refine.jl`: RIGID_DYNAMICS wings always keep their aerodynamic
  panel geometry (mesh- or YAML-defined); section rebuilding from
  structural points is now PARTICLE_DYNAMICS-only. The 2plate aero
  geometry was corrected to match its structural points.
- `get_sys_struct_hash` hashes `wing.origin`.

## SymbolicAWEModels v0.10.0 2026-05-30

### Changed
- BREAKING: `WingType` constants `QUATERNION` and `REFINE` are now
  deprecated. Use `RIGID_DYNAMICS` and `PARTICLE_DYNAMICS` instead.
  Deprecated bindings emit a warning and will be removed in a future
  release.
- `DataInterpolations` added as a package dependency (required for
  `PlateWing` polar interpolation).
- `bin/install` now displays an interactive menu to choose Julia
  version (1.11 or 1.12) when no version parameter is provided. The
  currently active Julia version is highlighted as the default. Menu
  is skipped if a version is specified via `--version` or `+X.Y`
  parameters.

### Added
- `PlateWing` and `PlateSurface` types for flat-plate CL/CD lookup
  aerodynamics.
- `AERO_PLATE` aerodynamics mode — evaluates lift and drag from a
  polar table (CL/CD vs α) via registered symbolic interpolants.
- `create_plate_interpolations(alpha_deg, cl_data, cd_data)` — helper
  to build CL and CD interpolation objects (cubic or linear spline)
  for use with `PlateWing`.
- `examples/kps4_comparison.jl` — comparison of a `PlateWing`-based
  rigid-body kite model against the KiteModels kps4 reference.
- `data/kps4/` — YAML settings and system definition for the kps4
  plate model.
- Added missing examples to `examples/menu.jl`:
  `coupled_linearize`, `cosine_steering_trajectory`,
  `kps4_comparison`, `vsm_linearization`, and `sam_tutorial`.

### Fixed
- `init_stretched_len` now works for multi-tether systems. Tethers
  sharing downstream structure are placed to a single effective
  length (the average of several specified values, with a warning),
  and the initial-positioning BFS no longer drags other tethers'
  ground anchors — it stops at `STATIC` points and winch points
  (which may be `DYNAMIC`).
- `bin/create_sys_image`: fixed a bug that prevented deletion of
  stale `.so` files before rebuilding the system image.
- `AUTHORS.md`: corrected contributor entry.
- `examples/kps4_comparison.jl`: fixed soft-scope ambiguity warning
  for `sys_state` inside the simulation loop.
- Multi-log `plot()` legend labels now render correctly as LaTeX.
  Added `lbl()` helper that places the symbol and suffix inside a
  single `$...\text{...}$` math environment, fixing the literal
  `$\gamma$ (SymAWE)` display in the legend.

### Removed
- `examples/makie_polar_plots.jl` — removed (functionality
  superseded).

## SymbolicAWEModels v0.9.0 2026-05-20

### Changed
- BREAKING: simplified `AERO_LINEARIZED`. ForwardDiff Jacobian
  over `[α, β, ω, θ_groups]` returning wind-axis coefficients
  `[CL, CD, CS, CM, cm_groups]`. Wing fields and accessors
  renamed `vsm_*` → `aero_*`.
- A RIGID_DYNAMICS wing can now have fewer groups than unrefined
  aero sections (one twist DOF drives several sections via a
  spatial partition). More groups than sections errors.
- Bumped `VortexStepMethod` compat to `3.3.0`.
- License changed from MIT/MPL-2.0 to LGPL-3.0-only. All source
  files updated with REUSE-compliant SPDX headers.
- `bin/install` rewritten: unified menu, optional precompile skip,
  removed `bin/update_manifest` and `bin/create_sys_image2`.
- `bin/create_sys_image` updated with improved comments and options.
- `bin/reuse_lint` made more robust with fallbacks for missing tools.
- Safe `atan`/`smooth_normalize` replacements for `asin`/`normalize`
  in VSM equations and linearisation to avoid NaN at edge cases.

### Added
- `examples/vsm_linearization.jl` — plots the VSM linearisation
  tangents around the operating point.
- `test/util.jl` — shared test utilities for allocation checks across
  all integrators.

## SymbolicAWEModels v0.8.3 2026-05-03

### Changed
- VSM solver type is taken from VSM settings instead of being
  hard-coded to `NONLIN`.
- At low apparent wind, aero outputs are zeroed instead of warning
  and skipping. Threshold via new `vsm_min_wind` kwarg (default 0.5)
  on `init!`, `reinit!`, `next_step!`.
- Bumped `VortexStepMethod` compat to `3.2.0`.

## SymbolicAWEModels v0.8.2 2026-04-26

### Changed
- Updated the default manifest files.

### Added
- `drag_force` field on `Point` — total drag in world frame (point's
  own aerodynamic drag plus its share of connected segment drag).
  Populated by `update_sys_struct!` each timestep.
- Manifest freshness tests in `test_helpers.jl`: verify that no bare
  `Manifest.toml` exists and that `.default` manifests are at least as
  recent as `Project.toml`.
- CI step to copy version-specific `.default` manifest before build,
  ensuring the correct manifest is used per Julia version.
- Drag-related tests in `test_point.jl`, `test_segment.jl`, and
  `test_wing.jl`.

### Fixed
- Crash with Julia 1.11; `setup_env` updated to fix that.

### Removed
- `plot_recipe.jl` — unused legacy Plots.jl recipe. Visualization is
  handled by `SymbolicAWEModelsMakieExt`.

## SymbolicAWEModels v0.8.1 2026-04-23

### Changed
- `SystemStructure.set` field is no longer `const`, allowing change
  after deserialisation.
- Replaced all `@unpack` macro usage with Julia's native destructuring
  syntax `(; a, b) = x`.

### Fixed
- Fixed JETLS warnings across multiple source files.
- `bin/install` now copies `.JETLSConfig.toml.default` to
  `.JETLSConfig.toml` if it does not exist, and warns when an existing
  config differs from the default.
- `bin/install` warning messages now use colored output for visibility.

## SymbolicAWEModels v0.8.0 2026-04-18

### Changed
- BREAKING: `SegmentType` positional argument removed from `Segment`
  constructor. Use `unit_stiffness`, `unit_damping`, `diameter_mm`
  kwargs or a YAML material instead. The `SegmentType` enum is kept
  temporarily to produce a helpful deprecation error.
- BREAKING: `winch_point` moved from `Tether` to `Winch`. Pass
  `winch_point` as a keyword to the `Winch` constructor instead.
- BREAKING: Heading calculation changed from wind-perpendicular
  projection to tangential sphere frame. `calc_heading(R_b_to_w,
  wind_norm)` → `calc_heading(R_b_to_w, wing_pos)`.
  `get_heading_components()` removed. `solve_heading_rotation` takes
  `wing_pos` instead of `k, wind_norm`.
- BREAKING: `Tether` struct fields restructured — `winch_point_idx/ref`
  removed, new fields: `start_point_idx/ref`, `end_point_idx/ref`,
  `n_segments`, `unit_stiffness`, `unit_damping`, `diameter`.
- BREAKING: `create_tether()` utility returns a 5-tuple (added
  `ground_point_idx`) and no longer takes a `SegmentType` argument.
- BREAKING: YAML segment format no longer has a `type` column. Existing
  YAML files with a `type` column in segments will raise an error.
- BREAKING: `tether_len` moved from `Winch` to `Tether`. Each tether
  now owns its length as an ODE state variable. Winch-connected tethers
  evolve via `D(tether_len) = winch_vel`; winch-less tethers have
  constant length (`D(tether_len) = 0`).
- BREAKING: `tether_vel` renamed to `winch_vel` and remains on `Winch`.
  `tether_acc` renamed to `winch_acc` in the generated equations.
- BREAKING: `SimpleLinModelWithAttributes` removed. The
  `simple_lin_model` field is no longer part of `SymbolicAWEModel`.
  `simple_linearize!` is no longer exported.
- BREAKING: `sim_oscillate!` and `sim_turn!` removed. Use `sim!` with
  a custom `set_values` matrix instead.
- BREAKING: `update_aero_yaml_from_struc_yaml!` no longer exported.
- BREAKING: `set` field removed from `SymbolicAWEModel`. Settings are
  now read from `sam.sys_struct.set`. The `set_set` setter was removed
  from `ProbWithAttributes` and `LinProbWithAttributes`.
- BREAKING: `get_struct_state` removed from `ProbWithAttributes`.
- Wind equations now use `get_wind_vec` internally instead of
  separate `get_v_wind`, `get_upwind_dir`, and `get_wind_elevation`
  accessors. Not breaking: KiteUtils `Settings` syncs `wind_vec`
  from `v_wind`/`upwind_dir`/`upwind_elevation` automatically when
  `use_wind_vec=false` (the default).
- Tethers no longer require a connected winch. Winch-less tethers use
  constant `l0` from segment properties.
- `compression_frac` description clarified: "Compressive/tensile
  stiffness ratio (0-1). 0 = no compression stiffness."
- `init!`, `next_step!`, `update_sys_state!` are no longer exported
  and must be imported from `KiteUtils`.
- `sim!` now requires `y_op` keyword argument when `lin_model` is
  provided (previously obtained from the removed simple lin model).
- `SerializedModel` type parameters tightened for `defaults` and
  `guesses` fields.
- fixed most `JETLS` warnings for improved robustness and performance.
- Package version is now included in `.bin` cache filenames, so
  upgrading the package automatically invalidates stale cached models.
- the script `bin/run_julia` was updated to work also with Julia 1.12.6

### Added
- Route 2 tether auto-generation: `Tether(name; start_point,
  end_point, n_segments)` automatically creates intermediate points
  and segments, evenly spaced between endpoints. YAML format:
  `headers: [name, start_point, end_point, n_segments, ...]`.
- Route 1 tethers auto-detect `start_point_idx` and `end_point_idx`
  from the first/last segment endpoints.
- Comprehensive docstrings on all `Point`, `Group`, `Segment`,
  `Pulley`, `Tether`, `Winch`, and `Transform` struct fields.
- `WeightedRefPoints` exported for weighted reference point support.
- `init!` keyword `reinit_sys` to optionally skip system structure
  reinitialization.
- New tests: "Route 2 auto-generated tether" and "Tether without
  winch" in `test_tether_winch.jl`.
- New test file `test_tether_init.jl` for tether initialization.
- New test file `test_yaml_weighted_ref.jl` for weighted reference
  point YAML loading.
- Airbag pressurized membrane simulation example (`examples/airbag.jl`).
- the script `bin/install`. Use it after installation from git.
- the script `bin/create_sys_image`. Improves time for first run
  by a factor of 3-5.
- the scripts `bin/install_jetls` and `bin/jetls` to install and run
  `JETLS.jl`, a static code checker for Julia.
- Developer documentation improvements (troubleshooting section for
  segfault issues, updated docs to use GLMakie).

### Fixed
- YAML `calculate_derived_properties!` no longer requires `l0` to
  compute `unit_stiffness` from material properties (needed for
  Route 2 tethers).
- YAML `update_yaml_from_sys_struct!` regex updated for the new
  segment format (no `type` column).
- YAML weighted reference point loading fixed (broken deserialization
  of weighted refs).
- Heading calculation uses tangential sphere frame, fixing drift issues
  with the old wind-perpendicular projection.
- Unknown solver string (e.g. `DFBDF` from default KiteUtils settings)
  no longer throws an error — a warning is emitted and the solver
  falls back to `FBDF`.
- README code examples now include the required
  `SymbolicAWEModels.init_module(; force=false)` call so they work
  correctly on a fresh install.
- README pendulum example also calls `set_data_path("data/base")`
  before loading `Settings`.

### Removed
- `SimpleLinModelWithAttributes` struct and `simple_linearize!`.
- `sim_oscillate!` and `sim_turn!` simulation functions.
- `getstate` and `setstate!` functions from `linearize.jl`.
- `upwind_dir` helper function (replaced by `wind_vec`).
- Branch-specific system images: `bin/create_sys_image` and
  `bin/run_julia` no longer embed the git branch name in the `.so`
  filename. A single `kps-image-<julia_major>.so` is used instead.

### Tests
- README pendulum example and README 2-plate kite example are now
  executed in `test/setup_integration.jl`.

## SymbolicAWEModels v0.7.2 2026-03-18

### Added
- `speed_controlled` field on `Winch` — when `true`, tether velocity
  is prescribed externally (`D(tether_vel) = 0`) while length still
  tracks velocity.
- Multi-system `record()` for recording side-by-side SysLog animations
  to video (MP4/GIF/MKV/WebM).
- Makie extension test suite (`test_makie_extension.jl`) covering
  multi-system plot, record, and replay.
- Zenodo metadata (`.zenodo.json`) and `CITATION.cff` for citing the
  package.
- CI: GLMakie tests on Linux via `xvfb-run`, Julia 1.12 test matrix.

### Fixed
- `reposition!()` now uses the analytical `solve_heading_rotation`
  for wind-relative heading, consistent with `reinit!`. Previously
  heading was applied as a relative delta, causing drift.
- `reposition!()` correctly updates PARTICLE_DYNAMICS wings by recalculating
  `R_b_to_w` and `pos_b` from structural points.
- Multi-system `plot()` now passes vector-typed segment colors,
  fixing a crash when `setup_segment_hover_events!` assigned
  `Vector{RGBA}`.
- `init!()` validates that `SystemStructure` uses `VSMWing` type
  before equation generation.
- `sim_reposition!()` passes absolute heading to the transform
  instead of subtracting the current wing heading.
- Typo fixes in README and documentation ("ODE solver" → "ODE
  problem").

### Changed
- `sam_tutorial.jl` example updated: adds WING-type points and uses
  `VSMSettings` with `data_prefix=false`.
- Examples updated to pass `data_prefix=false` to `VSMSettings`.
- 2plate_kite aero geometry TE z-coordinates adjusted.
- `settings.yaml` now includes `sample_freq` field.

## SymbolicAWEModels v0.7.1 2026-02-27

### Added
- `update_sys_struct_from_yaml!()` — update a `SystemStructure` in-place
  from a modified YAML file (point `pos_cad` and segment `l0`).
- `segment_cad_length()` and `autocalc_tether_len()` shared helpers,
  replacing duplicated code in the constructor, `reinit!`, and YAML loader.

### Fixed
- `SystemStructure` constructor auto-calculates `winch.tether_len` from
  all connected tethers (was only using the first).

## SymbolicAWEModels v0.7.0 2026-02-27

### Changed
- BREAKING: Julia version requirement raised from 1.10 to 1.11, 1.12.
- `reinit!()` uses a unified code path for all wing types, calling
  `match_aero_sections_to_structure!` and
  `compute_spatial_group_mapping!` during VSM rebuild.
- `test_bench.jl` refactored from ad-hoc benchmarks into a proper
  `@testset` suite with `setup_bench_sam()` helper.
- Added `[workspace]` configuration in `Project.toml` for docs, examples,
  scripts, and test sub-projects.
- Manifest files renamed to `.default` suffix and gitignored.

### Added
- Asymmetric aero/structural section counts: aerodynamic and structural
  meshes can now have different numbers of sections. When counts differ,
  `match_aero_sections_to_structure!()` rebuilds unrefined
  sections from structural LE/TE positions while `use_prior_polar=true`
  preserves existing refined panel polars. Opt-in via
  `use_prior_polar=true` on the VortexStepMethod wing.
- `identify_wing_segments()` — identifies LE/TE pairs from groups
  (preferred) or via a consecutive-pair heuristic.
- `compute_spatial_group_mapping!()` — maps groups to VSM sections by
  spatial proximity, supporting n_groups != n_aero_sections.
- PARTICLE_DYNAMICS wings can now have groups (used for LE/TE pair identification).
- RIGID_DYNAMICS wings can now have `wing_segments` for structural geometry
  locking.
- YAML loader fallback LE/TE detection in
  `update_aero_yaml_from_struc_yaml!()` when no groups are defined
  (consecutive-pair heuristic with x-coordinate check).
- `test_match_aero_sections.jl` — tests geometry matching and polar
  interpolation for both PARTICLE_DYNAMICS and RIGID_DYNAMICS wings, including
  mismatched section counts.
- Helper scripts: `bin/install` (environment setup, Julia version detection)
  and `bin/run_julia` (launcher with system image support).

## SymbolicAWEModels v0.6.1 2026-02-23

### Fixed
- Disable VSM auto-sorting of sections (`sort_sections=false`) in all
  VortexStepMethod calls. Auto-sorting silently broke the correspondence
  between VSM sections and structural point indices / group mappings.

## SymbolicAWEModels v0.6.0 2026-02-21

### Changed
- Component constructors (`Point`, `Segment`, `Wing`, `Winch`,
  `Transform`) now accept a symbolic `name` (Symbol) as the first
  argument in addition to numeric indices. Numeric `idx` values still
  work. Use e.g. `Point(:kcu, pos, DYNAMIC)`.
- BREAKING: `Segment` constructor takes separate `point_i`, `point_j`
  arguments instead of a `point_idxs` vector.
- BREAKING: Rotation matrix fields renamed from `R_a_b` to `R_a_to_b`
  throughout (e.g. `wing.R_b_w` → `wing.R_b_to_w`).
- BREAKING: `ControlPlotsExt` package extension removed. Visualization is
  now handled entirely by `SymbolicAWEModelsMakieExt`.
- BREAKING: Predefined model factory functions removed
  (`create_ram_sys_struct`, `create_simple_ram_sys_struct`). Build models
  using component constructors or YAML instead.
- BREAKING: Ram air kite and V3 kite models moved to dedicated packages
  ([RamAirKite.jl](https://github.com/OpenSourceAWE/RamAirKite.jl),
  [V3Kite.jl](https://github.com/OpenSourceAWE/V3Kite.jl)).
  Their data directories are removed from this package.
- `src/system_structure.jl` split into modular files under
  `src/system_structure/` (types, core, utilities, transforms, wing,
  named_collection).
- `src/generate_system.jl` split into 13 focused modules under
  `src/generate_system/` (point_eqs, segment_eqs, wing_eqs, group_eqs,
  winch_eqs, pulley_eqs, tether_eqs, scalar_eqs, vsm_eqs, accessors,
  helpers, create_sys).
- Makie extension significantly overhauled with new plotting functions.
- Test suite completely rewritten. The old tests (`test_simulation`,
  `test_linearization`, `test_initialization`, `test_sam`, etc.) tested
  the full assembled kite model as a black box, making failures hard to
  diagnose. The new tests isolate each component with minimal models
  built from constructors, verifying physics against analytical
  solutions:
  - `test_point` — gravity free-fall, damping, quasi-static equilibrium
  - `test_segment` — spring-damper forces, stiffness, drag
  - `test_wing` — RIGID_DYNAMICS and PARTICLE_DYNAMICS wing construction, VSM coupling
  - `test_wing_dynamics` — rigid body torque response, precession,
    angular momentum conservation
  - `test_tether_winch` — reel-out dynamics, Coulomb and viscous
    friction, terminal velocity
  - `test_pulley` — equal-tension constraints, multi-segment pulleys
  - `test_transform` — spherical coordinate positioning
  - `test_quaternion_conversions` — quaternion ↔ rotation matrix
  - `test_quaternion_auto_groups` — auto-generated twist DOFs
  - `test_principal_body_frame` — principal vs body frame separation
  - `test_heading_calculation` — kite heading from tether geometry
  - `test_section_alignment` — VSM section ↔ structural point mapping
  - `test_profile_law` — atmospheric wind profile verification
  - `test_bench` — performance regression tracking
- Complete documentation overhaul with new pages: coordinate_frames,
  vsm_coupling, pipeline, tutorial_julia, tutorial_yaml.
- Data files reorganised: base settings moved to `data/base/`, new
  `data/2plate_kite/` and `data/saddle_form/` model directories added.

### Added
- `NamedCollection` indexing — components support symbolic names
  (e.g. `sys.points[:kcu]`, `sys.segments[:bridle_1]`).
  `SystemStructure` resolves all symbolic references to numeric indices
  automatically via `assign_indices_and_resolve!()`.
- `WingType` enum (`RIGID_DYNAMICS`, `PARTICLE_DYNAMICS`) for explicit wing type
  selection. BREAKING: these names replace the previous `QUATERNION` and
  `REFINE` wing types. Update YAML configs from `type: QUATERNION` /
  `type: REFINE` to `dynamics_type: RIGID_DYNAMICS` / `dynamics_type: PARTICLE_DYNAMICS`,
  and rename the wing `type` field to `dynamics_type`.
  Update any code using the old exported constants. `PARTICLE_DYNAMICS`
  applies per-panel forces directly to structural points for higher
  fidelity aeroelastic coupling.
- `AeroMode` enum (`AERO_NONE`, `AERO_DIRECT`, `AERO_LINEARIZED`) for
  build-time control over aerodynamic computation strategy.
- YAML-based model definition via `load_sys_struct_from_yaml()`,
  `update_yaml_from_sys_struct!()`, and
  `update_aero_yaml_from_struc_yaml!()`.
- PARTICLE_DYNAMICS wing support (`src/vsm_refine.jl`) — structural deformation
  coupled directly to VSM panel geometry with moment-preserving force
  distribution.
- Principal vs body frame separation for RIGID_DYNAMICS wings. Principal
  frame (diagonal inertia) used for Euler equations, body frame (from
  reference points) used for output and VSM coupling.
- Auto-group generation for RIGID_DYNAMICS wings when groups are not
  explicitly provided.
- `record()` for saving simulation replays to MP4.
- `plot_sphere_trajectory`, `plot_body_frame`, `plot_aoa` plotting
  functions.
- `update_segment_forces!`, `set_world_frame_damping`,
  `set_body_frame_damping`, `segment_stretch_stats` utility functions.
- New examples: `hanging_mass`, `catenary_line`, `saddle_form`,
  `coupled_2plate_kite`, `coupled_realtime_visualization`,
  `coupled_linearize`, `coupled_simple_lin_model`,
  `coupled_tether_deflection`, `heading_gate`,
  `cosine_steering_trajectory`, `makie_polar_plots`,
  `static_load_2plate_kite`.
- Benchmark test (`test_bench.jl`) for performance tracking.

### Removed
- `predefined_structures.jl` and factory functions
  (`create_ram_sys_struct`, `create_simple_ram_sys_struct`,
  `create_tether_sys_struct`, `copy_to_simple!`).
- Ram air kite data files, LEI kite directory, `data/kite.obj`.
- Old examples: `ram_air_kite`, `lin_ram_model`, `simple_lin_model`,
  `lin_simple_tuned_model`, `simple_tuned_model`,
  `realtime_visualization`, `reposition`, `tether_props`.
- `SymbolicAWEModelsControlPlotsExt` package extension.
- `src/precompile.jl`.

## SymbolicAWEModels v0.5.0 2025-08-25
### Removed
- BREAKING: the Winch struct doesn't have a model field anymore. Instead, all equations are symbolic, and the WinchModels dependency is removed.
### Added
- The function `calc_steady_torque` calculates the torque that will result in zero acceleration.

## SymbolicAWEModels v0.4.2 2025-08-24
### Fixed
- Don't write protect manifest

## SymbolicAWEModels v0.4.1 2025-08-13
### Fixed
- Update Artifacts.toml.default

## SymbolicAWEModels v0.4.0 2025-08-13
### Added
- Structs with attributes for better serialization and code structure (`SimpleLinModelWithAttributes`, `ProbWithAttributes`, `LinProbWithAttributes`, `ControlFuncWithAttributes`).
- `plot_force` option to the plot recipe.
- `model_management.jl` file to better organize the code.
### Changed
- BREAKING: `init_module` function to simplify project setup, replacing `install_examples`, `copy_examples`, `copy_bin` and `copy_model_settings`.
- Major refactoring of the `SymbolicAWEModel` and its initialization process. The `SerializedModel` struct is now much simpler and more robust.
- The `run_julia` script is now much more powerful, with argument parsing for `--copy-manifest` and `--precompile`.
- The precompilation process now uses artifacts instead of downloading files directly.
### Fixed
- URLs in `Artifacts.toml.default`.
- Cross-correlation analysis in tests.
### Removed
- `data/kite.obj` file.
- `copy_examples`, `copy_bin`, `copy_model_settings`, `install_examples` functions.

## SymbolicAWEModels v0.3.3 2025-08-07
### Fixed
- Fix non-persistent state bug with `calc_tether_props`

## SymbolicAWEModels v0.3.2 2025-08-07
### Fixed
- Fix documentation for sim_oscillate!

## SymbolicAWEModels v0.3.1 2025-08-06
### Fixed
- Fix examples and menu

## SymbolicAWEModels v0.3.0 2025-08-06
### Changed
- Breaking: sim!, sim_oscillate! and sim_turn! return a tuple (sl, lin_sl) instead of just a sl
### Fixed
- Restrict LinearSolve version to `<3.25.0`
- Fixed `linearize!(sam)` to get updated when the state gets updated
### Added
- Added `lin_simple_tuned_model.jl` example

## SymbolicAWEModels v0.2.1 2025-08-01
### Fixed
- Import Pkg

## SymbolicAWEModels v0.2.0 2025-08-01
### Added
- Adds simple model and tether model
- Adds `copy_to_simple!` function, which copies the ram model state to the simple model state, uses the tether model to find the equivalent 1-segment spring properties of the tether
- Adds open-loop sim functions `sim!`, `sim_oscillate!`, `sim_turn!`
- Adds plotting function `plot(sys_struct::SystemStructure, sys_log::SysLog)`
- Adds documentation
- Adds new updated tests: test/test_sam.jl
### Fixed
- Fixes documentation
- Fixes the bug where the kite could not have negative position
### Changed
- Improved precompilation
- Breaking: `Segment` constructor has different arguments
### Removed
- Removed `.bin` files from git, will be added as release artifacts

## SymbolicAWEModels v0.1.3 2025-07-18
### Changed
- Add interface keyword arguments to `init!`

## SymbolicAWEModels v0.1.2 2025-07-13
### Changed
- Update VortexStepMethod.jl

## SymbolicAWEModels v0.1.1 2025-07-13
### Added
- Added a simple linearized model
### Changed
- Improved the reinitialization using scalar settings values
- Update KiteUtils and AtmosphericModels

## SymbolicAWEModels v0.1.0 2025-07-03
- Moved the SymbolicAWEModel from KiteModels.jl to SymbolicAWEModels.jl
