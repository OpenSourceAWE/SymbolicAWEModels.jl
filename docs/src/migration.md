```@meta
CurrentModule = SymbolicAWEModels
```

# Coming from version 0.21

Up to version 0.21 this package generated and compiled the equations of each kite with ModelingToolkit. They are now calculated by [SymAWECasADi](https://github.com/1-Bart-1/symawe-casadi), whose functions are used under their own names. Authoring files and KiteGeometry rows stay as they are; the code that runs a model changes.

```julia
# 0.21
sys, transforms = load_authoring("structure.yaml"; set)
sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
init!(sam)
for _ in 1:100
    next_step!(sam; set_values=[-20.0])
end

# now
system = build_system("system.yaml")
model = Model(system; vortex=VortexSettings(system))
model.system.winches["winch"].torque = -20.0
start!(model)
for _ in 1:100
    step!(model)
end
```

[`simulate!`](@ref) flies all steps in one call, as `sim!` did. Like `sim!`, it adds the torques it is given to those that hold the winches.

## Names

| Up to 0.21 | Now |
|---|---|
| `SymbolicAWEModel(set, sys; transforms, vsm_set)` | `Model(build_system(...); vortex=VortexSettings(system))` |
| `load_authoring` and `SymbolicAWEModel` | [`build_system`](@ref) with the path of the project file |
| `init!`, `next_step!` | [`start!`](@ref), [`step!`](@ref) |
| `sim!`, `sim_reposition!` | [`simulate!`](@ref) |
| `reposition!` | [`reposition`](@ref) |
| `find_equilibrium!`, `find_steady_state!`, `linearize!` | [`find_equilibrium`](@ref), [`find_steady_state`](@ref), [`linearize`](@ref) |
| `sam.points[:kite].pos_w`, `run_value` | [`evaluate`](@ref), [`part`](@ref) |
| `sam.segments[:a].unit_stiffness = 5e4`, `set_run_value!` | `model.system.segments["a"].unit_stiffness = 5e4` |
| `winch_force`, `tether_length`, `unstretched_length` | `evaluate(model, x, nothing, "winch_force")`, `"stretched_length"`, `"x.tether_len"` |
| `calc_steady_torque` | the field `"holding_torque"` of [`evaluate`](@ref) |
| `Logger`, `log!`, `SysState(sam)` | [`keep_log!`](@ref), [`save_log`](@ref), [`load_log`](@ref); `keep_log!(model, SysLog)` with KiteUtils loaded |
| `save_log(logger, sys, name)` | `syslog.metadata["topology"] = KiteGeometry.to_json(definition)`, then `save_log(path, syslog)` |
| `update_from_sysstate!` | `start!(model, x)` |
| `TimoshenkoTubeModel`, `ElasticTubeModel` | `TubeModel{:timoshenko}`, `TubeModel{:elastic}` |
| `ForceLaws`, `StrainEnergy` | `TubeModel{:timoshenko}`, `TubeModel{:timoshenko_energy}` |
| `TubeRigidityLaw`, `tube_linear_rigidities` | [`TubeLaw`](@ref), [`tube_rigidities`](@ref) |
| `AeroDirect()`, `AeroLinearized()`, `ContinuousAero()`, `AeroPressure()`, `AeroPlate()`, `AeroNone()` | `aero_mode` of a [`WingModel`](@ref): `"direct"`, `"linearized"`, `"continuous"`, `"pressure"`, `"plate"`, `"none"` |
| `TorqueWinch`, `CascadedLengthWinch` | `dynamics` of a [`WinchModel`](@ref): `(; model="TorqueWinch")`, `(; model="CascadedLengthWinch")` |
| `plot(sam)`, `plot(sam, log)`, `record`, `plot_aoa` | `plot_geometry`, `plot_flight`, `record_flight`, `plot_wing` |

## What is gone

- **Winch models of your own in Julia.** `AbstractWinchModel` and `register_winch_dynamics!` are gone. The two built-in winches stay, and a law compiled from CasADi can be loaded with [`load_laws`](@ref). The same holds for aerodynamic models of your own.
- **Backends and the model cache.** `MonolithBackend`, `KernelBackend` and `remake` have nothing to choose between, and the `model_*.bin` files can be deleted.
- **The interface of KiteUtils.** `init!` and `next_step!` of KiteUtils have no method for a [`Model`](@ref), which is not an `AbstractKiteModel`.
- **The search path for data.** Files are named by their own path, and a project file names the others beside it, so `set_data_path` has no effect on [`build_system`](@ref).

## What to check

- **A wing without an `aero_mode`** is now `continuous`. It was `AeroDirect` for a wing of points and `AeroLinearized` for a rigid one: name the mode to keep it.
- **`using KiteUtils`** beside this package makes `save_log` and `load_log` ambiguous, since both export them. Import the names you need: `using KiteUtils: Settings`.
- **The stations of a wing** must be listed from +y to -y.
- **The solvers differ**, for the motion and for the circulation, so a flight does not repeat to the last digit. A tolerance of 0.01, which earlier settings files have, is loose for the new one: on the 2-plate kite it puts the winch force 0.4 % off after 5 s, where 1e-4 is within 0.001 %. symawe-casadi lists [how the two compare](https://github.com/1-Bart-1/symawe-casadi/blob/main/docs/features.md).
