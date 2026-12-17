```@meta
CurrentModule = SymbolicAWEModels
```

# Examples

## Visualization with GLMakie

SymbolicAWEModels provides plotting functionality through a package extension.
It loads once both a Makie backend and `MakieControlPlots` are available:

```julia
using SymbolicAWEModels
import GLMakie
using MakieControlPlots  # together these load the plotting extension
```

**3D system structure** — interactive visualization with clickable segments:
```julia
plot(sam)
```

![2-plate kite structure](assets/2plate_kite_structure.png)

**Time-series data** — multi-panel plots of simulation results:
```julia
log = sim!(sam, set_values)
plot(sam, log; plot_default=true)
```

**Interactive replay** — scrub through a simulation with playback controls:
```julia
save_log(logger, "my_run")
syslog = load_log("my_run")
replay(syslog, sam)
```

**Record to video** — save a simulation as an MP4 file:
```julia
record(syslog, sam, "simulation.mp4"; framerate=30)
```

**Static or vector figure** — draw into an `Axis3` with CairoMakie and save a
PDF; see [Static and vector figures](@ref).

See the [Functions](exported_functions.md) page for plotting keyword arguments.

## Getting examples

**Registry users** — copy examples and data to your project:
```julia
using SymbolicAWEModels
import GLMakie
using MakieControlPlots
SymbolicAWEModels.copy_data()
SymbolicAWEModels.copy_examples()
include("examples/menu.jl")  # Interactive menu
```

**Cloned repository** — start Julia with the examples project:
```bash
julia --project=examples
```
```julia
using Pkg; pkg"dev ."  # First time only
include("examples/menu.jl")
```

## Structural examples

These examples demonstrate the building blocks without aerodynamics:

| Example | Description |
|---------|-------------|
| `hanging_mass.jl` | Simplest possible system: a mass on a spring |
| `catenary_line.jl` | Multi-segment tether hanging under gravity |
| `pulley.jl` | Pulley system with winch control |
| `saddle_form.jl` | Complex mesh demonstrating 3D structures |
| `airbag.jl` | Pressurized square membrane inflating under internal gauge pressure |
| `inflated_beam_fit.jl` | Fits a nonlinear bending law for a pressurised tube and validates the body/[`ElasticTubeModel`](@ref) chain as a cantilever |
| `tube_formulations.jl` | Compares the force-law and strain-energy tube formulations on an inflated cantilever against Breukels' measured curve ([Tube formulations](tube_formulations.md)) |
| `custom_tape_winch.jl` | Plugging in a custom [`AbstractWinchModel`](@ref) |

## Coupled examples

These examples combine structural dynamics with aerodynamics. See the
[architecture](pipeline.md) page for how models are built and run.

### [2-Plate Kite](@id plate-kite-2)

This example loads the 2-plate kite from YAML geometry and runs a coupled
aerodynamic-structural simulation with a steering ramp:

```julia
using SymbolicAWEModels, VortexStepMethod
using KiteUtils: init!, next_step!, update_sys_state!

set_data_path("data/2plate_kite")

struc_yaml = joinpath(get_data_path(), "rigid_structural_geometry.yaml")

# Load settings and VSM configuration
set = Settings("system.yaml")
vsm_set = VortexStepMethod.VSMSettings(
    project_file("vsm_settings"); data_prefix=false)

# Load the system definition from YAML
sys, transforms = load_authoring(struc_yaml;
    name="2plate_kite", set)

sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
init!(sam)

# Run with a steering ramp
for step in 1:600
    t = step * (10.0 / 600)
    ramp = clamp(t / 2.0, 0.0, 1.0)
    for (name, sign) in ((:kcu_steering_left, -1), (:kcu_steering_right, 1))
        rest_length = run_value(sam, :segments, name, :rest_length)
        set_run_value!(sam, :segments, name, :rest_length, rest_length + sign * 0.1 * ramp)
    end
    next_step!(sam; dt=10.0/600, vsm_interval=1)
end
```

![2-plate kite structure](assets/2plate_kite_structure.png)

See `coupled_2plate_kite.jl` for the full example with logging and replay.

### Other coupled examples

| Example | Description |
|---------|-------------|
| `coupled_2plate_kite_linear_vsm.jl` | The same kite with [`AeroLinearized`](@ref) aerodynamics |
| `coupled_tether_deflection.jl` | Tether deflection under aerodynamic load |
| `coupled_linearize.jl` | State-space linearization of a coupled model |
| `flutter_boundary.jl` | Sweeps the wind speed on a beam wing and finds where it flutters, from eigenvalues and in time ([Predicting flutter](@ref)) |
| `cosine_steering_trajectory.jl` | Prescribed cosine steering input |
| `heading_gate.jl` | Heading tracking through a gate |
| `vsm_linearization.jl` | Plots the VSM linearisation tangents around the operating point |
| `sam_tutorial.jl` | Step-by-step model build, mirroring the Julia tutorial |

### External kite models

Full kite models with bridle systems, detailed aerodynamics, and validation
have been moved to dedicated packages:

- **[RamAirKite.jl](https://github.com/OpenSourceAWE/RamAirKite.jl)** —
  Ram air kite with 4-tether steering and deformable wing sections
- **[V3Kite.jl](https://github.com/OpenSourceAWE/V3Kite.jl)** —
  TU Delft V3 leading-edge-inflatable kite (YAML-based)

## Real-time visualization

To watch a simulation live, call `plot(sam)` once to build the scene
and then `plot!(sam)` inside the loop. `plot!` pushes new positions
into the existing Makie observables rather than rebuilding the scene, so the
cost per frame is a redraw, not a re-plot:

```julia
plot(sam)
dt = 0.05
for _ in 1:500
    t_start = time()
    next_step!(sam; dt)
    plot!(sam)
    sleep(max(0, dt - (time() - t_start)))
end
```

Update only every few steps if the physics runs faster than the display. To
review a finished run instead, log it and use `replay` (see
`coupled_2plate_kite.jl`).
