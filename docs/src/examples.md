```@meta
CurrentModule = SymbolicAWEModels
```

# Examples

The scripts in `examples/` build their systems here. [`init_module`](@ref) copies them into your project, and `examples/menu.jl` lists them.

| Example | What it shows |
|---|---|
| `sam_tutorial.jl` | a tether, a winch, a pulley and a rigid wing, each from rows |
| `saddle_form.jl` | a net of springs, its rows read from a file of another format |
| `coupled_2plate_kite.jl` | a kite from its authoring file, steered into a turn |

The `examples/` of [symawe-casadi](https://github.com/1-Bart-1/symawe-casadi/tree/main/examples) show what can be done with a [`Model`](@ref): linearization, a flight along a path, inflated tubes, and laws of your own.

## Plots

With `GLMakie` and `MakieControlPlots` loaded:

| To see | Call |
|---|---|
| a system or a state in three dimensions | `plot_geometry(system)`, `plot_geometry(model, x)` |
| a path and outputs over time | `plot_flight(model, states)` |
| a flight with a slider | `replay(model, states)` |
| a flight as a film | `record_flight("flight.mp4", model, states)` |
| the flow along the span | `plot_wing(model, x)` |

For a figure in a paper, load `CairoMakie` instead of `GLMakie` and save it as a PDF.
