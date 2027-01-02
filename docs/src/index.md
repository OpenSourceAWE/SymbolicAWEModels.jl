```@meta
CurrentModule = SymbolicAWEModels
```

# SymbolicAWEModels.jl

[SymbolicAWEModels.jl](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl) builds and flies kites and other airborne wind energy systems: lines, tethers, winches, pulleys, rigid bodies, inflated tubes and wings.

Two packages do most of the work. A system is described with the rows or the files of [KiteGeometry.jl](https://github.com/OpenSourceAWE/KiteGeometry.jl), and its motion is calculated by [SymAWECasADi](https://github.com/1-Bart-1/symawe-casadi), a compiled library. This package turns the one into the other, and hands on every function of the second.

```mermaid
flowchart LR
    rows["rows in Julia"]
    files["a YAML file,<br/>named in a project file"]
    system["System"]
    model["Model"]
    states["states of a flight"]
    rows -->|"system_definition, build_system"| system
    files -->|"build_system"| system
    system -->|"Model"| model
    model -->|"simulate!"| states
```

Nothing is compiled per kite, so there is no long first run and no model cache.

## A pendulum

```julia
using SymbolicAWEModels
using KiteUtils: Settings
using KiteGeometry: Point, line_segment

data = joinpath(pkgdir(SymbolicAWEModels), "data", "base")
set = Settings(joinpath(data, "system.yaml"))

points = [Point(; name=:anchor, pos_ENU=[0, 0, 0], fixed=true),
          Point(; name=:mass, pos_ENU=[17, 0, -47], extra_mass=1.0)]
segments = [line_segment(:line, (:anchor, :mass), set; diameter=0.004,
                         unit_stiffness=614600.0,
                         model=SegmentSpring(; unit_damping=473.0))]
definition = system_definition("pendulum", set; points, segments)

model = Model(build_system(definition, joinpath(data, "settings.yaml")))
states = simulate!(model, nothing, nothing, zeros(0, 100), 0.05)
```

## Where to go next

- [Getting started](getting_started.md): install the package and run the examples.
- [Building a system using Julia](tutorial_julia.md) or [using YAML](tutorial_yaml.md).
- [Coming from version 0.21](migration.md): what replaces each function of the earlier versions.
- [Functions and types](api.md).

## Related packages

- [V3Kite.jl](https://github.com/OpenSourceAWE/V3Kite.jl): the V3 kite of TU Delft
- [RamAirKite.jl](https://github.com/OpenSourceAWE/RamAirKite.jl): a ram air kite
- [KiteUtils.jl](https://github.com/OpenSourceAWE/KiteUtils.jl): settings and logs
- [VortexStepMethod.jl](https://github.com/OpenSourceAWE/VortexStepMethod.jl): the aerodynamic method
- [KiteModels.jl](https://github.com/OpenSourceAWE/KiteModels.jl): predefined kite models
- [KiteControllers.jl](https://github.com/OpenSourceAWE/KiteControllers.jl): controllers

The winches and tethers are described in the [publications of Uwe Fechner](https://research.tudelft.nl/en/publications/?search=Fechner+wind&pageSize=50&ordering=rating&descending=true).

Questions are welcome as an [issue](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/issues/new) or a [discussion](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/discussions/new/choose).

Authors: Bart van de Lint, Uwe Fechner, Jelle Poland
