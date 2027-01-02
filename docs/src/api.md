```@meta
CurrentModule = SymbolicAWEModels
```

# Functions and types

## Building a system

```@docs
SymbolicAWEModels
system_definition
build_system
init_module
```

## Columns of the rows

```@docs
PointModel
SegmentSpring
StationModel
PulleyModel
TetherModel
WinchModel
WingModel
BodyModel
TubeModel
KiteGeometry.wing_spec(::WingModel)
```

## Flying

These are the functions and types of SymAWECasADi, which `using SymbolicAWEModels` brings along.

```@autodocs
Modules = [SymAWECasADi]
Private = false
```

## Internals

```@autodocs
Modules = [SymbolicAWEModels]
Public = false
Filter = item -> item !== SymbolicAWEModels
```
