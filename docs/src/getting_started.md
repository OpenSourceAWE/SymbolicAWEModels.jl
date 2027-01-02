```@meta
CurrentModule = SymbolicAWEModels
```

# Getting started

Install Julia 1.13 or later with [juliaup](https://github.com/JuliaLang/juliaup).

## In a project of your own

```bash
mkdir my_kite_project && cd my_kite_project
julia --project=.
```

```julia
using Pkg
pkg"add SymbolicAWEModels"
using SymbolicAWEModels
init_module()
include("examples/menu.jl")
```

[`init_module`](@ref) copies the data and the examples into the folder and adds the packages that the examples use. A file that is already there is kept.

Plots come from SymAWECasADi's extension on MakieControlPlots, loaded with a backend of Makie:

```julia
using GLMakie, MakieControlPlots
```

## In a clone

```bash
git clone https://github.com/OpenSourceAWE/SymbolicAWEModels.jl
cd SymbolicAWEModels.jl
./bin/install
./bin/run_julia
```

`menu()` then lists the examples. The [developer guide](developers.md) has the rest.
