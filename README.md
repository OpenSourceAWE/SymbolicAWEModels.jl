# SymbolicAWEModels

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://OpenSourceAWE.github.io/SymbolicAWEModels.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://OpenSourceAWE.github.io/SymbolicAWEModels.jl/dev)
[![CI](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/OpenSourceAWE/SymbolicAWEModels.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/OpenSourceAWE/SymbolicAWEModels.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.19092013-blue.svg?logo=doi)](https://doi.org/10.5281/zenodo.19092013)

## Overview

**SymbolicAWEModels.jl** builds and flies kites and other **Airborne Wind Energy** (AWE) systems: lines, tethers, winches, pulleys, rigid bodies, inflated tubes and wings.

A system is described with the rows or the YAML files of [KiteGeometry.jl](https://github.com/OpenSourceAWE/KiteGeometry.jl), and its motion is calculated by [SymAWECasADi](https://github.com/1-Bart-1/symawe-casadi), a compiled library whose functions this package hands on. Nothing is compiled per kite, so there is no long first run.

Coming from version 0.21 or earlier? See [what replaces each function](https://OpenSourceAWE.github.io/SymbolicAWEModels.jl/dev/migration/).

---

## Quick Start

Install Julia 1.13 or later with [juliaup](https://github.com/JuliaLang/juliaup), then in a folder of your own:

```julia
using Pkg
pkg"add SymbolicAWEModels"
using SymbolicAWEModels
init_module()
```

This copies the data and the examples, and adds the packages that the examples use.

### Minimal example: a pendulum

```julia
using SymbolicAWEModels, GLMakie, MakieControlPlots
using KiteGeometry: KiteGeometry, line_segment
using KiteUtils: Settings

set = Settings(abspath("data/base/system.yaml"))
points = [KiteGeometry.Point(; name=:anchor, pos_ENU=[0, 0, 0], fixed=true),
          KiteGeometry.Point(; name=:mass, pos_ENU=[17, 0, -47], extra_mass=1.0)]
segments = [line_segment(:line, (:anchor, :mass), set; diameter=0.004,
                         unit_stiffness=614600.0,
                         model=SegmentSpring(; unit_damping=473.0))]
definition = system_definition("pendulum", set; points, segments)

model = Model(build_system(definition, "data/base/settings.yaml"))
states = simulate!(model, nothing, nothing, zeros(0, 500), 0.05)
replay(model, states)
```

### 2-Plate Kite example

A kite whose rows are in a YAML file, with its aerodynamics:

```julia
using SymbolicAWEModels, GLMakie, MakieControlPlots

system = build_system("data/2plate_kite/system.yaml")
system.winches["main_winch"].brake = true
model = Model(system; vortex=VortexSettings(system))
states = simulate!(model, nothing, nothing, zeros(1, 200), 0.05)
replay(model, states)
```

`include("examples/menu.jl")` lists the other examples. The [documentation](https://OpenSourceAWE.github.io/SymbolicAWEModels.jl/dev) explains each step.

---

## Kite Models

- **[RamAirKite.jl](https://github.com/OpenSourceAWE/RamAirKite.jl)**: a ram air kite with four tethers and deformable wing sections
- **[V3Kite.jl](https://github.com/OpenSourceAWE/V3Kite.jl)**: the leading-edge-inflatable V3 kite of TU Delft

---

## Ecosystem

- [KiteGeometry.jl](https://github.com/OpenSourceAWE/KiteGeometry.jl): the geometry of a kite
- [KiteUtils.jl](https://github.com/OpenSourceAWE/KiteUtils.jl): settings and logs
- [VortexStepMethod.jl](https://github.com/OpenSourceAWE/VortexStepMethod.jl): the aerodynamic method
- [KiteModels.jl](https://github.com/OpenSourceAWE/KiteModels.jl): predefined kite models
- [KiteControllers.jl](https://github.com/OpenSourceAWE/KiteControllers.jl): controllers
- [Research Fechner](https://research.tudelft.nl/en/publications/?search=Fechner+wind&pageSize=50&ordering=rating&descending=true): the scientific background of winches and tethers

---

## Questions?

- Submit an [issue](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/issues/new)
- Start a [discussion](https://github.com/OpenSourceAWE/SymbolicAWEModels.jl/discussions/new/choose)
- Ask on [Julia Discourse](https://discourse.julialang.org/)
- Email Bart van de Lint: [bart@vandelint.net](mailto:bart@vandelint.net)

**Authors:**
Bart van de Lint ([bart@vandelint.net](mailto:bart@vandelint.net))
Uwe Fechner ([uwe.fechner.msc@gmail.com](mailto:uwe.fechner.msc@gmail.com))
Jelle Poland

---

## License

This project is licensed under the [LGPL-3.0 License](LICENSE).

---

## Citing SymbolicAWEModels

If you use SymbolicAWEModels in your research, please cite this repository:

```bibtex
@misc{SymbolicAWEModels,
  author = {Bart van de Lint, Uwe Fechner, Jelle Poland},
  title = {{SymbolicAWEModels}: Symbolic airborne wind energy system models},
  year = {2025},
  publisher = {GitHub},
  journal = {GitHub repository},
  howpublished = {\url{[https://github.com/OpenSourceAWE/SymbolicAWEModels.jl]}},
}
```

## Copyright Notice

Technische Universiteit Delft hereby disclaims all copyright interest in the package "SymbolicAWEModels.jl" (symbolic models for airborne wind energy systems) written by the Author(s).

Prof.dr. H.G.C. (Henri) Werij, Dean of Aerospace Engineering, Technische Universiteit Delft.

See copyright notices in the source files and the list of authors in [AUTHORS.md](AUTHORS.md).
