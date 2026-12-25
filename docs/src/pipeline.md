```@meta
CurrentModule = SymbolicAWEModels
```

# Architecture

A [`SymbolicAWEModel`](@ref) is one run of one kite system. This page shows what the
model holds, how it is built and cached, what one time step does, where the two
backends part ways and how a value of the run is read and set. Every box in the
diagrams links to the docstring of the type or function it stands for.

## The parts of a model

```mermaid
flowchart LR
    sam["SymbolicAWEModel"]
    subgraph definition_part["Definition"]
        definition["definition :: SystemDefinition"]
        transforms["transforms :: Rows{Transform}"]
        definition ~~~ transforms
    end
    subgraph aero_part["Aerodynamics, one per wing"]
        aero["aero[wing_idx] :: AbstractAeroModel"]
        engine["engine :: VSMEngine"]
        vsm["vsm_aero, vsm_wing, vsm_solver"]
        aero --> engine --> vsm
    end
    subgraph state_part["State"]
        sysstate["sysstate :: SysState"]
        integrator["integrator :: ODEIntegrator"]
        sysstate ~~~ integrator
    end
    subgraph compiled_part["Compiled model"]
        serialized["serialized_model :: SerializedModel"]
        prob["prob :: ProbWithAttributes"]
        serialized --> prob
    end
    sam --> definition_part
    sam --> aero_part
    sam --> state_part
    sam --> compiled_part

    classDef kitegeometry fill:#dbeafe,stroke:#1d4ed8
    classDef kiteutils fill:#dcfce7,stroke:#15803d
    classDef vortexstep fill:#fef3c7,stroke:#b45309
    classDef sam fill:#f3e8ff,stroke:#7e22ce
    classDef scimlbase fill:#f1f5f9,stroke:#475569
    class definition,transforms kitegeometry
    class sysstate kiteutils
    class vsm vortexstep
    class sam,aero,engine,serialized,prob sam
    class integrator scimlbase

    click sam "../exported_types/#SymbolicAWEModels.SymbolicAWEModel"
    click definition "https://OpenSourceAWE.github.io/KiteGeometry.jl/dev/structure/#KiteGeometry.SystemDefinition"
    click transforms "https://OpenSourceAWE.github.io/KiteGeometry.jl/dev/structure/#KiteGeometry.Transform"
    click aero "../exported_types/#SymbolicAWEModels.AbstractAeroModel"
    click engine "../exported_types/#SymbolicAWEModels.VSMEngine"
    click vsm "https://OpenSourceAWE.github.io/VortexStepMethod.jl/dev/types/#VortexStepMethod.BodyAerodynamics"
    click sysstate "../exported_types/#KiteUtils.SysState"
    click serialized "../private_functions/#SymbolicAWEModels.SerializedModel"
    click prob "../private_functions/#SymbolicAWEModels.ProbWithAttributes"
```

The colour says which package a type comes from: blue KiteGeometry, green KiteUtils,
yellow VortexStepMethod, purple SymbolicAWEModels, grey OrdinaryDiffEq.

| Part | Field | What it owns | A run writes it? |
|------|-------|--------------|------------------|
| Definition | `definition`, `transforms` | the authored rows and the transforms that place them | never; [`place!`](@ref) places the model again |
| Aerodynamics | `aero[wing_idx]` | the wing's aero mode; a VSM mode also its [`VSMEngine`](@ref) | each aerodynamic refresh |
| State | `sysstate`, `integrator` | the logged state and the ODE integrator with its parameters | every step |
| Compiled model | `serialized_model` | the compiled problem and its generated getters and setters | never; [`init!`](@ref) builds or loads it |

A wing's VortexStepMethod objects live in its aero mode: `sam.aero[wing_idx].engine`
holds the `BodyAerodynamics`, the `Wing` and the `Solver`. [`AeroNone`](@ref) and
[`AeroPlate`](@ref) have no engine. The definition holds no VSM object or setting.

The model copies the definition it is built on. A run never writes that copy, and
never the caller's definition. Only [`place!`](@ref) on the model, called by hand,
places the model's own rows again. Before [`init!`](@ref) you may also write a row
yourself, which the compiled parameters take as their default.

## From a description to a run

```mermaid
flowchart TD
    yaml["YAML file"] -->|"load_authoring"| placed
    rows["Point, Segment, Wing, ... rows"] -->|"system_definition"| placed
    placed["placed SystemDefinition + transforms"] -->|"SymbolicAWEModel(set, sys)"| model
    model["model: VSM engines built, SysState at the placed pose"] -->|"init!"| name
    name["get_model_name"] --> cached{"matching bin on disk?"}
    cached -->|"yes"| load["load_serialized_model!"]
    cached -->|"no"| create["create_sys!"] --> build["build_prob!"] --> write["serialize the SerializedModel to the bin"]
    load --> reinit
    write --> reinit
    reinit["reinit!: new integrator, SysState, first aero refresh, validate_run"] --> run["run: next_step!, sim!"]

    click placed "../exported_types/#SymbolicAWEModels.system_definition-Tuple{AbstractString, Any}"
    click rows "../exported_types/#SymbolicAWEModels.system_definition-Tuple{AbstractString, Any}"
    click yaml "https://OpenSourceAWE.github.io/KiteGeometry.jl/dev/structure/#KiteGeometry.load_authoring"
    click model "../exported_types/#SymbolicAWEModels.SymbolicAWEModel"
    click name "../private_functions/#SymbolicAWEModels.get_model_name"
    click load "../private_functions/#SymbolicAWEModels.load_serialized_model!"
    click create "../private_functions/#SymbolicAWEModels.create_sys!"
    click build "../private_functions/#SymbolicAWEModels.build_prob!"
    click write "../private_functions/#SymbolicAWEModels.SerializedModel"
    click reinit "../private_functions/#SymbolicAWEModels.reinit!"
    click run "../exported_functions/#KiteUtils.next_step!"
```

Building the model compiles nothing. It builds each wing's aero mode and VSM engine,
sizes a `SysState` for the system and starts the run at the placed pose
([`start_run!`](@ref)). [`init!`](@ref) compiles. On the [`MonolithBackend`](@ref),
`create_sys!` writes the equations with ModelingToolkit and `build_prob!` runs
`mtkcompile` and builds the `ODEProblem` with its getters.

[`init!`](@ref) writes one file, the bin
`model_v<version>_jl<julia>_<name>_<key>.bin` in `KiteUtils.get_data_path()`.
Its name carries the package and Julia version, the system's name and the model's
key ([`model_key`](@ref)), and a bin loads only when the key it holds matches the
run's. The key covers every input the model is compiled from: the definition and
transforms, the aero modes with their engines, the air constants of the settings, the
wind mode, the backend and the Jacobian options. It also covers the code that writes and
compiles the equations and that saves and loads the file, here and in the kite packages they call, as loaded in the session
([`code_key`](@ref)). An edited equation therefore compiles again, while an edit to a
comment, a docstring, the stepping, or an aero mode or backend the model does not use
does not. Numbers the run hands a built model,
its parameters and initial state, count by type and size only, so a model is reused
across runs that differ in them. A bin is also refused when a callable parameter of
the run, a polar or the wind profile, has another type than the one compiled in.

| In the bin (`SerializedModel`) | Not in the bin, built again in each session |
|--------------------------------|------------------------|
| the model's key and the type of each callable it was compiled for | the definition and transforms (the model's copy) |
| the symbolic system, its defaults, inputs and outputs | each wing's aero mode and VSM engine |
| the `ODEProblem` and its generated getters, setters and the readers that take a run's values into it, never a run's values | the `SysState` |
| the linearization problem, where built | the integrator, by [`reinit!`](@ref) |

Delete the bin or call `init!(sam; remake=true)` to compile again. A model with a
custom aero or winch component compiles on every `init!`, since the key does not
cover its equations.

## One time step

```mermaid
flowchart TD
    call["next_step!(sam; set_values, dt)"] --> controls["prob.set_set_values: winch set values into the integrator"]
    controls --> sync["sync_params!: run values the equations read as parameters"]
    sync --> step["OrdinaryDiffEqCore.step!(integrator, dt)"]
    step --> state["update_run_state!: integrator state into the SysState"]
    state --> due{"aero refresh due?"}
    due -->|"yes"| refresh["refresh_aero!: each wing's aero mode solves VSM"]
    refresh --> aerosync["sync_aero_params!: the new aero values into the integrator"]
    due -->|"no"| done["done"]
    aerosync --> done

    click call "../exported_functions/#KiteUtils.next_step!"
    click controls "../private_functions/#SymbolicAWEModels.ProbWithAttributes"
    click sync "../private_functions/#SymbolicAWEModels.sync_params!"
    click state "../private_definition/#SymbolicAWEModels.update_run_state!"
    click refresh "../private_functions/#SymbolicAWEModels.refresh_aero!"
    click aerosync "../private_functions/#SymbolicAWEModels.sync_aero_params!"
```

The aerodynamics are refreshed after the step, every `vsm_interval` steps (one by
default) where a wing has a VSM aero mode, so the forces of step `n` act in step `n + 1`. What a refresh computes depends on the aero mode: [`AeroDirect`](@ref) solves
VSM and freezes the forces, [`AeroLinearized`](@ref) also takes their Jacobian,
[`ContinuousAero`](@ref) and [`AeroPressure`](@ref) freeze the induced velocity or
the pressure pattern the right-hand side reads. [`AeroPlate`](@ref) computes its
forces inside the right-hand side and needs no refresh.

One step writes: the integrator's state, time and parameters, every `SysState` column
through `update_run_state!`, each refreshed aero mode's outputs and VSM circulation,
and the model's counters `t_0`, `iter`, `t_step` and `t_vsm`. It never writes the
definition.

## The two backends

```mermaid
flowchart TD
    shared["shared: SymbolicAWEModel, definition, aero modes, SysState, component physics, next_step!, run_value"]
    shared -->|"init!"| choice{"sam.backend"}
    choice -->|"MonolithBackend"| mono["create_sys!: one flat ModelingToolkit system"]
    mono --> mtk["build_prob!: mtkcompile, one generated right-hand side"]
    choice -->|"KernelBackend"| kernel["init_backend!: one compiled kernel per component type"]
    kernel --> rhs["build_prob!: assemble, KernelRHS, analytic sparse Jacobian"]
    mtk --> problem["ProbWithAttributes, serialized to the bin"]
    rhs --> problem

    click shared "../exported_types/#SymbolicAWEModels.SymbolicAWEModel"
    click choice "../exported_types/#SymbolicAWEModels.ModelBackend"
    click mono "../exported_types/#SymbolicAWEModels.MonolithBackend"
    click mtk "../private_functions/#SymbolicAWEModels.build_prob!"
    click kernel "../exported_types/#SymbolicAWEModels.KernelBackend"
    click rhs "../private_kernel_backend/#SymbolicAWEModels.KernelRHS"
    click problem "../private_functions/#SymbolicAWEModels.ProbWithAttributes"
```

The backends differ only in how [`init!`](@ref) assembles the right-hand side. Both
build their equations from the same component physics, wrap the result in the same
[`ProbWithAttributes`](@ref), and step, sync and read the run through the same
functions. Choose one with `SymbolicAWEModel(set, sys; backend=KernelBackend())`, or
for every new model with [`default_backend!`](@ref).

| | [`MonolithBackend`](@ref) | [`KernelBackend`](@ref) |
|---|---|---|
| right-hand side | one function for the whole system | one kernel per component type, run from a schedule |
| Jacobian | finite differences, dense | analytic, sparse, solved with KLU |
| features | all | some; a missing one throws [`BackendUnsupportedError`](@ref) |
| linearization | yes | no |

## Reading and setting a value

```mermaid
flowchart LR
    read["run_value(sam, collection, id, quantity)"] --> table["the collection's quantity table"]
    write["set_run_value!(sam, collection, id, quantity, value)"] --> table
    table --> columns["Columns: a SysState column"]
    table --> parameter["Parameter: an integrator parameter"]
    table --> authored["Parameter(Authored): an integrator parameter, default from the row"]
    table --> derived["Derived: computed when read"]

    click read "../exported_functions/#SymbolicAWEModels.run_value"
    click write "../exported_functions/#SymbolicAWEModels.set_run_value!"
    click columns "../private_definition/#SymbolicAWEModels.Columns"
    click parameter "../private_definition/#SymbolicAWEModels.Parameter"
    click authored "../private_definition/#SymbolicAWEModels.Authored"
    click derived "../private_definition/#SymbolicAWEModels.Derived"
```

Each quantity has one kind, fixed in its collection's table, and `id` is an index or
a row name. Before [`init!`](@ref) a parameter reads its default; once the integrator
exists it reads and writes the integrator.

```julia
# Columns: the SysState holds it. Set, it writes the column; a free tether's length
# reaches the integrator at the next step.
run_value(sam, :tethers, :main, :len)
set_run_value!(sam, :tethers, :main, :len, 48.0)

# Parameter: the integrator holds it once init! has built it.
run_value(sam, :segments, 1, :unit_stiffness)
set_run_value!(sam, :segments, 1, :unit_stiffness, 50_000.0)

# Parameter(Authored): before init! its value is the row's column.
run_value(sam, :winches, :winch, :brake)
set_run_value!(sam, :winches, :winch, :brake, true)

# Derived: follows from the rest of the run, so it cannot be set.
run_value(sam, :wings, 1, :total_mass)
```

Setting a parameter before [`init!`](@ref) errors: write the definition's row instead.
Setting a derived value errors and names what to set instead. A wing's aero outputs
`aero_x`, `aero_y` and `aero_jac` are derived from its aero mode, which each refresh
updates.

## What needs a new model

A changed value is set on the run. A changed structure needs a new definition, a new
[`SymbolicAWEModel`](@ref) and an [`init!`](@ref) that compiles it:

- adding or removing points, segments, wings, bodies or tubes
- connecting points differently
- changing a wing's dynamics type
- changing an aero mode, or any of its fields that is not a run value
