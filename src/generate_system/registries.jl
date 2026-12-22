# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The build-time records of a run's flattened parameters and initial conditions.

"""
    ParamEntry

One flattened parameter: the symbolic `param`, a `read(sam, sysstate)` callable that
returns its live value, a `kind` (`:scalar`, `:array`, or `:callable`), and the
`path` it was read from (a `(name,)` tuple for computed leaves). The `path` lets a
backend resolve a runtime address per instance (see `ParamView`).
"""
struct ParamEntry
    param::Any
    read::Any
    kind::Symbol
    path::Any
end

"""
    ParamRegistry

Single source of truth for the flattened parameters. Built during equation
generation; the `params` view records one [`ParamEntry`](@ref) per distinct field
it reads (memoised by cache key). After compilation it drives `sync_params!`.
"""
mutable struct ParamRegistry
    entries::Vector{ParamEntry}
    cache::Dict{Any, Any}
end
ParamRegistry() = ParamRegistry(ParamEntry[], Dict{Any, Any}())

"""
    InitialEntry

One initial-condition binding: the scalar state-variable terms `vars` (e.g.
`[pos[1,i], pos[2,i], pos[3,i]]`) and a `read(sam, sysstate)` returning their live
value (scalar or vector, element-aligned with `vars`).
"""
struct InitialEntry
    vars::Vector{Any}
    read::Any
end

"""
    InitialRegistry

Build-time record of every `bind_initial!` call. Transient: it lives only during
equation generation and drives `build_initial_sync` after compilation.
"""
mutable struct InitialRegistry
    entries::Vector{InitialEntry}
end
InitialRegistry() = InitialRegistry(InitialEntry[])
