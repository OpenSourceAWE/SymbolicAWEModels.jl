# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The parameters the runtime evaluates against, and the binding of a kernel's
# parameters to one instance. A kernel is compiled from one representative
# component, so its parameters carry that component's index in their recorded path
# (`(:points, 3, :extra_mass)`). Every other instance of the same kernel reads the
# same fields of *its* component, which is the recorded path with the container
# index swapped. The runtime address is `(instance, slot)` into our own buffer, so
# two reads of the same field name can never collide.
#
# This is the lowest layer that mentions the `SystemDefinition`: the runtime below it
# sees only integers and buffers: the numeric buffer is the problem's `p`, and the
# callable store is held by the right-hand side.

"""
    CallableSlot(store, position, slot)

One instance's callable at `slot`, as an address that can be written. `store` is
its kernel's per-instance callable tuples and `position` the instance's index among
them. The write goes through `Base.setindex` because the tuple is immutable — and
it is a tuple rather than a vector so that each slot keeps its own concrete type.
"""
struct CallableSlot{S}
    store::S
    position::Int
    slot::Int
end

"""The callable in the slot `target` addresses."""
read_callable(target::CallableSlot) = target.store[target.position][target.slot]

"""Put `value` in the slot `target` addresses."""
function write_callable!(target::CallableSlot, value)
    target.store[target.position] =
        Base.setindex(target.store[target.position], value, target.slot)
    return nothing
end

"""
    CallableGroup(targets, readers)

The callable readers sharing one concrete type with the [`CallableSlot`](@ref)s
they fill, the callable counterpart of [`ReaderGroup`](@ref) and there for the
same reason: one dispatch per group rather than one per slot.
"""
struct CallableGroup{T, R}
    targets::Vector{T}
    readers::Vector{R}
end

"""Write every callable of `group` into the slot it addresses."""
function sync_callables!(group::CallableGroup, sam)
    targets, readers = group.targets, group.readers
    for k in eachindex(targets)
        write_callable!(targets[k], readers[k](sam))
    end
    return nothing
end

"""
    group_callables(targets, readers) -> Vector{CallableGroup}

Split the parallel `targets`/`readers` vectors into one [`CallableGroup`](@ref)
per `(target, reader)` type pair, keeping the original order within each group.
"""
function group_callables(targets, readers)
    position = IdDict{Any, Int}()
    groups = CallableGroup[]
    for (target, reader) in zip(targets, readers)
        key = (typeof(target), typeof(reader))
        index = get(position, key, 0)
        if index == 0
            push!(groups, CallableGroup(Vector{key[1]}(), Vector{key[2]}()))
            position[key] = index = length(groups)
        end
        push!(groups[index].targets, target)
        push!(groups[index].readers, reader)
    end
    return groups
end

"""
    KernelParamSync(live_groups, aero_groups, run_groups, aero_callables, run_callables)

Copies the parameters of a run into the model: the [`ReaderGroup`](@ref)s of each sync
class (see [`sync_class`](@ref)) into the problem's numeric buffer, the
[`CallableGroup`](@ref)s into the [`callable_store`](@ref) the right-hand side holds:
`run_callables`, which only a run writes, where a run starts, the rest with every
aerodynamic refresh. The [`KernelBackend`](@ref)'s counterpart of [`ParamSync`](@ref),
grouped by type to stay allocation-free on the hot path.
"""
struct KernelParamSync
    live_groups::Vector{ReaderGroup}
    aero_groups::Vector{ReaderGroup}
    run_groups::Vector{ReaderGroup}
    aero_callables::Vector{CallableGroup}
    run_callables::Vector{CallableGroup}
end

function sync_params!(sync::KernelParamSync, target, sam)
    numeric = target.p
    for group in sync.live_groups
        sync_readers!(group, numeric, sam)
    end
    return nothing
end

function sync_aero_params!(sync::KernelParamSync, target, sam)
    for group in sync.aero_groups
        sync_readers!(group, target.p, sam)
    end
    for group in sync.aero_callables
        sync_callables!(group, sam)
    end
    return sync_params!(sync, target, sam)
end

function sync_run_params!(sync::KernelParamSync, target, sam)
    for group in sync.run_groups
        sync_readers!(group, target.p, sam)
    end
    for group in sync.run_callables
        sync_callables!(group, sam)
    end
    return sync_aero_params!(sync, target, sam)
end

"""
    KernelInitialSync(model)

Pushes a run's initial conditions onto a problem's `u0`, the
[`KernelBackend`](@ref)'s counterpart of the monolith's `InitialSync`. It exists for
the same reason: a serialized problem carries the state of the run it was built from,
and the model hash is structural, so the same bin is reused for another set of
positions and rest lengths.
"""
struct KernelInitialSync{M}
    model::M
end

function sync_initial!(sync::KernelInitialSync, prob, sam)
    model = sync.model
    initial_state!(prob.u0, model.system, sam, model.point_roles,
                   model.point_instances, model.body_instances, model.twist_instances)
    return nothing
end

function sync_body_state!(sync::KernelInitialSync, integrator, sam, body_idx)
    model = sync.model
    initial_body_state!(integrator.u, model.system, sam, body_idx,
                        model.body_instances[body_idx])
    return nothing
end

"""
    ScaledReader(reader, factor)

Reads `reader` and multiplies by `factor`. Used where a parameter is a fixed share
of a run value — an unwinched tether segment's rest length is its tether's
length over the segment count.
"""
struct ScaledReader{R}
    reader::R
    factor::SimFloat
end

(reader::ScaledReader)(sam) = reader.reader(sam) * reader.factor
path_reader(reader::ScaledReader) = path_reader(reader.reader)

"""
    kernel_param_slots(kernel) -> Dict{Symbol, Vector{Int}}

Map each of `kernel`'s numeric parameter *names* to every slot it occupies, so a
registry entry can be matched to the slots it survived as. Names, not symbolics: a
parameter a nested component declared comes back namespaced
(`aero₊p_wings_1_aero_v_ind_1_2`) while the registry holds the bare symbol it was
created under, so the two are different objects for the same field.
"""
kernel_param_slots(kernel::ComponentKernel) = name_slots(kernel.params.names)

"""
    name_slots(names) -> Dict{Symbol, Vector{Int}}

`name => slots` for one buffer's names, where a namespaced name is registered under
its leaf (the part after the last `₊`) as well as in full. One field can occupy
several slots: a component that both reads a field itself and passes it to a nested
subsystem declares it twice, once bare and once namespaced, and only the namespaced
copy is the one the subsystem's equations read. Writing every match is right rather
than lucky — the names agree because the *field* is the same, so the value is too.
"""
function name_slots(names)
    slots = Dict{Symbol, Vector{Int}}()
    for (k, name) in enumerate(names)
        push!(get!(Vector{Int}, slots, name), k)
        leaf = leaf_name(name)
        leaf === name || push!(get!(Vector{Int}, slots, leaf), k)
    end
    return slots
end

"""The slots a parameter symbolic occupies in a [`name_slots`](@ref) map, by the
name it scalarizes to; empty when the kernel does not carry it."""
matched_slots(slots, param) =
    get(slots, KernelCodegen.scalar_name(param), EMPTY_SLOTS)

"""No slots — the shared empty result of [`matched_slots`](@ref)."""
const EMPTY_SLOTS = Int[]

"""The part of a namespaced name after the last `₊`, or the name itself."""
function leaf_name(name::Symbol)
    text = string(name)
    cut = findlast('₊', text)
    return cut === nothing ? name : Symbol(text[nextind(text, cut):end])
end

"""
    kernel_callable_slots(kernel) -> Dict{Symbol, Vector{Int}}

As [`kernel_param_slots`](@ref), for the kernel's callable parameters.
"""
kernel_callable_slots(kernel::ComponentKernel) = name_slots(kernel.callables.names)

"""
    instance_readers(kernel, registry, index_map)

The live readers for one instance of `kernel`. Returns `(numeric, callable)`, each a
vector of `(slot, reader)` pairs: `reader(sam)` is the current value of the
parameter at that slot of the instance's slice. `index_map` gives this instance's
index in each container the kernel reads (`Dict(:points => 7)`); parameters the
kernel minted itself (a pulley's damping, say) are not in the registry and keep
their build-time default.
"""
function instance_readers(kernel::ComponentKernel, registry::ParamRegistry, index_map)
    numeric_slots = kernel_param_slots(kernel)
    callable_slots = kernel_callable_slots(kernel)
    numeric = Tuple{Int, Any}[]
    callable = Tuple{Int, Any}[]
    built_from = Dict{Symbol, Int}()
    for entry in registry.entries
        record_build_index!(built_from, entry, index_map)
        if entry.kind === :array
            for (k, element) in enumerate(vec(collect(Symbolics.scalarize(entry.param))))
                reader = entry_reader(entry, index_map, k)
                for slot in matched_slots(numeric_slots, element)
                    push!(numeric, (slot, reader))
                end
            end
        else
            target = entry.kind === :callable ? callable_slots : numeric_slots
            bound = entry.kind === :callable ? callable : numeric
            reader = entry_reader(entry, index_map, nothing)
            for slot in matched_slots(target, entry.param)
                push!(bound, (slot, reader))
            end
        end
    end
    return numeric, callable
end

"""
    entry_reader(entry, index_map, element)

The reader for one registry `entry` on the instance described by `index_map`: the
recorded path with its container index swapped, plus `element` when the entry is an
array whose components occupy separate slots. A computed entry (not a plain field
read) is instance-independent and is reused as it stands.
"""
function entry_reader(entry::ParamEntry, index_map, element)
    source = path_reader(entry.read)
    if source === nothing
        return element === nothing ? entry.read : ElementReader(entry.read, element)
    end
    remapped = remap_path(source.path, index_map)
    element === nothing && return read_at(entry.read, remapped)
    return PathReader((remapped..., element))
end

"""
    remap_path(path, index_map) -> Tuple

`path` with the index following each container named in `index_map` swapped for that
instance's. The container may sit at any depth, so a panel addressed as
`wings[1].aero.panels[3].v_ind` is remapped on `panels` while `wings` stays put.
"""
function remap_path(path::Tuple, index_map)
    isempty(index_map) && return path
    remapped = collect(Any, path)
    for k in 1:(length(remapped) - 1)
        index = get(index_map, remapped[k], nothing)
        index === nothing && continue
        remapped[k + 1] isa Int || continue
        remapped[k + 1] = index
    end
    return Tuple(remapped)
end

"""
    record_build_index!(built_from, entry, index_map)

Record which component of each remapped container the kernel was built from, and
error on a second one. Two components of one container in a single kernel would
both be swapped to the same instance index, silently reading the wrong one; the
components are written so this cannot happen, and this says so if that changes.
"""
function record_build_index!(built_from, entry::ParamEntry, index_map)
    source = path_reader(entry.read)
    source === nothing && return nothing
    path = source.path
    for k in 1:(length(path) - 1)
        haskey(index_map, path[k]) && path[k + 1] isa Int || continue
        previous = get!(built_from, path[k], path[k + 1])
        previous == path[k + 1] || error(
            "kernel reads $(path[k])[$(path[k + 1])] and $(path[k])[$previous]; a " *
            "kernel may read only one component of a container it is instanced over")
    end
    return nothing
end

"""The element of the parameter at `path` that `reader_path` reads: 0 for the whole of
it, `k` for its `k`-th element, `nothing` for another parameter."""
function path_element(reader_path, path)
    reader_path == path && return 0
    length(reader_path) == length(path) + 1 && reader_path[end] isa Int &&
        reader_path[1:end-1] == path && return reader_path[end]
    return nothing
end

"""
    build_parameter_access(sync::KernelParamSync, prob, path)

The [`KernelParameter`](@ref) `sync` fills from `path` in an integrator of `prob`, else
the [`KernelCallable`](@ref); `nothing` where nothing is read from `path`.
"""
function build_parameter_access(sync::KernelParamSync, prob, path)
    slots, elements = Int[], Int[]
    for group in Iterators.flatten((sync.live_groups, sync.aero_groups, sync.run_groups))
        for (slot, reader) in zip(group.targets, group.readers)
            inner = path_reader(reader)
            isnothing(inner) && continue
            element = path_element(inner.path, path)
            isnothing(element) && continue
            push!(slots, slot)
            push!(elements, reader isa ElementReader ? reader.index : element)
        end
    end
    isempty(slots) || return KernelParameter(slots, elements)
    targets = CallableSlot[]
    for group in Iterators.flatten((sync.aero_callables, sync.run_callables))
        for (target, reader) in zip(group.targets, group.readers)
            inner = path_reader(reader)
            isnothing(inner) || inner.path != path || push!(targets, target)
        end
    end
    return isempty(targets) ? nothing : KernelCallable(targets)
end

"""The value of the parameter `access` stands for in `integrator`: its first slot when
each slot holds all of it, else the first slot holding each element."""
function read_parameter(access::KernelParameter, integrator)
    numeric = integrator.p
    all(iszero, access.elements) && return numeric[first(access.slots)]
    return [numeric[access.slots[findfirst(==(k), access.elements)]]
            for k in 1:maximum(access.elements)]
end

read_parameter(access::KernelCallable, integrator) = read_callable(first(access.targets))

"""Write `value` to every slot `access` stands for in `integrator`: all of it, or the
element the slot holds."""
function write_parameter!(access::KernelParameter, integrator, value)
    numeric = integrator.p
    for (slot, element) in zip(access.slots, access.elements)
        numeric[slot] = element == 0 ? value : value[element]
    end
    return nothing
end
function write_parameter!(access::KernelCallable, integrator, value)
    for target in access.targets
        write_callable!(target, value)
    end
    return nothing
end
