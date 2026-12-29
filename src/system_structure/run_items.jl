# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# ==================== ITEMS OF A MODEL ==================== #

"""
    RunItem{C}

Item `index` of collection `C` of the model `sam`, as `sam.segments[:spring]` gives it. Its
properties are the item's quantities ([`run_value`](@ref)): reading one reads the run, and
setting one sets it as [`setproperty!`](@ref Base.setproperty!(::RunItem, ::Symbol, ::Any))
says.
"""
struct RunItem{C, S}
    sam::S
    index::Int
end

"""
    RunItems{C}(sam)

The items of collection `C` of the model `sam`, by index or row name: what `sam.points`,
`sam.spanwise_stations`, `sam.segments`, `sam.pulleys`, `sam.tethers`, `sam.winches`,
`sam.bodies`, `sam.wings` and `sam.tubes` give.
"""
struct RunItems{C, S} <: AbstractVector{RunItem{C, S}}
    sam::S
end
RunItems{C}(sam::S) where {C, S} = RunItems{C, S}(sam)

"""The rows of the definition the items of `items` are."""
item_rows(items::RunItems{C}) where {C} =
    getproperty(getfield(items.sam, :definition), C)

Base.size(items::RunItems) = size(item_rows(items))
@inline function Base.getindex(items::RunItems{C, S}, i::Int) where {C, S}
    @boundscheck checkbounds(items, i)
    return RunItem{C, S}(items.sam, i)
end
Base.getindex(items::RunItems, name::Union{Symbol, AbstractString}) =
    items[KiteGeometry.row_index(item_rows(items), name)]
Base.haskey(items::RunItems, name::Union{Symbol, AbstractString}) =
    haskey(item_rows(items), name)

Base.propertynames(::RunItem{C}) where {C} = keys(getfield(QUANTITIES, C))
Base.propertynames(::RunItem{:wings}) = (keys(WING_QUANTITIES)..., keys(BODY_QUANTITIES)...)

function Base.show(io::IO, item::RunItem{C}) where {C}
    sam, i = getfield(item, :sam), getfield(item, :index)
    definition = getfield(sam, :definition)
    print(io, definition.metadata.name, ".", C, "[",
          repr(getproperty(definition, C)[i].name), "]")
end

@inline function Base.getproperty(item::RunItem{C}, quantity::Symbol) where {C}
    value = run_value(getfield(item, :sam), Val(C), getfield(item, :index), Val(quantity))
    return value isa Union{MArray, Vector{Float64}, Matrix{Float64}} ? immutable(value) :
           value
end

"""
    setproperty!(item::RunItem, quantity::Symbol, value)

Set `quantity` of an item of a model, such as `sam.segments[:spring].unit_stiffness = 5e4`.

A parameter goes into the model's definition and, once [`init!`](@ref) has built it, its
integrator, so the running simulation uses it from its next step and it is still there
after a reset. What the definition works out from it follows in the run, but for the mass of
the rope on a body, taken when the run starts. State held in the `SysState`, such as a
position, a tether's `len` or a winch's `set_value`, is the run's alone. Refuses a quantity
the model computes, a parameter the compiled model does not hold, and a number for a law or
a law for a number once compiled; a refused write changes neither place.
"""
@inline function Base.setproperty!(item::RunItem{C}, quantity::Symbol, value) where {C}
    sam = getfield(item, :sam)
    spec, home, i = quantity_home(sam, Val(C), getfield(item, :index), Val(quantity))
    set_item_value!(spec, sam, home, i, Val(quantity), value)
    return value
end

@inline function set_item_value!(spec::Columns, sam, collection::Val{C}, i,
                                 quantity::Val{Q}, value) where {C, Q}
    spec.computed && error("$C $i: each step computes $Q; it cannot be set")
    return set_spec_value!(spec, sam, collection, i, quantity, value)
end

set_item_value!(spec::Derived, sam, collection::Val, i, quantity::Val, value) =
    set_spec_value!(spec, sam, collection, i, quantity, value)

function set_item_value!(spec::Union{Parameter, RowValue}, sam, collection::Val{C}, i,
                         quantity::Val{Q}, value) where {C, Q}
    definition_cell(sam, collection, i, quantity)
    isnothing(value) && error("$C $i: give $Q a value")
    previous = run_value(sam, collection, i, quantity)
    value isa AbstractArray && size(value) != size(previous) &&
        error("$C $i: $Q takes a value of size $(size(previous)), got $(size(value))")
    running = !isnothing(getfield(sam, :integrator))
    running && spec isa Parameter && check_parameter_write(sam, (C, i, Q), value)
    write_definition!(sam, collection, i, quantity, column_form(value))
    if running
        refresh_parameter!(sam, C, i, Q)
        follow_definition!(sam, collection, i, quantity)
    end
    return nothing
end

"""`value` as a definition row holds it, an array as a copy of its own."""
column_form(value) = value
column_form(value::Bool) = value
column_form(value::Real) = Float64(value)
column_form(value::AbstractArray) = Float64.(collect(value))

# ==================== WRITING THE DEFINITION ==================== #

"""
    definition_cell(sam, collection::Val, i, quantity::Val) -> (row, column)

Where the definition of `sam` holds `quantity` of item `i` of `collection`: the column of
its row of that name, unless a method says another place, such as the `material` naming the
row that holds a segment's `density`. Errors on a quantity the definition does not hold.
"""
function definition_cell(sam, ::Val{C}, i, ::Val{Q}) where {C, Q}
    row = getproperty(sam.definition, C)[i]
    hasproperty(row, Q) || error("$C $i: $Q follows from the rest of the definition; set " *
                                 "that instead")
    return row, Q
end

definition_cell(sam, ::Val{:tubes}, i, ::Val{:anchor_a_b}) =
    (sam.definition.tubes[i], :anchor_a)
definition_cell(sam, ::Val{:tubes}, i, ::Val{:anchor_b_b}) =
    (sam.definition.tubes[i], :anchor_b)
definition_cell(sam, ::Val{:segments}, i, ::Union{Val{:unit_stiffness}, Val{:density}}) =
    (sam.definition.segments[i], :material)
definition_cell(sam, ::Val{:pulleys}, i, ::Val{:sum_len}) =
    (sam.definition.pulleys[i], :segments)

function definition_cell(sam, ::Val{:bodies}, body_idx, ::Val{:group_points_moment})
    wing_idx = body_wing(sam, body_idx)
    wing_idx == 0 && error("bodies $body_idx: only a wing's body has group_points_moment")
    return sam.definition.wings[wing_idx], :group_points_moment
end

function definition_cell(sam, ::Val{:segments}, i, ::Val{:rest_length})
    sam.topology.segment_tethers[i] == 0 || error("segments $i: its tether shares its " *
        "len over its segments; set the tether's len")
    first(sam.topology.segment_pulleys[i]) == 0 || error("segments $i: its rest_length " *
        "is its side of the rope over its pulley; set the pulley's len or sum_len")
    return sam.definition.segments[i], :rest_length
end

"""
    write_definition!(sam, collection::Val, i, quantity::Val, value)

Write `value` into the [`definition_cell`](@ref) of `quantity` of item `i` of `collection`
of `sam`. A segment's `unit_stiffness` or `density` goes into a material of its own, its
`unit_damping` replaces a `damping_per_stiffness`, a pulley's `sum_len` sets the rest length
of its second segment, the stations of a wing share the `extra_mass` of its body, and an
`extra_mass` leaves the other points theirs ([`write_own_mass!`](@ref)).
"""
function write_definition!(sam, collection::Val, i, quantity::Val, value)
    row, column = definition_cell(sam, collection, i, quantity)
    return setproperty!(row, column, value)
end

function write_definition!(sam, ::Val{:pulleys}, i, ::Val{:sum_len}, value)
    (; segments) = sam.definition
    held, given = sam.definition.pulleys[i].segments
    held_length = something(segments[held].rest_length, 0.0)
    value > max(held_length, sam.sysstate.pulley_len[i]) || error("pulleys $i: a rope of " *
        "$value m leaves none for segment $(segments[given].name)")
    return segments[given].rest_length = value - held_length
end

function write_definition!(sam, ::Val{:segments}, i, ::Val{:unit_stiffness}, value)
    material = own_material!(sam, i)
    material.law = "unit_stiffness"
    delete!(material.parameters, "youngs_modulus")
    return material.parameters["unit_stiffness"] = value
end
write_definition!(sam, ::Val{:segments}, i, ::Val{:density}, value) =
    own_material!(sam, i).parameters["density"] = value

function write_definition!(sam, ::Val{:segments}, i, ::Val{:unit_damping}, value)
    segment = sam.definition.segments[i]
    segment.damping_per_stiffness = nothing
    return segment.unit_damping = value
end

write_definition!(sam, ::Val{:points}, i, ::Val{:extra_mass}, value) =
    write_own_mass!(sam, sam.definition.points[i], value)

function write_definition!(sam, ::Val{:bodies}, body_idx, ::Val{:extra_mass}, value)
    write_own_mass!(sam, sam.definition.bodies[body_idx], value)
    wing_idx = body_wing(sam, body_idx)
    shared = wing_idx != 0 && any(wing_station_idxs(sam, wing_idx)) do station_idx
        !isnothing(station_vsm(sam, station_idx, :station_body_mass))
    end
    shared && share_body_mass!(sam, wing_idx)
    return value
end

"""
    write_own_mass!(sam, row, value)

Write `value` into the `extra_mass` of `row`, a point or body of the definition of `sam`.
The other points of a wing sharing the settings' kite mass ([`kite_mass_shares`](@ref)) get
their shares written as their own mass where the wing would stop sharing it. Refuses a
`value` that leaves a wing without any mass, which would share it out again.
"""
function write_own_mass!(sam, row, value)
    (; points) = sam.definition
    shares = kite_mass_shares(sam)
    others = [i for i in keys(shares) if points[i] !== row]
    own_share = sum(shares[i] for i in setdiff(keys(shares), others); init=0.0)
    authored = [(item, item.extra_mass) for item in (row, (points[i] for i in others)...)]
    # A zero counts as no mass, so a point's share stands in while the others get theirs.
    row.extra_mass = iszero(value) ? own_share : value
    for i in setdiff(others, keys(kite_mass_shares(sam)))
        points[i].extra_mass = shares[i]
    end
    row.extra_mass = value
    issubset(keys(kite_mass_shares(sam)), others) && return value
    foreach(((item, mass),) -> item.extra_mass = mass, authored)
    return error("$(row.name): with an extra_mass of $value its wing has no mass of its " *
                 "own, and its points would share the settings' kite mass; set another " *
                 "mass of the wing first, or the settings' mass to 0")
end

"""
    own_material!(sam, i) -> Material

The material of segment `i` of `sam`, first replaced by a copy named after the segment
where another row of the definition names it too.
"""
function own_material!(sam, i)
    (; materials, segments, tubes, wings) = sam.definition
    segment = segments[i]
    material = materials[segment.material]
    shared = count(row -> row.material == segment.material, segments) > 1 ||
        any(row -> row.material == segment.material, tubes) ||
        any(row -> row.canopy_material == segment.material, wings)
    shared || return material
    own = KiteGeometry.Material(; name=Symbol(segment.name, :_, material.name),
                                material.law, parameters=copy(material.parameters),
                                material.model)
    push!(materials, own)
    segment.material = length(materials)
    return own
end

# ==================== THE RUN FOLLOWS THE DEFINITION ==================== #

"""Give the parameter `quantity` of item `i` of `collection` of the running `sam`, if its
integrator holds one, the value a reset would give it."""
function refresh_parameter!(sam, collection, i, quantity)
    spec = getfield(getfield(QUANTITIES, collection), quantity)
    spec isa Parameter || return nothing
    isnothing(parameter_access(sam, (collection, i, quantity))) && return nothing
    set_run_value!(sam, collection, i, quantity,
                   default_value(spec.default, sam, Val(collection), i))
    return nothing
end

"""
    follow_definition!(sam, collection::Val, i, quantity::Val)

Bring the parameters of the running `sam` that its definition works out from `quantity` of
item `i` of `collection` in line with a new value of it there.
"""
follow_definition!(sam, ::Val, i, ::Val) = nothing

follow_definition!(sam, ::Val{:segments}, i, ::Val{:unit_stiffness}) =
    refresh_parameter!(sam, :segments, i, :unit_damping)

function follow_definition!(sam, ::Val{:segments}, i, ::Val{:diameter})
    refresh_parameter!(sam, :segments, i, :unit_stiffness)
    refresh_parameter!(sam, :segments, i, :unit_damping)
    return refresh_point_carriers!(sam, sam.definition.segments[i].points)
end

follow_definition!(sam, ::Val{:segments}, i, ::Val{:density}) =
    refresh_point_carriers!(sam, sam.definition.segments[i].points)

follow_definition!(sam, ::Val{:points}, i, ::Union{Val{:anchor_b}, Val{:extra_mass}}) =
    refresh_point_carriers!(sam, i)

follow_definition!(sam, ::Val{:bodies}, body_idx, ::Val{:extra_inertia_KA}) =
    refresh_body_mass!(sam, body_idx)

function follow_definition!(sam, ::Val{:bodies}, body_idx, ::Val{:extra_mass})
    wing_idx = body_wing(sam, body_idx)
    wing_idx == 0 || foreach(wing_station_idxs(sam, wing_idx)) do station_idx
        refresh_parameter!(sam, :spanwise_stations, station_idx, :body_mass)
    end
    return refresh_body_mass!(sam, body_idx)
end

function follow_definition!(sam, ::Val{:tubes}, tube_idx,
                            ::Union{Val{:anchor_a_b}, Val{:anchor_b_b}})
    foreach(quantity -> refresh_parameter!(sam, :tubes, tube_idx, quantity),
            (:rest_length, :R_a_rel0, :R_b_rel0, :rest_offset_a, :R_rel0))
    for (i, point) in enumerate(sam.definition.points)
        point.tube == tube_idx || continue
        refresh_parameter!(sam, :points, i, :beam_frac)
        refresh_parameter!(sam, :points, i, :beam_offset_b)
    end
    return nothing
end

"""Give each body of the running `sam` carrying one of the points `idxs` its mass anew."""
function refresh_point_carriers!(sam, idxs)
    carriers = unique(carrier_body_idx(sam, i) for i in idxs)
    foreach(body_idx -> refresh_body_mass!(sam, body_idx), filter(!=(0), carriers))
    return nothing
end
