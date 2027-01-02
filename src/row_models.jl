# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""The columns of each block that SymAWECasADi reads beyond KiteGeometry's own, by name."""
const COLUMNS = YAML.load(SymAWECasADi.schema_text("structure_columns"))["columns"]

"""The laws of a tube that its `model` column names."""
const TUBE_LAWS = (:timoshenko, :elastic, :timoshenko_energy, :elastic_energy)

"""The columns a row model of `block` holds, in order."""
model_column_names(block) = sort!(Symbol.(collect(keys(delete!(copy(COLUMNS[block]), "model")))))

"""What the docstring of a row model says of the columns of `block`."""
function column_list(block)
    lines = map(model_column_names(block)) do name
        column = COLUMNS[block][String(name)]
        "- `$name` [$(column["unit"])]: $(strip(column["description"]))"
    end
    return join(lines, "\n")
end

"""The reference a `column` holds as KiteGeometry names it, `nothing` for none."""
function column_reference(column)
    haskey(column, "reference") || return nothing
    block = Symbol(column["reference"])
    kind = last(split(column["value"]["\$ref"], '/'))
    kind == "weighted_names" && return WeightedRefs(block)
    kind == "weighted_pair" && return (WeightedRefs(block), WeightedRefs(block))
    return block
end

"""The references of the columns of `block` that hold any."""
function column_references(block)
    names = filter(name -> haskey(COLUMNS[block][String(name)], "reference"),
                   model_column_names(block))
    return NamedTuple(name => column_reference(COLUMNS[block][String(name)])
                      for name in names)
end

"""`value` as a document holds it: a matrix as its rows, a named tuple as a table."""
cell(value) = value
cell(matrix::AbstractMatrix) = [collect(row) for row in eachrow(matrix)]
cell(table::NamedTuple) = Dict{String, Any}(String(key) => cell(item)
                                            for (key, item) in pairs(table))

for (name, block, row) in ((:PointModel, "points", "point"),
                           (:SegmentSpring, "segments", "segment"),
                           (:StationModel, "spanwise_stations", "station"),
                           (:PulleyModel, "pulleys", "pulley"),
                           (:TetherModel, "tethers", "tether"),
                           (:WinchModel, "winches", "winch"),
                           (:WingModel, "wings", "wing"),
                           (:BodyModel, "bodies", "body"))
    columns = model_column_names(block)
    fields = [:($column::Any = nothing) for column in columns]
    description = """
        $name(; columns...)

    What a $row has beyond its KiteGeometry row, its `model`. A column left `nothing` takes
    SymAWECasADi's default.

    $(column_list(block))
    """
    @eval begin
        @doc $description Base.@kwdef mutable struct $name <: AbstractModel
            $(fields...)
            $name(cells...) = new(map(cell, cells)...)
        end
        KiteGeometry.model_references(::Type{$name}) = $(column_references(block))
    end
end

let fields = [:($column::Any = nothing) for column in model_column_names("tubes")]
    description = """
        TubeModel(; columns...)
        TubeModel{law}(; columns...)

    What a tube has beyond its KiteGeometry row, its `model`, and the law it follows:
    `:timoshenko`, a beam, unless given, or `:elastic`, springs between its ends, each also
    with `_energy` as the gradient of a strain energy. A column left `nothing` takes
    SymAWECasADi's default.

    $(column_list("tubes"))
    """
    @eval begin
        @doc $description Base.@kwdef mutable struct TubeModel{law} <: AbstractModel
            $(fields...)
            TubeModel{law}(cells...) where {law} = new{law}(map(cell, cells)...)
        end
        TubeModel(cells...) = TubeModel{:timoshenko}(cells...)
    end
end

"""
    KiteGeometry.wing_spec(model::WingModel)

What frames and weighs the body of a wing whose row carries `model`, for KiteGeometry to put
it in its design pose.
"""
KiteGeometry.wing_spec(model::WingModel) =
    WingSpec(; particle=model.dynamics_type == "PARTICLE_DYNAMICS", origin=model.origin_idx,
             model.z_ref_points, model.y_ref_points, model.com,
             unit_inertia=inertia_matrix(model.unit_inertia))

"""An inertia as a matrix, given as its three rows or as xx, yy, zz, xy, xz and yz."""
inertia_matrix(::Nothing) = nothing
function inertia_matrix(inertia)
    first(inertia) isa AbstractVector && return reduce(vcat, permutedims.(inertia))
    xx, yy, zz, xy, xz, yz = inertia
    return [xx xy xz; xy yy yz; xz yz zz]
end

"""Let the rows of KiteGeometry's tables carry the models here."""
function register_row_models()
    units(block) = [COLUMNS[block][String(name)]["unit"]
                    for name in model_column_names(block)]
    for (block, name, M) in (("points", "sam_point", PointModel),
                             ("segments", "spring", SegmentSpring),
                             ("spanwise_stations", "sam_station", StationModel),
                             ("pulleys", "sam_pulley", PulleyModel),
                             ("tethers", "sam_tether", TetherModel),
                             ("winches", "sam_winch", WinchModel),
                             ("wings", "sam_wing", WingModel),
                             ("bodies", "sam_body", BodyModel))
        register_model!(Symbol(block), name, M, units(block); default=true)
    end
    for law in TUBE_LAWS
        register_model!(:tubes, String(law), TubeModel{law}, units("tubes");
                        default=law == :timoshenko)
    end
    return nothing
end
