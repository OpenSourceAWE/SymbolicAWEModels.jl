# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The code a compiled model depends on, as it is loaded in this session.

using Base: IdSet

"""The packages whose code writes the equations of a model."""
const EQUATION_PACKAGES = (SymbolicAWEModels, KiteGeometry, KiteUtils, AtmosphericModels,
                           VortexStepMethod)

"""The functions that compile the model of a run, the type a bin holds it in, and the
functions that write and read the bin."""
const MODEL_BUILDERS = (create_sys!, build_prob!, maybe_create_lin_prob!, SerializedModel,
                        serialize, deserialize)

"""The abstract types a model picks one of: a method for one it did not pick never runs."""
const MODEL_CHOICES = (ModelBackend, AbstractAeroModel, AbstractWinchModel)

"""The mutable constants that hold definitions; every other one holds a session's state."""
const CONSTANT_TABLES = Union{AbstractSet, AbstractArray{Symbol}, AbstractArray{<:Number}}

"""
    CodePart

SHA1 `digest` of one method, type or constant, and the `references` it makes to others.
"""
struct CodePart
    digest::Vector{UInt8}
    references::Vector{Any}
end

"""The [`CodePart`](@ref) of each method met so far."""
const METHOD_PARTS = Base.Lockable(IdDict{Method, CodePart}())

"""The last [`code_key`](@ref) of each set of choices, with the world age it holds in."""
const CODE_KEYS = Base.Lockable(Dict{Vector{Any}, Tuple{UInt, Vector{UInt8}}}())

"""
    code_key(sam) -> Vector{UInt8}

SHA1 key of the loaded code that compiles the run `sam`: every method, type and constant
of the [`EQUATION_PACKAGES`](@ref) that the [`MODEL_BUILDERS`](@ref) reach. Comments,
docstrings, line numbers and the order of definitions do not count. A caller that began
before an edit gets the key of the code it still runs.
"""
function code_key(sam)
    choices = Any[typeof(sam.backend); map(typeof, sam.aero);
                  [typeof(winch.model.dynamics) for winch in sam.definition.winches]]
    world = Base.tls_world_age()
    return @lock CODE_KEYS begin
        known_world, key = get(CODE_KEYS[], choices, (typemin(UInt), UInt8[]))
        known_world == world && return key
        key = code_key(MODEL_BUILDERS, choices)
        CODE_KEYS[][choices] = (world, key)
        return key
    end
end
function code_key(builders, choices)
    methods = equation_methods()
    seen, pending, digests = IdSet{Any}(), Any[builders...], Set{Vector{UInt8}}()
    while !isempty(pending)
        reference = pop!(pending)
        reference in seen && continue
        push!(seen, reference)
        for part in code_parts(reference, methods, choices)
            push!(digests, part.digest)
            append!(pending, part.references)
        end
    end
    return sha1(reduce(vcat, sort!(collect(digests)); init=UInt8[]))
end

"""Whether `mod` belongs to one of the [`EQUATION_PACKAGES`](@ref)."""
writes_equations(mod::Module) = Base.moduleroot(mod) in EQUATION_PACKAGES

"""
    code_parts(reference, methods, choices) -> Vector{CodePart}

What `reference`, a function, a type or a global name, stands for: the `methods` called on
it that a model of the types `choices` can run, and its fields or value.
"""
function code_parts(reference::GlobalRef, methods, choices)
    (; mod, name) = reference
    isdefined(mod, name) || return CodePart[]
    value = getglobal(mod, name)
    value isa Union{Function, Type} && return code_parts(value, methods, choices)
    counts = writes_equations(mod) && (isconst(mod, name) || isbits(value))
    return counts ? [code_part(value, name)] : CodePart[]
end
function code_parts(@nospecialize(reference), methods, choices)
    type = Base.unwrap_unionall(reference isa Type ? reference : typeof(reference))
    type isa DataType || return CodePart[]
    parts = [method_part(method) for method in get(methods, type.name, Method[])
             if can_run(method, choices)]
    if reference isa Type && writes_equations(parentmodule(type)) && !isabstracttype(type)
        push!(parts, code_part(Any[fieldnames(type), fieldtypes(type)...], type))
    end
    return parts
end

"""
    equation_methods() -> Dict{Core.TypeName, Vector{Method}}

The loaded methods of the [`EQUATION_PACKAGES`](@ref) by the type they are called on: a
function's, or for a constructor the type it makes.
"""
function equation_methods()
    methods = Dict{Core.TypeName, Vector{Method}}()
    Base.visit(Core.methodtable) do method
        writes_equations(method.module) || return
        match = Base._which(method.sig; world=Base.tls_world_age(), raise=false)
        (isnothing(match) || match.method !== method) && return
        push!(get!(Vector{Method}, methods, callee_name(method)), method)
    end
    return methods
end

"""The name of the type `method` is called on, past the keywords of a keyword call."""
function callee_name(method::Method)
    parameters = Base.unwrap_unionall(method.sig).parameters
    callee = Base.unwrap_unionall(parameters[parameters[1] === typeof(Core.kwcall) ? 3 : 1])
    Base.isType(callee) || return type_name(callee)
    return type_name(isdefined(Base, :type_parameter) ? Base.type_parameter(callee) :
                     callee.parameters[1])
end

"""The name of `type`, whatever its parameters; of a type variable, its bound's."""
type_name(type::TypeVar) = type_name(type.ub)
type_name(@nospecialize(type)) = Base.unwrap_unionall(type).name

"""Whether a model of the types `choices` can call `method`: it has one of each of the
[`MODEL_CHOICES`](@ref) the method takes."""
function can_run(method::Method, choices)
    return all(Base.unwrap_unionall(method.sig).parameters) do parameter
        type = parameter isa TypeVar ? parameter.ub : parameter
        type isa Type && type !== Union{} || return true
        any(choice -> type <: choice, MODEL_CHOICES) || return true
        return any(choice -> choice <: type || typeintersect(choice, type) !== Union{},
                   choices)
    end
end

"""The [`CodePart`](@ref) of `method`: its signature and its lowered code."""
function method_part(method::Method)
    return @lock METHOD_PARTS get!(METHOD_PARTS[], method) do
        code = isdefined(method, :source) ? Base.uncompressed_ast(method) :
               method.generator.gen
        code_part(code, method.sig)
    end
end

"""The [`CodePart`](@ref) of the code or value `content`, called `name`."""
function code_part(@nospecialize(content), @nospecialize(name))
    text, references = IOBuffer(), Any[]
    code_name!(text, name)
    code_walk!(text, references, content)
    return CodePart(sha1(take!(text)), references)
end

"""Write `name` to `text`, [`unnumbered`](@ref) and with every module path in full."""
code_name!(text, @nospecialize(name)) =
    print(text, unnumbered(sprint(print, name, ';'; context=:module => nothing)))
code_name!(text, @nospecialize(name::Type)) =
    print(text, unnumbered(String(type_text(name))))

"""`text` without the number in the name Julia gives a closure, which counts the
definitions before it."""
unnumbered(text) = replace(text, r"#\d+" => "#")

"""
    code_walk!(text, references, x)

Write the code or value `x` to `text`, and add the functions, types and constants it names
to `references`.
"""
function code_walk!(text, references, @nospecialize(x))
    type = typeof(x)
    code_name!(text, type)
    ours = writes_equations(parentmodule(type))
    ours && push!(references, type)
    if ismutable(x) || isprimitivetype(type) || !(ours || parentmodule(type) === Core)
        return isbits(x) ? code_name!(text, x) : nothing
    end
    for i in 1:nfields(x)
        isdefined(x, i) && code_walk!(text, references, getfield(x, i))
    end
    return nothing
end
function code_walk!(text, references, @nospecialize(x::Union{Function, Type}))
    push!(references, x)
    return code_name!(text, x isa Type ? x : typeof(x))
end
code_walk!(text, references, x::Union{Symbol, String, Module}) = code_name!(text, x)
code_walk!(text, references, ::LineNumberNode) = nothing
function code_walk!(text, references, x::GlobalRef)
    push!(references, x)
    return code_name!(text, x.name)
end
function code_walk!(text, references,
                    @nospecialize(x::Union{Tuple, NamedTuple, CONSTANT_TABLES}))
    code_name!(text, typeof(x))
    items = x isa AbstractSet ? sort!(collect(x); by=string) : x
    for i in eachindex(items)
        code_walk!(text, references, items[i])
    end
    return nothing
end
function code_walk!(text, references, x::Expr)
    code_name!(text, x.head)
    for argument in x.args
        code_walk!(text, references, argument)
    end
    return code_name!(text, :end)
end
function code_walk!(text, references, x::Core.CodeInfo)
    for statement in x.code
        is_log_place(statement, x.slotnames) && continue
        code_walk!(text, references, statement)
        name = module_member(statement, x.code)
        isnothing(name) || push!(references, name)
    end
    return nothing
end

"""The global name that `statement` of `code` reads from a module, as `Module.name` does,
or `nothing`."""
function module_member(statement, code)
    call = Meta.isexpr(statement, :(=), 2) ? statement.args[2] : statement
    Meta.isexpr(call, :call, 3) || return nothing
    reader, owner, name = call.args
    reader == GlobalRef(Base, :getproperty) && name isa QuoteNode || return nothing
    owner = owner isa Core.SSAValue ? code[owner.id] : owner
    owner = owner isa GlobalRef ? owner : module_member(owner, code)
    (isnothing(owner) || !isdefined(owner.mod, owner.name)) && return nothing
    mod = getglobal(owner.mod, owner.name)
    return mod isa Module ? GlobalRef(mod, name.value) : nothing
end

"""Whether `statement` sets the `file`, `line` or `id` a log macro reports itself by."""
function is_log_place(statement, slotnames)
    Meta.isexpr(statement, :(=), 2) || return false
    slot, value = statement.args
    slot isa Core.SlotNumber || return false
    name = last(split(string(slotnames[slot.id]), '#'))
    return (name == "line" && value isa Int) || (name == "file" && value isa String) ||
           (name == "id" && value isa QuoteNode && occursin(LOG_ID, string(value.value)))
end

"""The end of the identifier a log macro makes up: a hash, and a count of its reuses."""
const LOG_ID = r"_[0-9a-f]{8}\d*$"
