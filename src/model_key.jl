# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# What a compiled model depends on, and the key a serialized model is found by.

"""
Revision of the code a compiled model is generated from: the component kernels and
equations of both backends. The [`model_key`](@ref) walks the model's inputs, not this
code, so a bin compiled by older code would otherwise be taken. Increment it whenever
a change to that code changes what a model computes; every bin of an earlier revision
is then refused.

Revisions: 1, the segment spring and damper act per unit rest length (#555).
"""
const MODEL_REVISION = 1

"""
    model_key(sam; sparse, analytic_jacobian, revision=MODEL_REVISION) -> Vector{UInt8}

SHA1 key of the model [`init!`](@ref) compiles for the run `sam` with the Jacobian
options `sparse` and `analytic_jacobian`. It walks the code revision `revision`
([`MODEL_REVISION`](@ref)) and everything the model is built from: the definition and
transforms, the aero modes with their engines, the settings it bakes in
([`BAKED_SETTINGS`](@ref)), the wind mode and the backend. Every value counts, except
the numbers a run hands a built model ([`run_fields`](@ref)): those count by type and
size. Scratch state ([`scratch_fields`](@ref)) does not count.
"""
function model_key(sam; sparse, analytic_jacobian, revision=MODEL_REVISION)
    context = SHA1_CTX()
    baked = NamedTuple{BAKED_SETTINGS}(map(name -> getfield(sam.set, name), BAKED_SETTINGS))
    inputs = (revision, sam.definition, sam.transforms, sam.aero, baked, sam.wind_mode,
              sam.backend, sparse, analytic_jacobian)
    key_walk!(context, inputs, true, IdDict{Any, Int}())
    return SHA.digest!(context)
end

"""The settings a compiled model bakes in as constants: the air at sea level."""
const BAKED_SETTINGS = (:rho_0, :temp_ref, :height_gnd)

"""
    run_fields(T) -> Tuple

The fields of a `T` holding numbers a run hands its built model, as parameters or
initial state: they count in the [`model_key`](@ref) by type and size, not by value.
"""
run_fields(::Type) = ()

"""
    scratch_fields(T) -> Tuple

The fields of a `T` holding working state no compiled model reads: they do not count
in the [`model_key`](@ref).
"""
scratch_fields(::Type) = ()

run_fields(::Type{<:KiteGeometry.Point}) = (:pos_ENU, :extra_mass)
run_fields(::Type{PointModel}) = (:body_frame_damping, :world_frame_damping, :area,
                                  :drag_coeff, :anchor_b, :apparent_mass)
run_fields(::Type{<:KiteGeometry.Segment}) = (:rest_length, :diameter)
run_fields(T::Type{SegmentSpring}) = fieldnames(T)
run_fields(T::Type{TetherModel}) = fieldnames(T)
run_fields(::Type{StationModel}) = (:moment_frac, :damping, :stiffness, :chord, :y_airf,
                                    :area, :twist)
run_fields(::Type{PulleyModel}) = (:efficiency, :damping, :friction_epsilon)
run_fields(::Type{<:KiteGeometry.Winch}) = (:gear_ratio, :drum_radius)
run_fields(T::Type{<:WinchModel}) = filter(!=(:dynamics), fieldnames(T))
run_fields(T::Type{<:Union{TorqueWinch, CascadedLengthWinch}}) = fieldnames(T)
run_fields(::Type{<:KiteGeometry.Wing}) = (:pos_ENU, :Q_KA2ENU)
run_fields(::Type{WingModel}) = (:angular_damping, :drag_corr)
run_fields(::Type{<:KiteGeometry.Body}) = (:pos_ENU, :Q_KA2ENU, :extra_mass,
                                           :extra_inertia_KA)
run_fields(T::Type{BodyModel}) = fieldnames(T)
run_fields(::Type{<:KiteGeometry.Tube}) = (:diameter, :pressure)
run_fields(T::Type{<:Union{TimoshenkoTubeModel, ElasticTubeModel}}) = fieldnames(T)
run_fields(::Type{<:KiteGeometry.Material}) = (:parameters,)
run_fields(T::Type{KiteGeometry.Transform}) = fieldnames(T)

run_fields(::Type{<:VSMEngine}) = (:aero_y, :aero_x, :aero_jac, :station_le_b,
                                   :station_chord, :station_y_airf, :station_body_mass,
                                   :station_moment)
run_fields(::Type{UnsteadyAero}) = (:apparent_mass, :wagner_gains, :wagner_rates)
run_fields(::Type{<:ContinuousAero}) = (:v_ind,)
run_fields(::Type{<:AeroPressure}) = (:v_ind, :traction, :point_offset, :traction_net,
                                      :traction_moment, :residual_arm)
run_fields(T::Type{<:VortexStepMethod.BodyAerodynamics}) = fieldnames(T)
run_fields(T::Type{<:VortexStepMethod.Wing}) =
    filter(!=(:spanwise_direction), fieldnames(T))
run_fields(T::Type{<:VortexStepMethod.Solver}) = fieldnames(T)
scratch_fields(::Type{<:VortexStepMethod.BodyAerodynamics}) = (:cache,)
scratch_fields(::Type{<:VortexStepMethod.Wing}) = (:cache, :refined_section_left_idx)
scratch_fields(::Type{<:VortexStepMethod.Solver}) =
    (:cache, :cache_base, :cache_lin, :lr, :br, :sol, :nonlin_ipiv)

"""
    key_walk!(context, x, exact, seen)

Feed `x` into the SHA1 `context`: its type, then its contents. With `exact` false a
float counts by its type only, else to ten decimals, so a value worked out again from
the same inputs gives the same key. `seen` numbers the mutable objects already fed, so an
object reached twice, or a cycle, is fed once.
"""
function key_walk!(context, x, exact, seen)
    key_write!(context, typeof(x))
    if ismutable(x)
        index = get(seen, x, 0)
        index == 0 || return key_write!(context, index)
        seen[x] = length(seen) + 1
    end
    T = typeof(x)
    run, scratch = run_fields(T), scratch_fields(T)
    for (i, name) in enumerate(fieldnames(T))
        (name in scratch || !isdefined(x, i)) && continue
        key_walk!(context, getfield(x, i), exact && !(name in run), seen)
    end
    return nothing
end
function key_walk!(context, x::AbstractFloat, exact, seen)
    key_write!(context, typeof(x))
    exact && key_write!(context, round(x; digits=10) + 0.0)
    return nothing
end
function key_walk!(context,
                   x::Union{Nothing, Symbol, AbstractString, AbstractChar, Integer, Enum},
                   exact, seen)
    key_write!(context, typeof(x))
    return key_write!(context, x)
end
key_walk!(context, x::Union{Type, Module}, exact, seen) = key_write!(context, x)
function key_walk!(context, x::Union{AbstractArray, Tuple, NamedTuple}, exact, seen)
    key_write!(context, typeof(x))
    key_write!(context, x isa AbstractArray ? size(x) : length(x))
    exact || !(eltype(x) <: AbstractFloat) || return nothing
    for item in x
        key_walk!(context, item, exact, seen)
    end
    return nothing
end
function key_walk!(context, x::Union{AbstractDict, AbstractSet}, exact, seen)
    key_write!(context, typeof(x))
    key_write!(context, length(x))
    entries = x isa OrderedDict ? collect(x) : sort!(collect(x); by=string)
    for entry in entries
        key_walk!(context, entry, exact, seen)
    end
    return nothing
end

"""Feed the text of `x` into the SHA1 `context`."""
key_write!(context, x) = SHA.update!(context, codeunits(string(x, ';')))
key_write!(context, x::Type) = SHA.update!(context, type_text(x))

"""The text [`key_write!`](@ref) feeds for type `x`: its name with every module path in
full, whatever names `Main` has in scope."""
type_text(x::Type) = @lock TYPE_TEXT get!(TYPE_TEXT[], x) do
    codeunits(sprint(print, x, ';'; context=:module => nothing))
end

"""The [`type_text`](@ref) of each type met so far."""
const TYPE_TEXT = Base.Lockable(IdDict{Type, Base.CodeUnits{UInt8, String}}())
