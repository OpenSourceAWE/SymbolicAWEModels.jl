# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# What a compiled model depends on, and the key a serialized model is found by.

"""
    model_key(sam; sparse, analytic_jacobian) -> Vector{UInt8}

SHA1 key of the model [`init!`](@ref) compiles for the run `sam` with the Jacobian
options `sparse` and `analytic_jacobian`. It walks everything the model is built from:
the definition and transforms, the aero modes with their engines, the settings it bakes
in ([`BAKED_SETTINGS`](@ref)), the wind mode and the backend. Every value counts, except
the numbers a run hands a built model ([`run_fields`](@ref)): those count by type and
size. What a built model takes in any case ([`free_fields`](@ref)) does not count, so
setting it on a run leaves the model it compiled.
"""
function model_key(sam; sparse, analytic_jacobian)
    context = SHA1_CTX()
    baked = NamedTuple{BAKED_SETTINGS}(map(name -> getfield(sam.set, name), BAKED_SETTINGS))
    inputs = (sam.definition, segment_laws(sam), run_topology(sam).damping_wings,
              kernel_constants(sam), sam.transforms, sam.aero, baked, sam.wind_mode,
              sam.backend, sparse, analytic_jacobian)
    seen = IdDict{Any, Int}()
    key_walk!(context, inputs, true, seen)
    key_walk!(context, tube_laws(sam), false, seen)
    return SHA.digest!(context)
end

"""The settings a compiled model bakes in as constants: the air at sea level."""
const BAKED_SETTINGS = (:rho_0, :temp_ref, :height_gnd)

"""The force law each segment of `sam` has for a stiffness, `nothing` for a number."""
segment_laws(sam) = map(eachindex(sam.definition.segments)) do i
    stiffness = material_unit_stiffness(segment_material(sam, i), 1.0)
    return stiffness isa Real ? nothing : stiffness
end

"""The law each rigidity of each tube of `sam` follows, `nothing` for a number."""
tube_laws(sam) = map(enumerate(sam.definition.tubes)) do (tube_idx, tube)
    map(rigidity_fields(tube_columns(tube))) do column
        rigidity = tube_rigidity(sam, tube_idx, column)
        return rigidity isa Real ? nothing : rigidity
    end
end

"""What only the [`KernelBackend`](@ref) compiles into the model of `sam`, `nothing` on
another: whether each point sets a `body_frame_damping`, whose term it leaves out of a point
without one, and the `group_points_moment` of each body."""
kernel_constants(sam) = sam.backend isa KernelBackend ?
    ([!isnothing(point.body_frame_damping) for point in sam.definition.points],
     [run_value(sam, Val(:bodies), body_idx, Val(:group_points_moment))
      for body_idx in eachindex(sam.definition.bodies)]) : nothing

"""
    run_fields(T) -> Tuple

The fields of a `T` holding numbers a run hands its built model, as parameters or
initial state: they count in the [`model_key`](@ref) by type and size, not by value.
"""
run_fields(::Type) = ()

"""
    free_fields(T) -> Tuple

The fields of a `T` that do not count in the [`model_key`](@ref): working state no compiled
model reads, and columns a model holds as parameters whether a row sets them or not.
"""
free_fields(::Type) = ()

run_fields(::Type{<:KiteGeometry.Point}) = (:pos_ENU,)
free_fields(::Type{<:KiteGeometry.Point}) = (:extra_mass,)
free_fields(::Type{PointModel}) = (:body_frame_damping, :world_frame_damping, :area,
                                   :drag_coeff, :fix_sphere, :fix_static, :anchor_b,
                                   :apparent_mass, :ext_force_w)
free_fields(::Type{SystemDefinition}) = (:materials,)
free_fields(::Type{<:KiteGeometry.Segment}) = (:rest_length, :diameter, :material)
free_fields(T::Type{SegmentSpring}) = fieldnames(T)
run_fields(T::Type{TetherModel}) = fieldnames(T)
run_fields(::Type{StationModel}) = (:twist,)
free_fields(::Type{StationModel}) = (:moment_frac, :damping, :stiffness, :chord, :y_airf,
                                     :area)
free_fields(::Type{PulleyModel}) = (:efficiency, :damping, :brake, :friction_epsilon)
free_fields(::Type{<:KiteGeometry.Winch}) = (:gear_ratio, :drum_radius)
run_fields(::Type{<:WinchModel}) = (:init_vel, :friction_epsilon)
free_fields(::Type{<:WinchModel}) = (:brake, :speed_controlled, :coulomb_friction,
                                     :viscous_coefficient, :inertia_total)
run_fields(T::Type{<:Union{TorqueWinch, CascadedLengthWinch}}) = fieldnames(T)
run_fields(::Type{<:KiteGeometry.Wing}) = (:pos_ENU, :Q_KA2ENU)
run_fields(::Type{WingModel}) = (:angular_damping, :drag_corr)
free_fields(::Type{WingModel}) = (:group_points_moment,)
run_fields(::Type{<:KiteGeometry.Body}) = (:pos_ENU, :Q_KA2ENU)
free_fields(::Type{<:KiteGeometry.Body}) = (:extra_mass, :extra_inertia_KA)
run_fields(::Type{BodyModel}) = (:com_offset_b,)
free_fields(::Type{BodyModel}) = (:angular_damping, :world_frame_damping,
                                  :body_frame_damping, :fix_sphere, :fix_static,
                                  :ext_force_w, :ext_force_b, :ext_moment_b,
                                  :apparent_mass, :wind_disturb, :drag_frac)
run_fields(::Type{<:KiteGeometry.Tube}) = (:diameter, :pressure)
free_fields(::Type{<:KiteGeometry.Tube}) = (:material,)
free_fields(T::Type{<:Union{TimoshenkoTubeModel, ElasticTubeModel}}) = fieldnames(T)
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
free_fields(::Type{<:VortexStepMethod.BodyAerodynamics}) = (:cache,)
free_fields(::Type{<:VortexStepMethod.Wing}) = (:cache, :refined_section_left_idx)
free_fields(::Type{<:VortexStepMethod.Solver}) =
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
    run, free = run_fields(T), free_fields(T)
    for (i, name) in enumerate(fieldnames(T))
        (name in free || !isdefined(x, i)) && continue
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
