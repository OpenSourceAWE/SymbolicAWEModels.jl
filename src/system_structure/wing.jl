# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
Wing type and VSM-related wing code.

This file contains:
- AbstractWing, Wing structs (abstract aero types + VSMEngine live in types.jl;
  concrete aero modes live in src/aero_modes/)
- Wing constructors and helper functions
- VSM panel adjustment functions
"""

# ==================== ABSTRACT WING ==================== #

"""
    abstract type AbstractWing

Abstract base type for all wing implementations.

Concrete subtypes must implement rigid body dynamics and provide a reference frame
for attached points and stations.
"""
abstract type AbstractWing end

# ==================== WEIGHTED REF POINTS ==================== #

"""Single point from a Symbol ref."""
WeightedRefPoints(ref::Symbol) =
    WeightedRefPoints(NameRef[ref], Int64[], [1.0])

"""Single point from a String ref (converted to Symbol)."""
WeightedRefPoints(ref::AbstractString) =
    WeightedRefPoints(Symbol(ref))

"""
    WeightedRefPoints(id::Integer)

Single point from a resolved index. Stores in `ids`
(not `refs`) so `resolve!` is a no-op.
"""
WeightedRefPoints(id::Integer) =
    WeightedRefPoints(NameRef[], Int64[Int64(id)], [1.0])

"""
    WeightedRefPoints(refs::AbstractVector)

Equal-weight average of multiple ref points, or weighted
if elements are `(name, weight)` tuples.

Supports:
- `[:le, :te]` → equal-weight average
- `[(:le, 0.7), (:te, 0.3)]` → weighted combination
"""
function WeightedRefPoints(refs::AbstractVector)
    isempty(refs) && error(
        "WeightedRefPoints requires at least one " *
        "reference point, got empty vector")
    if refs[1] isa Tuple
        names = NameRef[to_name_ref(entry[1]) for entry in refs]
        weights = Float64[Float64(entry[2]) for entry in refs]
        validate_weights!(weights)
        return WeightedRefPoints(names, Int64[], weights)
    end
    names = NameRef[to_name_ref(v) for v in refs]
    n = length(names)
    WeightedRefPoints(names, Int64[], fill(1.0 / n, n))
end

# ==================== VSM ENGINE ==================== #

"""
    body_vsm_engine(body::Body, sym::Symbol)

Return the body's VSM engine; errors if the aero mode carries none
(e.g. AeroNone/AeroPlate).
"""
function body_vsm_engine(body::Body, sym::Symbol)
    aero = body_model(body).aero
    engine = vsm_engine(aero)
    engine === nothing && error(
        "Body $(getfield(body, :name)) aero mode " *
        "$(typeof(aero)) has no VSM engine; field `$sym` unavailable.")
    return engine
end

"""
    count_aero_log_points(wings) -> Int

Total extra `SysState` log slots contributed by the wings' aero modes
([`n_aero_log_points`](@ref)): 4 per VSM panel for VSM modes, 4 per section
quad for flat-plate wings, 0 by default.
"""
function count_aero_log_points(wings)
    total = 0
    for wing in wings
        total += n_aero_log_points(wing.aero, wing)
    end
    return total
end

# ==================== CONSTRUCTORS ==================== #

# Helper to convert to NameRef
to_name_ref(x::Integer) = Int(x)
to_name_ref(x) = Symbol(x)

"""Warn and normalize if weights don't sum to 1."""
function validate_weights!(weights::Vector{Float64})
    s = sum(weights)
    s > 0 || error(
        "Ref point weights sum to $s; " *
        "all weights must be positive")
    if !isapprox(s, 1.0; atol=1e-6)
        @warn "Ref point weights sum to $s, " *
            "normalizing to 1.0"
        weights ./= s
    end
end

"""Declare Wing as a generic function (not an extension of VortexStepMethod.Wing)."""
function Wing end

"""
    Wing(name, stations, Q_KA_to_ENU, pos_ENU, inertia_principal;
         angular_damping=[0.0, 150.0, 0.0], dynamics_type=RIGID_DYNAMICS, aero=nothing,
         z_ref_points=nothing, y_ref_points=nothing, origin=nothing, vsm=nothing)

Low-level `Wing` constructor. The `idx` and `station_idxs` are resolved by
`SystemStructure`.

# Arguments
- `name::Union{Int, Symbol}`: Name/identifier (e.g. `:main_wing`).
- `stations::Vector`: References to attached stations (names or indices).
- `Q_KA_to_ENU`: Body→world orientation quaternion before [`place!`](@ref) turns it.
- `pos_ENU::KVec3`: Body-origin position before [`place!`](@ref) moves it [m].
- `inertia_principal::KVec3`: Principal moments of inertia `[Ixx, Iyy, Izz]`.

# Keyword Arguments
- `angular_damping`: Per-axis spin damping [1/s] about the body axes, `dω/dt -=
  c .* (ω - Rᵀ·Ω)` with `Ω` the rotation of the wing's
  [`small_earth_frame`](@ref). A scalar is broadcast to all three axes.
- `world_frame_damping`, `body_frame_damping`: Per-mass translational damping
  [1/s] of the COM velocity, resolved on the world and body axes. `body_frame_damping`
  also damps the free points of the wing's tether, bridle and KCU chain
  ([`free_point_wings`](@ref)).
- `dynamics_type::WingType`: `RIGID_DYNAMICS` (default) or `PARTICLE_DYNAMICS`.
- `aero::AbstractAeroModel`: Aerodynamic model (defaults by `dynamics_type`).
- `group_points_moment::Bool=true`: When `false`, in-group (station) points
  add no moment to the wing body; their force still contributes. Runtime-switchable.
- `z_ref_points`, `y_ref_points`, `origin`: Body-frame reference points (raw refs).
  A VSM engine, when needed, lives in the `aero` mode (built by the VSM constructors).
"""
function Wing(name, stations::AbstractVector, Q_KA_to_ENU::AbstractVector,
              pos_ENU, inertia_principal;
              angular_damping=[0.0, 150.0, 0.0], world_frame_damping=0.0,
              body_frame_damping=0.0,
              dynamics_type::Union{Nothing,WingType}=nothing,
              aero::Union{Nothing,AbstractAeroModel}=nothing,
              wing_type::Union{Nothing,WingType}=nothing,
              group_points_moment::Bool=true,
              z_ref_points=nothing, y_ref_points=nothing, origin=nothing,
              principal_frame_method::PrincipalFrameMethod=EIGEN_DECOMP)
    # Handle deprecated wing_type keyword
    if !isnothing(wing_type)
        if !isnothing(dynamics_type)
            error("Cannot specify both `wing_type` and `dynamics_type`; `wing_type` is deprecated, use `dynamics_type`.")
        end
        @warn "Keyword argument `wing_type` is deprecated; use `dynamics_type` instead."
        dynamics_type = wing_type
    end
    # Apply defaults now that dynamics_type is resolved
    isnothing(dynamics_type) && (dynamics_type = RIGID_DYNAMICS)
    isnothing(aero) && (aero = dynamics_type == RIGID_DYNAMICS ?
        AeroLinearized() : AeroDirect())
    station_refs = Vector{NameRef}([to_name_ref(station) for station in stations])

    z_ref = isnothing(z_ref_points) ? nothing :
        (WeightedRefPoints(z_ref_points[1]), WeightedRefPoints(z_ref_points[2]))
    y_ref = isnothing(y_ref_points) ? nothing :
        (WeightedRefPoints(y_ref_points[1]), WeightedRefPoints(y_ref_points[2]))
    origin_rp = isnothing(origin) ? nothing : WeightedRefPoints(origin)

    # Mass properties and frames are placeholders filled by SystemStructure.
    body_type = dynamics_type == RIGID_DYNAMICS ? DYNAMIC : KINEMATIC
    damping_vec = broadcast_damping(angular_damping)
    return body_row(name, aero, wing_dynamics(dynamics_type); extra_mass=0.0,
        extra_inertia_b=Diagonal(inertia_principal), pos_ENU, Q_KA_to_ENU,
        type=string(body_type), angular_damping=Vector(damping_vec),
        world_frame_damping=Vector(broadcast_damping(world_frame_damping)),
        body_frame_damping=Vector(broadcast_damping(body_frame_damping)),
        fix_sphere=false, fix_static=false, ext_force_w=zeros(3), ext_force_b=zeros(3),
        ext_moment_b=zeros(3), principal_frame_method=string(principal_frame_method),
        inertia_principal=KVec3(inertia_principal), station_refs,
        group_points_moment, z_ref_points=z_ref, y_ref_points=y_ref, origin=origin_rp)
end

"""
    create_vsm_wing(set::Settings, vsm_set::VortexStepMethod.VSMSettings;
                    prn=true, sort_sections=true)

Create a `VortexStepMethod.Wing` geometry object from the settings provided.

This function checks for a `.obj` file in the model directory. If present it uses
`VortexStepMethod.ObjWing(obj_path; …)` to generate the aero geometry (airfoils
are extracted from the mesh; no `.dat` is needed). The mesh is sliced at panel
resolution — `ObjWing` defaults to one unrefined section per panel boundary
(`n_panels + 1`) — independent of the wing's station count; the twist
surfaces map onto the refined panels by distance later. The generated
`geometry.yaml` is cached under `<model_dir>/obj_geometry` and reused on later
runs. When no `.obj` is present each wing is built from its own `geometry_file`,
or from the project file's `aero_geometry:` where it names none. Aero only —
mass properties are handled separately (see [`VSMWing`](@ref) and
[`ObjAdapter`](@ref)).
"""
function create_vsm_wing(set::Settings, vsm_set::VortexStepMethod.VSMSettings;
                         prn=true, sort_sections=true)
    model_dir = get_data_path()
    obj_path = joinpath(model_dir, set.model)

    if isfile(obj_path)
        prn && @info "Generating wing aero geometry from .obj file"
        n_panels = isempty(vsm_set.wings) ? 56 : vsm_set.wings[1].n_panels
        return VortexStepMethod.ObjWing(obj_path;
            n_panels, crease_frac=set.crease_frac,
            output_dir=joinpath(model_dir, "obj_geometry"), verbose=prn)
    end

    prn && @info "Using provided VSMSettings for wing creation"
    aero_geometry = optional_project_file("aero_geometry")
    for wing_settings in vsm_set.wings
        geometry_file = wing_settings.geometry_file
        if isempty(geometry_file)
            geometry_file = something(aero_geometry, "")
        elseif !isabspath(geometry_file)
            geometry_file = joinpath(model_dir, basename(geometry_file))
        end
        wing_settings.geometry_file = geometry_file
    end
    return VortexStepMethod.Wing(vsm_set; sort_sections)
end

"""
    build_vsm_solver(vsm_aero, vsm_set, dynamics_type, n_stations)

Build the VortexStepMethod `Solver` with `vsm_set`'s solver settings, sized for the
unrefined sections the wing is solved with: one per station for a `PARTICLE_DYNAMICS`
wing with stations, which [`match_aero_sections_to_structure!`](@ref) re-sections onto
them, otherwise those of `vsm_aero`.
"""
function build_vsm_solver(vsm_aero::VortexStepMethod.BodyAerodynamics{P}, vsm_set,
                          dynamics_type, n_stations) where {P}
    n_sections = dynamics_type == PARTICLE_DYNAMICS && n_stations > 0 ?
        n_stations : VortexStepMethod.n_unrefined_sections(vsm_aero)
    return VortexStepMethod.Solver(P, n_sections;
        VortexStepMethod.solver_kwargs(vsm_set.solver_settings)...)
end

"""
    build_vsm_engine(set, vsm_set, dynamics_type; n_stations=0,
                     point_to_vsm_point=nothing, wing_segments=nothing,
                     aero_scale_chord=0.0, aero_z_offset=0.0)

Build a [`VSMEngine`](@ref): create the VortexStepMethod `vsm_wing`/`vsm_aero`/
`vsm_solver` and size the linearization state vectors. Aero-state sizes are
placeholders for `RIGID_DYNAMICS` (using the mesh's `n_unrefined_sections` as the
station-count proxy) and resized by `SystemStructure` once stations
are resolved.

# Keywords
- `n_stations`: the wing's station count, which sizes the solver
  ([`build_vsm_solver`](@ref)).
- `point_to_vsm_point`, `wing_segments`: VSM structural↔panel maps.
- `aero_scale_chord`, `aero_z_offset`: VSM force/panel adjustments.
- `unsteady`: the wing's [`UnsteadyAero`](@ref) corrections; `nothing` takes the
  defaults, which are all off.
"""
function build_vsm_engine(set::Settings, vsm_set::VortexStepMethod.VSMSettings,
                          dynamics_type::WingType; n_stations=0,
                          point_to_vsm_point=nothing, wing_segments=nothing,
                          aero_scale_chord=0.0, aero_z_offset=0.0, unsteady=nothing)
    vsm_wing = create_vsm_wing(set, vsm_set; prn=false, sort_sections=false)
    vsm_aero = VortexStepMethod.BodyAerodynamics([vsm_wing])
    vsm_solver = build_vsm_solver(vsm_aero, vsm_set, dynamics_type, n_stations)

    if dynamics_type == PARTICLE_DYNAMICS
        num_aero_outputs = 0
        num_aero_inputs = 0
    else
        n_stations_est = vsm_wing.n_unrefined_sections
        num_aero_outputs = 6 + n_stations_est
        num_aero_inputs = 5 + n_stations_est
    end

    return VSMEngine(vsm_aero, vsm_wing, vsm_solver,
        zeros(SimFloat, num_aero_inputs),
        zeros(SimFloat, num_aero_outputs),
        zeros(SimFloat, num_aero_outputs, num_aero_inputs),
        point_to_vsm_point, wing_segments,
        SimFloat(aero_scale_chord), SimFloat(aero_z_offset),
        isnothing(unsteady) ? UnsteadyAero() : unsteady)
end

"""
    VSMWing(name, set, stations, vsm_set; angular_damping=[0.0, 150.0, 0.0], ...)

Construct a [`Wing`](@ref) with Vortex Step Method aerodynamics. Builds the
[`VSMEngine`](@ref) (`vsm_wing`/`vsm_aero`/`vsm_solver`) internally and attaches
it to the wing.

# Arguments
- `name::Union{Int, Symbol}`: Name/identifier for the wing.
- `set::Settings`: Settings object for VSM configuration.
- `stations::Vector`: References to stations (names or indices).
- `vsm_set`: VSM settings for engine creation. Required for VSM-backed aero
  modes ([`AbstractVSMAero`](@ref)); may be `nothing` for engine-less modes
  like [`AeroNone`](@ref).

# Keyword Arguments
- `Q_KA_to_ENU`, `pos_ENU`, `inertia_diag`: Placeholders that [`SystemStructure`](@ref)
  overwrites from the wing's points and mesh.
- `extra_mass`, `com`, `unit_inertia`: the wing body's own mass [kg], COM and
  per-unit-mass inertia, without its points (see [`Body`](@ref)); `com` and
  `unit_inertia` default to the `.obj` mesh's.
- `angular_damping`: Per-axis spin damping [1/s]; a scalar is broadcast.
- `dynamics_type::WingType=RIGID_DYNAMICS`: Aerodynamic model type.
- `aero::AbstractAeroModel`: Aerodynamic model (defaults by `dynamics_type`).
- `group_points_moment::Bool=true`: When `false`, in-group (station) points
  add no moment to the wing body; their force still contributes. Runtime-switchable.
- `point_to_vsm_point`, `wing_segments`: VSM structural↔panel maps.
- `z_ref_points`, `y_ref_points`, `origin`: Body-frame references.
- `aero_scale_chord`, `aero_z_offset`: VSM force/panel adjustments.
"""
function VSMWing(name, set::Settings,
                 stations::AbstractVector,
                 vsm_set::Union{Nothing, VortexStepMethod.VSMSettings};
                 Q_KA_to_ENU::Union{Nothing,AbstractVector}=nothing,
                 pos_ENU::Union{Nothing,AbstractVector}=nothing,
                 angular_damping=[0.0, 150.0, 0.0], inertia_diag=nothing,
                 extra_mass=nothing,
                 com=nothing,
                 unit_inertia=nothing,
                 dynamics_type::Union{Nothing,WingType}=nothing,
                 aero::Union{Nothing,AbstractAeroModel}=nothing,
                 wing_type::Union{Nothing,WingType}=nothing,
                 group_points_moment::Bool=true,
                 point_to_vsm_point::Union{Nothing, Dict{Int64, Tuple{Int64, Symbol}}}=nothing,
                 wing_segments::Union{Nothing, Vector{Tuple{Int64, Int64}}}=nothing,
                 z_ref_points=nothing,
                 y_ref_points=nothing,
                 origin=nothing,
                 aero_scale_chord::SimFloat=0.0,
                 aero_z_offset::SimFloat=0.0,
                 principal_frame_method::PrincipalFrameMethod=EIGEN_DECOMP)

    # Handle deprecated wing_type keyword
    if !isnothing(wing_type)
        if !isnothing(dynamics_type)
            error("Cannot specify both `wing_type` and `dynamics_type`; `wing_type` is deprecated, use `dynamics_type`.")
        end
        @warn "Keyword argument `wing_type` is deprecated; use `dynamics_type` instead."
        dynamics_type = wing_type
    end
    isnothing(dynamics_type) && (dynamics_type = RIGID_DYNAMICS)

    # Validation
    if dynamics_type == PARTICLE_DYNAMICS
        @assert !isnothing(origin)
            "PARTICLE_DYNAMICS wings require origin to define KCU position"
        if !isnothing(pos_ENU)
            @warn "Wing '$name': pos_ENU is unused for " *
                "PARTICLE_DYNAMICS wings (position comes from " *
                "origin point)"
            pos_ENU = nothing
        end
    else
        @assert isnothing(point_to_vsm_point)
            "RIGID_DYNAMICS wings: no point_to_vsm_point"
    end

    # Engine-less modes (AeroNone/AeroPlate) need no vsm_set.
    isnothing(aero) && (aero = dynamics_type == RIGID_DYNAMICS ?
        AeroLinearized() : AeroDirect())
    if aero isa AbstractVSMAero
        isnothing(vsm_set) && error(
            "Wing '$name': aero mode $(typeof(aero)) needs VSM geometry " *
            "but no vsm_set was provided.")
        aero = attach_engine!(aero, build_vsm_engine(set, vsm_set, dynamics_type;
            n_stations=length(stations), point_to_vsm_point, wing_segments,
            aero_scale_chord, aero_z_offset))
        seed_wing_inertia!(aero.engine.vsm_wing, set, com, unit_inertia)
    end

    # Placeholders — overwritten by SystemStructure
    isnothing(Q_KA_to_ENU) && (Q_KA_to_ENU = SimFloat[1, 0, 0, 0])
    isnothing(pos_ENU) && (pos_ENU = zeros(KVec3))
    inertia_vec = isnothing(inertia_diag) ?
        ones(MVector{3, SimFloat}) : inertia_diag

    wing = Wing(name, stations, Q_KA_to_ENU, pos_ENU, inertia_vec;
        angular_damping, dynamics_type, aero, group_points_moment, z_ref_points,
        y_ref_points, origin, principal_frame_method)
    isnothing(extra_mass) || (wing.extra_mass = SimFloat(extra_mass))
    return wing
end

"""
    seed_wing_inertia!(vsm_wing, set, com, unit_inertia)

Seed a VSM mesh's per-unit-mass inertia `vsm_wing.inertia_tensor` (3×3, [m²]) and
COM `vsm_wing.T_cad_body = -com` so the SystemStructure inertia pipeline
([`normalized_inertia`](@ref)) uses them instead of the point-mass fallback.
`unit_inertia` accepts either the symmetric 6-vector `[Ixx,Iyy,Izz,Ixy,Ixz,Iyz]`
or a full 3×3. When `com`/`unit_inertia` are omitted they auto-compute from the
`.obj` at `joinpath(get_data_path(), set.model)` if present; with neither given
and no `.obj`, this is a no-op (point-mass fallback stays in effect).
"""
function seed_wing_inertia!(vsm_wing, set::Settings, com, unit_inertia)
    tensor = isnothing(unit_inertia) ? nothing :
        (unit_inertia isa AbstractMatrix ? Matrix{SimFloat}(unit_inertia) :
         Matrix{SimFloat}(ObjAdapter.unit_inertia_matrix(unit_inertia)))
    com_val = isnothing(com) ? nothing : KVec3(com)
    if isnothing(tensor) || isnothing(com_val)
        obj_path = joinpath(get_data_path(), set.model)
        if isfile(obj_path)
            com_auto, tensor_auto = ObjAdapter.unit_inertia_from_obj(obj_path)
            isnothing(com_val) && (com_val = KVec3(com_auto))
            isnothing(tensor) && (tensor = Matrix{SimFloat}(tensor_auto))
        end
    end
    (isnothing(tensor) || isnothing(com_val)) && return nothing
    vsm_wing.inertia_tensor = tensor
    vsm_wing.T_cad_body .= -com_val
    return nothing
end

# ==================== PLATE WING ==================== #

"""
    PlateWing(name, stations, calc_cl, calc_cd;
              dynamics_type=PARTICLE_DYNAMICS, angular_damping=[0.0, 150.0, 0.0],
              drag_corr=0.93,
              z_ref_points=nothing, y_ref_points=nothing, origin=nothing)

Construct a flat-plate [`Wing`](@ref) (no VSM engine; `vsm === nothing`). Each
flat-plate section is a 1-point `STATIC` [`Station`](@ref) carrying the
section's body-frame reference frame, area, and prescribed twist; the shared
polar lookups live on the wing's [`AeroPlate`](@ref) `aero` model. Supports both
`RIGID_DYNAMICS` and `PARTICLE_DYNAMICS`.

# Arguments
- `name`: Wing name/identifier.
- `stations`: References (names or indices) to the wing's flat-plate
  sections — each a 1-point `STATIC` [`Station`](@ref).
- `calc_cl`: CL lookup callable(alpha_deg) → CL.
- `calc_cd`: CD lookup callable(alpha_deg) → CD.

# Keyword Arguments
- `dynamics_type`: `RIGID_DYNAMICS` or `PARTICLE_DYNAMICS` (default).
- `angular_damping`: Per-axis spin damping [1/s]; a scalar is broadcast.
- `drag_corr`: Drag correction factor (stored on the `AeroPlate` model).
- `z_ref_points`, `y_ref_points`, `origin`: Body-frame references.
"""
function PlateWing(name, stations::AbstractVector,
                   calc_cl, calc_cd;
                   dynamics_type::WingType=PARTICLE_DYNAMICS,
                   angular_damping=[0.0, 150.0, 0.0],
                   drag_corr=0.93,
                   z_ref_points=nothing,
                   y_ref_points=nothing,
                   origin=nothing)
    return Wing(name, stations, SimFloat[1, 0, 0, 0],
                zeros(KVec3), ones(MVector{3, SimFloat});
                angular_damping, dynamics_type, aero=AeroPlate(calc_cl, calc_cd; drag_corr),
                z_ref_points, y_ref_points, origin)
end

# ==================== HELPER FUNCTIONS ==================== #

"""
    frame_sections(vsm_wing)

Every VSM section whose LE/TE are stored in the wing frame — `refined_sections`,
`non_deformed_sections` and `unrefined_sections` — as one iterator so a frame
transform reaches all three. The lists hold independent `Section` objects (VSM
copies on refine), so each is moved exactly once.
"""
frame_sections(vsm_wing) = Iterators.flatten((
    vsm_wing.refined_sections, vsm_wing.non_deformed_sections,
    vsm_wing.unrefined_sections))

"""
    adjust_vsm_panels_to_origin!(vsm_wing, origin_offset)

Adjust VSM panel positions when body frame origin changes.

When RIGID_DYNAMICS wings are loaded from YAML, the panel positions in aero_geometry.yaml
are specified in an absolute body frame. However, the body frame origin is adjusted
to the mean position of all wing-nodes. This function updates all panel positions
to be relative to the new origin by subtracting the offset.

# Arguments
- `vsm_wing`: VortexStepMethod.Wing with sections to adjust
- `origin_offset`: Vector [x, y, z] to subtract from panel positions
"""
function adjust_vsm_panels_to_origin!(vsm_wing, origin_offset)
    for section in frame_sections(vsm_wing)
        section.LE_point .-= origin_offset
        section.TE_point .-= origin_offset
    end
end

"""
    rotate_vsm_sections!(vsm_wing, R)

Rotate all VSM section LE/TE points by rotation matrix `R`.

Used during initialization to transform sections from the frame they are
authored in to the body frame. After the first step, `refresh_aero!()`
updates positions from `pos_b` (already in body frame).
"""
function rotate_vsm_sections!(vsm_wing, R)
    for section in frame_sections(vsm_wing)
        section.LE_point .= R * section.LE_point
        section.TE_point .= R * section.TE_point
    end
end

"""
    apply_aero_z_offset!(vsm_wing, aero_z_offset)

Apply z-axis offset to VSM panel positions in body frame.

For RIGID_DYNAMICS wings, this shifts the aerodynamic center of pressure
in the positive z-direction (body frame) to adjust the moment arm.
This is applied AFTER the COM adjustment.

# Arguments
- `vsm_wing`: VortexStepMethod.Wing with sections to adjust
- `aero_z_offset`: Distance to shift panels in +z direction [m]
"""
function apply_aero_z_offset!(vsm_wing, aero_z_offset)
    abs(aero_z_offset) > 1e-10 || return nothing
    offset_vec = [0.0, 0.0, aero_z_offset]
    for section in frame_sections(vsm_wing)
        section.LE_point .+= offset_vec
        section.TE_point .+= offset_vec
    end
    return nothing
end

"""
    calc_pos(wing::Wing, gamma, frac)

Calculate a position on the kite based on spanwise (`gamma`) and chordwise (`frac`) parameters.
"""
function calc_pos(wing::VortexStepMethod.Wing, gamma, frac)
    le_pos = [wing.le_interp[i](gamma) for i in 1:3]
    chord = [wing.te_interp[i](gamma) for i in 1:3] .- le_pos
    pos = le_pos .+ chord .* frac
    return pos
end

# ==================== BODY FRAMES ==================== #

"""
    get_ref_position_from_points(points, ref_pt; field=:pos_w)

Weighted position from structural points. `field` selects
which point coordinate to read (`:pos_w` or `:pos_ENU`).
"""
function get_ref_position_from_points(
    points::AbstractVector,
    ref_pt::WeightedRefPoints;
    field::Symbol=:pos_w,
)
    pos = zero(KVec3)
    for (idx, w) in zip(ref_pt.ids, ref_pt.weights)
        pos += w * getproperty(points[idx], field)
    end
    return pos
end

"""
    calc_particle_dynamics_wing_frame(points, z_ref_points, y_ref_points, origin;
                                      field=:pos_w)

Calculate R_b_to_w rotation matrix and origin position
from structural point positions, each point's `field`.

# Algorithm
1. Weighted ref point positions
2. Z-axis (normal): z_p1 → z_p2
3. X-axis (chord): Y_temp × Z
4. Y-axis (span): Z × X (orthogonal, right-handed)
5. Origin from weighted `origin` ref points
"""
function calc_particle_dynamics_wing_frame(
    points::AbstractVector,
    z_ref_points::Tuple{WeightedRefPoints,
                        WeightedRefPoints},
    y_ref_points::Tuple{WeightedRefPoints,
                        WeightedRefPoints},
    origin::WeightedRefPoints;
    field::Symbol=:pos_w,
)
    z_p1, z_p2 = z_ref_points
    y_p1, y_p2 = y_ref_points

    pos_z1 = get_ref_position_from_points(points, z_p1; field)
    pos_z2 = get_ref_position_from_points(points, z_p2; field)
    pos_y1 = get_ref_position_from_points(points, y_p1; field)
    pos_y2 = get_ref_position_from_points(points, y_p2; field)

    # Z direction (normal to wing, normalized)
    z_axis = normalize(pos_z2 - pos_z1)

    # Y temp direction (not necessarily orthogonal)
    y_temp = normalize(pos_y2 - pos_y1)

    # X = Y_temp × Z (chord, orthogonal to Z)
    x_axis = normalize(y_temp × z_axis)

    # Y = Z × X (orthogonal, right-handed)
    y_axis = z_axis × x_axis

    R_b_to_w = hcat(x_axis, y_axis, z_axis)
    origin_pos = get_ref_position_from_points(points, origin; field)

    return R_b_to_w, origin_pos
end

"""
    init_undeformed_offsets!(bodies, points)

Set every rigid wing node's `pos_undeformed_b`, its offset from the wing's centre of
mass in the body frame, from the initial pose.
"""
function init_undeformed_offsets!(bodies, points)
    for body in bodies
        body.dynamics_type == RIGID_DYNAMICS || continue
        R_initial = initial_rotation(body)
        com_initial = body.pos_ENU .+ R_initial * body.com_offset_b
        for point in points
            if point.is_wing_node && point.wing_idx == body.idx
                point.pos_undeformed_b .= R_initial' * (point.pos_ENU - com_initial)
            end
        end
    end
    return nothing
end
