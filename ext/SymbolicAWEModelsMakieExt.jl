# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

module SymbolicAWEModelsMakieExt

using MakieControlPlots.Makie
import MakieControlPlots
import MakieControlPlots: plot
using LinearAlgebra
using StaticArrays
using Statistics
using Printf
using Dates
using LaTeXStrings
using KiteUtils
using KiteUtils: SysLog
using SymbolicAWEModels
using SymbolicAWEModels: wing_body, point_wing, wing_node,
    tube_columns, quaternion_to_rotation_matrix, body_position_slot
using SymbolicAWEModels.KiteGeometry: rotate_v_around_k
using VortexStepMethod
using GeometryBasics

# Global storage for plot observables (for time-based plotting)
const PLOT_GEOMETRY_OBS = Ref{Union{Nothing, Observable}}(nothing)  # Single trigger observable
const PLOT_SEGMENT_COLORS_OBS = Ref{Union{Nothing, Observable}}(nothing)  # Separate for force coloring
const PLOT_SCENE = Ref{Union{Nothing, Scene}}(nothing)
const PLOT_RELEVANT_PLOTS = Ref{Union{Nothing, Vector}}(nothing)
# All plot layers by key (:bodies, :wings, :beam_tubes, :vsm, :airfoils, …), so
# the replay checkboxes can toggle each layer's visibility.
const PLOT_LAYERS = Ref{Union{Nothing, Dict{Symbol, Any}}}(nothing)
const PLOT_MODEL = Ref{Union{Nothing, SymbolicAWEModel}}(nothing)
const PLOT_VECTOR_SCALE = Ref{Float64}(1.0)
const PLOT_FORCE_COLOR = Ref{Bool}(false)
const PLOT_SEGMENT_COLOR = Ref{Any}(RGBf(0.25, 0.25, 0.25))
const PLOT_ZOOMED_IN = Ref{Bool}(false)
const PLOT_ZOOM_RELMARGIN = Ref{Float64}(0.2)
const PLOT_ZOOM_SEGMENT_IDX = Ref{Int}(-1)  # Which segment we're zoomed into (-1 = none)
const PLOT_ZOOM_BODY_IDX = Ref{Int}(-1)     # Which rigid body we're zoomed into (-1 = none)
const PLOT_BODY_FRAME = Ref{Bool}(false)  # Whether body frame tracking is active
const PLOT_CAMERA_DISTANCE = Ref{Union{Nothing, Float64}}(nothing)  # Stored camera distance
const PLOT_CAMERA_PAN = Ref{NTuple{3, Float64}}((1.0, 0.0, 0.0))  # (zoom, pan_horizontal, pan_vertical)
const PLOT_CAMERA_TILT = Ref{NTuple{2, Float64}}((0.0, 0.0))  # body-frame view tilt (horizontal, vertical) in degrees
const PLOT_PREV_BODY_FRAME = Ref{Bool}(false)  # Previous body frame state
const PLOT_PREV_ZOOMED_IN = Ref{Bool}(false)  # Previous zoomed state
const PLOT_PREV_SEGMENT_IDX = Ref{Int}(-1)  # Previous segment index
const PLOT_WORLD_EYEPOS = Ref{Union{Nothing, Vec3f}}(nothing)
const PLOT_WORLD_LOOKAT = Ref{Union{Nothing, Vec3f}}(nothing)
const PLOT_BODY_DISTANCE = Ref{Union{Nothing, Float64}}(nothing)
const PLOT_BODY_PREV_WING_POS = Ref{Union{Nothing, Vec3f}}(nothing)
# Wing orientation at the previous body-frame frame; with PLOT_BODY_PREV_WING_POS
# it re-anchors the user's camera onto the moving wing.
const PLOT_BODY_PREV_R = Ref{Union{Nothing, SMatrix{3, 3, Float32, 9}}}(nothing)

"""World position of point `i` of the run `sam` [m]."""
point_pos(sam, i) = run_value(sam, Val(:points), i, Val(:pos_w))

"""World position of the origin of body `body_idx` of the run `sam` [m]."""
body_pos(sam, body_idx) = run_value(sam, Val(:bodies), body_idx, Val(:pos_w))

"""Body→world rotation of body `body_idx` of the run `sam`."""
body_R(sam, body_idx) = run_value(sam, Val(:bodies), body_idx, Val(:R_b_to_w))

"""World position of the origin of wing `wing_idx` of the run `sam` [m]."""
wing_pos(sam, wing_idx) = body_pos(sam, wing_body(sam, wing_idx))

"""Body→world rotation of wing `wing_idx` of the run `sam`."""
wing_R(sam, wing_idx) = body_R(sam, wing_body(sam, wing_idx))

"""The indices of the two points segment `k` of the run `sam` connects."""
segment_ends(sam, k) = sam.definition.segments[k].points

"""Whether point `i` of the run `sam` is a wing node of wing `wing_idx`."""
wing_point(sam, i, wing_idx) =
    point_wing(sam, i) == wing_idx && wing_node(sam.definition, i)

"""
    wing_log_pos(sl, sam, wing_idx, k)

World position of wing `wing_idx` of the run `sam` at log frame `k`, read from the slot
of its body in the `SysLog`. Older logs lack that slot; in that case fall back to the
mean of the wing's wing-node structural points (or all points).
"""
function wing_log_pos(sl, sam, wing_idx, k)
    i = body_position_slot(sam, wing_body(sam, wing_idx))
    if i <= length(sl.X[k])
        return SVector{3, Float64}(
            sl.X[k][i], sl.Y[k][i], sl.Z[k][i])
    end
    idxs = [i for i in eachindex(sam.definition.points) if wing_point(sam, i, wing_idx)]
    isempty(idxs) && (idxs = eachindex(sl.X[k]))
    return SVector{3, Float64}(
        mean(@view sl.X[k][idxs]),
        mean(@view sl.Y[k][idxs]),
        mean(@view sl.Z[k][idxs]))
end

# Multi-system plotting support
const PLOT_MULTI_GEOMETRY_OBS = Ref{Union{Nothing, Vector{Observable}}}(nothing)

"""
    finite_force_arrows(origins, forces, scale) -> (origins, directions)

Arrows for `forces`, scaled so the largest is `scale` long. Non-finite forces are
dropped before the rest are sized, so one unset load cannot blank the layer through
the shared scale.
"""
function finite_force_arrows(origins, forces, scale)
    keep = [i for i in eachindex(forces) if all(isfinite, forces[i])]
    isempty(keep) && return (Point3f[], Vec3f[])
    max_force = maximum(norm(forces[i]) for i in keep)
    max_force > 0 || return (Point3f[], Vec3f[])
    return (origins[keep], [forces[i] * (scale / max_force) for i in keep])
end

"""
    segment_base_colors(sam, segment_color) -> Vector{RGBAf}

One colour per segment of the run `sam` from `segment_color`: a single colour for all of
them, a vector holding one per segment, or a function of the segment's definition row
returning its colour.
"""
segment_base_colors(sam, segment_color) =
    fill(to_color(segment_color), length(sam.definition.segments))

function segment_base_colors(sam, segment_color::AbstractVector)
    n_segments = length(sam.definition.segments)
    length(segment_color) == n_segments || throw(ArgumentError(
        "segment_color holds $(length(segment_color)) colours for " *
        "$n_segments segments"))
    return RGBAf[to_color(color) for color in segment_color]
end

segment_base_colors(sam, segment_color::Function) =
    RGBAf[to_color(segment_color(segment)) for segment in sam.definition.segments]

"""
    segment_display_colors(sam, segment_color, force_color)

One colour per segment of the run `sam`: `segment_base_colors`, or, when `force_color` is
set, a green-to-red ramp over the segments whose spring force is known. A segment with no
force, and every segment when the known forces are all equal, keeps its base colour.
"""
function segment_display_colors(sam, segment_color, force_color)
    colors = segment_base_colors(sam, segment_color)
    force_color || return colors
    forces = [run_value(sam, Val(:segments), k, Val(:force))
              for k in eachindex(sam.definition.segments)]
    # One unknown force must not blank the layer through the shared scale.
    known = filter(isfinite, forces)
    isempty(known) && return colors
    min_force, force_range = minimum(known), maximum(known) - minimum(known)
    force_range > 0 || return colors
    for (k, force) in enumerate(forces)
        isfinite(force) || continue
        fraction = (force - min_force) / force_range
        colors[k] = RGBAf(fraction, 1.0 - fraction, 0.0, 1.0)
    end
    return colors
end

"""
    refresh_segment_colors!(sam)

Write the current segment colours of the run `sam` into the observable the drawn
segments read.
"""
function refresh_segment_colors!(sam)
    isnothing(PLOT_SEGMENT_COLORS_OBS[]) && return nothing
    PLOT_SEGMENT_COLORS_OBS[][] = segment_display_colors(sam,
        PLOT_SEGMENT_COLOR[], PLOT_FORCE_COLOR[])
    return nothing
end

function SymbolicAWEModels.plot_wing_aero!(ax, sam, wing_idx,
        mode::SymbolicAWEModels.AbstractAeroModel;
        use_observables=false, geometry_obs=nothing, border_linewidth=1.5,
        transparency=true)
    return nothing
end

function SymbolicAWEModels.plot_wing_aero!(ax, sam, wing_idx,
        mode::SymbolicAWEModels.AbstractVSMAero;
        use_observables=false, geometry_obs=nothing, border_linewidth=1.5,
        transparency=true)
    return plot!(ax, mode.vsm_aero; R_b_w=wing_R(sam, wing_idx),
                 T_b_w=aero_plot_translation(sam, wing_idx), use_observables,
                 border_linewidth, transparency)
end

function SymbolicAWEModels.plot_wing_aero!(ax, sam, wing_idx, mode::AeroPlate;
        use_observables=false, geometry_obs=nothing, border_linewidth=1.5,
        transparency=true)
    quad_vertices() = [Point3f(corner)
        for station_idx in SymbolicAWEModels.wing_station_idxs(sam, wing_idx)
        for corner in SymbolicAWEModels.plate_corners(sam, station_idx,
                                                      wing_R(sam, wing_idx))]
    initial = quad_vertices()
    isempty(initial) && return nothing

    nan_point = Point3f(NaN, NaN, NaN)
    quad_borders(verts) = [point
        for quad_num in 1:(length(verts) ÷ 4)
        for point in (verts[4quad_num-3], verts[4quad_num-2],
                      verts[4quad_num-1], verts[4quad_num],
                      verts[4quad_num-3], nan_point)]
    faces = GLTriangleFace[]
    for quad_num in 1:(length(initial) ÷ 4)
        base = 4 * (quad_num - 1)
        push!(faces, GLTriangleFace(base + 1, base + 2, base + 3))
        push!(faces, GLTriangleFace(base + 1, base + 3, base + 4))
    end

    animate = use_observables && !isnothing(geometry_obs)
    vertices = animate ?
        @lift(begin; $geometry_obs; quad_vertices(); end) : initial
    p = mesh!(ax, vertices, faces; color=(:red, 0.2), transparency)
    borders = animate ?
        @lift(quad_borders($vertices)) : quad_borders(initial)
    lines!(ax, borders; color=:black, linewidth=border_linewidth, transparency)
    return p
end

SymbolicAWEModels.update_wing_aero_plot!(sam, wing_idx,
    ::SymbolicAWEModels.AbstractAeroModel) = nothing

SymbolicAWEModels.update_wing_aero_plot!(sam, wing_idx,
    mode::SymbolicAWEModels.AbstractVSMAero) =
    plot!(mode.vsm_aero; R_b_w=wing_R(sam, wing_idx),
          T_b_w=aero_plot_translation(sam, wing_idx))

"""
    aero_plot_translation(sam, wing_idx)

World-frame translation for the VSM panels of wing `wing_idx` of the run `sam` with
`aero_z_offset` removed, so panels render at the structural pose instead of the shifted
aero pose.
"""
aero_plot_translation(sam, wing_idx) = wing_pos(sam, wing_idx) .-
    wing_R(sam, wing_idx) * [0.0, 0.0, sam.aero[wing_idx].aero_z_offset]

"""
    aero_mapping_segments(sam) -> (segments, receivers, line_groups, receiver_ids)

World-frame geometry of the `AeroPressure` build-time coupling map of the run `sam`: one
`(surface_node, receiver_point)` pair per mapped airfoil contour node — the contour
node lofted from `loft_contour_node` and transformed with the same pose as the drawn
panels ([`aero_plot_translation`](@ref)) — plus the unique structural `WING` receiver
positions. `segments` is a flat `Point3f` vector (endpoint pairs, for
`linesegments!`); `line_groups` is the receiver point index each line maps to (one per
line, for per-group coloring) and `receiver_ids` the sorted unique receiver indices
matching `receivers`. Empty when no wing uses `AeroPressure`.
"""
function aero_mapping_segments(sam)
    segments = Point3f[]
    line_groups = Int[]
    for (wing_idx, mode) in enumerate(sam.aero)
        mode isa SymbolicAWEModels.AeroPressure || continue
        isempty(mode.station_point) && continue
        translation = aero_plot_translation(sam, wing_idx)
        R_b_to_w = wing_R(sam, wing_idx)
        for (i, panel) in enumerate(mode.vsm_aero.panels)
            panel.section_aero === nothing && continue
            xc, yc, _, _ = VortexStepMethod.section_surface(
                panel.section_aero, 0.0, panel.delta)
            assigned = mode.station_point[i]
            for k in eachindex(xc)
                node_b = SymbolicAWEModels.loft_contour_node(panel, xc, yc, k)
                node_w = translation .+ R_b_to_w * node_b
                push!(segments, Point3f(node_w...))
                push!(segments, Point3f(point_pos(sam, assigned[k])...))
                push!(line_groups, assigned[k])
            end
        end
    end
    receiver_ids = sort!(unique(line_groups))
    receivers = [Point3f(point_pos(sam, i)...) for i in receiver_ids]
    return segments, receivers, line_groups, receiver_ids
end

"""
    aero_mapping_overlay!(ax, sam; colormap, alpha, linewidth, receiver_color,
                          receiver_size, show, transparency) -> plots

Draw the `AeroPressure` surface→receiver mapping of the run `sam` onto `ax`: a line from
each airfoil surface node to its matched `WING` receiver (colored per receiver node from
`colormap`, `alpha`), and the receiver points. `show` sets initial visibility; press
`m` in an interactive window to toggle. Returns `(lines, receivers)` plots, or
`nothing` when the model has no `AeroPressure` wing. Used by
`plot(sam; aero_mapping=true)`.
"""
function aero_mapping_overlay!(ax, sam; colormap=:turbo, alpha=0.7, linewidth=1.0,
                               receiver_color=:red, receiver_size=10, show=true,
                               transparency=true)
    segments, receivers, line_groups, receiver_ids = aero_mapping_segments(sam)
    if isempty(segments)
        @warn "aero_mapping=true but the model has no AeroPressure wing " *
              "(build with aero_mode=AeroPressure()); overlay skipped."
        return nothing
    end
    group_of = Dict(id => k for (k, id) in enumerate(receiver_ids))
    palette = Makie.resample_cmap(colormap, max(length(receiver_ids), 2))
    ## linesegments! colors are per-vertex, so each line's color is pushed twice.
    vertex_colors = RGBAf[]
    for g in line_groups
        c = palette[group_of[g]]
        col = RGBAf(c.r, c.g, c.b, alpha)
        push!(vertex_colors, col, col)
    end
    map_lines = linesegments!(ax, segments; color=vertex_colors, linewidth, transparency)
    map_pts = scatter!(ax, receivers; color=receiver_color, markersize=receiver_size,
                       transparency)
    map_lines.visible[] = show
    map_pts.visible[] = show
    on(events(ax).keyboardbutton) do event
        if event.action == Keyboard.press && event.key == Keyboard.m
            vis = !map_lines.visible[]
            map_lines.visible[] = vis
            map_pts.visible[] = vis
        end
        return Consume(false)
    end
    return (lines=map_lines, receivers=map_pts)
end

"""
    body_frame_arrows(frames, scale)

Build flat `(origins, directions)` arrays of RGB body-frame axes (x→red,
y→green, z→blue) for a list of `(position, rotation_matrix)` frames, each axis
scaled by `scale`. Shared by the wing and rigid-body renderers.
"""
function body_frame_arrows(frames, scale)
    origins = Point3f[]
    directions = Vec3f[]
    for (position, R) in frames
        origin_pos = Point3f(position)
        for i in 1:3
            push!(origins, origin_pos)
            push!(directions, Vec3f(R[:, i]) * scale)
        end
    end
    return origins, directions
end

"""World-frame `(position, R_b_to_w)` per wing of the run `sam`."""
wing_frames(sam) = [(wing_pos(sam, wing_idx), wing_R(sam, wing_idx))
                    for wing_idx in eachindex(sam.definition.wings)]

"""World-frame `(position, R_b_to_w)` per rigid body of the run `sam`."""
rigid_body_frames(sam) = [(body_pos(sam, body_idx), body_R(sam, body_idx))
                          for body_idx in eachindex(sam.definition.bodies)]

"""
    elastic_tubes(sam) -> Vector{Int}

The indices of the tubes of the run `sam` simulated as a lumped elastic tube.
"""
elastic_tubes(sam) = [tube_idx for (tube_idx, tube) in enumerate(sam.definition.tubes)
                      if tube_columns(tube) isa ElasticTubeModel]

"""
    tube_anchors_w(sam, tube_idx) -> (anchor_a_w, anchor_b_w)

World positions of the two ends of tube `tube_idx` of the run `sam`, each on its body.
"""
function tube_anchors_w(sam, tube_idx)
    body_a, body_b = sam.definition.tubes[tube_idx].bodies
    anchor_a_b = run_value(sam, :tubes, tube_idx, :anchor_a_b)
    anchor_b_b = run_value(sam, :tubes, tube_idx, :anchor_b_b)
    return (body_pos(sam, body_a) .+ body_R(sam, body_a) * anchor_a_b,
            body_pos(sam, body_b) .+ body_R(sam, body_b) * anchor_b_b)
end

"""
    body_tube_spokes(sam) -> Vector{Point3f}

Flat list of segment endpoints (consecutive pairs, for `linesegments!`): for each
elastic tube of the run `sam`, a rigid spoke from each connected body's origin to its
anchor on that tube. This shows a body's rigid extent and the actual tube connectivity,
rather than assuming a rod shape or a fixed body order. (Point→body spokes would
slot in here the same way once points can attach to rigid bodies.)
"""
function body_tube_spokes(sam)
    points = Point3f[]
    for tube_idx in elastic_tubes(sam)
        body_a, body_b = sam.definition.tubes[tube_idx].bodies
        anchor_a_w, anchor_b_w = tube_anchors_w(sam, tube_idx)
        push!(points, Point3f(body_pos(sam, body_a)), Point3f(anchor_a_w))
        push!(points, Point3f(body_pos(sam, body_b)), Point3f(anchor_b_w))
    end
    return points
end

# Sub-cylinders per Timoshenko beam element, so its curved centerline reads as
# a smooth tube. Elastic tubes stay a single straight cylinder.
const BEAM_CURVE_SEGMENTS = 12

"""
    beam_centerline(sam, tube_idx) -> Vector{Point3f}

World samples (`BEAM_CURVE_SEGMENTS + 1`) of the deformed corotational cubic-Hermite
centerline of Timoshenko tube `tube_idx` of the run `sam`, so the drawn tube bends with
the beam. Mirrors the `x_center` construction in `beam_hermite_ride_eqs`.
"""
function beam_centerline(sam, tube_idx)
    body_a, body_b = sam.definition.tubes[tube_idx].bodies
    R_a, R_b = body_R(sam, body_a), body_R(sam, body_b)
    x_a, x_b = tube_anchors_w(sam, tube_idx)
    e1, e2, e3, beam_len =
        SymbolicAWEModels.timoshenko_element_frame(x_a, x_b, R_a)
    element_frame = [e1[1] e2[1] e3[1];
                     e1[2] e2[2] e3[2];
                     e1[3] e2[3] e3[3]]
    Da = (element_frame' * R_a) * run_value(sam, :tubes, tube_idx, :R_a_rel0)'
    Db = (element_frame' * R_b) * run_value(sam, :tubes, tube_idx, :R_b_rel0)'
    θ_a = [0.5 * (Da[3, 2] - Da[2, 3]), 0.5 * (Da[1, 3] - Da[3, 1]),
           0.5 * (Da[2, 1] - Da[1, 2])]
    θ_b = [0.5 * (Db[3, 2] - Db[2, 3]), 0.5 * (Db[1, 3] - Db[3, 1]),
           0.5 * (Db[2, 1] - Db[1, 2])]
    samples = Point3f[]
    for k in 0:BEAM_CURVE_SEGMENTS
        sfrac = k / BEAM_CURVE_SEGMENTS
        N2 = beam_len * (sfrac - 2sfrac^2 + sfrac^3)
        N4 = beam_len * (-sfrac^2 + sfrac^3)
        v_defl = N2 * θ_a[3] + N4 * θ_b[3]
        w_defl = -(N2 * θ_a[2] + N4 * θ_b[2])
        x_center = x_a .+ (sfrac * beam_len) .* e1 .+ v_defl .* e2 .+ w_defl .* e3
        push!(samples, Point3f(x_center))
    end
    return samples
end

"""
    beam_elements(sam) -> Vector{Tuple{Point3f, Point3f, Float32}}

World endpoints and plot radius of every drawn cylinder segment of the run `sam`, at
half the tube's diameter. An elastic tube is a pivot, so it contributes two straight
segments meeting at the tube's midpoint (body-A origin → pivot → body-B origin),
which kink as the bodies rotate about it. Timoshenko tubes contribute
`BEAM_CURVE_SEGMENTS` segments tracing their deformed Hermite centerline. The
segment count is fixed by the tube set, so observable-driven redraws keep a stable
indexing.
"""
function beam_elements(sam)
    elements = Tuple{Point3f, Point3f, Float32}[]
    tubes = sam.definition.tubes
    for tube_idx in elastic_tubes(sam)
        body_a, body_b = tubes[tube_idx].bodies
        pos_a, pos_b = body_pos(sam, body_a), body_pos(sam, body_b)
        norm(pos_b .- pos_a) < 1e-9 && continue
        anchor_a_w, anchor_b_w = tube_anchors_w(sam, tube_idx)
        pivot = Point3f(0.5 .* (anchor_a_w .+ anchor_b_w))
        radius = Float32(tubes[tube_idx].diameter / 2)
        push!(elements, (Point3f(pos_a), pivot, radius))
        push!(elements, (pivot, Point3f(pos_b), radius))
    end
    for (tube_idx, tube) in enumerate(tubes)
        tube_columns(tube) isa TimoshenkoTubeModel || continue
        radius = Float32(tube.diameter / 2)
        samples = beam_centerline(sam, tube_idx)
        norm(samples[end] .- samples[1]) < 1e-9 && continue
        for k in 1:length(samples) - 1
            push!(elements, (samples[k], samples[k + 1], radius))
        end
    end
    return elements
end

"""
    tube_rotation(dir) -> Quaternionf

Quaternion rotating local +z onto `normalize(dir)`, for orienting a unit-cylinder
`meshscatter` marker. Identity when `dir` is near-zero or already +z; a 180° flip
about x when anti-parallel. Roll is irrelevant since the marker is axisymmetric.
"""
function tube_rotation(dir)
    len = norm(dir)
    len < 1f-9 && return Quaternionf(0, 0, 0, 1)
    v = dir ./ len
    axis = cross(Vec3f(0, 0, 1), Vec3f(v))
    s = norm(axis)
    c = clamp(Float32(v[3]), -1f0, 1f0)
    s < 1f-9 && return c > 0 ? Quaternionf(0, 0, 0, 1) : Quaternionf(1, 0, 0, 0)
    axis = axis ./ s
    half = atan(s, c) / 2
    return Quaternionf(axis[1] * sin(half), axis[2] * sin(half),
                       axis[3] * sin(half), cos(half))
end

"""
    beam_tube_instances(elements) -> (positions, rotations, sizes)

Instance attributes for drawing every beam element as one instanced
`meshscatter` of a unit cylinder (local +z, radius 1, length 1): base anchor as
`positions`, `tube_rotation` of the axis as `rotations`, and `Vec3f(r, r, length)`
as `sizes`.
"""
function beam_tube_instances(elements)
    n = length(elements)
    positions = Vector{Point3f}(undef, n)
    rotations = Vector{Quaternionf}(undef, n)
    sizes = Vector{Vec3f}(undef, n)
    for i in 1:n
        a, b, radius = elements[i]
        axis = b .- a
        positions[i] = a
        rotations[i] = tube_rotation(axis)
        sizes[i] = Vec3f(radius, radius, norm(axis))
    end
    return positions, rotations, sizes
end

"""
    segment_points(sam) -> Vector{Point3f}

World endpoints of every segment of the run `sam`, two per segment in segment order, for
`linesegments!`.
"""
function segment_points(sam)
    points = Point3f[]
    for k in eachindex(sam.definition.segments)
        i, j = segment_ends(sam, k)
        push!(points, Point3f(point_pos(sam, i)), Point3f(point_pos(sam, j)))
    end
    return points
end

"""
    segment_midpoints(sam) -> Vector{Point3f}

World-frame midpoint of every segment of the run `sam`, in segment order.
"""
segment_midpoints(sam) = [Point3f(0.5 .* (point_pos(sam, segment_ends(sam, k)[1]) .+
                                          point_pos(sam, segment_ends(sam, k)[2])))
                          for k in eachindex(sam.definition.segments)]

"""
    point_positions(sam) -> Vector{Point3f}

World-frame position of every point of the run `sam`, in point order.
"""
point_positions(sam) =
    [Point3f(point_pos(sam, i)) for i in eachindex(sam.definition.points)]

"""
    taper_reference(ax, sam, eye) -> Float32

Reference distance for the depth taper: the camera's focal distance (eye → lookat),
i.e. how far the camera is from what it is aimed at. Elements at that distance keep
their base size while nearer ones thicken and farther ones thin, so the taper reads
as true camera depth regardless of how the points are clustered. Falls back to the
median point distance when no orbit camera exposes a `lookat`.
"""
function taper_reference(ax, sam, eye)
    eye === nothing && return 1.0f0
    try
        lookat = Vec3f(Makie.cameracontrols(ax).lookat[])
        focal = Float32(norm(eye .- lookat))
        focal > 0 && return focal
    catch
    end
    isempty(sam.definition.points) && return 1.0f0
    ref = Float32(median([norm(position .- eye) for position in point_positions(sam)]))
    return ref > 0 ? ref : 1.0f0
end

"""
    camera_view_obs(ax) -> Observable

The 3D camera's view-matrix observable for `ax`, which fires on every orbit / pan /
zoom. Tapered-size observables depend on it so widths re-track the camera live, not
only on playback frames. Returns an inert `Observable(nothing)` when `ax` has no
such camera (e.g. a static `Axis3`).
"""
function camera_view_obs(ax)
    try
        return ax.camera.view
    catch
        return Observable(nothing)
    end
end

"""
    taper_sizes(positions, eye, ref, base, strength) -> Vector{Float32}

Per-position draw size that shrinks with distance from the camera `eye` — further
things render smaller. Size is `base · clamp((ref / dist)^strength, 0.15, 4.0)` with
`ref` the shared scene reference from `taper_reference`, so `strength = 0` gives a
constant `base`, `1` an inverse-distance falloff, and larger values a stronger
taper. Falls back to a constant `base` when `eye === nothing` (camera not yet
initialised). Shared by segment line widths, point marker sizes and panel widths.
"""
function taper_sizes(positions, eye, ref, base, strength)
    isempty(positions) && return Float32[]
    eye === nothing && return fill(Float32(base), length(positions))
    return Float32[base * clamp((ref / norm(pos .- eye))^strength, 0.15, 4.0)
                   for pos in positions]
end

"""
    segment_taper_widths(midpoints, eye, ref, base, strength) -> Vector{Float32}

`taper_sizes` for segments, each width duplicated to the two vertices a
`linesegments!` list uses per segment.
"""
segment_taper_widths(midpoints, eye, ref, base, strength) =
    repeat(taper_sizes(midpoints, eye, ref, base, strength); inner=2)

"""
    taper_width(pos, eye, ref, base, strength) -> Float32

Scalar tapered size for a single world position `pos` (e.g. a whole wing's panel
lines sized by the wing distance). Constant `base` when `eye === nothing`.
"""
taper_width(pos, eye, ref, base, strength) =
    eye === nothing ? Float32(base) :
    Float32(base * clamp((ref / norm(Point3f(pos) .- eye))^strength, 0.15, 4.0))

"""
    plot_eye(ax) -> Union{Vec3f, Nothing}

Current camera eye position for `ax`, read live from its 3D camera controls so the
depth taper follows playback from the first frame. Falls back to the stored
`PLOT_WORLD_EYEPOS` (then `nothing`) when `ax` has no orbit camera (e.g. a static
`Axis3`), in which case tapered elements render at their constant base size.
"""
function plot_eye(ax)
    try
        return Vec3f(Makie.cameracontrols(ax).eyeposition[])
    catch
        return PLOT_WORLD_EYEPOS[]
    end
end

"""
    wing_border_linewidth(ax, sam, wing_idx, geometry_obs, base, strength)

Depth-tapered line width for the VSM panel borders and airfoil ribs of wing `wing_idx` of
the run `sam`, sized by the whole wing's camera distance so the panels thin with the rest
of the scene. Returns the constant `base` when `strength == 0`, an observable that
re-tapers each frame when `geometry_obs` is set, else a scalar.
"""
function wing_border_linewidth(ax, sam, wing_idx, geometry_obs, base, strength)
    iszero(strength) && return base
    view_obs = camera_view_obs(ax)
    isnothing(geometry_obs) || return @lift begin
        $geometry_obs  # Trigger dependency
        $view_obs  # Re-taper on camera move
        live = PLOT_MODEL[]
        eye = plot_eye(ax)
        taper_width(wing_pos(live, wing_idx), eye, taper_reference(ax, live, eye), base,
                    strength)
    end
    eye = plot_eye(ax)
    return taper_width(wing_pos(sam, wing_idx), eye, taper_reference(ax, sam, eye), base,
                       strength)
end

"""
    spoke_body_indices(sam) -> Vector{Int}

Body index owning each spoke, in the same order as `body_tube_spokes` emits them
(per tube: body_a's spoke then body_b's). Used to highlight a hovered body's
spokes.
"""
function spoke_body_indices(sam)
    idxs = Int[]
    for tube_idx in elastic_tubes(sam)
        push!(idxs, sam.definition.tubes[tube_idx].bodies...)
    end
    return idxs
end

"""
    plot_frame_axes!(ax, plots, key, sam, n, frames_of, scale, geometry_obs)

Plot RGB body-frame axes for `n` entities, reading frames via `frames_of(sam)`.
Static when `geometry_obs === nothing`, otherwise observable-driven from
`PLOT_MODEL[]`. No-op when `n == 0`.
"""
function plot_frame_axes!(ax, plots, key, sam, n, frames_of, scale, geometry_obs;
                          facets=8)
    n == 0 && return nothing
    axis_colors = repeat([:red, :green, :blue], n)
    if isnothing(geometry_obs)
        origins, directions = body_frame_arrows(frames_of(sam), scale)
        plots[key] = arrows3d!(ax, origins, directions; color=axis_colors, quality=facets)
    else
        origins_dirs = @lift begin
            $geometry_obs  # Trigger dependency
            body_frame_arrows(frames_of(PLOT_MODEL[]), PLOT_VECTOR_SCALE[])
        end
        plots[key] = arrows3d!(ax, @lift($origins_dirs[1]),
            @lift($origins_dirs[2]); color=axis_colors, quality=facets)
    end
    return nothing
end

"""
    aero_force_arrows(sam, scale) -> (origins, directions)

Arrows of the aerodynamic forces on the wings of the run `sam`, the largest `scale`
long: a rigid wing's total force at its origin; a particle wing's force on each of its
wing nodes, and with `scale > 0` its total force at its origin too.
"""
function aero_force_arrows(sam, scale)
    origins = Point3f[]
    forces = Vec3f[]
    for wing_idx in eachindex(sam.definition.wings)
        dynamics = body_dynamics_type(sam, wing_body(sam, wing_idx))
        aero_force_w = wing_R(sam, wing_idx) *
            run_value(sam, Val(:wings), wing_idx, Val(:aero_force_b))
        if dynamics == SymbolicAWEModels.PARTICLE_DYNAMICS
            for i in eachindex(sam.definition.points)
                wing_point(sam, i, wing_idx) || continue
                point_force_w = run_value(sam, Val(:points), i, Val(:aero_force))
                iszero(point_force_w) && continue
                push!(origins, Point3f(point_pos(sam, i)))
                push!(forces, Vec3f(point_force_w))
            end
            scale > 0 || continue
        elseif dynamics != RIGID_DYNAMICS
            continue
        end
        iszero(aero_force_w) && continue
        push!(origins, Point3f(wing_pos(sam, wing_idx)))
        push!(forces, Vec3f(aero_force_w))
    end
    return finite_force_arrows(origins, forces, scale)
end

"""
    Makie.plot!(ax, sam::SymbolicAWEModel; segment_color, force_color, show_points,
                show_segments, show_wing_frame, show_body_frame, plot_vsm, plot_airfoils,
                plot_aero, taper, transparency, geometry_obs=nothing, kwargs...) -> plots

Draw the run `sam` as it stands into `ax` (a `Scene`, `LScene` or `Axis3`): its segments,
points, rigid bodies and beam tubes, wing and body frames, aero panels and forces. To
draw a structure, draw a model built on it, `plot!(ax, SymbolicAWEModel(nothing, sys))`.
`segment_color` is one colour, one per segment, or a function of a segment's definition
row. With `geometry_obs`, the layers redraw from `PLOT_MODEL[]` when it fires. Returns a
`Dict` of the plots by layer.
"""
function Makie.plot!(ax, sam::SymbolicAWEModel;
                     point_color = :darkred, segment_color = RGBf(0.25, 0.25, 0.25),
                     wing_colors = Makie.wong_colors(), vector_scale = 1.0,
                     show_points = true, show_segments = true, show_orient = true,
                     show_body_frame = false, show_wing_frame = true,
                     show_beams = true,
                     force_color = false,
                     plot_vsm = false, plot_aero = true, plot_airfoils = true,
                     airfoil_color = :deepskyblue, airfoil_opacity = 0.2,
                     aero_mapping = false,
                     aero_mapping_colormap = :turbo, aero_mapping_alpha = 0.7,
                     aero_mapping_linewidth = 1.0, show_aero_mapping = true,
                     receiver_color = :red, receiver_size = 10,
                     extra_points = nothing,
                     extra_groups = nothing,
                     mesh = nothing,
                     # `facets` sets the orientation-arrow quality; `linewidth`
                     # sizes the segment/rigid-body lines and `point_size` the
                     # point-node markers.
                     facets::Int = 8,
                     linewidth = 2,
                     point_size = 9,
                     point_opacity = 1.0,
                     segment_opacity = 1.0,
                     segment_linewidth = linewidth,
                     taper = 1.0,
                     beam_color = :blue,
                     beam_opacity = 0.15,
                     # Single lever to switch order-independent transparency (OIT)
                     # on/off across every layer at once; `false` is much faster.
                     transparency = true,
                     # Optional observable for real-time updates
                     geometry_obs = nothing)

    plots = Dict{Symbol, Any}()
    # Camera view observable: taper widths re-track the camera on orbit, not only
    # on playback frames.
    taper_view_obs = camera_view_obs(ax)

    # === Plot Segments ===
    if show_segments && !isempty(sam.definition.segments)
        if isnothing(geometry_obs)
            lineseg_points = segment_points(sam)
        else
            # Dynamic plotting: compute from PLOT_MODEL when triggered
            lineseg_points = @lift begin
                $geometry_obs  # Trigger dependency
                segment_points(PLOT_MODEL[])
            end
        end

        seg_colors = Observable(segment_display_colors(sam, segment_color, force_color))

        if iszero(taper)
            seg_linewidth = segment_linewidth
        elseif isnothing(geometry_obs)
            eye = plot_eye(ax)
            seg_linewidth = segment_taper_widths(segment_midpoints(sam), eye,
                taper_reference(ax, sam, eye), segment_linewidth, taper)
        else
            seg_linewidth = @lift begin
                $geometry_obs  # Trigger dependency
                $taper_view_obs  # Re-taper on camera move
                live = PLOT_MODEL[]
                eye = plot_eye(ax)
                segment_taper_widths(segment_midpoints(live), eye,
                    taper_reference(ax, live, eye), segment_linewidth, taper)
            end
        end

        plots[:segments] = linesegments!(ax, lineseg_points; color=seg_colors,
                                         linewidth=seg_linewidth, alpha=segment_opacity,
                                         transparency, label="Segments")
        plots[:segment_colors_obs] = seg_colors
    end

    # === Plot Points ===
    if show_points
        if isnothing(geometry_obs)
            positions = point_positions(sam)
        else
            positions = @lift begin
                $geometry_obs  # Trigger dependency
                point_positions(PLOT_MODEL[])
            end
        end
        if iszero(taper)
            markersize = point_size
        elseif isnothing(geometry_obs)
            eye = plot_eye(ax)
            markersize = taper_sizes(positions, eye, taper_reference(ax, sam, eye),
                point_size, taper)
        else
            markersize = @lift begin
                $geometry_obs  # Trigger dependency
                $taper_view_obs  # Re-taper on camera move
                live = PLOT_MODEL[]
                eye = plot_eye(ax)
                taper_sizes(point_positions(live), eye,
                    taper_reference(ax, live, eye), point_size, taper)
            end
        end
        plots[:points] = scatter!(ax, positions; color=point_color,
                                  markersize=markersize, alpha=point_opacity,
                                  label="Points", transparency)
    end

    # === Plot Rigid Bodies (standalone, e.g. a beam) ===
    if !isempty(sam.definition.bodies)
        # Grey spokes from each body origin to its tube anchors: show the rigid
        # extent and the true tube connectivity (works for chains, stars, Ys).
        if !isempty(elastic_tubes(sam))
            if isnothing(geometry_obs)
                spoke_points = body_tube_spokes(sam)
            else
                spoke_points = @lift begin
                    $geometry_obs  # Trigger dependency
                    body_tube_spokes(PLOT_MODEL[])
                end
            end
            spoke_colors = Observable(fill(to_color(RGBf(0.32, 0.32, 0.32)),
                                           length(spoke_body_indices(sam))))
            if iszero(taper)
                spoke_linewidth = linewidth
            elseif isnothing(geometry_obs)
                eye = plot_eye(ax)
                spoke_linewidth = taper_sizes(spoke_points, eye,
                    taper_reference(ax, sam, eye), linewidth, taper)
            else
                spoke_linewidth = @lift begin
                    $geometry_obs  # Trigger dependency
                    $taper_view_obs  # Re-taper on camera move
                    live = PLOT_MODEL[]
                    eye = plot_eye(ax)
                    taper_sizes(body_tube_spokes(live), eye,
                        taper_reference(ax, live, eye), linewidth, taper)
                end
            end
            plots[:body_chain] = linesegments!(ax, spoke_points; color=spoke_colors,
                                               linewidth=spoke_linewidth,
                                               label="Rigid bodies")
            plots[:body_chain_colors_obs] = spoke_colors
        end

        # See-through tube per beam element (elastic + Timoshenko tubes), drawn as
        # one instanced meshscatter of a unit cylinder so the whole beam is a single
        # GPU-instanced draw call instead of one re-tessellated mesh per element.
        if show_beams && !isempty(sam.definition.tubes)
            tube_color = (beam_color, beam_opacity)
            tube_marker = Cylinder(Point3f(0, 0, 0), Point3f(0, 0, 1), 1f0)
            if isnothing(geometry_obs)
                positions, rotations, sizes = beam_tube_instances(beam_elements(sam))
                plots[:beam_tubes] = meshscatter!(ax, positions; marker=tube_marker,
                    markersize=sizes, rotation=rotations, color=tube_color, transparency)
            else
                instances = @lift begin
                    $geometry_obs  # Trigger dependency
                    beam_tube_instances(beam_elements(PLOT_MODEL[]))
                end
                plots[:beam_tubes] = meshscatter!(ax, (@lift $instances[1]);
                    marker=tube_marker, markersize=(@lift $instances[3]),
                    rotation=(@lift $instances[2]), color=tube_color, transparency)
            end
        end

        # RGB body-frame axes per body, from the orientation quaternion.
        if show_body_frame
            plot_frame_axes!(ax, plots, :bodies, sam, length(sam.definition.bodies),
                             rigid_body_frames, vector_scale, geometry_obs; facets)
        end
    end

    # === Plot Wings (RGB body-frame axes from the orientation quaternion) ===
    if show_wing_frame
        plot_frame_axes!(ax, plots, :wings, sam, length(sam.definition.wings),
                         wing_frames, vector_scale, geometry_obs; facets)
    end

    # === Plot VSM Aerodynamics ===
    # VSM panels - use observables if we're in dynamic mode
    if plot_vsm && !isempty(sam.definition.wings)
        plots[:vsm] = []
        use_obs = !isnothing(geometry_obs)
        for (wing_idx, mode) in enumerate(sam.aero)
            border_lw = wing_border_linewidth(ax, sam, wing_idx, geometry_obs,
                segment_linewidth, taper)
            p = SymbolicAWEModels.plot_wing_aero!(ax, sam, wing_idx, mode;
                use_observables=use_obs, geometry_obs, border_linewidth=border_lw,
                transparency)
            isnothing(p) || push!(plots[:vsm], p)
        end
    end

    # === Plot lofted airfoil skin (one see-through wing mesh + rib per section) ===
    if plot_airfoils && !isempty(sam.definition.wings)
        plots[:airfoils] = []
        use_obs = !isnothing(geometry_obs)
        for (wing_idx, mode) in enumerate(sam.aero)
            SymbolicAWEModels.has_vsm_engine(mode) || continue
            border_lw = wing_border_linewidth(ax, sam, wing_idx, geometry_obs,
                segment_linewidth, taper)
            p = plot!(ax, mode.vsm_aero; airfoils=true, R_b_w=wing_R(sam, wing_idx),
                T_b_w=aero_plot_translation(sam, wing_idx), use_observables=use_obs,
                airfoil_color, airfoil_opacity, border_linewidth=border_lw,
                transparency)
            isnothing(p) || append!(plots[:airfoils], p)
        end
    end

    # === Plot Aero Forces ===
    if plot_aero
        if isnothing(geometry_obs)
            aero_origins, aero_directions = aero_force_arrows(sam, vector_scale)
            if !isempty(aero_origins)
                plots[:aero_forces] = arrows3d!(ax, aero_origins, aero_directions,
                                               color=:magenta,
                                               label="Aero Forces")
            end
        else
            # Dynamic plotting: compute from PLOT_MODEL when triggered
            aero_origins_dirs = @lift begin
                $geometry_obs  # Trigger dependency
                aero_force_arrows(PLOT_MODEL[], PLOT_VECTOR_SCALE[])
            end
            plots[:aero_forces] = arrows3d!(ax, @lift($aero_origins_dirs[1]),
                                           @lift($aero_origins_dirs[2]), color=:magenta)
        end
    end

    # === Calculate arrow scale from data bounding box ===
    data_char_length = 20.0  # fallback for empty systems
    if !isempty(sam.definition.points)
        positions = point_positions(sam)
        all_x = [position[1] for position in positions]
        all_y = [position[2] for position in positions]
        all_z = [position[3] for position in positions]

        xr, yr, zr = extrema(all_x), extrema(all_y), extrema(all_z)
        data_char_length = max(
            xr[2] - xr[1], yr[2] - yr[1], zr[2] - zr[1],
            1.0,  # minimum to avoid zero
        )
    elseif !isempty(sam.definition.bodies)
        positions = [body_pos(sam, body_idx)
                     for body_idx in eachindex(sam.definition.bodies)]
        all_x = [position[1] for position in positions]
        all_y = [position[2] for position in positions]
        all_z = [position[3] for position in positions]
        xr, yr, zr = extrema(all_x), extrema(all_y), extrema(all_z)
        data_char_length = max(xr[2]-xr[1], yr[2]-yr[1], zr[2]-zr[1], 1.0)
    end

    axis_length = data_char_length * 0.2

    # === Plot Global Axes ===
    if show_orient
        origins = [Point3f(0, 0, 0), Point3f(0, 0, 0), Point3f(0, 0, 0)]
        directions = [
            Vec3f(axis_length, 0, 0),
            Vec3f(0, axis_length, 0),
            Vec3f(0, 0, axis_length),
        ]
        axis_colors = [:red, :green, :blue]
        plots[:global_axes] = arrows3d!(ax, origins, directions;
                                        shaftradius=0.02,
                                        tipradius=0.08,
                                        tiplength=0.2,
                                        color=axis_colors,
                                        label="Global Axes")
    end

    # === Plot Mesh (e.g., OBJ file) ===
    if !isnothing(mesh)
        # Transform mesh vertices to world frame using wing orientation
        if !isempty(sam.definition.wings)
            R_b_w = wing_R(sam, 1)
            T_b_w = wing_pos(sam, 1)
            old_vertices = GeometryBasics.coordinates(mesh)
            new_vertices = [Point3f(R_b_w * Vector(v) + T_b_w) for v in old_vertices]
            transformed_mesh = GeometryBasics.Mesh(new_vertices, GeometryBasics.faces(mesh))
        else
            transformed_mesh = mesh
        end
        plots[:mesh] = mesh!(ax, transformed_mesh;
                            color=(:lightblue, 0.3),
                            transparency)
    end

    # === Plot Extra Points (e.g., from external CSV) ===
    if !isnothing(extra_points)
        extra_positions = [Point3f(p...) for p in extra_points]

        # Draw lines connecting points within each group
        if !isnothing(extra_groups)
            for (_gname, indices) in extra_groups
                for i in 1:(length(indices)-1)
                    p1 = extra_positions[indices[i]]
                    p2 = extra_positions[indices[i+1]]
                    lines!(ax, [p1[1], p2[1]], [p1[2], p2[2]], [p1[3], p2[3]];
                           color=(:blue, 0.6), linewidth=2, transparency)
                end
            end
        end

        plots[:extra_points] = scatter!(ax, extra_positions, color=:blue,
                                        markersize=10, label="Extra Points",
                                        transparency)
    end

    if aero_mapping
        overlay = aero_mapping_overlay!(ax, sam; colormap=aero_mapping_colormap,
            alpha=aero_mapping_alpha, linewidth=aero_mapping_linewidth,
            receiver_color, receiver_size, show=show_aero_mapping, transparency)
        if overlay !== nothing
            plots[:aero_mapping_lines] = overlay.lines
            plots[:aero_mapping_receivers] = overlay.receivers
            plots[:aero_mapping] = [overlay.lines, overlay.receivers]
        end
    end

    return plots
end

"""
    SymbolicAWEModels.update_plot_observables!(sam::SymbolicAWEModel)

Trigger plot updates by notifying the geometry observable, which makes Makie
recompute all geometry from `PLOT_MODEL[]` through its `@lift`
expressions. The run `sam` should already carry the new state (e.g. from
`next_step!` or `update_from_sysstate!`).

```julia
scene = plot(sam)
for step in 1:steps
    next_step!(sam; ...)
    update_plot_observables!(sam)
end
```
"""
function SymbolicAWEModels.update_plot_observables!(sam::SymbolicAWEModel)
    # Trigger geometry observable - this causes all @lift expressions to recompute
    if !isnothing(PLOT_GEOMETRY_OBS[])
        PLOT_GEOMETRY_OBS[][] = time()  # Use timestamp as trigger value
    end

    PLOT_FORCE_COLOR[] && refresh_segment_colors!(sam)

    # Update per-mode aero plots (VSM panel meshes; quad plots update
    # through the geometry observable on their own)
    if !isnothing(PLOT_GEOMETRY_OBS[])
        for (wing_idx, mode) in enumerate(sam.aero)
            SymbolicAWEModels.update_wing_aero_plot!(sam, wing_idx, mode)
        end
    end

    if !isnothing(PLOT_SCENE[]) && !isnothing(PLOT_RELEVANT_PLOTS[]) &&
            !isnothing(PLOT_MODEL[])
        scene = PLOT_SCENE[]
        relevant_plots = PLOT_RELEVANT_PLOTS[]
        live = PLOT_MODEL[]

        mode_changed = (PLOT_PREV_BODY_FRAME[] != PLOT_BODY_FRAME[] ||
                        PLOT_PREV_ZOOMED_IN[] != PLOT_ZOOMED_IN[] ||
                        PLOT_PREV_SEGMENT_IDX[] != PLOT_ZOOM_SEGMENT_IDX[])

        apply_zoom_mode!(scene, relevant_plots, live; mode_changed)
    end

    return nothing
end

"""
    point_line_segment_distance(p, a, b)

Calculate the minimum 2D distance from a point `p` to a line segment defined
by points `a` and `b`.
"""
function point_line_segment_distance(p, a, b)
    # Vector from a to b
    ab = b - a
    # Vector from a to p
    ap = p - a
    # Length squared of the segment.
    len_sq = dot(ab, ab)
    # If the segment is just a point, return distance from p to a.
    if len_sq ≈ 0.0
        return norm(ap)
    end
    # Project ap onto ab to find the closest point on the infinite line.
    # t is the normalized position of the projection.
    t = dot(ap, ab) / len_sq
    # Clamp t to the [0, 1] range to stay on the segment.
    t_clamped = clamp(t, 0.0, 1.0)
    # Calculate the closest point on the segment.
    closest_point = a + t_clamped * ab
    # Return the distance from p to that closest point.
    return norm(p - closest_point)
end

function gradient_uniform(y::AbstractVector{<:Real}, ts::Real)
    n = length(y)
    grad = Vector{Float64}(undef, n)
    if n == 0
        return grad
    elseif n == 1
        grad[1] = 0.0
        return grad
    end
    grad[1] = (y[2] - y[1]) / ts
    for i in 2:(n - 1)
        grad[i] = (y[i + 1] - y[i - 1]) / (2 * ts)
    end
    grad[n] = (y[n] - y[n - 1]) / ts
    return grad
end

function moving_average_same(x::AbstractVector{<:Real}, window::Int)
    n = length(x)
    if window <= 1 || n == 0
        return Float64.(x)
    end
    left = window ÷ 2
    right = window - 1 - left
    padded = Vector{Float64}(undef, n + left + right)
    padded[1:left] .= 0.0
    padded[(left + 1):(left + n)] .= x
    padded[(left + n + 1):end] .= 0.0
    out = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        s = 0.0
        for k in 0:(window - 1)
            s += padded[i + k]
        end
        out[i] = s / window
    end
    return out
end

"""
    compute_turn_radius(sl; smooth_window=10, eps=1e-12)

Compute the signed turn radius [m] of the log `sl` from velocity and smoothed
acceleration using the instantaneous center of rotation (ICR). The sign follows the body
x-axis projected into the world xy-plane. Returns `nothing` for a log of fewer than two
samples.
"""
function compute_turn_radius(sl; smooth_window=10, eps=1e-12)
    n = length(sl.time)
    n < 2 && return nothing

    ts = mean(diff(sl.time))
    ts = isfinite(ts) && ts > eps ? ts : eps

    v_x = Vector{Float64}(undef, n)
    v_y = Vector{Float64}(undef, n)
    v_z = Vector{Float64}(undef, n)
    @inbounds for k in eachindex(v_x)
        v = sl.vel_kite[k]
        v_x[k] = v[1]
        v_y[k] = v[2]
        v_z[k] = v[3]
    end

    a_x = gradient_uniform(v_x, ts)
    a_y = gradient_uniform(v_y, ts)
    a_z = gradient_uniform(v_z, ts)

    if smooth_window > 1
        a_x = moving_average_same(a_x, smooth_window)
        a_y = moving_average_same(a_y, smooth_window)
        a_z = moving_average_same(a_z, smooth_window)
    end

    radius = Vector{Float64}(undef, n)
    @inbounds for k in eachindex(radius)
        v = SVector{3, Float64}(v_x[k], v_y[k], v_z[k])
        a = SVector{3, Float64}(a_x[k], a_y[k], a_z[k])
        v_norm = norm(v)
        if !isfinite(v_norm) || v_norm <= eps
            radius[k] = NaN
            continue
        end
        v_hat = v / v_norm
        a_t = dot(a, v_hat) * v_hat
        omega = cross(a - a_t, v) / (v_norm^2)
        omega_norm = norm(omega)
        if !isfinite(omega_norm) || omega_norm <= eps
            radius[k] = NaN
            continue
        end
        icr = cross(v, omega) / (omega_norm^2)
        R_b_w = quaternion_to_rotation_matrix(sl.orient[k])
        e_x = SVector{3, Float64}(R_b_w[:, 1])
        det = e_x[1] * icr[2] - e_x[2] * icr[1]
        if !isfinite(det) || abs(det) <= eps
            radius[k] = NaN
        else
            radius[k] = -(det < 0 ? -1.0 : 1.0) * norm(icr)
        end
    end

    return radius
end

"""
    MakieControlPlots.plot(sam::SymbolicAWEModel, lg::SysLog; kwargs...)

Create a multi-panel plot of key simulation results from a `SysLog`.

# Arguments
- `sam::SymbolicAWEModel`: A run of the system that wrote the log, used for its
  structure (e.g. its tethers and the log slots of its wings).
- `lg::SysLog`: The simulation log data to be plotted.

# Keyword Arguments
- `plot_default::Bool=true`: The default of the panels below marked `plot_default`; the aero
  force, angle of attack and heading panels need a wing and stay off without one.
- `plot_turn_rates::Bool=false`: Show the panel with the wing's body-frame angular
  velocities (ω_x, ω_y, ω_z).
- `plot_turn_radius::Bool=false`: Show signed turn radius derived from velocity and
  acceleration.
- `plot_reelout::Bool=plot_default`: Show the panel with the reel-out velocities of the
  steering winches.
- `plot_aero_force::Bool=plot_default`: Show the panel with the z-component of aerodynamic
  force.
- `plot_aero_moment::Bool=false`: Show the panel with the z-component of aerodynamic moment.
- `plot_tether::Bool=false`: Show the panel with winched tether length.
- `plot_tether_actual::Bool=false`: Show the panel with actual tether length from nodal
  positions.
- `plot_twist::Bool=false`: Show the panel with the twist angles for each wing group.
- `plot_v_app::Bool=false`: Show the panel with the apparent wind speed at the wing.
- `plot_kite_vel::Bool=false`: Show the panel with the kite's speed.
- `plot_aoa::Bool=plot_default`: Show the panel with the angle of attack.
- `plot_sideslip::Bool=false`: Show the panel with the sideslip angle.
- `plot_heading::Bool=plot_default`: Show the panel with the kite's heading and course
  angles.
- `plot_course::Bool=true`: Show the course in the heading panel.
- `plot_elevation::Bool=false`: Show the panel with the kite's elevation angle.
- `plot_azimuth::Bool=false`: Show the panel with the kite's azimuth angle.
- `plot_distance::Bool=false`: Show the panel with the kite distance from origin (norm of
  position).
- `plot_yaw_rate::Bool=false`: Show yaw rate `dψ/dt` derived from the wind-referenced
  heading.
- `turn_radius_ylims::Union{Nothing,Tuple}=(0.0, 70.0)`: Y-axis limits for the turn-radius
  panel (`nothing` leaves autoscaling).
- `plot_cone_angle::Bool=false`: Show the panel with the cone angle (angle between wind
  vector and normalized kite position).
- `plot_wind::Bool=false`: Show the panel with the ground wind speed.
- `plot_winch_force::Bool=plot_default`: Show the panel with the winch forces.
- `plot_set_values::Bool=false`: Show the panel with the set torque values.
- `setpoints::Union{Nothing,Dict}=nothing`: Setpoint series, one value per log sample, drawn
  dashed with the final error, under the keys `:l_tether`, `:v_app`, `:v_kite`,
  `:winch_force`, and in radians `:aoa`, `:heading`, `:elevation`, `:azimuth`.
- `ylims::Union{Nothing,Dict}=nothing`: Y-axis limits `(min, max)` under the keys `:v_app`,
  `:aoa`, `:heading`, `:winch_force`.
- `suffixes::Vector{String}`: One label suffix per log; defaults to the system names.
- `size::Tuple=(1200, 800)`: Figure size in pixels.
- `label_fontsize::Int=16`: Axis (x/y) label font size.
- `ticklabelsize::Int=12`: Tick label font size.
- `show_legend::Bool=true`: Show a legend in each panel with several traces.
- `legend_position::Symbol=:rt`: Where in the panel the legend goes.
- `legendsize::Int=10`: Legend label font size.

# Example
```julia
# Plot only the angle of attack and heading
plot(sam, log, plot_reelout=false, plot_aero_force=false, plot_twist=false,
     plot_winch_force=false)
```
"""
function MakieControlPlots.plot(sam::SymbolicAWEModel, lg::SysLog{N}; kwargs...) where N
    return MakieControlPlots.plot([sam], [lg]; kwargs...)
end

"""
    MakieControlPlots.plot(sam::SymbolicAWEModel, logs::Vector{SysLog}; kwargs...)

Create a multi-panel plot comparing several simulation logs (e.g. from
PARTICLE_DYNAMICS and RIGID_DYNAMICS models) on the same panels. Each log's traces are
labeled with its system name.

# Arguments
- `sam::SymbolicAWEModel`: A run of the system (can be of any of the models).
- `logs::Vector{SysLog}`: Vector of simulation logs to compare.

# Keyword Arguments
Same as the single-syslog version. See
`MakieControlPlots.plot(sam::SymbolicAWEModel, lg::SysLog)` for details.

# Example
```julia
# Compare PARTICLE_DYNAMICS vs RIGID_DYNAMICS models
plot(sam, [syslog_refine, syslog_quat];
     plot_turn_rates=true, plot_azimuth=false,
     plot_heading=false, plot_v_app=false, plot_aoa=false,
     plot_default=false, plot_aero_force=false)
```
"""
function MakieControlPlots.plot(sam::SymbolicAWEModel, logs::Vector{<:SysLog}; kwargs...)
    return MakieControlPlots.plot([sam for _ in logs], logs; kwargs...)
end

"""Whether every one of the runs `sams` has a wing."""
all_winged(sams) = all(sam -> !isempty(sam.definition.wings), sams)

"""The `angles` [rad] in degrees, `nothing` for none."""
degrees(angles) = rad2deg.(angles)
degrees(::Nothing) = nothing

"""
    with_suffix(label, suffix)

The trace `label` followed by the plain-text `suffix`, set inside the math of a LaTeX
label.
"""
with_suffix(label, suffix) = label * suffix
function with_suffix(label::LaTeXString, suffix)
    isempty(suffix) && return label
    math = replace(String(label), r"^\$|\$$" => "")
    return LaTeXString("\$" * math * "\\text{" * suffix * "}\$")
end

"""How far `value` ends from `setpoint`, absolute and relative, as a panel states it."""
function setpoint_error(value, setpoint)
    difference = value - setpoint
    percentage = abs(setpoint) > 1e-6 ? 100.0 * difference / abs(setpoint) : NaN
    relative = isnan(percentage) ? "N/A" : @sprintf("%.1f%%", percentage)
    return @sprintf("Δ=%.2f (%s)", difference, relative)
end

"""
    add_panel!(traces, panels, runs, ylabel; ylim=nothing, setpoint=nothing,
               setpoint_label="")

Add to `panels` the panel showing, for each `(sam, syslog, suffix)` of `runs`, the
`label => values` pairs `traces(sam, syslog)` returns, where `values` start at the log's
first sample. For each log with traces, the `setpoint` is drawn dashed, and the panel
states how far that log's first trace ends from it. A panel without traces is left out.
"""
function add_panel!(traces, panels, runs, ylabel; ylim=nothing, setpoint=nothing,
                    setpoint_label="")
    lines = []
    errors = String[]
    for (sam, syslog, suffix) in runs
        log_traces = traces(sam, syslog)
        isempty(log_traces) && continue
        for (label, values) in log_traces
            push!(lines, (; label=with_suffix(label, suffix), values,
                          time=syslog.time[eachindex(values)], linestyle=:solid))
        end
        isnothing(setpoint) && continue
        push!(lines, (; label=with_suffix(setpoint_label, suffix), values=setpoint,
                      time=syslog.time, linestyle=:dash))
        _, controlled = first(log_traces)
        push!(errors, setpoint_error(controlled[end], setpoint[end]))
    end
    isempty(lines) || push!(panels, (; lines, errors, ylabel, ylim))
    return nothing
end

"""Draw the traces, limits and setpoint errors of a `panel` made by `add_panel!`."""
function draw_panel!(ax, panel)
    for (; label, values, time, linestyle) in panel.lines
        if length(values) != length(time)
            @warn "Skipping trace '$label': data length $(length(values)) != " *
                  "time length $(length(time))"
            continue
        end
        lines!(ax, time, values; label, linestyle)
    end
    isnothing(panel.ylim) || Makie.ylims!(ax, panel.ylim...)
    isempty(panel.errors) ||
        text!(ax, 0.98, 0.02; text=join(panel.errors, "\n"), space=:relative,
              align=(:right, :bottom), fontsize=12, color=:black,
              glowwidth=4.0, glowcolor=(:white, 1.0))
    return nothing
end

"""
    winch_traces(label, samples)

One trace per winch from the logged per-winch vectors `samples`, labelled `label(winch)`.
A winch after the first whose values are all zero gets none.
"""
function winch_traces(label, samples)
    n_winch = isempty(samples) ? 0 : minimum(length, samples)
    series = [[sample[winch] for sample in samples] for winch in 1:n_winch]
    return [label(winch) => series[winch] for winch in 1:n_winch
            if winch == 1 || !all(iszero, series[winch])]
end

"""
The heading's rate of change, holding the last value over jumps above 200 °/s, and the
body-frame yaw rate where the log has turn rates.
"""
function yaw_rate_traces(_, syslog)
    heading_steps = rem2pi.(diff(syslog.heading), RoundNearest)
    heading_rate = rad2deg.(heading_steps) ./ diff(syslog.time)
    for k in eachindex(heading_rate)
        if abs(heading_rate[k]) > 200
            heading_rate[k] = k > 1 ? heading_rate[k - 1] : 0.0
        end
    end
    traces = Pair[L"\dot{\psi}" => heading_rate]
    turn_rates = stack(syslog.turn_rates)
    all(iszero, turn_rates) ||
        push!(traces, L"\omega_{b,z}" => rad2deg.(turn_rates[3, :]))
    return traces
end

"""
The angular velocity [rad/s] in the body frame that turns orientation `quat` into
`next_quat` within `dt`.
"""
function body_turn_rate(quat, next_quat, dt)
    R = quaternion_to_rotation_matrix(quat)
    R_step = quaternion_to_rotation_matrix(next_quat) * R'
    angle = acos(clamp((tr(R_step) - 1) / 2, -1.0, 1.0))
    angle < 1e-9 && return zeros(SVector{3, Float64})
    axis = SVector(R_step[3, 2] - R_step[2, 3], R_step[1, 3] - R_step[3, 1],
                   R_step[2, 1] - R_step[1, 2]) / (2 * sin(angle) + eps())
    return R' * (angle / dt * axis)
end

"""The body-frame turn rates, from the orientations where the log has no turn rates."""
function turn_rate_traces(_, syslog)
    turn_rates = syslog.turn_rates
    if all(rate -> all(iszero, rate), turn_rates)
        turn_rates = body_turn_rate.(syslog.orient[1:end-1], syslog.orient[2:end],
                                     diff(syslog.time) .+ eps())
    end
    return ["ω_b,$axis" => [rad2deg(rate[i]) for rate in turn_rates]
            for (i, axis) in enumerate("xyz")]
end

"""The signed turn radius, none for a log that is too short."""
function turn_radius_traces(sam, syslog)
    radius = compute_turn_radius(syslog)
    isnothing(radius) || return ["r_turn" => radius]
    @warn "Too few samples in the log of $(sam.definition.metadata.name); " *
          "skipping plot_turn_radius"
    return []
end

"""The summed distance between the points `(i, j)` of each of `ends`."""
summed_distance(ends, X, Y, Z) =
    sum(norm((X[j] - X[i], Y[j] - Y[i], Z[j] - Z[i])) for (i, j) in ends)

"""The length of the first tether along its logged points, none without a tether."""
function actual_tether_traces(sam, syslog)
    (; tethers, segments, metadata) = sam.definition
    if isempty(tethers) || isempty(first(tethers).segments)
        @warn "No tether segments in $(metadata.name); skipping plot_tether_actual"
        return []
    end
    ends = [segments[segment].points for segment in first(tethers).segments]
    tether_length = summed_distance.(Ref(ends), syslog.X, syslog.Y, syslog.Z)
    return ["l_tether_actual" => tether_length]
end

"""The angle between the ground wind and the direction from the origin to the wing."""
function cone_angle_traces(sam, syslog)
    cone_angle = map(eachindex(syslog.X)) do k
        position = normalize(wing_log_pos(syslog, sam, 1, k))
        acosd(clamp(dot(position, normalize(syslog.v_wind_gnd[k])), -1.0, 1.0))
    end
    return [L"\theta_c" => cone_angle]
end

function MakieControlPlots.plot(sams::Vector{<:SymbolicAWEModel}, logs::Vector{<:SysLog};
                   plot_default=true,
                   plot_reelout=plot_default,
                   plot_aero_force=plot_default && all_winged(sams),
                   plot_twist=false,
                   plot_yaw_rate=false,
                   turn_radius_ylims=(0.0, 70.0),
                   plot_v_app=false,
                   plot_kite_vel=false,
                   plot_aoa=plot_default && all_winged(sams),
                   plot_sideslip=false,
                   plot_heading=plot_default && all_winged(sams),
                   plot_course=true,
                   plot_aero_moment=false,
                   plot_turn_rates=false,
                   plot_turn_radius=false,
                   plot_elevation=false,
                   plot_azimuth=false,
                   plot_wind=false,
                   plot_tether_actual=false,
                   plot_winch_force=plot_default,
                   plot_set_values=false,
                   plot_distance=false,
                   plot_cone_angle=false,
                   plot_tether=false,
                   setpoints=nothing,
                   ylims=nothing,
                   suffixes=nothing,
                   size=(1200, 800),
                   show_legend=true,
                   ticklabelsize=12,
                   label_fontsize=16,
                   legend_position=:rt,
                   legendsize=10)
    names = something(suffixes, [sam.definition.metadata.name for sam in sams])
    log_suffixes = length(logs) == 1 ? [""] : [" ($name)" for name in names]
    runs = [(sams[i], logs[i].syslog, log_suffixes[i]) for i in eachindex(logs)]
    setpoint(key) = get(something(setpoints, Dict()), key, nothing)
    ylim(key) = get(something(ylims, Dict()), key, nothing)

    panels = []
    if plot_yaw_rate
        add_panel!(yaw_rate_traces, panels, runs, L"\omega \; [°/s]")
    end
    if plot_turn_rates
        add_panel!(turn_rate_traces, panels, runs, "ω_b [°/s]\nturn-rate")
    end
    if plot_turn_radius
        add_panel!(turn_radius_traces, panels, runs, "turn radius [m]";
                   ylim=turn_radius_ylims)
    end
    if plot_reelout
        add_panel!(panels, runs, L"v_{ro} \; [m/s]") do _, syslog
            winch_traces(winch -> L"v_{ro,%$winch}", syslog.v_reelout)
        end
    end
    if plot_tether
        add_panel!(panels, runs, L"l_t \; [m]"; setpoint=setpoint(:l_tether),
                   setpoint_label="l_tether ref") do _, syslog
            [L"l_t" => [isempty(lengths) ? 0.0 : lengths[1]
                        for lengths in syslog.l_tether]]
        end
    end
    if plot_tether_actual
        add_panel!(actual_tether_traces, panels, runs, "actual tether length [m]")
    end
    if plot_aero_force
        add_panel!(panels, runs, L"F_{a,z} \; [N]") do _, syslog
            [L"F_{aero,z}" => [force[3] for force in syslog.aero_force_KA]]
        end
    end
    if plot_aero_moment
        add_panel!(panels, runs, L"M_{a,z} \; [Nm]") do _, syslog
            [L"M_{aero,z}" => [moment[3] for moment in syslog.aero_moment_KA]]
        end
    end
    if plot_twist
        add_panel!(panels, runs, L"\beta \; [°]") do _, syslog
            [L"\beta_%$station" => [rad2deg(twist[station])
                                    for twist in syslog.twist_angles]
             for station in eachindex(syslog.twist_angles[1])]
        end
    end
    if plot_v_app
        add_panel!(panels, runs, L"v_a \; [m/s]"; ylim=ylim(:v_app),
                   setpoint=setpoint(:v_app), setpoint_label="v_app ref") do _, syslog
            [L"v_a" => syslog.v_app]
        end
    end
    if plot_kite_vel
        add_panel!(panels, runs, L"v_k \; [m/s]"; setpoint=setpoint(:v_kite),
                   setpoint_label="|v_kite| ref") do _, syslog
            [L"v_k" => norm.(syslog.vel_kite)]
        end
    end
    if plot_aoa
        add_panel!(panels, runs, L"\alpha \; [°]"; ylim=ylim(:aoa),
                   setpoint=degrees(setpoint(:aoa)),
                   setpoint_label=L"\alpha_{ref}") do _, syslog
            [L"\alpha" => degrees(syslog.AoA)]
        end
    end
    if plot_sideslip
        add_panel!(panels, runs, L"\beta \; [°]") do _, syslog
            [L"\beta" => degrees(syslog.side_slip)]
        end
    end
    if plot_heading
        ylabel = plot_course ? L"\psi, \chi \; [°]" : L"\psi \; [°]"
        add_panel!(panels, runs, ylabel; ylim=ylim(:heading),
                   setpoint=degrees(setpoint(:heading)),
                   setpoint_label=L"\psi_{ref}") do _, syslog
            heading = L"\psi" => degrees(syslog.heading)
            plot_course ? [heading, L"\chi" => degrees(syslog.course)] : [heading]
        end
    end
    if plot_distance
        add_panel!(panels, runs, L"r \; [m]") do sam, syslog
            [L"r" => [norm(wing_log_pos(syslog, sam, 1, k)) for k in eachindex(syslog.X)]]
        end
    end
    if plot_cone_angle
        add_panel!(cone_angle_traces, panels, runs, L"\theta_c \; [°]")
    end
    if plot_elevation
        add_panel!(panels, runs, L"\gamma \; [°]"; setpoint=degrees(setpoint(:elevation)),
                   setpoint_label=L"\gamma_{ref}") do _, syslog
            [L"\gamma" => degrees(syslog.elevation)]
        end
    end
    if plot_azimuth
        add_panel!(panels, runs, L"\phi \; [°]"; setpoint=degrees(setpoint(:azimuth)),
                   setpoint_label=L"\phi_{ref}") do _, syslog
            [L"\phi" => degrees(syslog.azimuth)]
        end
    end
    if plot_wind
        add_panel!(panels, runs, L"v_w \; [m/s]") do _, syslog
            [L"v_w" => norm.(syslog.v_wind_gnd)]
        end
    end
    if plot_winch_force
        add_panel!(panels, runs, L"F_t \; [N]"; ylim=ylim(:winch_force),
                   setpoint=setpoint(:winch_force),
                   setpoint_label="F_winch ref") do _, syslog
            winch_traces(winch -> L"F_{t,%$winch}", syslog.winch_force)
        end
    end
    if plot_set_values
        add_panel!(panels, runs, L"\tau \; [Nm]") do _, syslog
            winch_traces(winch -> L"\tau_%$winch", syslog.set_torque)
        end
    end
    isempty(panels) &&
        error("No plot sections enabled. Enable at least one plot panel.")

    fig = Figure(; size)
    axes = map(enumerate(panels)) do (i, panel)
        ax = Axis(fig[i, 1]; ylabel=panel.ylabel, ylabelsize=label_fontsize,
                  xticklabelsvisible=i in (1, length(panels)),
                  xticklabelsize=ticklabelsize, yticklabelsize=ticklabelsize)
        draw_panel!(ax, panel)
        if show_legend && length(panel.lines) > 1
            axislegend(ax; position=legend_position, labelsize=legendsize,
                       patchsize=(10, 5))
        end
        ax
    end
    linkxaxes!(axes...)
    axes[end].xlabel = L"t \; [s]"
    axes[end].xlabelsize = label_fontsize

    Makie.resize_to_layout!(fig)
    return fig
end

"""
    pan_world_offset(cam_dir, up_ref)

World-space translation for the active `PLOT_CAMERA_PAN` horizontal/vertical
pan (meters in the camera's screen plane). `cam_dir` is the unit target→eye
direction; the screen axes (`right`, `up`) are built from `cam_dir` and
`up_ref`. The same offset is added to both the eye and the look-at target, so
panning slides the whole camera rig — viewing direction and zoom distance stay
fixed. In body-frame view `up_ref` is the body z-axis, so the pan moves the
camera in the body's y/z plane.
"""
function pan_world_offset(cam_dir, up_ref)
    _, pan_horizontal, pan_vertical = PLOT_CAMERA_PAN[]
    (pan_horizontal == 0 && pan_vertical == 0) && return Vec3f(0, 0, 0)
    cam_dir = normalize(Vec3f(cam_dir))
    forward = -cam_dir
    right = normalize(cross(Vec3f(up_ref), forward))
    screen_up = normalize(cross(forward, right))
    return pan_horizontal * right + pan_vertical * screen_up
end

"""
    zoomed_distance(auto_distance)

Scale an auto-fit `auto_distance` by the active `PLOT_CAMERA_PAN` zoom factor,
where `zoom == 1` fits exactly and larger values move the camera closer.
"""
zoomed_distance(auto_distance) = auto_distance / PLOT_CAMERA_PAN[][1]

function zoom_out!(scene, cam, plots, distance=nothing;
                   relmargin=0.2, direction=nothing)
    # --- ROBUST ZOOM OUT ---
    # 1. View direction: explicit when given, else read from live camera.
    if isnothing(direction)
        inv_view_matrix = inv(cam.view[])
        cam_dir_vec = normalize(Vec3f(inv_view_matrix[1, 3],
                                      inv_view_matrix[2, 3],
                                      inv_view_matrix[3, 3]))
    else
        cam_dir_vec = normalize(Vec3f(direction))
    end
    # 2. Get the scene's bounding box and its center (the new target)
    #    Expand to include origin so global axes arrows are always visible
    bbox = data_limits(plots)
    lo = min.(bbox.origin, Vec3f(0, 0, 0))
    hi = max.(bbox.origin .+ bbox.widths, Vec3f(0, 0, 0))
    bbox = Rect3f(lo, hi .- lo)
    center = lo .+ (hi .- lo) ./ 2

    # 3. Calculate distance only if not provided (auto-fit scaled by zoom)
    if isnothing(distance)
        radius = norm(bbox.widths) / 2.0
        fov_rad = 2 * atan(1 / cam.projection[][2, 2])
        distance = zoomed_distance(radius / tan(fov_rad / 2.0) * (1 + relmargin))
    end

    # 4. Place eye at the zoom distance, then pan the whole rig
    offset = pan_world_offset(cam_dir_vec, Vec3f(0, 0, 1))
    update_cam!(scene, center + cam_dir_vec * distance + offset, center + offset)

    return distance
end

function zoom_in!(scene, cam, sam, segment_idx, distance=nothing)
    # --- ZOOM IN ON SEGMENT ---
    i, j = segment_ends(sam, segment_idx)
    p1_w, p2_w = point_pos(sam, i), point_pos(sam, j)

    # Calculate segment center
    center = (p1_w + p2_w) / 2.0f0

    # Calculate distance only if not provided
    if isnothing(distance)
        segment_len = norm(p2_w - p1_w)
        distance = zoomed_distance(segment_len * 1.5 + 2.0)
    end

    # Get camera direction
    inv_view_matrix = inv(cam.view[])
    cam_dir_vec = normalize(Vec3f(inv_view_matrix[1, 3],
                                  inv_view_matrix[2, 3],
                                  inv_view_matrix[3, 3]))

    offset = pan_world_offset(cam_dir_vec, Vec3f(0, 0, 1))

    # Update camera
    update_cam!(scene, center + cam_dir_vec * distance + offset, center + offset)

    return distance
end

"""
    zoom_body_frame!(scene, cam, sam, distance=nothing)

Set camera to body-frame view tracking the orientation of the first wing of the run `sam`.
Camera positioned in front of the kite looking forward along body x-axis.
The active `PLOT_CAMERA_PAN` shifts the whole rig in the body y/z plane (meters)
and scales the auto distance by its zoom factor; without `distance` the distance
is derived from geometry.

# Returns
- Camera distance used (for storage/reuse)
"""
function zoom_body_frame!(scene, cam, sam, distance=nothing)
    if isempty(sam.definition.wings)
        @warn "No wings in system, cannot use body frame view"
        return nothing
    end

    kite_pos = wing_pos(sam, 1)
    R_b_w = wing_R(sam, 1)

    # Characteristic system length drives the distance when not provided
    if isnothing(distance)
        if !isempty(sam.definition.points)
            positions = point_positions(sam)
            all_x = [position[1] for position in positions]
            all_y = [position[2] for position in positions]
            all_z = [position[3] for position in positions]

            xlims = extrema(all_x)
            ylims = extrema(all_y)
            zlims = extrema(all_z)

            char_length = max(xlims[2] - xlims[1], ylims[2] - ylims[1], zlims[2] - zlims[1])
        else
            char_length = 10.0
        end
        distance = zoomed_distance(char_length * 0.1)
    end

    # cam_dir is the target->eye direction: in front of the kite (−body x).
    cam_dir = Vec3f(-R_b_w[:, 1])
    up = Vec3f(R_b_w[:, 3])
    cam_dir, up = tilt_body_view(cam_dir, up, Vec3f(R_b_w[:, 2]), PLOT_CAMERA_TILT[])
    offset = pan_world_offset(cam_dir, up)
    kite = Vec3f(kite_pos)

    update_cam!(scene, kite + cam_dir * distance + offset, kite + offset, up)

    return distance
end

"""
    tilt_body_view(cam_dir, up, right, (tilt_h, tilt_v)) -> (cam_dir, up)

Rotate the body-frame view direction by `tilt_h` degrees about the up axis
(horizontal orbit) and `tilt_v` degrees about the tilted right axis (vertical
orbit), so a saved body-frame figure can be shown from any angle. Returns the
unchanged inputs when both tilts are zero.
"""
function tilt_body_view(cam_dir, up, right, tilt)
    tilt_h, tilt_v = tilt
    (tilt_h == 0 && tilt_v == 0) && return cam_dir, up
    th, tv = deg2rad(tilt_h), deg2rad(tilt_v)
    right_h = rotate_v_around_k(right, up, th)
    cam_dir = rotate_v_around_k(rotate_v_around_k(cam_dir, up, th), right_h, tv)
    up = rotate_v_around_k(up, right_h, tv)
    return normalize(cam_dir), normalize(up)
end

"""
    zoom_in_body!(scene, cam, sam, body_idx, distance=nothing)

Center the camera on rigid body `body_idx` of the run `sam`. Without `distance`, derives
one from the body's spoke reach (tube anchors) so the body fills the view. The active
`PLOT_CAMERA_PAN` then shifts the whole rig within the screen plane (meters).
"""
function zoom_in_body!(scene, cam, sam, body_idx, distance=nothing)
    center = Vec3f(body_pos(sam, body_idx))
    if isnothing(distance)
        reach = 0.0
        for tube_idx in elastic_tubes(sam)
            bodies = sam.definition.tubes[tube_idx].bodies
            for (anchor, tube_body) in zip((:anchor_a_b, :anchor_b_b), bodies)
                tube_body == body_idx || continue
                reach = max(reach, norm(run_value(sam, :tubes, tube_idx, anchor)))
            end
        end
        distance = zoomed_distance(reach * 4.0 + 2.0)
    end
    inv_view = inv(cam.view[])
    cam_dir = normalize(Vec3f(inv_view[1, 3], inv_view[2, 3], inv_view[3, 3]))
    offset = pan_world_offset(cam_dir, Vec3f(0, 0, 1))
    update_cam!(scene, center + cam_dir * distance + offset, center + offset)
    return distance
end

function apply_zoom_mode!(scene, relevant_plots, sam; mode_changed::Bool)
    cam = scene.camera

    if mode_changed
        if PLOT_PREV_BODY_FRAME[] && !isempty(sam.definition.wings)
            cc = Makie.cameracontrols(scene)
            PLOT_BODY_DISTANCE[] = norm(Vec3f(cc.eyeposition[]) - Vec3f(cc.lookat[]))
        elseif !PLOT_PREV_ZOOMED_IN[] && !PLOT_PREV_BODY_FRAME[]
            cc = Makie.cameracontrols(scene)
            PLOT_WORLD_EYEPOS[] = Vec3f(cc.eyeposition[])
            PLOT_WORLD_LOOKAT[] = Vec3f(cc.lookat[])
        end
    end

    if PLOT_BODY_FRAME[] && !isempty(sam.definition.wings)
        wing_now = Vec3f(wing_pos(sam, 1))
        R_now = SMatrix{3, 3, Float32}(wing_R(sam, 1))
        if mode_changed || isnothing(PLOT_BODY_PREV_WING_POS[]) ||
                isnothing(PLOT_BODY_PREV_R[])
            dist = zoom_body_frame!(scene, cam, sam, PLOT_BODY_DISTANCE[])
            PLOT_BODY_DISTANCE[] = dist
        else
            # Re-anchor the live camera (with any mouse pan/zoom/orbit) from the
            # previous wing pose onto the current one.
            cc = Makie.cameracontrols(scene)
            prev_pos = PLOT_BODY_PREV_WING_POS[]
            R_prev = PLOT_BODY_PREV_R[]
            rel_eye = R_prev' * (Vec3f(cc.eyeposition[]) - prev_pos)
            rel_lookat = R_prev' * (Vec3f(cc.lookat[]) - prev_pos)
            rel_up = R_prev' * Vec3f(cc.upvector[])
            new_eye = wing_now + R_now * rel_eye
            new_lookat = wing_now + R_now * rel_lookat
            update_cam!(scene, new_eye, new_lookat, R_now * rel_up)
            PLOT_BODY_DISTANCE[] = norm(new_eye - new_lookat)
        end
        PLOT_CAMERA_DISTANCE[] = PLOT_BODY_DISTANCE[]
        PLOT_BODY_PREV_WING_POS[] = wing_now
        PLOT_BODY_PREV_R[] = R_now
    elseif PLOT_ZOOMED_IN[] && PLOT_ZOOM_SEGMENT_IDX[] > 0
        PLOT_CAMERA_DISTANCE[] = zoom_in!(scene, cam, sam,
                                          PLOT_ZOOM_SEGMENT_IDX[], PLOT_CAMERA_DISTANCE[])
    elseif PLOT_ZOOMED_IN[] && PLOT_ZOOM_BODY_IDX[] > 0
        PLOT_CAMERA_DISTANCE[] = zoom_in_body!(scene, cam, sam,
                                               PLOT_ZOOM_BODY_IDX[], PLOT_CAMERA_DISTANCE[])
    elseif !PLOT_ZOOMED_IN[]
        if mode_changed
            if !isnothing(PLOT_WORLD_EYEPOS[]) && !isnothing(PLOT_WORLD_LOOKAT[])
                update_cam!(scene, PLOT_WORLD_EYEPOS[], PLOT_WORLD_LOOKAT[])
            else
                PLOT_CAMERA_DISTANCE[] = zoom_out!(scene, cam, relevant_plots,
                                                   PLOT_CAMERA_DISTANCE[];
                                                   relmargin=PLOT_ZOOM_RELMARGIN[])
            end
        end
    end

    if mode_changed
        PLOT_PREV_BODY_FRAME[] = PLOT_BODY_FRAME[]
        PLOT_PREV_ZOOMED_IN[] = PLOT_ZOOMED_IN[]
        PLOT_PREV_SEGMENT_IDX[] = PLOT_ZOOM_SEGMENT_IDX[]
    end

    return nothing
end

"""
    hover_ref_label(name, idx)

Hover label for a point/segment: its `name` ref (e.g. `bridle_1`) when set,
falling back to the integer `idx` for auto-generated components with no name.
"""
hover_ref_label(name, idx) = isnothing(name) ? string(idx) : string(name)

"""
    setup_segment_hover_events!(scene, sams::Vector{<:SymbolicAWEModel},
                                 segment_color_obs::Vector, all_plots;
                                 segment_colors, highlight_color=:yellow,
                                 relmargin=0.2)

Add hover labels and click-to-zoom for segments across the runs `sams`.

`segment_color_obs[i]` is run `i`'s per-segment color observable (the one
driving the `linesegments!` colors); the highlight is applied by writing to it.
Segment endpoints are read from the live run, not the plot.

For multi-system, labels show "sys_idx:seg_ref" and "sys_idx:pt_ref" format.
For single system, labels show just "seg_ref" and "pt_ref".
"""
function setup_segment_hover_events!(scene, sams::Vector{<:SymbolicAWEModel},
                                      segment_color_obs::Vector, all_plots;
                                      segment_colors::Vector,
                                      highlight_color=:yellow,
                                      relmargin=0.2)
    # Track hover state per system
    last_hovered = Ref((-1, -1))  # (sys_idx, seg_idx)
    zoomed_in = Ref(false)

    # Create label observables
    segment_label = Observable("")
    segment_label_pos = Observable(Point2f(0, 0))
    segment_label_visible = Observable(false)
    text!(scene, segment_label, position=segment_label_pos, space=:pixel,
          fontsize=14, color=:black, overdraw=true,
          align=(:center, :center), visible=segment_label_visible, transparency=true)

    point1_label = Observable("")
    point1_label_pos = Observable(Point2f(0, 0))
    point1_label_visible = Observable(false)
    text!(scene, point1_label, position=point1_label_pos, space=:pixel,
          fontsize=14, color=:black, overdraw=true,
          align=(:center, :center), visible=point1_label_visible, transparency=true)

    point2_label = Observable("")
    point2_label_pos = Observable(Point2f(0, 0))
    point2_label_visible = Observable(false)
    text!(scene, point2_label, position=point2_label_pos, space=:pixel,
          fontsize=14, color=:black, overdraw=true,
          align=(:center, :center), visible=point2_label_visible, transparency=true)

    # --- Hover handler: find closest segment across ALL systems ---
    on(events(scene).mouseposition, priority=2) do mp
        min_dist = Inf
        closest = (-1, -1)  # (sys_idx, seg_idx)
        mouse_pos_2d = Point2f(mp)
        margin_px = 30.0

        for (sys_i, sam) in enumerate(sams)
            for seg_i in eachindex(sam.definition.segments)
                i, j = segment_ends(sam, seg_i)
                p1_2d = Makie.project(scene, Point3f(point_pos(sam, i)))
                p2_2d = Makie.project(scene, Point3f(point_pos(sam, j)))
                dist = point_line_segment_distance(mouse_pos_2d, p1_2d, p2_2d)
                if dist < min_dist
                    min_dist = dist
                    closest = (sys_i, seg_i)
                end
            end
        end

        hover = (min_dist < margin_px) ? closest : (-1, -1)
        if hover != last_hovered[]
            # Reset all segment colors (per-segment obs drives the mesh vertices)
            for (sys_i, sam) in enumerate(sams)
                new_colors = segment_display_colors(sam,
                    segment_colors[sys_i], PLOT_FORCE_COLOR[])
                if hover[1] == sys_i && hover[2] != -1
                    new_colors[hover[2]] = to_color(highlight_color)
                end
                segment_color_obs[sys_i][] = new_colors
            end

            if hover != (-1, -1)
                sys_i, seg_i = hover
                sam = sams[sys_i]
                seg = sam.definition.segments[seg_i]
                i, j = segment_ends(sam, seg_i)
                p1_3d, p2_3d = point_pos(sam, i), point_pos(sam, j)

                # Multi-system label format: "1:seg_ref" or just "seg_ref" if single system
                prefix = length(sams) > 1 ? "$(sys_i):" : ""
                p1, p2 = sam.definition.points[i], sam.definition.points[j]

                mid_point_2d = Makie.project(scene, (p1_3d + p2_3d) / 2)
                segment_label[] = "$(prefix)$(hover_ref_label(seg.name, seg_i))"
                segment_label_pos[] = mid_point_2d + Point2f(20, 0)
                segment_label_visible[] = true

                p1_2d = Makie.project(scene, p1_3d)
                p2_2d = Makie.project(scene, p2_3d)
                point1_label[] = "$(prefix)$(hover_ref_label(p1.name, i))"
                point1_label_pos[] = p1_2d + Point2f(20, 0)
                point1_label_visible[] = true
                point2_label[] = "$(prefix)$(hover_ref_label(p2.name, j))"
                point2_label_pos[] = p2_2d + Point2f(20, 0)
                point2_label_visible[] = true
            else
                segment_label_visible[] = false
                point1_label_visible[] = false
                point2_label_visible[] = false
            end
            last_hovered[] = hover
        end
    end

    # --- Camera movement: update label positions ---
    on(scene.camera.view, priority=1) do _
        sys_i, seg_i = last_hovered[]
        if sys_i != -1 && seg_i != -1
            sam = sams[sys_i]
            i, j = segment_ends(sam, seg_i)
            p1_3d, p2_3d = point_pos(sam, i), point_pos(sam, j)

            mid_point_2d = Makie.project(scene, (p1_3d + p2_3d) / 2)
            segment_label_pos[] = mid_point_2d + Point2f(20, 0)

            p1_2d = Makie.project(scene, p1_3d)
            p2_2d = Makie.project(scene, p2_3d)
            point1_label_pos[] = p1_2d + Point2f(20, 0)
            point2_label_pos[] = p2_2d + Point2f(20, 0)
        end
    end

    # --- Click-to-zoom handler ---
    on(events(scene).mousebutton, priority=1) do event
        if event.button == Mouse.left && event.action == Mouse.press
            cam = scene.camera
            sys_i, seg_i = last_hovered[]

            if sys_i != -1 && seg_i != -1
                sam = sams[sys_i]
                i, j = segment_ends(sam, seg_i)
                p1_w, p2_w = point_pos(sam, i), point_pos(sam, j)

                center = (p1_w + p2_w) / 2.0f0
                segment_len = norm(p2_w - p1_w)
                dist_heuristic = zoomed_distance(segment_len * 1.5 + 2.0)

                if !PLOT_ZOOMED_IN[] && !PLOT_BODY_FRAME[]
                    cc = Makie.cameracontrols(scene)
                    PLOT_WORLD_EYEPOS[] = Vec3f(cc.eyeposition[])
                    PLOT_WORLD_LOOKAT[] = Vec3f(cc.lookat[])
                end

                inv_view_matrix = inv(cam.view[])
                cam_dir = normalize(Vec3f(inv_view_matrix[1,3], inv_view_matrix[2,3], inv_view_matrix[3,3]))
                offset = pan_world_offset(cam_dir, Vec3f(0, 0, 1))

                update_cam!(scene, center + dist_heuristic * cam_dir + offset,
                            center + offset)
                PLOT_CAMERA_DISTANCE[] = dist_heuristic
                zoomed_in[] = true
                PLOT_ZOOMED_IN[] = true
                PLOT_ZOOM_SEGMENT_IDX[] = seg_i
                PLOT_ZOOM_BODY_IDX[] = -1
                PLOT_PREV_ZOOMED_IN[] = true
                PLOT_PREV_SEGMENT_IDX[] = seg_i

                sleep(0.01)
                p1_3d, p2_3d = point_pos(sam, i), point_pos(sam, j)
                mid_point_2d = Makie.project(scene, (p1_3d + p2_3d) / 2)
                segment_label_pos[] = mid_point_2d + Point2f(20, 0)
                p1_2d = Makie.project(scene, p1_3d)
                p2_2d = Makie.project(scene, p2_3d)
                point1_label_pos[] = p1_2d + Point2f(20, 0)
                point2_label_pos[] = p2_2d + Point2f(20, 0)

                return Consume(true)
            elseif zoomed_in[] && sys_i == -1
                zoomed_in[] = false
                PLOT_ZOOMED_IN[] = false
                PLOT_ZOOM_SEGMENT_IDX[] = -1
                if !isnothing(PLOT_MODEL[])
                    apply_zoom_mode!(scene, all_plots, PLOT_MODEL[]; mode_changed=true)
                else
                    zoom_out!(scene, cam, all_plots; relmargin)
                end

                return Consume(true)
            end
        end
        return Consume(false)
    end

    return nothing
end

"""
    setup_body_zoom_events!(scene, sam; spoke_colors_obs=nothing, highlight_color=:red)

Hover labels and click-to-zoom for standalone rigid bodies, picking on the grey
tube spokes (origin→anchor segments) of the run `sam`. Hovering a body shows its name
and, when `spoke_colors_obs` (the per-spoke color observable of `plots[:body_chain]`) is
given, recolors that body's spokes to `highlight_color`. Clicking zooms in and
tracks it (`PLOT_ZOOM_BODY_IDX`, followed each frame by `apply_zoom_mode!`);
clicking empty space restores the prior view. No-op when the system has no rigid
bodies. Mirrors `setup_segment_hover_events!`; the two don't clash because
segment-less models (e.g. a beam) never install the segment one.
"""
function setup_body_zoom_events!(scene, sam; spoke_colors_obs=nothing,
                                 highlight_color=:red)
    bodies = sam.definition.bodies
    isempty(bodies) && return nothing
    last_body = Ref(-1)
    base_spoke_color = to_color(RGBf(0.32, 0.32, 0.32))
    spoke_owner = spoke_body_indices(sam)

    body_label = Observable("")
    body_label_pos = Observable(Point2f(0, 0))
    body_label_visible = Observable(false)
    text!(scene, body_label, position=body_label_pos, space=:pixel,
          fontsize=14, color=:black, overdraw=true,
          align=(:center, :center), visible=body_label_visible, transparency=true)

    # Min 2D distance from the cursor to any of body `b`'s tube spokes.
    function spoke_distance(b, mouse_2d)
        origin_2d = Makie.project(scene, Point3f(body_pos(sam, b)))
        dist = Inf
        for tube_idx in elastic_tubes(sam)
            tube_bodies = sam.definition.tubes[tube_idx].bodies
            for (anchor_w, tube_body) in zip(tube_anchors_w(sam, tube_idx), tube_bodies)
                tube_body == b || continue
                anchor_2d = Makie.project(scene, Point3f(anchor_w))
                dist = min(dist,
                           point_line_segment_distance(mouse_2d, origin_2d, anchor_2d))
            end
        end
        return dist
    end

    on(events(scene).mouseposition, priority=2) do mp
        mouse_2d = Point2f(mp)
        margin_px = 30.0
        best, best_dist = -1, Inf
        for b in eachindex(bodies)
            d = spoke_distance(b, mouse_2d)
            d < best_dist && ((best, best_dist) = (b, d))
        end
        hovered = best_dist < margin_px ? best : -1
        if hovered != last_body[]
            if !isnothing(spoke_colors_obs)
                spoke_colors_obs[] = [owner == hovered ? to_color(highlight_color) :
                                      base_spoke_color for owner in spoke_owner]
            end
            if hovered != -1
                body_label[] = hover_ref_label(bodies[hovered].name, hovered)
                body_label_pos[] =
                    Makie.project(scene, Point3f(body_pos(sam, hovered))) + Point2f(20, 0)
                body_label_visible[] = true
            else
                body_label_visible[] = false
            end
            last_body[] = hovered
        end
    end

    on(scene.camera.view, priority=1) do _
        if last_body[] != -1
            body_label_pos[] = Makie.project(scene,
                Point3f(body_pos(sam, last_body[]))) + Point2f(20, 0)
        end
    end

    on(events(scene).mousebutton, priority=1) do event
        if event.button == Mouse.left && event.action == Mouse.press
            cam = scene.camera
            if last_body[] != -1
                if !PLOT_ZOOMED_IN[] && !PLOT_BODY_FRAME[]
                    cc = Makie.cameracontrols(scene)
                    PLOT_WORLD_EYEPOS[] = Vec3f(cc.eyeposition[])
                    PLOT_WORLD_LOOKAT[] = Vec3f(cc.lookat[])
                end
                PLOT_CAMERA_DISTANCE[] = zoom_in_body!(scene, cam, sam, last_body[])
                PLOT_ZOOMED_IN[] = true
                PLOT_PREV_ZOOMED_IN[] = true
                PLOT_ZOOM_BODY_IDX[] = last_body[]
                PLOT_ZOOM_SEGMENT_IDX[] = -1
                return Consume(true)
            elseif PLOT_ZOOMED_IN[]
                PLOT_ZOOMED_IN[] = false
                PLOT_ZOOM_BODY_IDX[] = -1
                PLOT_ZOOM_SEGMENT_IDX[] = -1
                if !isnothing(PLOT_WORLD_EYEPOS[]) && !isnothing(PLOT_WORLD_LOOKAT[])
                    update_cam!(scene, PLOT_WORLD_EYEPOS[], PLOT_WORLD_LOOKAT[])
                end
                return Consume(true)
            end
        end
        return Consume(false)
    end
    return nothing
end

function plot_with_panes(sam::SymbolicAWEModel;
                    size = (1200, 800),
                    relmargin = 0.2,
                    segment_color = RGBf(0.25, 0.25, 0.25),
                    highlight_color = :red,
                    force_color = false,
                    body_frame = false,
                    extra_points = nothing,
                    extra_groups = nothing,
                    mesh = nothing,
                    kwargs...)
    # Use LScene for advanced camera controls
    scene = Scene(; camera=cam3d!, show_axis = false, size, zoommode = :free, samples = 16)
    plots = plot!(scene, sam; segment_color, force_color,
                  extra_points, extra_groups, mesh, kwargs...)
    
    relevant_plots = AbstractPlot[]
    if haskey(plots, :segments)
        push!(relevant_plots, plots[:segments])
    end
    if haskey(plots, :points)
        push!(relevant_plots, plots[:points])
    end
    if haskey(plots, :wings)
        # plots[:wings] can be either an array (static) or a single plot (observables)
        if plots[:wings] isa AbstractArray
            append!(relevant_plots, plots[:wings])
        else
            push!(relevant_plots, plots[:wings])
        end
    end
    # Standalone rigid bodies (so the camera frames a body-only scene, e.g. a beam)
    haskey(plots, :body_chain) && push!(relevant_plots, plots[:body_chain])
    haskey(plots, :bodies) && push!(relevant_plots, plots[:bodies])
    # Beam tubes (single instanced plot) and airfoil skin (vector), so a beam-only
    # or airfoil-only scene still frames.
    for key in (:beam_tubes, :airfoils)
        haskey(plots, key) || continue
        layer = plots[key]
        if layer isa AbstractArray
            for layer_plot in layer
                layer_plot isa AbstractPlot && push!(relevant_plots, layer_plot)
            end
        elseif layer isa AbstractPlot
            push!(relevant_plots, layer)
        end
    end

    # --- Event Handling for Segments ---
    if haskey(plots, :segments)
        setup_segment_hover_events!(scene, [sam], [plots[:segment_colors_obs]],
                                    relevant_plots;
                                    segment_colors=[segment_color],
                                    highlight_color, relmargin)
    end
    # Hover labels + highlight + click-to-zoom for standalone rigid bodies.
    setup_body_zoom_events!(scene, sam; highlight_color,
                            spoke_colors_obs=get(plots, :body_chain_colors_obs, nothing))

    # Set initial camera position
    cam = scene.camera
    if body_frame
        initial_distance = zoom_body_frame!(scene, cam, sam)
    else
        world_dir = Vec3f(-100, -100, 100)
        update_cam!(scene, world_dir, Vec3f(0, 0, 0))
        initial_distance = zoom_out!(scene, cam, relevant_plots,
            nothing; relmargin, direction=world_dir)
    end

    return scene, plots, relevant_plots, initial_distance
end

"""
    MakieControlPlots.plot(sam::SymbolicAWEModel; vector_scale=1.0, force_color=false,
                           segment_color, body_frame=nothing, zoom=1.0, kwargs...)

Draw the run `sam` in a new interactive 3D scene whose layers follow the run: after
`next_step!` or `update_from_sysstate!`, `plot!(sam)` redraws it. To draw a structure,
draw a model built on it, `plot(SymbolicAWEModel(nothing, sys))`. Remaining keywords go
to [`Makie.plot!(ax, ::SymbolicAWEModel)`](@ref). Returns the scene.
"""
function MakieControlPlots.plot(sam::SymbolicAWEModel;
                    vector_scale=1.0,
                    force_color=false,
                    segment_color=RGBf(0.25, 0.25, 0.25),
                    plot_aero=true,
                    relmargin=0.2,
                    body_frame=nothing,
                    zoom=1.0,
                    pan_horizontal=0.0,
                    pan_vertical=0.0,
                    tilt_horizontal=0.0,
                    tilt_vertical=0.0,
                    extra_points=nothing,
                    extra_groups=nothing,
                    mesh=nothing,
                    kwargs...)
    ## aero_mapping defaults the camera to the wing body frame.
    aero_mapping = get(kwargs, :aero_mapping, false)
    body_frame = body_frame === nothing ? aero_mapping : body_frame
    PLOT_CAMERA_PAN[] = (Float64(zoom), Float64(pan_horizontal), Float64(pan_vertical))
    PLOT_CAMERA_TILT[] = (Float64(tilt_horizontal), Float64(tilt_vertical))
    # Store the system globally FIRST so @lift expressions can access it
    PLOT_MODEL[] = sam
    PLOT_VECTOR_SCALE[] = vector_scale
    PLOT_FORCE_COLOR[] = force_color
    PLOT_SEGMENT_COLOR[] = segment_color
    PLOT_BODY_FRAME[] = body_frame

    # Create single geometry trigger observable
    geometry_obs = Observable(0.0)

    # Create scene with observables using internal function
    scene, plots, relevant_plots, initial_distance = plot_with_panes(sam;
                geometry_obs,
                vector_scale,
                force_color,
                segment_color,
                plot_aero,
                relmargin,
                body_frame,
                extra_points,
                extra_groups,
                mesh,
                kwargs...)

    # Get the segment colors observable from the plots if available
    segment_colors_obs = nothing
    if haskey(plots, :segment_colors_obs)
        segment_colors_obs = plots[:segment_colors_obs]
    end

    # Store observables and settings globally
    PLOT_GEOMETRY_OBS[] = geometry_obs
    PLOT_SEGMENT_COLORS_OBS[] = segment_colors_obs
    PLOT_SCENE[] = scene
    PLOT_RELEVANT_PLOTS[] = relevant_plots
    PLOT_LAYERS[] = plots
    # The system and settings already stored above before plot creation
    PLOT_ZOOMED_IN[] = false  # Initialize zoom state (not zoomed in)
    PLOT_ZOOM_RELMARGIN[] = relmargin  # Store relmargin for auto-updates
    PLOT_ZOOM_SEGMENT_IDX[] = -1  # No segment zoomed initially
    PLOT_ZOOM_BODY_IDX[] = -1
    PLOT_CAMERA_DISTANCE[] = initial_distance  # Preserve initial zoom during replay
    PLOT_BODY_DISTANCE[] = body_frame ? initial_distance : nothing
    PLOT_BODY_PREV_WING_POS[] = nothing
    PLOT_BODY_PREV_R[] = nothing
    # Reset mode tracking so the first frame keeps the just-set camera.
    PLOT_PREV_BODY_FRAME[] = body_frame
    PLOT_PREV_ZOOMED_IN[] = false
    PLOT_PREV_SEGMENT_IDX[] = -1
    PLOT_WORLD_EYEPOS[] = nothing
    PLOT_WORLD_LOOKAT[] = nothing

    ## A saved figure needs the body-frame camera applied now, not on first event.
    if body_frame
        apply_zoom_mode!(scene, relevant_plots, sam; mode_changed=true)
    end

    return scene
end

"""
    build_geometry_observables(sam::SymbolicAWEModel, trigger::Observable)

Build geometry observables for the run `sam` that update when trigger is notified.
Used for multi-system plotting where each system needs its own observable.

# Returns
- Dict with keys :segment_points, :point_positions
"""
function build_geometry_observables(sam::SymbolicAWEModel, trigger::Observable)
    obs = Dict{Symbol, Any}()
    obs[:segment_points] = @lift begin
        $trigger
        segment_points(sam)
    end
    obs[:point_positions] = @lift begin
        $trigger
        point_positions(sam)
    end
    return obs
end

"""
    MakieControlPlots.plot(sams::Vector{<:SymbolicAWEModel}; ghost_color=...,
                           ghost_alpha=0.5, ...)

Plot several runs in one 3D scene: the first as the fully-featured
primary, the rest as flat grey, non-interactive "ghost" outlines behind it.

`sams[1]` is drawn through the full single-system [`plot`](@ref) (aero, beam
tubes, wing/body frames, layer toggles, selectable segments) and the camera fits
to it. Every other system is drawn as grey segments + points only, so it reads as
a reference shape. The ghost geometry observables are stored in
`PLOT_MULTI_GEOMETRY_OBS` so `replay`/`record` can animate them.

# Arguments
- `sams::Vector{<:SymbolicAWEModel}`: `sams[1]` is the primary; the rest ghosts.

# Keyword Arguments
- `ghost_color`, `ghost_alpha`: colour/opacity of the ghost systems.
- `vector_scale::Real=1.0`: wing orientation arrow scale (primary only).
- Remaining keywords are forwarded to the primary's single-system plot.

# Returns
- Scene with the primary plus grey ghosts.

# Example
```julia
scene = plot([sam_full, sam_collapsed])  # full model, collapsed as grey ghost
```
"""
function MakieControlPlots.plot(sams::Vector{<:SymbolicAWEModel};
                    ghost_color=RGBf(0.6, 0.6, 0.6),
                    ghost_alpha=0.5,
                    vector_scale=1.0,
                    colors=nothing,
                    use_observables=nothing,
                    highlight_color=nothing,
                    kwargs...)
    isempty(sams) && error("No systems provided for plot")
    scene = plot(sams[1]; vector_scale, kwargs...)

    base = to_color(ghost_color)
    gcol = RGBAf(base.r, base.g, base.b, ghost_alpha)
    triggers = Observable{Float64}[]
    for sam in @view sams[2:end]
        trig = Observable(0.0)
        push!(triggers, trig)
        obs = build_geometry_observables(sam, trig)
        linesegments!(scene, obs[:segment_points]; color=gcol, linewidth=1.5,
                      transparency=true)
        scatter!(scene, obs[:point_positions]; color=gcol, markersize=6,
                 transparency=true)
    end
    PLOT_MULTI_GEOMETRY_OBS[] = isempty(triggers) ? nothing : triggers
    return scene
end

"""
    update_multi_states!(sams, logs, idx)

Advance every run in a multi-system replay/record to frame `idx` (clamped to
each log's length).
"""
function update_multi_states!(sams, logs, idx)
    for (sam, lg) in zip(sams, logs)
        update_from_sysstate!(sam, lg.syslog[min(idx, length(lg.syslog))])
    end
    return nothing
end

"""
    refresh_multi_frame!(primary; vector_scale=1.0)

Redraw a multi-system scene after states are set: refresh the primary through its
observables and trigger every ghost geometry observable in `PLOT_MULTI_GEOMETRY_OBS`.

Uses the lower-level `update_plot_observables!` rather than `plot!` so it also
works while recording headless (where no interactive window is open).
"""
function refresh_multi_frame!(primary; vector_scale=1.0)
    PLOT_VECTOR_SCALE[] = vector_scale
    SymbolicAWEModels.update_plot_observables!(primary)
    isnothing(PLOT_MULTI_GEOMETRY_OBS[]) && return nothing
    for obs in PLOT_MULTI_GEOMETRY_OBS[]
        obs[] = time()
    end
    return nothing
end

"""
    Makie.plot!(sam::SymbolicAWEModel; vector_scale=1.0)

Update the displayed plot with the current state of the run `sam`, by writing the
scene's observables. Requires an earlier `plot(sam)` to have created them; returns
`nothing`.

# Keyword Arguments
- `vector_scale::Real=1.0`: Scale factor for wing orientation arrows

```julia
scene = plot(sam)
for i in 1:100
    next_step!(sam)
    plot!(sam)
end
```

# See Also
- `plot(::SymbolicAWEModel)`: Create a new scene (non-mutating)
- `update_plot_observables!`: Lower-level observable update function
"""
function Makie.plot!(sam::SymbolicAWEModel; vector_scale=1.0)
    # Check if geometry observable exists
    if isnothing(PLOT_GEOMETRY_OBS[]) || isnothing(PLOT_SCENE[])
        error("No existing plot to update. Call plot(sam) first to create a scene.")
    end

    # Check if the scene is still active
    scene = PLOT_SCENE[]
    scene_has_display = false
    try
        if hasfield(typeof(scene), :events) &&
           hasfield(typeof(scene.events), :window_open)
            scene_has_display = scene.events.window_open[]
        else
            scene_has_display = true
        end
    catch
        scene_has_display = false
    end

    if !scene_has_display
        error("Plot window has been closed. Call plot(sam) to create a new scene.")
    end

    # Update vector scale if changed
    if vector_scale != PLOT_VECTOR_SCALE[]
        PLOT_VECTOR_SCALE[] = vector_scale
    end

    # Trigger observable update
    update_plot_observables!(sam)

    return nothing
end

"""
    record(lg::SysLog, sam::SymbolicAWEModel, filename::String; framerate=30, kwargs...)

Record a SysLog animation to a video or GIF file. The output format is
determined by the file extension (`.mp4`, `.gif`, `.mkv`, `.webm`).

# Arguments
- `lg::SysLog`: The simulation log to record
- `sam::SymbolicAWEModel`: A run of the system that wrote the log, which the replay sets
  to each frame
- `filename::String`: Output filename (e.g., `"sim.mp4"`, `"sim.gif"`)

# Keyword Arguments
- `framerate::Int=30`: Framerate (frames per second)
- `vector_scale::Real=0.2`: Scale factor for wing orientation arrows
- All other keyword arguments are passed through to the system plot function

# Returns
- The Scene object used for recording

# Example
```julia
record(log, sam, "output.mp4")
record(log, sam, "output.gif"; framerate=20)
record(log, sam, "sim.mp4"; framerate=60, vector_scale=0.3)
```
"""
function SymbolicAWEModels.record(lg::SysLog, sam::SymbolicAWEModel, filename::String;
                                   framerate::Int=30,
                                   vector_scale::Real=0.2,
                                   kwargs...)
    n_frames = length(lg.syslog)
    n_frames == 0 && error("Empty SysLog provided for recording")

    println("Recording video to: $filename")
    println("Framerate: $framerate fps")
    println("Total frames: $n_frames")

    # Initialize with first state
    update_from_sysstate!(sam, lg.syslog[1])

    # Create initial plot with observables (following standard Makie pattern)
    scene = plot(sam; vector_scale, kwargs...)

    # Record video by stepping through all frames
    Makie.record(scene, filename, 1:n_frames; framerate=framerate) do frame_num
        # Update system state
        update_from_sysstate!(sam, lg.syslog[frame_num])

        # Update plot observables (mutating, following standard Makie pattern)
        plot!(sam; vector_scale)

        # Without yielding to GLMakie's render thread, record repeats the first frame.
        sleep(0.001)

        # Print progress every 10% or at the end
        if frame_num % max(1, div(n_frames, 10)) == 0 || frame_num == n_frames
            progress_pct = round(100 * frame_num / n_frames, digits=1)
            println("  Progress: $progress_pct% ($frame_num/$n_frames frames)")
        end
    end

    println("Video saved successfully!")
    return scene
end

"""
    record(logs::Vector{<:SysLog}, sams::Vector{<:SymbolicAWEModel},
           filename::String; framerate=30, ghost_color=..., vector_scale=0.2, kwargs...)

Record a multi-system SysLog animation to a video or GIF file, with `sams[1]` as
the primary and the rest as grey ghosts (see [`plot`](@ref plot(::Vector))).
The output format is determined by the file extension
(`.mp4`, `.gif`, `.mkv`, `.webm`).

# Arguments
- `logs::Vector{<:SysLog}`: Simulation logs; `logs[1]` is the primary.
- `sams::Vector{<:SymbolicAWEModel}`: Runs of the systems (must match logs length).
- `filename::String`: Output filename (e.g., `"sim.mp4"`, `"sim.gif"`).

# Keyword Arguments
- `framerate::Int=30`: Framerate (frames per second).
- `ghost_color`, `ghost_alpha`: colour/opacity of the ghost systems.
- `vector_scale::Real=0.2`: Scale factor for wing arrows.
- All other keyword arguments are passed through to `plot`.

# Returns
- The Scene object used for recording

# Example
```julia
record([log_full, log_collapsed], [sam_full, sam_collapsed], "output.mp4")
```
"""
function SymbolicAWEModels.record(
        logs::Vector{<:SysLog},
        sams::Vector{<:SymbolicAWEModel},
        filename::String;
        framerate::Int=30,
        ghost_color=RGBf(0.6, 0.6, 0.6),
        ghost_alpha=0.5,
        vector_scale::Real=0.2,
        kwargs...)
    length(logs) == length(sams) ||
        error("logs and systems must have same length")
    isempty(sams) && error("No systems provided for recording")
    n_frames = minimum(length(lg.syslog) for lg in logs)
    n_frames == 0 &&
        error("Empty SysLog provided for recording")

    println("Recording multi-system video to: $filename")
    println("Framerate: $framerate fps")
    println("Total frames: $n_frames")
    println("Systems: $(length(sams)) (1 primary + $(length(sams) - 1) ghost)")

    update_multi_states!(sams, logs, 1)
    scene = plot(sams; ghost_color, ghost_alpha, vector_scale, kwargs...)

    Makie.record(scene, filename, 1:n_frames; framerate) do frame_num
        update_multi_states!(sams, logs, frame_num)
        refresh_multi_frame!(sams[1]; vector_scale)
        sleep(0.001)  # yield to the render thread for observable updates
        if frame_num % max(1, div(n_frames, 10)) == 0 || frame_num == n_frames
            pct = round(100 * frame_num / n_frames, digits=1)
            println("  Progress: $pct% ($frame_num/$n_frames frames)")
        end
    end

    println("Video saved successfully!")
    return scene
end

"""
    set_layer_visible!(layer, visible::Bool)

Set the visibility of a stored plot layer — a single Makie plot or a (possibly
nested) vector of them. `nothing` and non-plot entries are skipped.
"""
function set_layer_visible!(layer, visible::Bool)
    if layer isa AbstractVector
        for element in layer
            set_layer_visible!(element, visible)
        end
    elseif layer isa Makie.AbstractPlot
        layer.visible[] = visible
    end
    return nothing
end

"""
    apply_view_toggle!(key::Symbol, enabled::Bool)

Switch the replay checkbox for `PLOT_LAYERS` entry `key` on or off:
`:segment_colors_obs` colours the segments by spring force, every other key shows or
hides the layer of that name.
"""
function apply_view_toggle!(key::Symbol, enabled::Bool)
    if key === :segment_colors_obs
        PLOT_FORCE_COLOR[] = enabled
        sam = PLOT_MODEL[]
        isnothing(sam) || refresh_segment_colors!(sam)
    elseif !isnothing(PLOT_LAYERS[])
        set_layer_visible!(get(PLOT_LAYERS[], key, nothing), enabled)
    end
    return nothing
end

"""
    wait_until(target_ns)

Busy-wait until `time_ns()` reaches `target_ns` (nanoseconds). `sleep` oversleeps
by an unpredictable amount at short intervals, so this spins instead and calls
`yield()` each turn to let the scheduler run Makie's rendering and event handling.
"""
function wait_until(target_ns)
    while Float64(time_ns()) < target_ns
        yield()
    end
end

"""
    replay_toggles(; show_wing_frame, show_body_frame, show_beam, show_panels,
                   show_airfoils, show_aero_mapping, force_color)

The replay checkboxes, each a `(label, key, enabled)` naming the `PLOT_LAYERS` entry
it switches, dropping the ones the current plot did not build.
"""
function replay_toggles(; show_wing_frame, show_body_frame, show_beam, show_panels,
                        show_airfoils, show_aero_mapping, force_color)
    layers = something(PLOT_LAYERS[], Dict{Symbol, Any}())
    return [toggle for toggle in
                ((label="Wing frame",   key=:wings,       enabled=show_wing_frame),
                 (label="Body frame",   key=:bodies,      enabled=show_body_frame),
                 (label="Beam",         key=:beam_tubes,  enabled=show_beam),
                 (label="Panels",       key=:vsm,         enabled=show_panels),
                 (label="Airfoil",      key=:airfoils,    enabled=show_airfoils),
                 (label="Aero map",     key=:aero_mapping, enabled=show_aero_mapping),
                 (label="Spring force", key=:segment_colors_obs, enabled=force_color))
            if haskey(layers, toggle.key)]
end

"""
    setup_replay_controls!(scene, n_frames, update_frame!, get_time;
                           replay_speed=1.0, autoplay=false, loop=false)

Create replay UI controls (slider, buttons, animation loop) for a scene.

# Arguments
- `scene`: Parent scene to overlay UI on
- `n_frames`: Total number of frames
- `update_frame!(idx)`: Callback to update geometry for frame idx
- `get_time(idx)`: Callback to get simulation time for frame idx

# Keyword Arguments
- `replay_speed::Real=1.0`: Replay speed factor
- `autoplay::Bool=false`: Start playing automatically
- `loop::Bool=false`: Loop playback continuously

# Returns
- `(ui_scene, frame_idx, is_playing)`: UI scene and observables for external control
"""
function setup_replay_controls!(scene, n_frames, update_frame!, get_time;
                                 replay_speed=1.0, autoplay=false, loop=false,
                                 toggles=[])
    # Create pixel-space subscene for UI controls overlay
    ui_scene = Scene(scene, viewport=scene.viewport, clear=false, camera=campixel!)

    # Create observable for current frame index
    frame_idx = Observable(1)

    # UI Layout constants (pixel coordinates from bottom-left)
    ui_height = 120
    ui_margin = 20
    button_height = 30
    button_width = 80
    slider_height = 20

    # Get scene size
    scene_width = Observable(scene.viewport[].widths[1])
    scene_height = Observable(scene.viewport[].widths[2])

    # Update scene size on resize
    on(scene.viewport) do area
        scene_width[] = area.widths[1]
        scene_height[] = area.widths[2]
    end

    # --- Slider Implementation ---
    slider_y = ui_margin + button_height + 10
    slider_x_start = ui_margin
    slider_width_obs = @lift($(scene_width) - 2 * ui_margin)

    # Slider track
    slider_track_rect = @lift(Rect2f(slider_x_start, slider_y, $(slider_width_obs), slider_height))
    poly!(ui_scene, slider_track_rect, color=RGBAf(0.3, 0.3, 0.3, 0.8))

    # Slider thumb position
    slider_thumb_x = @lift(slider_x_start + ($(frame_idx) - 1) / max(1, n_frames - 1) * $(slider_width_obs))
    slider_thumb_pos = @lift(Point2f($(slider_thumb_x), slider_y + slider_height / 2))
    scatter!(ui_scene, slider_thumb_pos, color=:white, markersize=15)

    # --- Show/hide layer checkboxes (legend-style, top-right corner) ---
    checkbox_size = 16
    checkbox_row = 24
    checkbox_states = Observable{Bool}[]
    checkbox_rects = Observable{Rect2f}[]
    for (row, toggle) in enumerate(toggles)
        state = Observable(toggle.enabled)
        push!(checkbox_states, state)
        box_x = @lift($(scene_width) - ui_margin - checkbox_size)
        box_y = @lift($(scene_height) - ui_margin - row * checkbox_row)
        box_rect = @lift(Rect2f($box_x, $box_y, checkbox_size, checkbox_size))
        push!(checkbox_rects, box_rect)
        box_color = @lift($(state) ? RGBAf(0.3, 0.6, 0.8, 0.95) : RGBAf(0.5, 0.5, 0.5, 0.6))
        poly!(ui_scene, box_rect; color=box_color, strokecolor=:black, strokewidth=1)
        text!(ui_scene, toggle.label;
              position=@lift(Point2f($box_x - 6, $box_y + checkbox_size / 2)),
              align=(:right, :center), fontsize=14, color=:white,
              strokecolor=:black, strokewidth=1.5)
        apply_view_toggle!(toggle.key, toggle.enabled)
    end

    on(events(ui_scene).mousebutton, priority=3) do event
        (event.button == Mouse.left && event.action == Mouse.press) || return Consume(false)
        mp = events(ui_scene).mouseposition[]
        for (i, box_rect) in enumerate(checkbox_rects)
            rect = box_rect[]
            if mp[1] >= rect.origin[1] && mp[1] <= rect.origin[1] + rect.widths[1] &&
               mp[2] >= rect.origin[2] && mp[2] <= rect.origin[2] + rect.widths[2]
                new_visible = !checkbox_states[i][]
                checkbox_states[i][] = new_visible
                apply_view_toggle!(toggles[i].key, new_visible)
                return Consume(true)
            end
        end
        return Consume(false)
    end

    # --- Button Implementation ---
    button_y = ui_margin

    # Play/Pause button
    is_playing = Observable(autoplay)
    play_button_x = ui_margin
    play_button_rect = Rect2f(play_button_x, button_y, button_width, button_height)
    play_button_color = @lift($(is_playing) ? RGBAf(0.8, 0.3, 0.3, 0.8) : RGBAf(0.3, 0.8, 0.3, 0.8))
    poly!(ui_scene, play_button_rect, color=play_button_color)
    play_button_label = @lift($(is_playing) ? "Pause" : "Play")
    text!(ui_scene, play_button_label, position=Point2f(play_button_x + button_width/2, button_y + button_height/2),
          align=(:center, :center), fontsize=14, color=:white)

    # Step backward button
    step_back_x = play_button_x + button_width + 10
    step_back_rect = Rect2f(step_back_x, button_y, button_width, button_height)
    poly!(ui_scene, step_back_rect, color=RGBAf(0.4, 0.4, 0.4, 0.8))
    text!(ui_scene, "<", position=Point2f(step_back_x + button_width/2, button_y + button_height/2),
          align=(:center, :center), fontsize=14, color=:white)

    # Step forward button
    step_forward_x = step_back_x + button_width + 10
    step_forward_rect = Rect2f(step_forward_x, button_y, button_width, button_height)
    poly!(ui_scene, step_forward_rect, color=RGBAf(0.4, 0.4, 0.4, 0.8))
    text!(ui_scene, ">", position=Point2f(step_forward_x + button_width/2, button_y + button_height/2),
          align=(:center, :center), fontsize=14, color=:white)

    # Body frame toggle button
    body_frame_button_x = step_forward_x + button_width + 10
    body_frame_button_rect = Rect2f(body_frame_button_x, button_y, button_width, button_height)
    body_frame_obs = Observable(PLOT_BODY_FRAME[])
    body_frame_button_color = @lift($(body_frame_obs) ? RGBAf(0.3, 0.6, 0.8, 0.8) : RGBAf(0.5, 0.5, 0.5, 0.8))
    poly!(ui_scene, body_frame_button_rect, color=body_frame_button_color)
    body_frame_button_label = @lift($(body_frame_obs) ? "Body" : "World")
    text!(ui_scene, body_frame_button_label, position=Point2f(body_frame_button_x + button_width/2, button_y + button_height/2),
          align=(:center, :center), fontsize=14, color=:white)

    # Save button
    save_button_x = body_frame_button_x + button_width + 10
    save_button_rect = Rect2f(save_button_x, button_y, button_width, button_height)
    poly!(ui_scene, save_button_rect, color=RGBAf(0.2, 0.7, 0.3, 0.8))
    text!(ui_scene, "Save", position=Point2f(save_button_x + button_width/2, button_y + button_height/2),
          align=(:center, :center), fontsize=14, color=:white)

    # Info label
    info_label_x = save_button_x + button_width + 20
    info_text = @lift("Frame: $($(frame_idx))/$n_frames | Time: $(@sprintf("%.2f", get_time($(frame_idx)))) s | Speed: $(replay_speed)x")
    text!(ui_scene, info_text, position=Point2f(info_label_x, button_y + button_height/2),
          align=(:left, :center), fontsize=14, color=:white, strokecolor=:black, strokewidth=1)

    # Combined mouse event handling for slider and buttons
    slider_dragging = Ref(false)

    on(events(ui_scene).mousebutton, priority = 2) do event
        if event.button == Mouse.left
            mp = events(ui_scene).mouseposition[]

            if event.action == Mouse.press
                # Check if click is on slider
                track_rect = slider_track_rect[]
                if mp[2] >= track_rect.origin[2] && mp[2] <= track_rect.origin[2] + track_rect.widths[2] &&
                   mp[1] >= track_rect.origin[1] && mp[1] <= track_rect.origin[1] + track_rect.widths[1]
                    slider_dragging[] = true
                    # Update frame immediately
                    rel_pos = clamp((mp[1] - slider_x_start) / slider_width_obs[], 0.0, 1.0)
                    new_idx = round(Int, 1 + rel_pos * (n_frames - 1))
                    frame_idx[] = clamp(new_idx, 1, n_frames)
                    update_frame!(frame_idx[])
                    return Consume(true)
                end

                # Check play button
                if mp[1] >= play_button_rect.origin[1] && mp[1] <= play_button_rect.origin[1] + play_button_rect.widths[1] &&
                   mp[2] >= play_button_rect.origin[2] && mp[2] <= play_button_rect.origin[2] + play_button_rect.widths[2]
                    # Restart from beginning if at the end
                    if frame_idx[] >= n_frames
                        frame_idx[] = 1
                        update_frame!(1)
                    end
                    is_playing[] = !is_playing[]
                    return Consume(true)
                end

                # Check step back button
                if mp[1] >= step_back_rect.origin[1] && mp[1] <= step_back_rect.origin[1] + step_back_rect.widths[1] &&
                   mp[2] >= step_back_rect.origin[2] && mp[2] <= step_back_rect.origin[2] + step_back_rect.widths[2]
                    new_idx = max(1, frame_idx[] - 1)
                    frame_idx[] = new_idx
                    update_frame!(new_idx)
                    return Consume(true)
                end

                # Check step forward button
                if mp[1] >= step_forward_rect.origin[1] && mp[1] <= step_forward_rect.origin[1] + step_forward_rect.widths[1] &&
                   mp[2] >= step_forward_rect.origin[2] && mp[2] <= step_forward_rect.origin[2] + step_forward_rect.widths[2]
                    new_idx = min(n_frames, frame_idx[] + 1)
                    frame_idx[] = new_idx
                    update_frame!(new_idx)
                    return Consume(true)
                end

                # Check body frame toggle button
                if mp[1] >= body_frame_button_rect.origin[1] && mp[1] <= body_frame_button_rect.origin[1] + body_frame_button_rect.widths[1] &&
                   mp[2] >= body_frame_button_rect.origin[2] && mp[2] <= body_frame_button_rect.origin[2] + body_frame_button_rect.widths[2]
                    PLOT_BODY_FRAME[] = !PLOT_BODY_FRAME[]
                    body_frame_obs[] = PLOT_BODY_FRAME[]
                    if PLOT_BODY_FRAME[]
                        PLOT_ZOOMED_IN[] = false
                        PLOT_ZOOM_SEGMENT_IDX[] = -1
                    end
                    if !isnothing(PLOT_SCENE[]) && !isnothing(PLOT_RELEVANT_PLOTS[]) &&
                            !isnothing(PLOT_MODEL[])
                        apply_zoom_mode!(PLOT_SCENE[], PLOT_RELEVANT_PLOTS[],
                                         PLOT_MODEL[]; mode_changed=true)
                    end
                    return Consume(true)
                end

                # Check save button
                if mp[1] >= save_button_rect.origin[1] && mp[1] <= save_button_rect.origin[1] + save_button_rect.widths[1] &&
                   mp[2] >= save_button_rect.origin[2] && mp[2] <= save_button_rect.origin[2] + save_button_rect.widths[2]
                    # Generate filename with timestamp and simulation time
                    sim_time = get_time(frame_idx[])
                    timestamp = Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS")
                    filename = "replay_$(timestamp)_t$(round(sim_time, digits=2))s_frame$(frame_idx[]).png"
                    # Hide UI scene, save, then restore
                    ui_scene.visible[] = false
                    save(filename, scene; px_per_unit=2)
                    ui_scene.visible[] = true
                    @info "Saved high-res screenshot" filename
                    return Consume(true)
                end
            elseif event.action == Mouse.release
                if slider_dragging[]
                    slider_dragging[] = false
                    return Consume(true)
                end
            end
        end
        return Consume(false)
    end

    on(events(ui_scene).mouseposition, priority=2) do mp
        if slider_dragging[]
            rel_pos = clamp((mp[1] - slider_x_start) / slider_width_obs[], 0.0, 1.0)
            new_idx = round(Int, 1 + rel_pos * (n_frames - 1))
            frame_idx[] = clamp(new_idx, 1, n_frames)
            update_frame!(frame_idx[])
        end
    end

    # Animation loop anchored to the wall clock: each frame is shown at its log
    # time (scaled by replay_speed), so a slow wait on one frame is corrected on
    # the next instead of accumulating into drift. Re-anchored on pause, loop,
    # and when the slider or step buttons move the frame externally.
    @async begin
        anchor_ns = Float64(time_ns())
        anchor_time = get_time(frame_idx[])
        expected_idx = frame_idx[]
        while true
            if frame_idx[] != expected_idx
                anchor_ns = Float64(time_ns())
                anchor_time = get_time(frame_idx[])
                expected_idx = frame_idx[]
            end
            if is_playing[] && frame_idx[] < n_frames
                new_idx = frame_idx[] + 1
                frame_idx[] = new_idx
                expected_idx = new_idx
                update_frame!(new_idx)
                target_ns = anchor_ns +
                    (get_time(new_idx) - anchor_time) / replay_speed * 1e9
                wait_until(target_ns)
            elseif is_playing[] && loop
                frame_idx[] = 1
                expected_idx = 1
                update_frame!(1)
                anchor_ns = Float64(time_ns())
                anchor_time = get_time(1)
            else
                is_playing[] && (is_playing[] = false)  # stop at the end
                sleep(0.03)
            end
        end
    end

    return ui_scene, frame_idx, is_playing
end

"""
    replay(lg::SysLog, sam::SymbolicAWEModel; replay_speed=1.0, autoplay=false,
           loop=false, kwargs...)

Replay a SysLog with interactive 3D visualization and playback controls.

# Arguments
- `lg::SysLog`: The simulation log to replay
- `sam::SymbolicAWEModel`: A run of the system that wrote the log, which the replay sets
  to each frame

# Keyword Arguments
# - `replay_speed::Real=1.0`: Replay speed factor (1.0 = real-time, 2.0 = 2x speed, etc.)
# - `autoplay::Bool=false`: Start playing automatically when opened
# - `loop::Bool=false`: Loop playback continuously
# - `vector_scale::Real=1.0`: Scale factor for wing orientation arrows
# - `show_panes::Bool=true`: Show gray background reference panes (set `false` for white-only background)
# - `show_aero_mapping::Bool=false`: Draw which structural point each panel's surface nodes map to; off by default, toggle it with the "Aero map" checkbox
# - `force_color::Bool=false`: Colour the segments green-to-red by spring force;
#   off by default, toggle it with the "Spring force" checkbox
# - All other keyword arguments are passed through to the system plot function

# Returns
- A Scene with interactive controls overlaid on the 3D visualization

# UI Controls
- **Slider**: Drag to scrub through time
- **Play/Pause button**: Toggle playback (green when stopped, red when playing)
- **< button**: Step backward one frame
- **> button**: Step forward one frame
- **Info display**: Shows current frame, time, and playback speed

# Example
```julia
# Create interactive replay viewer
scene = replay(log, sam)

# Auto-play at 2x speed with looping
scene = replay(log, sam, replay_speed=2.0, autoplay=true, loop=true)

# Replay with custom visualization settings
scene = replay(log, sam, replay_speed=0.5, vector_scale=0.3)
```

# See Also
- `record`: For saving replay to MP4 video file
"""
function SymbolicAWEModels.replay(lg::SysLog, sam::SymbolicAWEModel;
                      replay_speed=1.0,
                      autoplay=false,
                      loop=false,
                      vector_scale=1.0,
                      show_panes::Bool=true,
                      show_body_frame=false,
                      show_wing_frame=true,
                      show_beam=true,
                      show_panels=false,
                      show_airfoils=true,
                      show_aero_mapping=false,
                      force_color=false,
                      transparency=true,
                      kwargs...)

    n_frames = length(lg.syslog)
    n_frames == 0 && error("Empty SysLog provided for replay")

    # Initialize with first state
    update_from_sysstate!(sam, lg.syslog[1])

    # Create every toggleable layer up front (so the checkboxes can show any of
    # them); their initial visibility is set from the `show_*` flags below.
    passthrough = filter(pair -> !(pair.first in
        (:plot_vsm, :plot_airfoils, :show_body_frame, :show_wing_frame,
         :aero_mapping, :show_aero_mapping)), kwargs)
    scene = plot(sam; vector_scale, plot_vsm=true, plot_airfoils=true,
                 show_body_frame=true, show_wing_frame=true,
                 aero_mapping=true, show_aero_mapping, force_color, transparency,
                 passthrough...)

    # Define callbacks for UI controls
    function update_frame!(idx)
        update_from_sysstate!(sam, lg.syslog[idx])
        plot!(sam; vector_scale)
    end

    get_time(idx) = lg.syslog[idx].time

    toggles = replay_toggles(; show_wing_frame, show_body_frame, show_beam,
                             show_panels, show_airfoils, show_aero_mapping,
                             force_color)

    # Setup replay controls using shared function
    setup_replay_controls!(scene, n_frames, update_frame!, get_time;
                           replay_speed, autoplay, loop, toggles)

    return scene
end

"""
    replay(logs::Vector{<:SysLog}, sams::Vector{<:SymbolicAWEModel}; ghost_color=..., ...)

Replay several SysLogs together, with the first one as the primary system and the
rest overlaid as grey ghosts.

`logs[1]`/`sams[1]` is the primary: it is drawn with the full single-system
visualization (aero, beam tubes, wing/body frames, layer toggles and selectable
segments) exactly like [`replay(::SysLog, ::SymbolicAWEModel)`](@ref). Every other
system is drawn as flat grey, non-interactive geometry (segments + points) on the
same scene so it reads as a reference outline behind the primary. The camera is
fitted to the primary only.

# Arguments
- `logs::Vector{<:SysLog}`: simulation logs; `logs[1]` is the primary.
- `sams::Vector{<:SymbolicAWEModel}`: runs of the systems that wrote the logs (same
  length as `logs`).

# Keyword Arguments
- `ghost_color`: colour of the ghost systems (default: grey).
- `ghost_alpha::Real=0.5`: opacity of the ghost systems.
- `replay_speed::Real=1.0`: Replay speed factor.
- `autoplay::Bool=false`: Start playing automatically.
- `loop::Bool=false`: Loop playback continuously.
- `vector_scale::Real=1.0`: Scale factor for wing orientation arrows.
- Remaining keywords (e.g. `show_beam`, `show_panels`) are forwarded to the
  primary's single-system plot.

# Returns
- A Scene with interactive controls overlaid on the 3D visualization.

# Example
```julia
# Full model as primary, collapsed model as grey ghost behind it
scene = replay([log_full, log_collapsed], [sam_full, sam_collapsed])
```
"""
function SymbolicAWEModels.replay(logs::Vector{<:SysLog}, sams::Vector{<:SymbolicAWEModel};
                      colors=nothing,
                      ghost_color=RGBf(0.6, 0.6, 0.6),
                      ghost_alpha=0.5,
                      replay_speed=1.0,
                      autoplay=false,
                      loop=false,
                      vector_scale=1.0,
                      transparency=true,
                      show_body_frame=false,
                      show_wing_frame=true,
                      show_beam=true,
                      show_panels=false,
                      show_airfoils=true,
                      show_aero_mapping=false,
                      force_color=false,
                      kwargs...)

    length(logs) == length(sams) || error("logs and systems must have same length")
    isempty(sams) && error("No systems provided for replay")
    n_frames = minimum(length(lg.syslog) for lg in logs)
    n_frames == 0 && error("Empty SysLog provided for replay")
    primary_log = logs[1]

    update_multi_states!(sams, logs, 1)

    # Build the primary with every toggleable layer so the checkboxes can show any.
    passthrough = filter(pair -> !(pair.first in
        (:plot_vsm, :plot_airfoils, :show_body_frame, :show_wing_frame,
         :aero_mapping, :show_aero_mapping)), kwargs)
    scene = plot(sams; ghost_color, ghost_alpha, vector_scale, transparency,
                 plot_vsm=true, plot_airfoils=true,
                 show_body_frame=true, show_wing_frame=true,
                 aero_mapping=true, show_aero_mapping, force_color,
                 passthrough...)

    update_frame!(idx) = (update_multi_states!(sams, logs, idx);
                          refresh_multi_frame!(sams[1]; vector_scale))

    get_time(idx) = primary_log.syslog[min(idx, length(primary_log.syslog))].time

    toggles = replay_toggles(; show_wing_frame, show_body_frame, show_beam,
                             show_panels, show_airfoils, show_aero_mapping,
                             force_color)

    setup_replay_controls!(scene, n_frames, update_frame!, get_time;
                           replay_speed, autoplay, loop, toggles)

    return scene
end

"""
    plot_sphere_trajectory(logs; radius=1.0, colors=nothing, labels=nothing, ...)

Plot elevation-azimuth trajectories as lines on a sphere surface.

# Arguments
- `logs`: Vector of SysLog objects (or single SysLog)
- `radius`: Sphere radius (default 1.0)
- `colors`: Optional vector of colors for each trajectory
- `labels`: Optional vector of labels for legend
- `sphere_alpha`: Transparency of reference sphere (default 0.2)
- `linewidth`: Line width for trajectories (default 2.0)
- `size`: Figure size tuple (default (800, 800))
"""
function SymbolicAWEModels.plot_sphere_trajectory(lg::SysLog; kwargs...)
    SymbolicAWEModels.plot_sphere_trajectory([lg]; kwargs...)
end

function SymbolicAWEModels.plot_sphere_trajectory(logs::Vector{<:SysLog};
    radius=1.0,
    colors=nothing,
    labels=nothing,
    sphere_alpha=0.2,
    linewidth=2.0,
    size=(800, 800)
)
    fig = Figure(; size)
    ax = LScene(fig[1, 1], show_axis=false)
    # Disable perspective (orthographic projection)
    ax.scene.camera.projection[] = Makie.orthographicprojection(
        -2f0, 2f0, -2f0, 2f0, -10f0, 10f0)

    # Draw semi-transparent sphere
    sphere_mesh = Sphere(Point3f(0, 0, 0), Float32(radius))
    mesh!(ax, sphere_mesh, color=(:gray, sphere_alpha), transparency=true)

    # Draw origin and reference axes
    axis_len = radius * 1.3
    scatter!(ax, [Point3f(0, 0, 0)], color=:black, markersize=10)
    # X axis: azimuth=0 (east)
    lines!(ax, [Point3f(0, 0, 0), Point3f(axis_len, 0, 0)],
           color=:red, linewidth=3)
    text!(ax, Point3f(axis_len * 1.1, 0, 0), text="X (az=0°)",
          fontsize=14, color=:red)
    # Y axis: azimuth=90° (north)
    lines!(ax, [Point3f(0, 0, 0), Point3f(0, axis_len, 0)],
           color=:green, linewidth=3)
    text!(ax, Point3f(0, axis_len * 1.1, 0), text="Y (az=90°)",
          fontsize=14, color=:green)
    # Z axis: elevation=90° (up)
    lines!(ax, [Point3f(0, 0, 0), Point3f(0, 0, axis_len)],
           color=:blue, linewidth=3)
    text!(ax, Point3f(0, 0, axis_len * 1.1), text="Z (el=90°)",
          fontsize=14, color=:blue)

    # Default colors if not provided
    default_colors = [:blue, :red, :green, :orange, :purple, :cyan]
    actual_colors = isnothing(colors) ? default_colors : colors

    # Plot each trajectory
    for (i, lg) in enumerate(logs)
        sl = lg.syslog
        elevation = sl.elevation
        azimuth = sl.azimuth

        # Convert to Cartesian (ENU frame, azimuth_east convention)
        x = radius .* cos.(elevation) .* cos.(azimuth)
        y = radius .* cos.(elevation) .* sin.(azimuth)
        z = radius .* sin.(elevation)

        color = actual_colors[mod1(i, length(actual_colors))]
        label = isnothing(labels) ? "trajectory $i" : labels[i]
        lines!(ax, x, y, z; color, linewidth, label)
    end

    # Add legend if multiple logs
    if length(logs) > 1 || !isnothing(labels)
        Legend(fig[1, 2], ax)
    end

    return fig
end

"""
    wing_node_position_b(sam, i)

Where wing node `i` of the run `sam` is in its wing's body frame: a particle wing's from
its current world position, a rigid wing's its undeformed offset.
"""
function wing_node_position_b(sam, i)
    wing_idx = point_wing(sam, i)
    body_dynamics_type(sam, wing_body(sam, wing_idx)) ==
        SymbolicAWEModels.PARTICLE_DYNAMICS ||
        return run_value(sam, Val(:points), i, Val(:pos_undeformed_b))
    return wing_R(sam, wing_idx)' * (point_pos(sam, i) - wing_pos(sam, wing_idx))
end

"""
    plot_body_frame(sam::SymbolicAWEModel; extra_points=nothing, dir=:front)

Plot wing points in 2D body frame coordinates: all wing-node points, a particle wing's
where they are now in its frame.

# Arguments
- `sam::SymbolicAWEModel`: The run to plot
- `extra_points`: Optional vector of (x,y,z) tuples to overlay
- `dir::Symbol`: Viewing direction (:side, :front, or :top, default :front)

# Returns
- Figure with 2D scatter plot of wing points in body frame
"""
function SymbolicAWEModels.plot_body_frame(sam::SymbolicAWEModel;
                         extra_points=nothing,
                         dir::Symbol=:front,
                         point_size=10,
                         extra_point_size=6,
                         figsize=(800, 600))
    definition = sam.definition

    # Collect wing-node points
    wing_points = [i for i in eachindex(definition.points)
                   if wing_node(definition, i) && !isnothing(point_wing(sam, i))]
    pos_b = Dict(i => wing_node_position_b(sam, i) for i in wing_points)

    # Extract coordinates and depth based on viewing direction
    # :front = looking in +x direction (shows y-z plane)
    # :side = looking in +y direction (shows x-z plane)
    # :top = looking in -z direction (shows x-y plane)
    if dir == :top
        coords = [(pos_b[i][1], pos_b[i][2]) for i in wing_points]
        depths = [-pos_b[i][3] for i in wing_points]  # -z: lower z = further
        xlabel, ylabel = "x [m]", "y [m]"
    elseif dir == :side
        coords = [(pos_b[i][1], pos_b[i][3]) for i in wing_points]
        depths = [pos_b[i][2] for i in wing_points]  # +y: higher y = further
        xlabel, ylabel = "x [m]", "z [m]"
    else  # :front (default)
        coords = [(pos_b[i][2], pos_b[i][3]) for i in wing_points]
        depths = [pos_b[i][1] for i in wing_points]  # +x: higher x = further
        xlabel, ylabel = "y [m]", "z [m]"
    end

    x_vals = [c[1] for c in coords]
    y_vals = [c[2] for c in coords]

    # Compute colors based on depth (closer = red, further = green)
    if !isempty(depths)
        d_min, d_max = extrema(depths)
        d_range = d_max - d_min
        if d_range > 0
            norm_d = [(d - d_min) / d_range for d in depths]
            # Closer (low depth) = red, further (high depth) = green
            point_colors = [RGBf(1.0 - nd, nd, 0.0) for nd in norm_d]
        else
            point_colors = fill(RGBf(0.5, 0.5, 0.0), length(depths))
        end
    else
        point_colors = [:red]
    end

    # Create figure
    fig = Figure(size=figsize)
    ax = Axis(fig[1, 1];
              xlabel, ylabel,
              title="Wing Points (Body Frame)",
              aspect=DataAspect())

    # Helper to get 2D coords from body frame position
    function get_2d(pos_b)
        if dir == :top
            return (pos_b[1], pos_b[2])
        elseif dir == :side
            return (pos_b[1], pos_b[3])
        else  # :front
            return (pos_b[2], pos_b[3])
        end
    end

    # Plot segments as thin gray lines
    wing_point_idxs = Set(wing_points)
    for seg in definition.segments
        # Only plot segments between wing points
        from_idx, to_idx = seg.points
        if from_idx in wing_point_idxs && to_idx in wing_point_idxs
            c1 = get_2d(pos_b[from_idx])
            c2 = get_2d(pos_b[to_idx])
            lines!(ax, [c1[1], c2[1]], [c1[2], c2[2]];
                   color=:gray, linewidth=0.5)
        end
    end

    # Plot wing points with depth-based coloring
    scatter!(ax, x_vals, y_vals;
             markersize=point_size,
             color=point_colors)

    # Add point indices as labels, placed away from other points
    for (k, point_idx) in enumerate(wing_points)
        px, py = coords[k]

        # Calculate direction away from nearby points
        away_x, away_y = 0.0, 0.0
        for (j, _) in enumerate(wing_points)
            if k != j
                ox, oy = coords[j]
                dx, dy = px - ox, py - oy
                dist = sqrt(dx^2 + dy^2) + 0.01
                # Weight by inverse distance (closer points push harder)
                away_x += dx / dist^2
                away_y += dy / dist^2
            end
        end

        # Normalize and determine offset direction
        away_len = sqrt(away_x^2 + away_y^2)
        if away_len > 0
            away_x /= away_len
            away_y /= away_len
        else
            away_x, away_y = 1.0, 1.0
        end

        # Set offset and alignment based on direction
        offset_dist = 12
        offset = (offset_dist * sign(away_x), offset_dist * sign(away_y))
        align_x = away_x >= 0 ? :left : :right
        align_y = away_y >= 0 ? :bottom : :top

        text!(ax, px, py;
              text=string(point_idx),
              fontsize=12,
              align=(align_x, align_y),
              offset=offset)
    end

    # Plot extra points if provided
    if !isnothing(extra_points)
        # Transform extra points to body frame
        R_w_b = wing_R(sam, 1)'

        extra_body = [R_w_b * (collect(p) - wing_pos(sam, 1)) for p in extra_points]

        if dir == :top
            extra_coords = [(p[1], p[2]) for p in extra_body]
            extra_depths = [-p[3] for p in extra_body]
        elseif dir == :side
            extra_coords = [(p[1], p[3]) for p in extra_body]
            extra_depths = [p[2] for p in extra_body]
        else  # :front
            extra_coords = [(p[2], p[3]) for p in extra_body]
            extra_depths = [p[1] for p in extra_body]
        end

        ex_x = [c[1] for c in extra_coords]
        ex_y = [c[2] for c in extra_coords]

        # Depth-based colors for extra points (same red-to-green as sim)
        if !isempty(extra_depths)
            ed_min, ed_max = extrema(extra_depths)
            ed_range = ed_max - ed_min
            if ed_range > 0
                norm_ed = [(d - ed_min) / ed_range for d in extra_depths]
                extra_colors = [RGBf(1.0 - nd, nd, 0.0) for nd in norm_ed]
            else
                extra_colors = fill(RGBf(0.5, 0.5, 0.0), length(extra_depths))
            end
        else
            extra_colors = [:red]
        end

        scatter!(ax, ex_x, ex_y;
                 markersize=extra_point_size + 6,
                 color=extra_colors,
                 marker=:cross)
    end

    # Auto-zoom to fit all wing-node points with margin for labels
    if !isempty(x_vals)
        x_min, x_max = extrema(x_vals)
        y_min, y_max = extrema(y_vals)
        # Larger margin to accommodate point index labels
        margin_x = 0.15 * (x_max - x_min) + 0.3
        margin_y = 0.15 * (y_max - y_min) + 0.3
        limits!(ax, x_min - margin_x, x_max + margin_x,
                    y_min - margin_y, y_max + margin_y)
    end

    # Custom legend
    legend_elements = [
        MarkerElement(color=:black, marker=:circle, markersize=10),
    ]
    legend_labels = ["sim"]

    if !isnothing(extra_points)
        push!(legend_elements,
              MarkerElement(color=:black, marker=:cross, markersize=12))
        push!(legend_labels, "photogrammetry")
    end

    # Depth color scale as two entries
    push!(legend_elements,
          MarkerElement(color=RGBf(1, 0, 0), marker=:rect, markersize=10))
    push!(legend_labels, "close")
    push!(legend_elements,
          MarkerElement(color=RGBf(0, 1, 0), marker=:rect, markersize=10))
    push!(legend_labels, "far")

    Legend(fig[1, 2], legend_elements, legend_labels)

    return fig
end

"""
    plot_aoa(sam::SymbolicAWEModel; wing_idx=1, figsize=(800, 400))

Plot the angle of attack distribution along the wing span.

# Arguments
- `sam::SymbolicAWEModel`: The run whose wing has a VSM solver
- `wing_idx::Int`: Index of the wing to plot (default: 1)
- `figsize`: Figure size tuple (default: (800, 400))

# Returns
- Figure with angle of attack vs panel index
"""
function SymbolicAWEModels.plot_aoa(sam::SymbolicAWEModel;
                                    wing_idx::Int=1,
                                    figsize=(800, 400))
    alpha_dist = SymbolicAWEModels.circulation_alpha(sam, wing_idx)

    # Use panel indices for x-axis
    panel_indices = 1:length(alpha_dist)

    # Convert to degrees for plotting
    alpha_deg = rad2deg.(alpha_dist)

    fig = Figure(size=figsize)
    ax = Axis(fig[1, 1];
              xlabel="Panel index",
              ylabel="Angle of attack [deg]",
              title="Angle of Attack Distribution")

    lines!(ax, panel_indices, alpha_deg; linewidth=2)
    scatter!(ax, panel_indices, alpha_deg; markersize=6)

    return fig
end

using PrecompileTools: @setup_workload, @compile_workload, workload_enabled

# @setup_workload would read this extension module's preference, not the package's.
if workload_enabled(SymbolicAWEModels)
    @setup_workload begin
        fixture = SymbolicAWEModels.workload_fixture()
        @compile_workload begin
            SymbolicAWEModels.run_workload(fixture)
        end
    end
end

end
