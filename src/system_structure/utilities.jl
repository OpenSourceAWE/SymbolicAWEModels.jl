# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
Utility functions for SystemStructure.

This file contains:
- Validation functions
- reinit! for SystemStructure
- State copy and update functions
- Damping setters
- Segment statistics
"""

# ==================== SHARED HELPERS ==================== #

"""
    segment_initial_length(segment, points)

Compute segment length from endpoint `pos_ENU` positions.
"""
function segment_initial_length(segment, points)
    point1 = points[segment.point_idxs[1]]
    point2 = points[segment.point_idxs[2]]
    return norm(point1.pos_ENU - point2.pos_ENU)
end

"""
    segment_world_length(segment, points)

Compute segment length from endpoint `pos_w` positions.
"""
function segment_world_length(segment, points)
    point1 = points[segment.point_idxs[1]]
    point2 = points[segment.point_idxs[2]]
    return norm(point1.pos_w - point2.pos_w)
end




# ==================== VALIDATION ==================== #

"""
    validate_sys_struct(sys_struct::SystemStructure)

Check a `SystemStructure` for configurations that cause initialization failures or
numerical problems: warnings for suspicious values, assertions for definite errors.

# Validations Performed
- **Points**: NaN or negative `extra_mass`, non-positive `total_mass` on DYNAMIC
  points, NaN position (usually a consequence of zero mass).
- **Wings**: non-positive mass, zero/near-zero or NaN principal inertia on
  RIGID_DYNAMICS wings, empty station list, NaN position.
- **Winches**: non-positive, tiny or NaN `inertia_total`, non-positive `drum_radius`
  or `gear_ratio`.
- **Segments**: diameter outside (0, 1) m, non-positive rest length `l0`,
  non-positive stiffness, negative damping.
- **Pulleys**: zero total length constraint.
- **Stations**: inconsistent `moment_frac`.
"""
function validate_sys_struct(sys_struct)
    (; points, stations, segments, pulleys, wings, winches) = sys_struct

    # ==================== POINT VALIDATIONS ==================== #
    for point in points
        # Check for NaN extra_mass
        if isnan(point.extra_mass)
            error("Point $(point.name) has NaN extra_mass")
        end

        # Warn about negative extra_mass (physically nonsensical but still works)
        if point.extra_mass < 0
            @warn "Point $(point.name) has negative extra_mass $(point.extra_mass) kg. " *
                  "This is physically nonsensical."
        end

        # Check mass before NaN position: NaN pos is often caused by zero mass.
        if point.type == DYNAMIC && point.total_mass <= 0
            error("Point $(point.name) has non-positive total_mass ($(point.total_mass)). " *
                  "This will cause division by zero in acceleration calculations.")
        end

        # Check for NaN position (often a symptom of zero mass)
        if any(isnan.(point.pos_w))
            error("Point $(point.name) has NaN position: pos_w = $(point.pos_w)")
        end
    end

    # ==================== WING VALIDATIONS ==================== #
    for wing in wings
        # Check mass/inertia before NaN position: NaN pos is often caused by zero mass.
        if wing.total_mass <= 0
            error("Wing $(wing.name) has non-positive total_mass ($(wing.total_mass)). " *
                  "This will cause division by zero in acceleration calculations.")
        end

        if wing.dynamics_type == RIGID_DYNAMICS
            I_b = wing.inertia_principal

            # Check for zero or suspiciously small inertia (before NaN checks)
            for i in 1:3
                if I_b[i] ≈ 0.0
                    error("Wing $(wing.name) has zero inertia component " *
                          "I_b[$i] = $(I_b[i]). " *
                          "All principal inertia components must be non-zero.")
                elseif I_b[i] < 1e-6
                    @warn "Wing $(wing.name) has very small inertia component " *
                          "I_b[$i] = $(I_b[i]) kg⋅m², may cause numerical issues"
                end
            end

            # Check for NaN inertia
            if any(isnan.(I_b))
                error("Wing $(wing.name) has NaN inertia: I_b = $I_b")
            end

            # AeroNone does not couple to sections, so missing stations is fine.
            if isempty(wing.station_idxs) &&
               couples_to_sections(wing.aero)
                @warn "Wing $(wing.name) (RIGID_DYNAMICS)" *
                    " has no stations"
            end
        end

        # Check for NaN position (often a symptom of zero mass/inertia)
        if any(isnan.(wing.pos_w))
            error("Wing $(wing.name) has NaN position: pos_w = $(wing.pos_w)")
        end
    end

    # ==================== WINCH VALIDATIONS ==================== #
    for winch in winches
        # Check for NaN inertia
        if isnan(winch.inertia_total)
            error("Winch $(winch.name) has NaN inertia_total")
        end

        # Check for zero or negative inertia
        if winch.inertia_total ≈ 0.0
            error("Winch $(winch.name) has zero inertia_total. " *
                  "All winches must have non-zero inertia.")
        elseif winch.inertia_total < 0
            error("Winch $(winch.name) has negative inertia_total " *
                  "$(winch.inertia_total) kg⋅m². Inertia must be positive.")
        elseif winch.inertia_total < 1e-6
            @warn "Winch $(winch.name) has very small inertia_total " *
                  "$(winch.inertia_total) kg⋅m², may cause numerical issues"
        end

        # Check for non-positive drum_radius
        if winch.drum_radius <= 0
            error("Winch $(winch.name) has non-positive drum_radius ($(winch.drum_radius)). " *
                  "This will cause division by zero in torque conversions.")
        end

        # Check for non-positive gear_ratio
        if winch.gear_ratio <= 0
            error("Winch $(winch.name) has non-positive gear_ratio ($(winch.gear_ratio)). " *
                  "This will cause division by zero in speed/torque calculations.")
        end
    end

    # ==================== SEGMENT VALIDATIONS ==================== #
    for segment in segments
        # Wing structural segments don't use diameter (stiffness explicit, drag from VSM)
        wing_structural = all(points[i].is_wing_node for i in segment.point_idxs)
        if !wing_structural && !(0 < segment.diameter < 1)
            @warn "Segment $(segment.name) has unusual diameter " *
                  "$(segment.diameter) m (expected range: 0 to 1 m)"
        end

        # Rest length must be positive
        if segment.l0 <= 0
            error("Segment $(segment.name) has non-positive rest length " *
                  "l0 = $(segment.l0) m. This will cause division by zero.")
        end

        # Warn about zero or negative stiffness/damping (callable laws self-validate).
        if segment.unit_stiffness isa Real
            if segment.unit_stiffness ≈ 0.0
                @warn "Segment $(segment.name) has zero stiffness"
            elseif segment.unit_stiffness < 0
                @warn "Segment $(segment.name) has negative stiffness " *
                      "$(segment.unit_stiffness) N"
            end
        end

        if segment.unit_damping < 0
            @warn "Segment $(segment.name) has negative damping " *
                  "$(segment.unit_damping) N⋅s"
        end
    end

    # ==================== PULLEY VALIDATIONS ==================== #
    for pulley in pulleys
        if pulley.sum_len ≈ 0
            error("Pulley $(pulley.name) has zero total length constraint " *
                  "(sum_len = $(pulley.sum_len) m). " *
                  "Pulley constraints must have non-zero total length.")
        end
    end

    # ==================== STATION VALIDATIONS ==================== #
    if length(stations) > 0
        first_moment_frac = stations[1].moment_frac
        for station in stations
            if !(station.moment_frac ≈ first_moment_frac)
                error("Station $(station.name) has moment_frac = " *
                      "$(station.moment_frac), but all stations must have the " *
                      "same moment_frac (first station has $(first_moment_frac))")
            end
        end
    end

    return nothing
end

# ==================== TETHER INIT LEN ==================== #

"""
    tether_ordered_point_idxs(tether, segments)

Point indices along the tether, ordered from `start_point_idx`
through each segment's far endpoint to the end point.
"""
function tether_ordered_point_idxs(tether, segments)
    idxs = Int64[tether.start_point_idx]
    for seg_idx in tether.segment_idxs
        push!(idxs, segments[seg_idx].point_idxs[2])
    end
    return idxs
end

"""
    tether_anchor_free(tether, boundary)

Return `(anchor_idx, free_idx)` for a root tether: the endpoint in
`boundary` (`STATIC`/winch points) is the anchor, the other is free.
Returns `(nothing, nothing)` if neither endpoint is on a boundary, or if
both are (a both-fixed tether cannot be placed; the caller warns and skips it).
"""
function tether_anchor_free(tether, boundary)
    start_on_boundary = tether.start_point_idx in boundary
    end_on_boundary = tether.end_point_idx in boundary
    if start_on_boundary && end_on_boundary
        return nothing, nothing
    elseif start_on_boundary
        return tether.start_point_idx, tether.end_point_idx
    elseif end_on_boundary
        return tether.end_point_idx, tether.start_point_idx
    end
    return nothing, nothing
end

"""
    world_fixed_points(points, winches, bodies, tubes) -> Set{Int64}

The points fixed in the world: winch points, `STATIC` points, and `BODY_STATIC` points
carried only by `STATIC` bodies.
"""
function world_fixed_points(points, winches, bodies, tubes)
    fixed = Set{Int64}(winch.winch_point_idx for winch in winches)
    for point in points
        point.type == STATIC && push!(fixed, point.idx)
        point.type == BODY_STATIC || continue
        carriers = anchor_body_idxs(point, tubes)
        isempty(carriers) && continue
        all(bodies[body_idx].type == STATIC for body_idx in carriers) &&
            push!(fixed, point.idx)
    end
    return fixed
end

"""
    rigid_wing_node(sys_struct, point) -> Bool

Whether `point` is a structural node of a `RIGID_DYNAMICS` wing, which is placed by a
twist-deformed offset in the wing body frame instead of riding anything.
"""
rigid_wing_node(sys_struct, point) =
    point.is_wing_node &&
    sys_struct.bodies[point.wing_idx].dynamics_type == RIGID_DYNAMICS

"""
    pulley_point_index(sys_struct, pulley) -> Int

The point a pulley splits its rope over: the single point its two segments share.
"""
function pulley_point_index(sys_struct, pulley)
    first_points = sys_struct.segments[pulley.segment_idxs[1]].point_idxs
    second_points = sys_struct.segments[pulley.segment_idxs[2]].point_idxs
    shared = intersect(first_points, second_points)
    length(shared) == 1 || error(
        "Pulley $(pulley.name) segments share $(length(shared)) points; expected " *
        "exactly 1.")
    return only(shared)
end

"""
    point_wing(sys_struct, point) -> Int

The wing `point` is part of: its own `wing_idx`, else the wing of the body it rides; 0
for neither.
"""
function point_wing(sys_struct, point)
    point.wing_idx > 0 && return point.wing_idx
    point.body_idx > 0 || return 0
    body = sys_struct.bodies[point.body_idx]
    return is_wing(body) ? body.idx : body.wing_idx
end

"""
    damping_wings(sys_struct) -> Vector{Int}

For each point, the wing whose [`small_earth_frame`](@ref) its body-frame damping acts
against: its own `wing_idx`, or for a free `DYNAMIC` point of no wing the wing its
tether, bridle or KCU chain hangs from. Such a point belongs to a wing when the free
points it is joined to by segments, without crossing a world-fixed point
([`world_fixed_points`](@ref)), touch points of that wing ([`point_wing`](@ref)) and of
no other. A free point of no wing with a non-zero `body_frame_damping` errors.
"""
function damping_wings(sys_struct)
    points = sys_struct.points
    fixed = world_fixed_points(points, sys_struct.winches, sys_struct.bodies,
                               sys_struct.tubes)
    wings = [point.wing_idx for point in points]
    loose = [point.type == DYNAMIC && point.wing_idx == 0 && point.body_idx == 0 &&
             point.tube_idx == 0 && !(point.idx in fixed) for point in points]
    neighbours = [Int[] for _ in points]
    for segment in sys_struct.segments
        i, j = segment.point_idxs
        push!(neighbours[i], j)
        push!(neighbours[j], i)
    end
    seen = falses(length(points))
    for start in findall(loose)
        seen[start] && continue
        chain, touched = loose_chain!(seen, neighbours, loose, start), Set{Int}()
        for idx in chain, next in neighbours[idx]
            wing = point_wing(sys_struct, points[next])
            loose[next] || next in fixed || wing == 0 || push!(touched, wing)
        end
        length(touched) == 1 && (wings[chain] .= only(touched))
    end
    for point in points
        loose[point.idx] && wings[point.idx] == 0 &&
            any(!iszero, point.body_frame_damping) && error("Point $(point.name) sets " *
            "body_frame_damping but belongs to no wing, so it has no frame to damp in.")
    end
    return wings
end

"""
    loose_chain!(seen, neighbours, loose, start) -> Vector{Int}

The `loose` points joined to `start` through `loose` points by the segment
`neighbours`, marking each `seen`.
"""
function loose_chain!(seen, neighbours, loose, start)
    chain, queue = Int[], [start]
    seen[start] = true
    while !isempty(queue)
        idx = pop!(queue)
        push!(chain, idx)
        for next in neighbours[idx]
            (loose[next] && !seen[next]) || continue
            seen[next] = true
            push!(queue, next)
        end
    end
    return chain
end

"""
    anchor_body_idxs(point, tubes) -> Tuple

Body indices whose placement carries `point`: the node `Body` it rides
(`body_idx`), both ends of the beam element it rides (`tube_idx`, a
`BODY_STATIC` point on a Timoshenko centerline), or the body of the
`RIGID_DYNAMICS` wing it is a node of (`wing_idx`, since wings are bodies).
Empty for a point that stands free.
"""
function anchor_body_idxs(point, tubes)
    point.body_idx != 0 && return (point.body_idx,)
    if point.tube_idx != 0
        tube = tubes[point.tube_idx]
        return (tube.body_a_idx, tube.body_b_idx)
    end
    (point.is_wing_node && point.wing_idx != 0) && return (point.wing_idx,)
    return ()
end

"""
    beam_body_neighbors(tubes) -> Dict{Int64, Vector{Int64}}

Adjacency of the beam graph: each body index mapped to the bodies it shares a
tube with.
"""
function beam_body_neighbors(tubes)
    neighbors = Dict{Int64, Vector{Int64}}()
    for tube in tubes
        body_a, body_b = tube.body_a_idx, tube.body_b_idx
        (body_a == 0 || body_b == 0) && continue
        push!(get!(neighbors, body_a, Int64[]), body_b)
        push!(get!(neighbors, body_b, Int64[]), body_a)
    end
    return neighbors
end

"""
    translated_body_idxs(seeds, bodies, body_neighbors) -> Set{Int64}

Bodies that translate rigidly with `seeds` (the bodies the repositioned points
ride): the seeds plus everything reachable from them through `body_neighbors`.
This is what carries beam bodies no point rides at all. Expansion stops at
`STATIC` bodies, which are clamped to the world — a beam with a clamped end
deforms rather than translating, so only its free part moves.
"""
function translated_body_idxs(seeds, bodies, body_neighbors)
    moved = Set{Int64}()
    queue = Int64[]
    for seed in seeds
        (seed in moved || bodies[seed].type == STATIC) && continue
        push!(moved, seed)
        push!(queue, seed)
    end
    while !isempty(queue)
        current = pop!(queue)
        for neighbor in get(body_neighbors, current, Int64[])
            (neighbor in moved || bodies[neighbor].type == STATIC) && continue
            push!(moved, neighbor)
            push!(queue, neighbor)
        end
    end
    return moved
end

"""
    rigid_point_siblings(points, wings, tubes, root)

Map each point index that rides a rigid structure to the set of all points
sharing it, so downstream traversal moves them as one unit. Which bodies carry a
point comes from [`anchor_body_idxs`](@ref); `root` (from
[`connected_body_groups`](@ref)) collapses bodies tied by tubes into one
component, so all points riding any body in a tube-connected chain are
siblings. This is how the two halves of a beam wing — bridged only through the
beam, not by inter-point segments — are recognised as one structure.
"""
function rigid_point_siblings(points, wings, tubes, root)
    siblings = Dict{Int64, Set{Int64}}()
    for wing in wings
        wing.dynamics_type == RIGID_DYNAMICS || continue
        members = Set{Int64}(point.idx for point in points
            if point.is_wing_node && point.wing_idx == wing.idx)
        for member in members
            siblings[member] = members
        end
    end

    body_members = Dict{Int64, Set{Int64}}()
    for point in points
        (point.type == BODY_STATIC || point.is_wing_node) || continue
        for body_idx in anchor_body_idxs(point, tubes)
            push!(get!(body_members, root[body_idx], Set{Int64}()), point.idx)
        end
    end
    for members in values(body_members)
        for member in members
            siblings[member] = members
        end
    end
    return siblings
end

"""
    tether_downstream_idxs(tether, segments, boundary, from_idx,
                           anchor_idx, rigid_siblings)

Breadth-first set of point indices reachable from `from_idx` (the
tether's free end) through segments outside this tether and through
`rigid_siblings`, stopping at boundary points. These are the points
that must translate with the free end when the tether is repositioned.
Errors if traversal reaches `anchor_idx` (a loop back to the anchor).
"""
function tether_downstream_idxs(tether, segments, boundary,
                                from_idx, anchor_idx, rigid_siblings)
    own = Set{Int64}(tether_ordered_point_idxs(tether, segments))
    tether_segment_set = Set(tether.segment_idxs)
    visited = copy(own)
    downstream = Set{Int64}()
    queue = Int64[from_idx]
    while !isempty(queue)
        current_idx = pop!(queue)
        neighbors = Int64[]
        for seg in segments
            seg.idx in tether_segment_set && continue
            point_idx1, point_idx2 = seg.point_idxs
            if point_idx1 == current_idx
                push!(neighbors, point_idx2)
            elseif point_idx2 == current_idx
                push!(neighbors, point_idx1)
            end
        end
        if haskey(rigid_siblings, current_idx)
            for sibling in rigid_siblings[current_idx]
                sibling == current_idx || push!(neighbors, sibling)
            end
        end
        for neighbor_idx in neighbors
            if neighbor_idx == anchor_idx
                error("Tether $(tether.name): downstream structure " *
                      "connects back to the anchor point. Cannot " *
                      "apply tether length scaling.")
            end
            neighbor_idx in visited && continue
            push!(visited, neighbor_idx)
            neighbor_idx in boundary && continue
            push!(downstream, neighbor_idx)
            push!(queue, neighbor_idx)
        end
    end
    return downstream
end

"""
    station_tethers_by_overlap(specified, reach)

Cluster the `specified` tethers with a union-find over `reach`
(point indices each tether touches): tethers whose reaches intersect
share structure and land in the same cluster. Returns a vector of
tether vectors, one per cluster.
"""
function station_tethers_by_overlap(specified, reach)
    n = length(specified)
    parent = collect(1:n)
    function find_root(i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    for i in 1:n
        for j in i+1:n
            isempty(intersect(reach[specified[i].idx],
                              reach[specified[j].idx])) && continue
            root_i = find_root(i)
            root_j = find_root(j)
            root_i == root_j && continue
            parent[root_i] = root_j
        end
    end
    stations = Dict{Int64, Vector{eltype(specified)}}()
    for i in 1:n
        push!(get!(() -> eltype(specified)[], stations, find_root(i)), specified[i])
    end
    return collect(values(stations))
end

"""
    tether_unit_stiffness(tether, segments)

Return the common per-unit-length stiffness `[N]` of the tether's
segments. Errors if the segments are not uniform, since the spring
inversion in `apply_tether_init_forces!` assumes a single stiffness.
"""
function tether_unit_stiffness(tether, segments)
    any(!(segments[i].unit_stiffness isa Real) for i in tether.segment_idxs) &&
        error("Tether $(tether.name): init_tether_force needs constant " *
              "unit_stiffness; a segment has a nonlinear force law. " *
              "Use init_stretch_frac instead.")
    stiffness_values = SimFloat[segments[seg_idx].unit_stiffness
                                for seg_idx in tether.segment_idxs]
    stiffness = first(stiffness_values)
    all(≈(stiffness), stiffness_values) ||
        error("Tether $(tether.name): requires uniform unit_stiffness " *
              "across its segments, got $stiffness_values")
    return stiffness
end

"""
    cluster_standoff_shift(spans, mean_len) -> Vector

Translation `t·d` that brings the mean length of the anchor→free vectors `spans` to
`mean_len`, with `d` the direction of their mean: the structure moves straight away
from (or towards) the mean anchor. Newton's method on `t`, from `t = 0`.
"""
function cluster_standoff_shift(spans, mean_len)
    direction = normalize(sum(spans))
    t = 0.0
    for _ in 1:50
        lens = [norm(span .+ t .* direction) for span in spans]
        residual = sum(lens) / length(lens) - mean_len
        abs(residual) < 1e-12 * mean_len && break
        slope = sum(dot(span .+ t .* direction, direction) / len
                    for (span, len) in zip(spans, lens)) / length(lens)
        t -= residual / slope
    end
    return t .* direction
end

"""
    apply_cluster_init_stretched_len!(cluster, points, segments, bodies,
                                      tubes, body_neighbors,
                                      downstream, boundary; prn=true)

Reposition one cluster of root tethers to their `init_stretched_len` standoff. The
free ends and everything downstream of them are translated along the line from the
mean anchor through the mean free end until the tethers' mean length is their mean
`init_stretched_len` ([`cluster_standoff_shift`](@ref)); interior points are then
redistributed proportionally along each tether. A single tether lands at exactly its
length, tethers that already have their lengths stay, and placing again moves
nothing. For a multi-tether cluster, logs an `@info` when `prn`.

The bodies the moved points ride are translated too, expanded over the beam graph
by [`translated_body_idxs`](@ref) so bodies that carry no point of their own do
not stay behind.
"""
function apply_cluster_init_stretched_len!(
    cluster, points, segments, bodies, tubes, body_neighbors,
    downstream, boundary; prn=true)
    snaps = map(cluster) do tether
        anchor_idx, free_idx = tether_anchor_free(tether, boundary)
        anchor_pos = copy(points[anchor_idx].pos_w)
        free_pos = copy(points[free_idx].pos_w)
        ordered = tether_ordered_point_idxs(tether, segments)
        seg_lens = SimFloat[segment_world_length(segments[seg_idx], points)
                            for seg_idx in tether.segment_idxs]
        if ordered[1] != anchor_idx
            reverse!(ordered)
            reverse!(seg_lens)
        end
        path_len = sum(seg_lens)
        path_len > 0 || error("Tether $(tether.name): current length is " *
            "zero, cannot scale to its stretched length")
        (; tether, free_idx, anchor_pos, free_pos, ordered, seg_lens, path_len)
    end

    delta = cluster_standoff_shift(
        [snap.free_pos .- snap.anchor_pos for snap in snaps],
        sum(snap.tether.init_stretched_len::SimFloat for snap in snaps) / length(snaps))

    if length(cluster) > 1 && prn
        names = join((string(snap.tether.name) for snap in snaps), ", ")
        @info "Tethers ($names) feed one structure; placing it at their mean " *
              "stretched length."
    end
    norm(delta) ≈ 0 && return

    moved = Set{Int64}()
    for snap in snaps
        for idx in downstream[snap.tether.idx]
            idx in moved && continue
            push!(moved, idx)
            points[idx].pos_w .+= delta
        end
        if !(snap.free_idx in moved)
            push!(moved, snap.free_idx)
            points[snap.free_idx].pos_w .+= delta
        end
    end

    # Move the body, not its points: the pos~anchor constraint would snap them back.
    seeds = Set{Int64}()
    for idx in moved
        union!(seeds, anchor_body_idxs(points[idx], tubes))
    end
    for body_idx in translated_body_idxs(seeds, bodies, body_neighbors)
        bodies[body_idx].pos_w .+= delta
    end

    for snap in snaps
        length(snap.ordered) <= 2 && continue
        line = (snap.free_pos .+ delta) .- snap.anchor_pos
        cum = 0.0
        for k in 2:length(snap.ordered)-1
            cum += snap.seg_lens[k-1]
            points[snap.ordered[k]].pos_w .=
                snap.anchor_pos .+ (cum / snap.path_len) .* line
        end
    end
end

"""
    apply_tether_init_stretched_lens!(sys_struct::SystemState; prn=true)

Scale `pos_w` so each tether with an explicit `init_stretched_len` sits at
that standoff. Call after [`reset_to_initial_pose!`](@ref). Rest length is derived
separately by `apply_tether_init_forces!`.

Only tethers with one endpoint on a boundary (`STATIC` or winch point) are
placed; that endpoint is the fixed anchor (start or end). Scaling runs from
the anchor toward the free end, translating everything downstream of it.
A tether with neither endpoint anchored is an error. Roots feeding one
structure form a cluster, placed at their mean length
([`apply_cluster_init_stretched_len!`](@ref)).

Errors if a downstream segment connects back to the anchor.
"""
function apply_tether_init_stretched_lens!(sys_struct::SystemState;
                                           prn=true)
    (; points, segments, tethers, winches, wings) = sys_struct

    specified = [tether for tether in tethers
                 if !isnothing(tether.init_stretched_len)]
    isempty(specified) && return

    bodies = sys_struct.bodies
    tubes = sys_struct.tubes
    body_neighbors = beam_body_neighbors(tubes)
    root = connected_body_groups(length(bodies), tubes)
    rigid_siblings = rigid_point_siblings(points, wings, tubes, root)

    boundary = world_fixed_points(points, winches, bodies, tubes)

    # Both-fixed tethers (both endpoints on a boundary) are warned and skipped.
    both_fixed(tether) = tether.start_point_idx in boundary &&
                         tether.end_point_idx in boundary
    placeable = filter(!both_fixed, specified)
    for tether in specified
        both_fixed(tether) && @warn "Tether $(tether.name): both endpoints " *
            "are fixed; skipping its length placement."
    end
    isempty(placeable) && return
    specified = placeable

    anchor_free = Dict(tether.idx => tether_anchor_free(tether, boundary)
                       for tether in specified)
    non_root = [tether for tether in specified
                if isnothing(anchor_free[tether.idx][1])]
    if !isempty(non_root)
        names = join((string(tether.name) for tether in non_root), ", ")
        error("tether length is only supported on tethers anchored at " *
              "a STATIC or winch point. Tether(s) ($names) have neither " *
              "endpoint anchored; their position rides the root tether.")
    end

    downstream = Dict(tether.idx => tether_downstream_idxs(
                          tether, segments, boundary, anchor_free[tether.idx][2],
                          anchor_free[tether.idx][1], rigid_siblings)
                      for tether in specified)
    reach = Dict(tether.idx => union(
        setdiff(Set{Int64}(tether_ordered_point_idxs(tether, segments)),
                boundary),
        downstream[tether.idx]) for tether in specified)

    for cluster in station_tethers_by_overlap(specified, reach)
        apply_cluster_init_stretched_len!(cluster, points, segments, bodies,
                                          tubes, body_neighbors,
                                          downstream, boundary; prn)
    end
end

"""
    init_unstretched_len(tether, segments) -> SimFloat

Derived initial unstretched (rest) length from the tether's current
(placed) stretched length `stretched = Σ segment lengths`:
- `init_stretch_frac` set: `len = stretch_frac · stretched`
  (`< 1` pre-stretch, `1` neutral, `> 1` slack).
- otherwise from `init_tether_force` (default 0):
  `len = stretched · (1 − force / unit_stiffness)` (zero-velocity,
  tension branch). Force 0 gives `len = stretched` (no tension).

Errors if both `init_stretch_frac` and `init_tether_force` are set,
if `stretch_frac ≤ 0`, if `force < 0`, if `force ≥
unit_stiffness`, or if the segments have non-uniform `unit_stiffness`.
"""
function init_unstretched_len(tether, segments)
    stretched = sum(segments[seg_idx].len
                    for seg_idx in tether.segment_idxs)
    frac = tether.init_stretch_frac
    force = tether.init_tether_force
    if !isnothing(frac) && !isnothing(force)
        error("Tether $(tether.name): set only one of " *
              "init_stretch_frac and init_tether_force")
    end
    if !isnothing(frac)
        frac > 0 || error("Tether $(tether.name): " *
            "init_stretch_frac $frac must be positive")
        return stretched * frac
    end
    force = something(force, 0.0)
    force >= 0 || error("Tether $(tether.name): " *
        "init_tether_force $force N is negative; " *
        "compression is not supported")
    force == 0 && return stretched
    stiffness = tether_unit_stiffness(tether, segments)
    force < stiffness || error("Tether $(tether.name): " *
        "init_tether_force $force N ≥ unit_stiffness $stiffness N; " *
        "no positive rest length achieves this force")
    return stretched * (1 - force / stiffness)
end

"""
    set_unstretched_length!(sys_struct::SystemState, tether, len)

Set `tether`'s unstretched length [m] and share it equally over its segments'
`l0`. Point positions, body poses, tube rest geometry and station flap
references are left as they are.
"""
function set_unstretched_length!(sys_struct::SystemState, tether, len)
    len > 0 || error("Tether $(tether.name): unstretched length $len m " *
        "must be positive")
    isempty(tether.segment_idxs) && error("Tether $(tether.name): " *
        "has no segments to carry an unstretched length")
    tether.len = len
    l0 = len / length(tether.segment_idxs)
    for seg_idx in tether.segment_idxs
        sys_struct.segments[seg_idx].l0 = l0
    end
    return nothing
end

"""
    apply_tether_init_forces!(sys_struct::SystemState)

Set every tether's `len` to its [`init_unstretched_len`](@ref), and its segments'
`l0` with it. Must be called after segment world lengths are current.
"""
function apply_tether_init_forces!(sys_struct::SystemState)
    (; segments, tethers) = sys_struct
    for tether in tethers
        isempty(tether.segment_idxs) && continue
        set_unstretched_length!(sys_struct, tether,
                                init_unstretched_len(tether, segments))
    end
end

"""
    seed_per_point_wind!(state::SystemState)

Give every point and every wing the ground wind `set.wind_vec` as its own wind, so a
[`PerPointWind`](@ref) model that is never written to flies in the uniform wind the
settings describe. Called from [`init_wind!`](@ref); from then on these winds belong to the
caller, who writes them between steps.
"""
function seed_per_point_wind!(state)
    for point in state.points
        point.wind_vec .= state.set.wind_vec
    end
    for wing in state.wings
        wing.wind_vec .= state.set.wind_vec
    end
    return nothing
end

# ==================== PLACEMENT ==================== #

"""
    reset_to_initial_pose!(state::SystemState; reset_vel=true)

Put every point and body back at its initial pose (`pos_ENU`, `Q_KA_to_ENU`), zero the
twist of every non-`STATIC` station and set every winch's reel-out speed to
`init_vel`. `reset_vel` zeroes point and body velocities as well.
"""
function reset_to_initial_pose!(state::SystemState; reset_vel::Bool=true)
    for winch in state.winches
        winch.vel = winch.init_vel
    end
    for point in state.points
        point.pos_w .= point.pos_ENU
        reset_vel && (point.vel_w .= 0.0)
    end
    for body in state.bodies
        body.pos_w .= body.pos_ENU
        body.Q_b_to_w .= body.Q_KA_to_ENU
        reset_vel && (body.vel_w .= 0.0; body.ω_b .= 0.0)
    end
    for station in state.stations
        station.type == STATIC && continue
        station.twist = 0.0
        station.twist_ω = 0.0
    end
    return nothing
end

"""
    update_segment_lengths!(state::SystemState)

Set a zero `l0` of a segment to its world length.
"""
function update_segment_lengths!(state::SystemState)
    for segment in state.segments
        (segment.l0 ≈ 0) && (segment.l0 = segment.len)
    end
    return nothing
end

"""
    init_pulley_lengths!(state::SystemState)

Set every pulley's `sum_len` to its two segments' summed `l0`, split it between
them in proportion to their current `len` into `len` and the two segments' `l0`, and
stop the pulley.
"""
function init_pulley_lengths!(state::SystemState)
    (; segments) = state
    for pulley in state.pulleys
        segment1 = segments[pulley.segment_idxs[1]]
        segment2 = segments[pulley.segment_idxs[2]]
        pulley.sum_len = segment1.l0 + segment2.l0
        pulley.len = segment1.len / (segment1.len + segment2.len) * pulley.sum_len
        segment1.l0 = pulley.len
        segment2.l0 = pulley.sum_len - pulley.len
        pulley.vel = 0.0
    end
    return nothing
end

"""
    remake_wing_aero!(state::SystemState, set::Settings)

Rebuild every wing's aero engine from `set` and the structure's `vsm_set`, e.g.
after editing `aero_geometry.yaml`. A no-op for aero modes without an engine.
"""
function remake_wing_aero!(state, set::Settings)
    for wing in state.wings
        remake_aero!(wing.aero, wing, set, state.vsm_set,
                     state.points, state.stations)
    end
    return nothing
end

"""
    init_wind!(state::SystemState, set::Settings)

Set each wing's wind from the ground wind `set.wind_vec` at the wing's height, or
seed every point and wing with it under [`PerPointWind`](@ref), and initialise each
wing's aerodynamic operating point from that wind.
"""
function init_wind!(state, set::Settings)
    (; wings) = state
    if per_point_wind(state)
        seed_per_point_wind!(state)
    else
        wind_factor = WindFactor(state.am, set.profile_law)
        for wing in wings
            wing.wind_vec .= wind_factor(wing.pos_w[3]) * set.wind_vec
        end
    end
    for wing in wings
        R_b_to_w = wing.R_b_to_w::Matrix{SimFloat}
        if wing.dynamics_type == PARTICLE_DYNAMICS
            va_wing_w = wing.wind_vec - wing.vel_w + wing.wind_disturb
            wing.va_b .= R_b_to_w' * va_wing_w
        else
            init_aero_state!(wing.aero, wing, R_b_to_w' *
                (per_point_wind(state) ? wing.wind_vec : set.wind_vec))
        end
    end
    return nothing
end

"""
    init_sys_struct!(state::SystemState, set::Settings; remake_vsm=false, prn=true)

Bring a placed structure to the start of a run: derive its mass properties and rest
geometry ([`init_derived_properties!`](@ref)), rebuild every wing's aero engine when
`remake_vsm` ([`remake_wing_aero!`](@ref)), and set the wind and aero operating point
([`init_wind!`](@ref)). [`init!`](@ref) runs it.
"""
function init_sys_struct!(state, set::Settings;
                          remake_vsm::Bool=false, prn::Bool=true)
    init_derived_properties!(state; prn)
    remake_vsm && remake_wing_aero!(state, set)
    init_wind!(state, set)
    return nothing
end

"""
    relax_segments!(sys_struct::SystemState)

Set every segment's `l0` to its current world length, so no segment is stretched.
"""
function relax_segments!(sys_struct::SystemState)
    for segment in sys_struct.segments
        segment.l0 = segment_world_length(segment, sys_struct.points)
    end
    return nothing
end

"""
    init_rest_geometry!(sys_struct::SystemStructure)

Capture every tube's rest configuration and every flap station's rest deflection
from the initial pose, so the structure is unstrained there.
"""
function init_rest_geometry!(sys_struct)
    init_tube_rest!.(sys_struct.tubes, Ref(sys_struct.bodies))
    init_station_flap!.(sys_struct.stations, Ref(sys_struct))
    return nothing
end

"""
    init_derived_properties!(sys_struct::SystemStructure; prn=true)

Derive from the initial pose every body's mass properties
([`update_mass_properties!`](@ref)) and the rest geometry of its tubes and flap
stations ([`init_rest_geometry!`](@ref)).
"""
function init_derived_properties!(sys_struct; prn::Bool=true)
    update_mass_properties!(sys_struct; prn)
    init_rest_geometry!(sys_struct)
    return nothing
end

"""
    place!(sys::SystemStructure, transforms=Transform[]; ignore_l0=false, prn=true)

Place `sys` in the world by KiteGeometry `transforms` and its tether lengths, and make
where it lands its initial pose: its points' and bodies' `pos_ENU` and `Q_KA_to_ENU`, its
segments' `l0` and its tethers' `len`. Runs, on the state a run would start from:

1. [`reset_to_initial_pose!`](@ref)
2. [`apply_tether_init_stretched_lens!`](@ref)
3. [`update_segment_lengths!`](@ref)
4. [`apply_tether_init_forces!`](@ref)
5. [`init_pulley_lengths!`](@ref)
6. `place_transforms!(state, transforms)`
7. [`carry_body_points!`](@ref)
8. [`relax_segments!`](@ref) — only with `ignore_l0=true`
9. [`store_initial_pose!`](@ref)

The `SystemStructure` constructor runs it with no transforms. Run again after a transform
changes, it places the structure anew from its initial pose. `prn` prints the info
messages of step 2.
"""
function KiteGeometry.place!(sys::SystemStructure, transforms=Transform[];
                             ignore_l0::Bool=false, prn::Bool=true)
    state = SystemState(sys; transforms)
    reset_to_initial_pose!(state)
    apply_tether_init_stretched_lens!(state; prn)
    update_segment_lengths!(state)
    apply_tether_init_forces!(state)
    init_pulley_lengths!(state)
    place_transforms!(state, transforms)
    carry_body_points!(state)
    ignore_l0 && relax_segments!(state)
    store_initial_pose!(state)
    return nothing
end

"""
    start_run!(state::SystemState; reset_vel=true)

Put `state` at the start of a run from the pose its structure is placed in: every
point and body at its initial pose ([`reset_to_initial_pose!`](@ref)), the twist of a
`STATIC` station, masses, segment, tether and pulley lengths from the structure's, and
points and bodies moving as the rates of its transforms say
([`set_transform_velocities!`](@ref)). `reset_vel=false` keeps the velocities `state`
holds.
"""
function start_run!(state; reset_vel::Bool=true)
    foreach(station -> station.twist = station.row.twist, state.stations)
    reset_to_initial_pose!(state; reset_vel)
    for point in state.points
        point.total_mass = point.row.total_mass
        point.apparent_mass = point.row.apparent_mass
    end
    foreach(body -> body.apparent_mass = body.row.apparent_mass, state.bodies)
    foreach(segment -> segment.l0 = segment.row.l0, state.segments)
    update_segment_lengths!(state)
    for tether in state.tethers
        tether.len = sum(state.segments[idx].l0 for idx in tether.segment_idxs; init=0.0)
    end
    init_pulley_lengths!(state)
    fit_body_frames!(state.points, state.bodies)
    reset_vel && set_transform_velocities!(state, state.transforms)
    return state
end

"""
    Pose(state::SystemState)

The KiteGeometry `Pose` `state` stands in: the position of each point, and the origin
and frame of each body.
"""
KiteGeometry.Pose(state::SystemState) =
    Pose([KiteGeometry.Vec3(point.pos_w) for point in state.points],
         [KiteGeometry.Vec3(body.pos_w) for body in state.bodies],
         [KiteGeometry.Mat3(body.R_b_to_w) for body in state.bodies])

"""Put the points and bodies of `state` where `pose` has them."""
function set_pose!(state::SystemState, pose)
    foreach((point, pos) -> point.pos_w .= pos, state.points, pose.pos)
    for (body, pos, R) in zip(state.bodies, pose.body_pos, pose.body_R)
        body.pos_w .= pos
        body.R_b_to_w = R
    end
    return state
end

"""
    place_transforms!(state::SystemState, transforms)

Apply KiteGeometry `transforms` to the points and bodies of `state` from where they
stand ([`Pose`](@ref)), then fit the body frames to them ([`fit_body_frames!`](@ref)).
"""
function KiteGeometry.place_transforms!(state::SystemState, transforms)
    fit_body_frames!(state.points, state.bodies)
    design = Pose(state)
    set_pose!(state, place_transforms!(copy(design), design, transforms))
    fit_body_frames!(state.points, state.bodies)
    return state
end

"""
    reposition!(state::SystemState, transforms=state.transforms; update_vel=false)

Turn the points and bodies of a running `state` to the current elevation, azimuth and
heading of each of `transforms` about its base where it stands, with KiteGeometry's
`reposition!`, and their velocities with them ([`turn_velocities!`](@ref)). `update_vel`
sets the velocities to the transforms' rates instead ([`set_transform_velocities!`](@ref)).
"""
function KiteGeometry.reposition!(state::SystemState, transforms=state.transforms;
                                  update_vel::Bool=false)
    fit_body_frames!(state.points, state.bodies)
    before = Pose(state)
    after = reposition!(copy(before), transforms)
    set_pose!(state, after)
    if update_vel
        set_transform_velocities!(state, transforms)
    else
        turn_velocities!(state, transforms, before, after)
    end
    fit_body_frames!(state.points, state.bodies)
    return state
end

"""
    turn_velocities!(state::SystemState, transforms, before, after)

Rotate the velocity of each point and body of `state` that one of `transforms` moves as
its members turned from the pose `before` to `after` ([`turn_rotation`](@ref)). A body's
`ω_b` is in its own axes, which turn with it, and is left alone.
"""
function turn_velocities!(state::SystemState, transforms, before, after)
    for transform in transforms
        R = turn_rotation(transform, transforms, before, after)
        for index in transform.points
            state.points[index].vel_w .= R * state.points[index].vel_w
        end
        for index in transform.bodies
            state.bodies[index].vel_w .= R * state.bodies[index].vel_w
        end
    end
    return state
end

"""
    turn_rotation(transform, transforms, before, after)

The rotation KiteGeometry's `reposition!` gave the members of `transform`, one of
`transforms`, from the pose `before` to `after`: that of the frame of its `body`, else the
smallest rotation of what it turns about its base.
"""
function turn_rotation(transform, transforms, before, after)
    (; body) = transform
    isnothing(body) || return after.body_R[body] * before.body_R[body]'
    base_pos = KiteGeometry.base_position(after, transforms, transform)
    axis, angle = KiteGeometry.min_rotation(
        normalize(KiteGeometry.turned_position(before, transform) - base_pos),
        normalize(KiteGeometry.turned_position(after, transform) - base_pos))
    return KiteGeometry.rotate_frame(KiteGeometry.Mat3(I), axis, angle)
end

"""
    set_transform_velocities!(state::SystemState, transforms)

Set every point and body of `state` to the velocity KiteGeometry's
`transform_velocities` gives it, zero for one no transform moves; a `RIGID_DYNAMICS`
body takes the matching `ω_b` as well.
"""
function set_transform_velocities!(state::SystemState, transforms)
    point_vel, body_vel, body_spin = transform_velocities(Pose(state), transforms)
    foreach((point, vel) -> point.vel_w .= vel, state.points, point_vel)
    for (body, vel, spin) in zip(state.bodies, body_vel, body_spin)
        body.vel_w .= vel
        body.ω_b .= body.dynamics_type == RIGID_DYNAMICS ? body.R_b_to_w' * spin : 0.0
    end
    return state
end

"""
    fit_body_frames!(points, bodies)

Fit each `PARTICLE_DYNAMICS` body's frame and origin to its reference points and set its
nodes' undeformed offsets from them, and the rigid wings' nodes' offsets from the initial
pose ([`init_undeformed_offsets!`](@ref)).
"""
function fit_body_frames!(points, bodies)
    for body in bodies
        body.dynamics_type == PARTICLE_DYNAMICS || continue
        (isnothing(body.z_ref_points) || isnothing(body.y_ref_points) ||
         isnothing(body.origin)) && continue
        R_b_to_w, origin = calc_particle_dynamics_wing_frame(
            points, body.z_ref_points, body.y_ref_points, body.origin)
        body.R_b_to_w = R_b_to_w
        body.pos_w .= origin
        for point in points
            if point.is_wing_node && point.wing_idx == body.idx
                point.pos_undeformed_b .= R_b_to_w' * (point.pos_w - origin)
            end
        end
    end
    init_undeformed_offsets!(bodies, points)
end

"""
    transform_base(transforms, body_idx) -> Union{Int, Nothing}

The base point of the transform among `transforms` moving body `body_idx`: 0 for the
world origin, `nothing` where no transform moves the body.
"""
function transform_base(transforms, body_idx)
    for transform in transforms
        body_idx in transform.bodies && return something(transform.base_point, 0)
    end
    return nothing
end

"""
    damping_base(state, body_idx) -> Union{Int, Nothing}

The [`transform_base`](@ref) of the wing body `body_idx` flies with in `state`: its
parent wing's, or its own where it has none.
"""
function damping_base(state, body_idx)
    wing_idx = state.bodies[body_idx].wing_idx
    return transform_base(state.transforms, wing_idx == 0 ? body_idx : wing_idx)
end

"""
    transform_base_point(transforms, body_idx) -> Int

The point among the [`transform_base`](@ref) of body `body_idx` from which its
elevation and azimuth are measured; 0 for the world origin.
"""
transform_base_point(transforms, body_idx) =
    something(transform_base(transforms, body_idx), 0)

"""
    carry_body_points!(sys_struct::SystemState)

Put every point a body carries at its `anchor_b` on that body, where the body is now.
"""
function carry_body_points!(sys_struct::SystemState)
    for point in sys_struct.points
        point.body_idx > 0 || continue
        body = sys_struct.bodies[point.body_idx]
        point.pos_w .= body.pos_w .+ body.R_b_to_w * point.anchor_b
    end
    return nothing
end

"""
    store_initial_pose!(state::SystemState)

Make the pose `state` holds its structure's initial one: `pos_ENU = pos_w` for every
point and body, `Q_KA_to_ENU = Q_b_to_w` for every body, and the rest lengths `l0` of
its segments and `len` of its tethers, in the structure and in its definition.
"""
function store_initial_pose!(state::SystemState)
    store_definition_pose!(state)
    for point in state.points
        point.pos_ENU .= point.pos_w
    end
    for body in state.bodies
        body.pos_ENU .= body.pos_w
        body.Q_KA_to_ENU .= body.Q_b_to_w
    end
    foreach(segment -> segment.row.l0 = segment.l0, state.segments)
    foreach(tether -> tether.row.len = tether.len, state.tethers)
    return nothing
end

# ==================== STATE COPY ==================== #

"""
    copy!(sys1::SystemStructure, sys2::SystemStructure)

Copy the dynamic state (positions, velocities, …) from one `SystemStructure` to
another, which may be of a different fidelity — e.g. from a multi-segment tether model
to a single-segment one.

- Same structure: direct copy of all point states.
- `sys2` a 1-segment-per-tether version of `sys1`: the tether endpoints' positions and
  velocities are copied.
- Wing, station, winch and pulley states are copied where applicable.
"""
function copy!(sys1::SystemStructure, sys2::SystemStructure)

    # copy point pos and vel
    if length(sys1.points) > 0
        if length(sys1.points) == length(sys2.points)
            for (point1, point2) in zip(sys1.points, sys2.points)
                point2.pos_w .= point1.pos_w
                point2.vel_w .= point1.vel_w
                point2.disturb .= point1.disturb
            end
        # if different number of points, copy only the tether points
        elseif length(sys1.tethers) > 1 && length(sys1.tethers) == length(sys2.tethers)
            for (tether1, tether2) in zip(sys1.tethers, sys2.tethers)
                if length(tether1.segment_idxs) == length(tether2.segment_idxs)
                    # copy the points of the segments of the tethers
                    for (segment_idx1, segment_idx2) in zip(tether1.segment_idxs, tether2.segment_idxs)
                        point_idxs1 = sys1.segments[segment_idx1].point_idxs
                        point_idxs2 = sys2.segments[segment_idx2].point_idxs
                        for (point_idx1, point_idx2) in zip(point_idxs1, point_idxs2)
                            sys2.points[point_idx2].pos_w .= sys1.points[point_idx1].pos_w
                            sys2.points[point_idx2].vel_w .= sys1.points[point_idx1].vel_w
                            sys2.points[point_idx2].disturb .= sys1.points[point_idx1].disturb
                        end
                    end
                elseif length(tether2.segment_idxs) == 1
                    # copy the first and last point of the tether
                    point_idxs1 = [sys1.segments[tether1.segment_idxs[1]].point_idxs[1],
                                   sys1.segments[tether1.segment_idxs[end]].point_idxs[2]]
                    point_idxs2 = sys2.segments[tether2.segment_idxs[1]].point_idxs
                    sys2.points[point_idxs2[1]].pos_w .= sys1.points[point_idxs1[1]].pos_w
                    sys2.points[point_idxs2[2]].pos_w .= sys1.points[point_idxs1[2]].pos_w
                    sys2.points[point_idxs2[1]].vel_w .= sys1.points[point_idxs1[1]].vel_w
                    sys2.points[point_idxs2[2]].vel_w .= sys1.points[point_idxs1[2]].vel_w
                    sys2.points[point_idxs2[1]].disturb .= sys1.points[point_idxs1[1]].disturb
                    sys2.points[point_idxs2[2]].disturb .= sys1.points[point_idxs1[2]].disturb
                end
            end
        end
    end

    # copy twist and twist_ω of stations
    if length(sys1.stations) > 0 && length(sys1.stations) == length(sys2.stations)
        for (station1, station2) in zip(sys1.stations, sys2.stations)
            station2.twist = station1.twist
            station2.twist_ω = station1.twist_ω
        end
    end

    # copy tether lengths
    if length(sys1.tethers) > 0 &&
       length(sys1.tethers) == length(sys2.tethers)
        for (tether2, tether1) in
                zip(sys2.tethers, sys1.tethers)
            tether2.len = tether1.len
        end
    end

    # copy winch velocities
    if length(sys1.winches) > 0 &&
       length(sys1.winches) == length(sys2.winches)
        for (winch2, winch1) in
                zip(sys2.winches, sys1.winches)
            winch2.vel = winch1.vel
        end
    end

    # copy pulley lengths and velocities
    if length(sys1.pulleys) > 0 && length(sys1.pulleys) == length(sys2.pulleys)
        for (pulley1, pulley2) in zip(sys1.pulleys, sys2.pulleys)
            pulley2.len = pulley1.len
            pulley2.vel = pulley1.vel
        end
    end

    # copy wing positions and velocities
    if length(sys1.wings) > 0 && length(sys1.wings) == length(sys2.wings)
        for (wing1, wing2) in zip(sys1.wings, sys2.wings)
            wing2.pos_w .= wing1.pos_w
            wing2.vel_w .= wing1.vel_w
            wing2.ω_b .= wing1.ω_b
            wing2.Q_b_to_w .= wing1.Q_b_to_w
        end
    end
end

# ==================== SYSSTATE INTEROP ==================== #

"""
    restore_point_aero_forces!(sys, wing, sys_state)

Put each of `wing`'s nodes back to the body-frame aero force the log holds for it,
rotating the logged world-frame `aero_force_x/y/z` by the frame just restored. A log
without those channels restores zeros.
"""
function restore_point_aero_forces!(sys, wing, sys_state)
    length(sys_state.aero_force_x) == length(sys_state.X) || return nothing
    rot = quaternion_to_rotation_matrix(wing.Q_b_to_w)
    for point in sys.points
        (point.is_wing_node && point.wing_idx == wing.idx) || continue
        point.aero_force_b .= rot' * [sys_state.aero_force_x[point.idx],
                                      sys_state.aero_force_y[point.idx],
                                      sys_state.aero_force_z[point.idx]]
    end
    return nothing
end

"""
    update_from_sysstate!(sys::SystemState, sys_state::SysState)

Copy the state a `SysState` carries (point positions, wing orientations, winch
lengths, twist angles, segment spring forces) into a run's state, e.g. to plot one
snapshot of a `SysLog` with the Makie extension. Fields `SysState`
cannot supply (net point forces, winch forces, station moments) are set to `NaN` so
they are not plotted.

`sys` must have been created with the same model configuration as the simulation that
produced the log; its point count must match the parametric type `P` of `SysState{P}`.

Every field the log can reach is written, whether or not the compiler integrates it,
because a derived field can still seed `u0` as a torn variable.
"""
function update_from_sysstate!(sys::SystemState, sys_state::SysState{P}) where P
    (; points, segments, stations, pulleys, tethers, winches, wings, bodies) = sys

    # Position slot layout (points, panel corners, wing origins, body origins).
    slots = position_slots(sys)
    n_points = length(points)
    n_panel_corners = count_aero_log_points(wings)
    n_wings = length(wings)
    total_without_wings = n_points + n_panel_corners
    has_wing_slots = P == slots.total

    if !has_wing_slots && P != total_without_wings
        error("SystemStructure expects $(slots.total) points " *
              "($n_points regular + $n_panel_corners corners + " *
              "$n_wings wings + $(length(bodies)) bodies) or " *
              "$total_without_wings without wing slots, but SysState has $P points")
    end

    # Logs written before the velocity columns existed restart from rest.
    has_velocity = length(sys_state.VX) == length(sys_state.X)
    for point in points
        point.pos_w[1] = sys_state.X[point.idx]
        point.pos_w[2] = sys_state.Y[point.idx]
        point.pos_w[3] = sys_state.Z[point.idx]
        point.vel_w .= has_velocity ?
            (sys_state.VX[point.idx], sys_state.VY[point.idx],
             sys_state.VZ[point.idx]) : (0.0, 0.0, 0.0)
        # Set forces to NaN (not available in SysState)
        point.force .= NaN
    end

    # Update wing state if wings exist
    if length(wings) > 0 && length(wings) == 1  # Currently only support single-wing systems
        wing = wings[1]

        # Copy orientation quaternion
        wing.Q_b_to_w .= sys_state.orient

        # Copy spherical coordinates
        wing.elevation = Float64(sys_state.elevation)
        wing.azimuth = Float64(sys_state.azimuth)
        wing.heading = Float64(sys_state.heading)

        if has_wing_slots
            wing_slot = slots.wings[wing.idx]
            wing.pos_w[1] = sys_state.X[wing_slot]
            wing.pos_w[2] = sys_state.Y[wing_slot]
            wing.pos_w[3] = sys_state.Z[wing_slot]
        else
            wing.pos_w .= [mean(sys_state.X), mean(sys_state.Y), mean(sys_state.Z)]
        end

        # Copy velocity if available in vel_kite
        wing.vel_w .= sys_state.vel_kite

        # Set angular velocity to NaN (turn_rates in SysState, but need conversion)
        wing.ω_b .= sys_state.turn_rates

        wing.aero_force_b .= sys_state.aero_force_KA
        wing.aero_moment_b .= sys_state.aero_moment_KA
        wing.va_b .= NaN
        restore_point_aero_forces!(sys, wing, sys_state)
        wing.wind_vec .= sys_state.v_wind_kite
        wing.aoa = Float64(sys_state.AoA)
        wing.course = Float64(sys_state.course)
        wing.acc_w .= 0.0
        wing.turn_rate .= sys_state.turn_rates
        wing.turn_acc .= 0.0
    end

    # Standalone bodies: origins after the wing slots, orientations after the wings.
    if has_wing_slots
        for rigid_body in bodies
            slot = slots.bodies[rigid_body.idx]
            frame = n_wings + rigid_body.idx
            rigid_body.pos_w[1] = sys_state.X[slot]
            rigid_body.pos_w[2] = sys_state.Y[slot]
            rigid_body.pos_w[3] = sys_state.Z[slot]
            has_velocity && (rigid_body.vel_w .= (sys_state.VX[slot],
                sys_state.VY[slot], sys_state.VZ[slot]))
            rigid_body.Q_b_to_w .= sys_state.orients[frame]
            frame <= length(sys_state.turn_rate_x) &&
                (rigid_body.ω_b .= (sys_state.turn_rate_x[frame],
                    sys_state.turn_rate_y[frame], sys_state.turn_rate_z[frame]))
        end
    end

    # Logs written before twist_vel existed restart the surfaces at rest.
    has_twist_vel = length(sys_state.twist_vel) == length(stations)
    for station in stations
        i = station.idx
        if i <= length(sys_state.twist_angles)
            station.twist = Float64(sys_state.twist_angles[i])
            station.twist_ω = has_twist_vel ?
                Float64(sys_state.twist_vel[i]) : 0.0
        end
        station.tether_force = NaN
        station.tether_moment = NaN
        station.aero_moment = NaN
    end
    for pulley in pulleys
        pulley.idx > length(sys_state.pulley_len) && break
        pulley.len = Float64(sys_state.pulley_len[pulley.idx])
        pulley.vel = Float64(sys_state.pulley_vel[pulley.idx])
    end

    for wing in wings
        restore_aero_twist!(wing.aero, wing, stations)
    end

    # Update tether lengths from SysState (per-tether)
    for (tether_idx, tether) in enumerate(tethers)
        tether_idx > length(sys_state.l_tether) && break
        tether.len = Float64(sys_state.l_tether[tether_idx])
    end

    # Update winch state from SysState (per-winch)
    for i in eachindex(winches)
        winches[i].force .= NaN
        winches[i].friction = NaN
        winches[i].acc = 0.0
        i > length(sys_state.v_reelout) && continue
        winches[i].vel = Float64(sys_state.v_reelout[i])
        winches[i].set_value = Float64(sys_state.set_torque[i])
    end

    corner_idx = n_points
    for wing in wings
        corner_idx = read_aero_log_points!(wing.aero, wing, sys,
                                           sys_state, corner_idx)
        restore_flap_delta!(wing.aero, wing, sys_state)
        restore_live_shape!(wing.aero, wing, sys.points)
    end

    set = sys.set
    if !isnothing(set) && set.use_wind_vec
        set.wind_vec = MVec3(sys_state.v_wind_gnd)
    end

    # Only the force is logged; `segment.len` still comes from the symbolic getters.
    has_spring_force = length(sys_state.spring_force) == length(segments)
    for segment in segments
        segment.force = has_spring_force ?
            Float64(sys_state.spring_force[segment.idx]) : NaN
    end

    return nothing
end

# ==================== DAMPING SETTERS ==================== #

"""
    assign_damping!(components, field, damping, idxs)

Write `damping` (scalar or 3-vector) into `field` of `components[idx]` for every
`idx` in `idxs`. A fresh vector reaches each component, so later edits to one
never leak into the others.
"""
function assign_damping!(components, field::Symbol,
                         damping::Union{Real, AbstractVector}, idxs)
    damp_vec = damping isa Real ?
        SVector{3,SimFloat}(damping, damping, damping) : SVector{3,SimFloat}(damping)
    for idx in idxs
        setproperty!(components[idx], field, damp_vec)
    end
    return nothing
end

"""
    set_world_frame_damping(sys::SystemStructure, damping[, point_idxs])
    set_world_frame_damping(components::AbstractVector, damping[, idxs])

Set the world-frame damping coefficient, on `sys.points` by default or on any
component vector given directly — pass `sys.bodies` to damp the rigid bodies of a
beam wing.

World-frame damping applies a velocity-dependent drag in the global reference
frame: ``\\mathbf{a}_{damp} = -c_{damp} \\odot \\mathbf{v}``, where ``c_{damp}``
is the per-mass damping vector [1/s] and ``\\odot`` is element-wise
multiplication. A scalar `damping` applies to all three axes.
"""
set_world_frame_damping(sys::SystemStructure, damping::Union{Real, AbstractVector},
                        point_idxs) =
    assign_damping!(sys.points, :world_frame_damping, damping, point_idxs)

set_world_frame_damping(sys::SystemStructure, damping::Union{Real, AbstractVector}) =
    set_world_frame_damping(sys, damping, eachindex(sys.points))

set_world_frame_damping(components::AbstractVector, damping::Union{Real, AbstractVector},
                        idxs=eachindex(components)) =
    assign_damping!(components, :world_frame_damping, damping, idxs)

"""
    set_body_frame_damping(sys::SystemStructure, damping[, point_idxs])
    set_body_frame_damping(components::AbstractVector, damping[, idxs])

Set the body-frame damping coefficient, on `sys.points` by default or on any
component vector given directly — pass `sys.bodies` to damp the rigid bodies of a
beam wing.

The velocity is resolved on the body axes before damping, so a per-axis
coefficient damps selectively: `[0, 0, 20]` on a wing body resists motion normal
to the wing without slowing flight along it. Coefficients are per-mass [1/s]; a
scalar applies to all three axes.
"""
set_body_frame_damping(sys::SystemStructure, damping::Union{Real, AbstractVector},
                       point_idxs) =
    assign_damping!(sys.points, :body_frame_damping, damping, point_idxs)

set_body_frame_damping(sys::SystemStructure, damping::Union{Real, AbstractVector}) =
    set_body_frame_damping(sys, damping, eachindex(sys.points))

set_body_frame_damping(components::AbstractVector, damping::Union{Real, AbstractVector},
                       idxs=eachindex(components)) =
    assign_damping!(components, :body_frame_damping, damping, idxs)

"""
    set_angular_damping(bodies::AbstractVector, damping[, idxs])

Set the angular damping coefficient of rigid bodies: the spin relative to the
[`small_earth_frame`](@ref) of the wing a body flies with is resolved on the body's own
axes and damped per axis, `dω/dt -= c .* (ω - Rᵀ·Ω)`, so `[0, 20, 0]` resists rotation
about the body `y` axis alone. Coefficients are [1/s]; a scalar applies to all three
axes.
"""
set_angular_damping(bodies::AbstractVector, damping::Union{Real, AbstractVector},
                    idxs=eachindex(bodies)) =
    assign_damping!(bodies, :angular_damping, damping, idxs)

# ==================== SEGMENT STATISTICS ==================== #

"""
    segment_stretch_stats(sys::SystemStructure)

Maximum and mean relative stretch `(len - l0) / l0` over the segments in tension
(`len > l0`), plus the index of the most stretched one.

For pulley segments, the combined length of both legs is used against the pulley's
`sum_l0`, since the pulley constraint distributes length between them.

# Arguments
- `sys::SystemStructure`: System structure with current segment states

# Returns
- `(max_stretch, mean_stretch, max_idx)`: Tuple of maximum stretch, mean stretch,
  and index of the segment with maximum stretch (or first pulley segment index)
"""
function segment_stretch_stats(sys::SystemState)
    if isempty(sys.segments)
        return (0.0, 0.0, 0)
    end

    # Build set of segment indices that belong to pulleys
    pulley_seg_idxs = Set{Int64}()
    for pulley in sys.pulleys
        push!(pulley_seg_idxs, pulley.segment_idxs[1])
        push!(pulley_seg_idxs, pulley.segment_idxs[2])
    end

    stretch_data = Tuple{Int64, Float64}[]

    # Add pulley stretches (combined length of both segments)
    for pulley in sys.pulleys
        seg1 = sys.segments[pulley.segment_idxs[1]]
        seg2 = sys.segments[pulley.segment_idxs[2]]
        combined_len = seg1.len + seg2.len
        sum_l0 = pulley.sum_len  # sum_len stores seg1.l0 + seg2.l0
        if combined_len > sum_l0
            push!(stretch_data, (pulley.segment_idxs[1],
                                 (combined_len - sum_l0) / sum_l0))
        end
    end

    # Add non-pulley segment stretches
    for seg in sys.segments
        if seg.idx ∉ pulley_seg_idxs && seg.len > seg.l0
            push!(stretch_data, (seg.idx, (seg.len - seg.l0) / seg.l0))
        end
    end

    if isempty(stretch_data)
        return (0.0, 0.0, 0)
    end

    stretches = [entry[2] for entry in stretch_data]
    max_stretch = maximum(stretches)
    mean_stretch = sum(stretches) / length(stretches)
    max_idx = stretch_data[argmax(stretches)][1]

    return (max_stretch, mean_stretch, max_idx)
end

"""
    write_total_mass!(sys_struct)

Write each point's effective translational mass — `extra_mass` plus the half-mass
of every incident segment — into `point.total_mass`, so `validate_sys_struct` and
the diagnostics see it. The monolith gets the same value from its `point_mass`
observable; the batched backends compute it here because no single component owns
it.
"""
function write_total_mass!(sys_struct)
    for point in sys_struct.points
        point.total_mass = point.extra_mass
    end
    for segment in sys_struct.segments
        half = segment_half_mass(segment.l0, segment.diameter, segment.density)
        sys_struct.points[segment.point_idxs[1]].total_mass += half
        sys_struct.points[segment.point_idxs[2]].total_mass += half
    end
    return nothing
end

"""
    frame_quaternion(x_dir, ref) -> Vector{Float64}

Quaternion of the right-handed frame with `x̂` along `x_dir` and `ẑ` along the
component of `ref` orthogonal to `x̂` (`ref` must not be parallel to `x_dir`).
"""
function frame_quaternion(x_dir, ref)
    x_axis = normalize(Vector{Float64}(x_dir))
    ref_vec = Vector{Float64}(ref)
    z_axis = normalize(ref_vec - (ref_vec ⋅ x_axis) * x_axis)
    y_axis = z_axis × x_axis
    return rotation_matrix_to_quaternion(hcat(x_axis, y_axis, z_axis))
end

"""
    frame_quaternion_xy(x_dir, y_ref) -> Vector{Float64}

Quaternion of the right-handed frame with `x̂` along `x_dir` (kept exact) and `ŷ`
along the component of `y_ref` orthogonal to `x̂`, so `ẑ = x̂ × ŷ`. Use when the
primary axis is `x` — e.g. a node body whose `x̂` is the strut/chord direction and
`ŷ` the in-plane span, matching `flap_axis=[0,1,0]`. `y_ref` must not be parallel
to `x_dir`.
"""
function frame_quaternion_xy(x_dir, y_ref)
    x_axis = normalize(Vector{Float64}(x_dir))
    y_vec = Vector{Float64}(y_ref)
    y_axis = normalize(y_vec - (y_vec ⋅ x_axis) * x_axis)
    z_axis = x_axis × y_axis
    return rotation_matrix_to_quaternion(hcat(x_axis, y_axis, z_axis))
end
