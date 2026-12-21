# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Shared force-law kernels — the single source of truth every backend's point and
# segment physics consumes. Pure functions: geometry and material properties in,
# forces out. The environment (air density, apparent wind) is injected by the
# caller, so these never read the atmosphere or wind profile themselves and stay
# identical between the monolith and the `KernelBackend`.

"""
    segment_geometry(pos_src, pos_dst, vel_src, vel_dst)

Kinematics of a segment spanning `pos_src → pos_dst`. Returns
`(segment_vec, len, unit_vec, spring_vel)`, where `len` is the smoothed length,
`unit_vec` the axis, and `spring_vel = (vel_src - vel_dst) · unit_vec` the
along-axis closing speed (positive when the endpoints approach).
"""
function segment_geometry(pos_src, pos_dst, vel_src, vel_dst)
    segment_vec = pos_dst .- pos_src
    len = smooth_norm(segment_vec)
    unit_vec = segment_vec ./ len
    spring_vel = (vel_src .- vel_dst) ⋅ unit_vec
    return segment_vec, len, unit_vec, spring_vel
end

"""
    segment_spring_force(len, rest_length, spring_vel, unit_stiffness, unit_damping,
                         compression_frac, compression_damping_frac=1.0)

Scalar spring-damper force along a segment (the Real-`unit_stiffness` branch of
`segment_eqs!`). Stiffness is `unit_stiffness / rest_length` in tension, Hooke's law with
the engineering strain `(len - rest_length) / rest_length` (as KiteModels.jl), and softens
to `compression_frac` of that under compression; the damping term
`(unit_damping / rest_length) · spring_vel` opposes the closing speed and softens to
`compression_damping_frac` of itself over the same branch. Dividing by the current length
`len` instead would cap the tension at `unit_stiffness` however far the segment is
stretched (#555).

The default `compression_damping_frac = 1.0` leaves the damping unaffected and the
force continuous at `len == rest_length`, but the damping ratio jumps by
`1/sqrt(compression_frac)` as a segment goes slack. `compression_damping_frac =
compression_frac` keeps one damping ratio on both branches, and `0.0` with
`compression_frac = 0.0` makes a slack segment carry no force at all — at the cost of
a force step of `(1 - compression_damping_frac) · unit_damping / rest_length · spring_vel`
at the crossing, which a taut tether sits on.

Multiply by the segment `unit_vec` for the force vector on the source endpoint.
"""
function segment_spring_force(len, rest_length, spring_vel, unit_stiffness, unit_damping,
                              compression_frac, compression_damping_frac=1.0)
    taut = len > rest_length
    damping = ifelse(taut, unit_damping,
                     compression_damping_frac * unit_damping) / rest_length
    stiffness = ifelse(taut, unit_stiffness, compression_frac * unit_stiffness) / rest_length
    return stiffness * (len - rest_length) - damping * spring_vel
end

"""
    segment_nonlinear_force(len, rest_length, spring_vel, force_law, unit_damping)

Scalar force along a segment whose `unit_stiffness` is a callable force law of the
strain `(len − rest_length) / rest_length` (the callable branch of `segment_eqs!`). The
law owns the whole curve, slack and compression included, so there is no
`compression_frac`; the damping term `(unit_damping / rest_length) · spring_vel` is the
same as in the linear case.
"""
function segment_nonlinear_force(len, rest_length, spring_vel, force_law, unit_damping)
    return force_law((len - rest_length) / rest_length) -
           (unit_damping / rest_length) * spring_vel
end

"""
    segment_perp_drag(va, unit_vec, rho, cd_tether, area)

Aerodynamic drag vector on a tether segment. Only the component of the apparent
wind `va` perpendicular to the segment axis `unit_vec` contributes:
`0.5 ρ c_d |va| A` scaling the perpendicular apparent wind. `area = len · diameter`
is the segment's projected area.
"""
function segment_perp_drag(va, unit_vec, rho, cd_tether, area)
    app_perp_vel = va .- (va ⋅ unit_vec) .* unit_vec
    return (0.5 * rho * cd_tether * smooth_norm(va) * area) .* app_perp_vel
end

"""
    air_density(am, height)

Air density [kg/m³] at `height` above the ground, clamped at zero so a component that
dips below `z = 0` keeps sea-level density instead of extrapolating the atmospheric
model backwards. Every consumer — points, segments and wings, in both backends — reads
density through here, so the clamp cannot differ between them.
"""
air_density(am, height) = calc_rho(am, max(0.0, height))

"""
    point_drag_force(va, rho, drag_coeff, area)

Aerodynamic drag on a point mass from apparent wind `va`:
`0.5 ρ c_d |va| A · va`. Unlike a segment, the full apparent wind acts (no
axis projection).
"""
function point_drag_force(va, rho, drag_coeff, area)
    return (0.5 * rho * drag_coeff * smooth_norm(va) * area) .* va
end

"""
    segment_half_mass(rest_length, diameter, density)

Mass [kg] of half a tether segment, `density · π (diameter/2)² · rest_length / 2`. Each
endpoint of a segment carries this share, so the two halves sum to the full
segment mass; a point's translational mass is `extra_mass` plus the halves of all
incident segments.
"""
function segment_half_mass(rest_length, diameter, density)
    mass_per_meter = density * π * (diameter / 2)^2
    return mass_per_meter * rest_length / 2
end
