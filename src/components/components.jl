# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# The component physics — the single source of truth both backends assemble from.
# The force laws themselves are the shared kernels (`kernels.jl`); this file adds the
# symbolic layer over them: the parameter reads (`params.<kind>[idx]`,
# flat_params.jl), the environment (captured from `sam` at build time, so air density
# and wind enter identically everywhere), and the per-component expression bundles.
#
# The first half is pure expression builders that the monolith's equation generators
# in `src/generate_system/` call directly. The second half wraps them into the small
# MTK `System`s the `KernelBackend` compiles one kernel from, each declaring
# exactly the inputs it reads and the outputs someone wires — no uniform width to pad
# to and nothing baked per endpoint orientation.
#
# Aggregation is by explicit force *inputs*, not an MTK `Flow`/`connect` connector,
# which is what keeps array-valued I/O (`pos(t)[1:3]`) intact: a point receives the
# summed force of its incident segments through `force_in`, and each backend supplies
# that sum its own way — the `KernelBackend` gathers it from the wiring, the
# monolith writes it as an explicit equation.

"""`vector` with its component along the unit `axis` removed."""
remove_along(vector, axis) = vector .- (vector ⋅ axis) .* axis

"""Only `vector`'s component along the unit `axis`."""
keep_along(vector, axis) = (vector ⋅ axis) .* axis

"""
    WindMode

Where a model takes its wind from, chosen once per [`SymbolicAWEModel`](@ref) through
its `wind_mode` keyword and baked into the equations: [`ProfileWind`](@ref),
[`PerPointWind`](@ref) or [`TurbulentWind`](@ref). A further mode adds a `wind_source`
method per consumer rather than a branch inside one.
"""
abstract type WindMode end

"""
    PrescribedWind

A [`WindMode`](@ref) in which every point's and wing's `wind_vec` is a parameter written
between steps rather than an output of the height profile.
"""
abstract type PrescribedWind <: WindMode end

"""
    ProfileWind()

The default wind mode: the ground wind `set.wind_vec` scaled by the height profile
`set.profile_law` of `AtmosphericModels`, evaluated at each consumer's own height.
"""
struct ProfileWind <: WindMode end

"""
    PerPointWind()

Wind mode in which every point carries its own wind vector: its `wind_vec` becomes
a parameter, settable between steps, instead of an output of the height profile. A
segment takes the mean of its two endpoints' winds and a wing reads its own
`wing.wind_vec`; `set.profile_law` is unused. `reinit!` seeds every point and wing
with `set.wind_vec`, so a model that is never written to flies in a uniform wind.
"""
struct PerPointWind <: PrescribedWind end

"""
    TurbulentWind()

Wind mode in which every point and wing flies in the turbulent wind field of
`AtmosphericModels` at its own position: the winds of [`PerPointWind`](@ref), written by
[`update_turbulent_wind!`](@ref) at the start of every step and held through it. The mean
wind points along `set.wind_vec`; with `set.use_turbulence == 0` it is the wind of
[`ProfileWind`](@ref).
"""
struct TurbulentWind <: PrescribedWind end

"""The [`WindMode`](@ref) of the run a build-time `params` view reads."""
wind_mode(params) = params.sam.wind_mode

"""Whether the run `sam` takes its wind per point ([`PrescribedWind`](@ref))."""
per_point_wind(sam) = sam.wind_mode isa PrescribedWind

"""
    AbstractWindSource

Build-time source of the wind vector at one component. `source(height)` returns the
world-frame wind as a length-3 expression, either the profile law's wind at that
height ([`ProfileWindSource`](@ref)) or a wind the caller prescribes
([`PrescribedWindSource`](@ref)). Which one a component gets is decided once, by the
model's [`WindMode`](@ref), so the equations carry no runtime branch.
"""
abstract type AbstractWindSource end

"""
    ProfileWindSource(factor, ground)

The wind of a height profile law: the ground wind ([`ground_wind_vec`](@ref)) scaled
by the callable `wind_factor` parameter at the caller's height.
"""
struct ProfileWindSource{F, V} <: AbstractWindSource
    factor::F
    ground::V
end
(source::ProfileWindSource)(height) = source.factor(height) .* source.ground

"""
    PrescribedWindSource(wind)

A wind expression that does not depend on height — under a [`PrescribedWind`](@ref)
mode the component's own wind parameter, or an expression in the winds of the points
it spans. The height it is asked for is ignored.
"""
struct PrescribedWindSource{V} <: AbstractWindSource
    wind::V
end
(source::PrescribedWindSource)(height) = source.wind

"""
    profile_wind_source(params, ground)

The height-profile wind source, registering the ground wind and the live
`wind_factor` on `params`. The monolith passes its own `wind_vec_gnd` variable as
`ground` so the ground wind keeps being written once for the whole system; `nothing`
registers it here.
"""
profile_wind_source(params, ground) =
    ProfileWindSource(param_computed!(params, :wind_factor, WindFactorReader()),
                      collect(isnothing(ground) ? ground_wind_vec(params) : ground))

"""
    point_wind_source(params, idx, ground=nothing)

The wind source of point `idx`: its own `wind_vec` parameter under a
[`PrescribedWind`](@ref) mode, else the height profile.
"""
point_wind_source(params, idx, ground = nothing) =
    point_wind_source(wind_mode(params), params, idx, ground)
point_wind_source(::ProfileWind, params, idx, ground) =
    profile_wind_source(params, ground)
point_wind_source(::PrescribedWind, params, idx, ground) =
    PrescribedWindSource(collect(params.points[idx].wind_vec))

"""
    wing_wind_source(params, idx, ground=nothing)

The wind source of wing `idx`: its own `wind_vec` parameter under a
[`PrescribedWind`](@ref) mode, else the height profile. This is the wind a rigid wing's
aerodynamics fly in; the per-point winds reach the VSM panels through
[`AeroInflowPoint`](@ref) instead.
"""
wing_wind_source(params, idx, ground = nothing) =
    wing_wind_source(wind_mode(params), params, idx, ground)
wing_wind_source(::ProfileWind, params, idx, ground) =
    profile_wind_source(params, ground)
wing_wind_source(::PrescribedWind, params, idx, ground) =
    PrescribedWindSource(collect(params.wings[idx].wind_vec))

"""
    segment_wind_source(params, idx, src_wind, dst_wind, ground=nothing)

The wind source of segment `idx`: the mean of the winds at its two endpoints under
a [`PrescribedWind`](@ref) mode — the same averaging its drag already applies to their
velocities — else the height profile at its midpoint. `src_wind`/`dst_wind` are the
endpoint winds as each backend addresses them and are unused under
[`ProfileWind`](@ref).
"""
segment_wind_source(params, idx, src_wind, dst_wind, ground = nothing) =
    segment_wind_source(wind_mode(params), params, idx, src_wind, dst_wind, ground)
segment_wind_source(::ProfileWind, params, idx, src_wind, dst_wind, ground) =
    profile_wind_source(params, ground)
segment_wind_source(::PrescribedWind, params, idx, src_wind, dst_wind, ground) =
    PrescribedWindSource(0.5 .* (collect(src_wind) .+ collect(dst_wind)))

"""
    segment_wind_params(params, idx, with_drag) -> (wind_source, minted)

The wind source a segment kernel uses and the parameters it has to declare for it.
Under a [`PrescribedWind`](@ref) mode a drag-carrying segment mints `src_wind`/`dst_wind`,
which `bind_segment_winds!` points at its two endpoints' `wind_vec` — the
kernel is instanced over `:segments`, so the endpoints cannot be reached through the
registry's per-instance index remapping. The monolith reads its endpoints'
`wind_at_point` directly and calls [`segment_wind_source`](@ref) itself.
"""
function segment_wind_params(params, idx, with_drag)
    wind_mode(params) isa PrescribedWind ||
        return segment_wind_source(params, idx, nothing, nothing), []
    with_drag || return PrescribedWindSource(zeros(3)), []
    src_wind = make_array_param(:src_wind, zeros(3))
    dst_wind = make_array_param(:dst_wind, zeros(3))
    return segment_wind_source(params, idx, src_wind, dst_wind), [src_wind, dst_wind]
end

"""
    point_acceleration(sam, pos, vel, structural_force, mass, drag_coeff, area,
                       world_damping, wind_source, g_earth;
                       apparent_mass=0.0)

`(; net_force, accel)` for a point mass: [`point_net_force`](@ref) and that per unit
inertia, minus world-frame damping. `apparent_mass` is the air the point accelerates, its
own and what its wing entrains ([`apply_apparent_mass!`](@ref)); it resists acceleration
but has no weight, so it divides the net force without entering the gravity that built it.
"""
function point_acceleration(sam, pos, vel, structural_force, mass, drag_coeff, area,
                            world_damping, wind_source, g_earth;
                            apparent_mass=0.0)
    net_force = point_net_force(sam, pos, vel, structural_force, mass, drag_coeff,
                                area, wind_source, g_earth)
    return (; net_force,
            accel = net_force ./ (mass .+ apparent_mass) .- world_damping .* vel)
end

"""
    point_net_force(sam, pos, vel, structural_force, mass, drag_coeff, area,
                    wind_source, g_earth)

The physical force on a point: the structural force gathered from its segments plus
its own aerodynamic drag against the wind its `wind_source` gives at its height and
gravity — the monolith's `point_force`. `structural_force` is the net force on the
point (positive sign); each backend supplies it in its own aggregation convention. A
clamped point reads it without moving, which is how an anchor's or a winch's load is
read off. Both backends pass the registered `params.set.g_earth` as `g_earth` so
gravity stays settable after construction; reading the setting here instead would
bake it in at build time.
"""
function point_net_force(sam, pos, vel, structural_force, mass, drag_coeff, area,
                         wind_source::AbstractWindSource, g_earth)
    rho = air_density(sam.am, pos[3])
    va = wind_source(pos[3]) .- vel
    drag = point_drag_force(va, rho, drag_coeff, area)
    gravity = [0.0, 0.0, -g_earth * mass]
    return structural_force .+ drag .+ gravity
end

"""
    point_particle_params(params, idx)

The shared DYNAMIC-particle parameters read from `params.points[idx]` — mass, drag,
area and world-frame damping as the point's run values — plus the registered
gravity `g_earth` and the point's [`point_wind_source`](@ref). Returns a named tuple
consumed by [`dynamic_point_dynamics`](@ref); each read registers the parameter on
`params`, so gravity stays settable after construction.
"""
function point_particle_params(params, idx)
    point = params.points[idx]
    return (; extra_mass = point.extra_mass,
            apparent_mass = point.apparent_mass + point.entrained_mass,
            drag_coeff = point.drag_coeff,
            area = point.area, world_damping = point.world_frame_damping,
            fix_sphere = point.fix_sphere, fix_static = point.fix_static,
            g_earth = params.set.g_earth,
            wind_source = point_wind_source(params, idx))
end

"""
    confined_derivatives(pos, vel, accel, pars)

`(D(pos), D(vel))` for a point that may be pinned: `fix_static` freezes it where it
is, and `fix_sphere` confines it to a sphere about the world origin by keeping only
the radial part of its velocity and acceleration. Matches the pair of `ifelse`s in
`point_eqs!`.
"""
function confined_derivatives(pos, vel, accel, pars)
    axis = collect(smooth_normalize(collect(pos)))
    velocity = ifelse.(pars.fix_sphere == true, keep_along(collect(vel), axis),
                       collect(vel))
    acceleration = ifelse.(pars.fix_sphere == true, keep_along(accel, axis), accel)
    frozen = pars.fix_static == true
    return ifelse.(frozen, zeros(3), velocity), ifelse.(frozen, zeros(3), acceleration)
end

"""
    dynamic_point_dynamics(sam, pos, vel, force, mass, pars, net_force;
                           frame_damping=zeros(3))

Shared body of the DYNAMIC point/pulley vertices: `D(pos)=vel`,
`D(vel)=point_acceleration(...)` from the shared kernel less `frame_damping`, and the
point's observed `net_force`, reading its drag/damping/wind parameters `pars` (a
[`point_particle_params`](@ref) named tuple).
"""
function dynamic_point_dynamics(sam, pos, vel, force, mass, pars, net_force;
                                frame_damping=zeros(3))
    motion = point_acceleration(sam, collect(pos), collect(vel), collect(force),
        mass, pars.drag_coeff, pars.area, collect(pars.world_damping),
        pars.wind_source, pars.g_earth; pars.apparent_mass)
    velocity, acceleration = confined_derivatives(pos, vel,
                                                  motion.accel .- frame_damping, pars)
    return [D.(collect(pos)) .~ velocity; D.(collect(vel)) .~ acceleration;
            collect(net_force) .~ motion.net_force]
end

"""
    wing_node(sys, point)

Whether point `point` of definition `sys` is a structural node of a wing: a member of one
of its spanwise stations.
"""
wing_node(sys, point) = any(station -> point in station.points, sys.spanwise_stations)

"""
    wing_structural_segment(sys, idx)

Whether segment `idx` is an internal wing-structural link — both endpoints are wing
nodes. Such a segment carries no tether drag (its aerodynamic load is owned by the
wing's VSM), so the assembly gives it the drag-free segment type rather than passing
a per-segment drag coefficient.
"""
wing_structural_segment(sys, idx) =
    all(point -> wing_node(sys, point), sys.segments[idx].points)

"""
    segment_role(sys, segment) -> Symbol

What `segment`, a segment row of definition `sys`, is in the system:
`:winched_tether` when it is in a tether a winch reels, `:unwinched_tether` when it is in a
tether no winch reels, `:wing` when it is a [`wing_structural_segment`](@ref), and `:free`
otherwise.
"""
function segment_role(sys, segment)
    idx = findfirst(row -> row.name == segment.name, sys.segments)
    for (tether_idx, tether) in enumerate(sys.tethers)
        idx in tether.segments || continue
        winched = any(tether_idx in winch.tethers for winch in sys.winches)
        return winched ? :winched_tether : :unwinched_tether
    end
    wing_structural_segment(sys, idx) && return :wing
    return :free
end

"""
    segment_spring_params(params, idx; with_drag=true)

The spring-damper parameters read from `params.segments[idx]` (stiffness, damping,
compression fraction, diameter, density as the segment's run values), plus
the global tether drag `cd_tether` (`params.set.cd_tether`). With `with_drag=false`
(the [`wing_structural_segment`](@ref) edge) `cd_tether` is a literal `0` and unused.
`nonlinear` marks a callable `unit_stiffness` force law. Each read registers the
parameter on `params`.
"""
function segment_spring_params(params, idx; with_drag = true)
    seg = params.segments[idx]
    cd_tether = with_drag ? params.set.cd_tether : 0.0
    nonlinear = !(run_value(params.sam, :segments, idx, :unit_stiffness) isa Real)
    return (; unit_stiffness = seg.unit_stiffness, unit_damping = seg.unit_damping,
            compression_frac = seg.compression_frac,
            compression_damping_frac = seg.compression_damping_frac,
            diameter = seg.diameter,
            density = seg.density, cd_tether, nonlinear)
end

"""
    segment_load_terms(sam, src_pos, src_vel, dst_pos, dst_vel, unit_stiffness,
                       unit_damping, compression_frac, compression_damping_frac,
                       rest_length, diameter, density, cd_tether, wind_source;
                       with_drag=true, nonlinear=false, rest_len_rate=0.0)

Every load term a segment produces, as a named tuple: the geometry (`segment_vec`,
`len`, `unit_vec`, `spring_vel`), the signed scalar spring-damper tension `spring`
and its vector `spring_vec`, the `half_mass` and `half_drag` each endpoint carries,
and the total `force_on_src`/`force_on_dst` in the positive force-on-point sign.
With `nonlinear` the `unit_stiffness` is a callable force law of strain
([`segment_nonlinear_force`](@ref)) rather than a linear rate; with
`with_drag = false` the tether drag is dropped entirely, so
`cd_tether`/`wind_source` are unused.

`rest_len_rate` is `d(rest_length)/dt` for a segment whose rest length is a state — a
pulley leg or a winched tether member. The damper resists the rate of change of the
extension `len - rest_length`, so `spring_vel` is the endpoint closing speed plus
`rest_len_rate`; zero there would leave the rest-length degree of freedom undamped while
its segments' dampers still drive it, which lets the damping inject energy.
"""
function segment_load_terms(sam, src_pos, src_vel, dst_pos, dst_vel,
                            unit_stiffness, unit_damping, compression_frac,
                            compression_damping_frac,
                            rest_length, diameter, density, cd_tether,
                            wind_source::AbstractWindSource;
                            with_drag = true, nonlinear = false,
                            rest_len_rate = 0.0)
    segment_vec, len, unit_vec, closing_vel =
        segment_geometry(src_pos, dst_pos, src_vel, dst_vel)
    spring_vel = closing_vel + rest_len_rate
    spring = nonlinear ?
        segment_nonlinear_force(len, rest_length, spring_vel, unit_stiffness,
                                unit_damping) :
        segment_spring_force(len, rest_length, spring_vel, unit_stiffness, unit_damping,
                             compression_frac, compression_damping_frac)
    spring_vec = spring .* unit_vec
    half_mass = segment_half_mass(rest_length, diameter, density)
    half_drag = zeros(Num, 3)
    if with_drag
        seg_pos_z = 0.5 * (src_pos[3] + dst_pos[3])
        rho = air_density(sam.am, seg_pos_z)
        seg_vel = 0.5 .* (src_vel .+ dst_vel)
        va = wind_source(seg_pos_z) .- seg_vel
        half_drag = 0.5 .*
            segment_perp_drag(va, unit_vec, rho, cd_tether, len * diameter)
    end
    return (; segment_vec, len, unit_vec, spring_vel, spring, spring_vec, half_mass,
            half_drag, force_on_src = spring_vec .+ half_drag,
            force_on_dst = .-spring_vec .+ half_drag)
end

"""
    ground_wind_vec(params)

Ground-level wind vector as symbolic parameters — `params.set.wind_vec`, with a tiny
x-axis fallback when it is exactly zero (avoids normalize-by-zero, matching
`scalar_eqs!`). Returns a length-3 `Vector{Num}`.
"""
function ground_wind_vec(params)
    raw = collect(params.set.wind_vec)
    near_zero = sum(abs2, raw) < 1e-20
    fallback = (1e-10, 0.0, 0.0)
    return [ifelse(near_zero, fallback[k], raw[k]) for k in 1:3]
end

"""Largest twist a surface may reach either way [rad]; beyond it the plate is folded."""
MAX_TWIST_ANGLE = deg2rad(90)

"""
    station_dynamics(; free_angle, twist_vel, aero_moment, node_moment, mass,
                           chord, damping, stiffness)

The hinged thin-plate twist degree of freedom.

Inertia about the hinged leading edge is `⅓·m·L²` with `L` the surface chord, the
angle is clamped to ±[`MAX_TWIST_ANGLE`](@ref), and the driving moment is the wing
aero's plus the one its points deliver, restrained by the surface's own stiffness and
damping.

Returns `(; inertia, angle, twist_acc, twist_vel_rate)`, where `twist_acc` is the
unrestrained angular acceleration and `twist_vel_rate` the full right-hand side.
"""
function station_dynamics(; free_angle, twist_vel, aero_moment, node_moment,
                                mass, chord, damping, stiffness)
    inertia = 1 / 3 * mass * smooth_norm(collect(chord))^2
    angle = clamp(free_angle, -MAX_TWIST_ANGLE, MAX_TWIST_ANGLE)
    twist_acc = (aero_moment + node_moment) / inertia
    return (; inertia, angle, twist_acc,
            twist_vel_rate = twist_acc - damping * twist_vel -
                             stiffness * angle / inertia)
end

"""
    wing_scalar_kinematics(; rel_pos, e_x, R_t_to_w, R_v_to_w, R_b_to_w, vel, acc,
                           omega_b, alpha_b, va_b, twist_offset)

The derived scalar kinematics of one wing.

`rel_pos` is the wing origin relative to its transform base point, so the spherical
angles are centred there rather than on the world origin. The frames come in already
built ([`calc_R_v_to_w`](@ref), KiteGeometry's `calc_R_t_to_w`) so a caller may pass
bound variables instead of expressions. `twist_offset` is added to the angle of
attack, carrying the mid-span twist of a wing that has stations.

Returns `(; heading, turn_rate, turn_acc, distance, distance_vel, distance_acc,
elevation, elevation_vel, elevation_acc, azimuth, azimuth_vel, azimuth_acc, course,
angle_of_attack)`. `heading` is the direction of the nose, `-e_x`, and `course` that of
`vel`, both [rad]: zero towards zenith and positive to the right as seen from the ground
station. `turn_rate`/`turn_acc` are the wing's spin and spin rate on the view axes
`R_v_to_w`.
"""
function wing_scalar_kinematics(; rel_pos, e_x, R_t_to_w, R_v_to_w, R_b_to_w, vel,
                                acc, omega_b, alpha_b, va_b, twist_offset)
    ground_radius = smooth_norm([rel_pos[1], rel_pos[2]])
    distance = smooth_norm(rel_pos)
    return (;
        heading = atan(e_x ⋅ R_t_to_w[:, 2], e_x ⋅ R_t_to_w[:, 1]),
        turn_rate = R_v_to_w' * (R_b_to_w * omega_b),
        turn_acc = R_v_to_w' * (R_b_to_w * alpha_b),
        distance,
        distance_vel = vel ⋅ R_t_to_w[:, 3],
        distance_acc = acc ⋅ R_t_to_w[:, 3],
        elevation = KiteUtils.calc_elevation(rel_pos),
        elevation_vel = dot(vel, -R_t_to_w[:, 1]) / distance,
        elevation_acc = dot(acc, -R_t_to_w[:, 1]) / distance,
        azimuth = KiteUtils.azimuth_east(rel_pos),
        azimuth_vel = dot(vel, R_t_to_w[:, 2]) / ground_radius,
        azimuth_acc = dot(acc, R_t_to_w[:, 2]) / ground_radius,
        course = atan(vel ⋅ -R_t_to_w[:, 2], vel ⋅ -R_t_to_w[:, 1]),
        angle_of_attack = calc_angle_of_attack(va_b) + twist_offset)
end

"""
    mid_span_twist(twist, station_idxs)

The twist at the middle of a wing's span [rad]: its middle station's, or the mean of the
two middle ones, and zero for a wing with no station. `twist(i)` is station `i`'s twist.
"""
function mid_span_twist(twist, station_idxs)
    isempty(station_idxs) && return 0.0
    n_stations = length(station_idxs)
    return 0.5 * twist(station_idxs[(n_stations + 1) ÷ 2]) +
           0.5 * twist(station_idxs[n_stations ÷ 2 + 1])
end

"""
    TubeFormulation

How a tube's forces follow from its rigidities: [`ForceLaws`](@ref) or
[`StrainEnergy`](@ref), the type parameter of [`TimoshenkoTubeModel`](@ref) and
[`ElasticTubeModel`](@ref).
"""
abstract type TubeFormulation end

"""
    ForceLaws <: TubeFormulation

Tube forces and moments from force laws: each rigidity times its deformation, in
small rotations. The default, and the formulation of the row models `timoshenko` and
`elastic`.
"""
struct ForceLaws <: TubeFormulation end

"""
    StrainEnergy <: TubeFormulation

Tube forces and moments as minus the gradient of the tube's strain energy, at finite
rotations, as in awegroup/Billow. The formulation of the row models
`timoshenko_energy` and `elastic_energy`.
"""
struct StrainEnergy <: TubeFormulation end

"""
    timoshenko_local_wrench(rigidities, L0, kshear, δ, θ_a, θ_b)

Consistent Timoshenko end wrench `(F_a, M_a, F_b, M_b)` in element-frame
coordinates for one set of generalized deformations. `rigidities` is
`(EA, GAy, GAz, GJ, EIy, EIz)`, already evaluated at the current strain. Linear in
`(δ, θ_a, θ_b)`, so passing β times the deformation *rates* yields the Rayleigh
stiffness-proportional damping wrench from the same assembly.
"""
function timoshenko_local_wrench(rigidities, L0, kshear, δ, θ_a, θ_b)
    EA_eff, GAy_eff, GAz_eff, GJ_eff, EIy_eff, EIz_eff = rigidities
    Φy = 12 * EIy_eff / (kshear * GAy_eff * L0^2)
    Φz = 12 * EIz_eff / (kshear * GAz_eff * L0^2)
    by = EIy_eff / (L0 * (1 + Φy))
    bz = EIz_eff / (L0 * (1 + Φz))
    shy = 6 * EIy_eff / (L0^2 * (1 + Φy))
    shz = 6 * EIz_eff / (L0^2 * (1 + Φz))
    Mt = GJ_eff / L0
    f_axial = EA_eff * δ / L0
    F_a = [f_axial, -shz * (θ_a[3] + θ_b[3]), shy * (θ_a[2] + θ_b[2])]
    M_a = [-Mt * (θ_a[1] - θ_b[1]),
           -by * ((4 + Φy) * θ_a[2] + (2 - Φy) * θ_b[2]),
           -bz * ((4 + Φz) * θ_a[3] + (2 - Φz) * θ_b[3])]
    F_b = [-f_axial, shz * (θ_a[3] + θ_b[3]), -shy * (θ_a[2] + θ_b[2])]
    M_b = [-Mt * (θ_b[1] - θ_a[1]),
           -by * ((2 - Φy) * θ_a[2] + (4 + Φy) * θ_b[2]),
           -bz * ((2 - Φz) * θ_a[3] + (4 + Φz) * θ_b[3])]
    return (F_a, M_a, F_b, M_b)
end

"""
    rotation_vector(D) -> Vector

Rotation vector `vee((D − Dᵀ)/2)` of a near-identity rotation matrix `D`.
"""
rotation_vector(D) = [0.5 * (D[3, 2] - D[2, 3]), 0.5 * (D[1, 3] - D[3, 1]),
                      0.5 * (D[2, 1] - D[1, 2])]

"""
    rotation_vector_jacobian(D) -> Matrix

Change of [`rotation_vector`](@ref)`(D)` per spin `ψ` of `D` (`δD = ψ×·D`):
`½·(tr D·I − D)`.
"""
rotation_vector_jacobian(D) =
    0.5 .* ((D[1, 1] + D[2, 2] + D[3, 3]) .* Matrix(I, 3, 3) .- D)

"""
    cross_matrix(v) -> Matrix

The matrix `v×` with `cross_matrix(v) * w == v × w`.
"""
cross_matrix(v) = [0 -v[3] v[2]; v[3] 0 -v[1]; -v[2] v[1] 0]

"""
    node_misalignment(frame, R, R_rel0) -> Matrix

Rotation of a node of world rotation `R` away from its rest orientation `R_rel0` in an
element `frame` (columns `e1`, `e2`, `e3`): `frameᵀ·R·R_rel0ᵀ`, the identity at rest.
"""
node_misalignment(frame, R, R_rel0) = (frame' * R) * R_rel0'

"""
    timoshenko_node_rotations(tube, frame, R_a, R_b) -> (theta_a, theta_b)

Each node's [`rotation_vector`](@ref) relative to the element `frame` of a Timoshenko
tube whose run quantities are `tube`, for body rotations `R_a`, `R_b`.
"""
timoshenko_node_rotations(tube, frame, R_a, R_b) =
    (rotation_vector(node_misalignment(frame, R_a, collect(tube.R_a_rel0))),
     rotation_vector(node_misalignment(frame, R_b, collect(tube.R_b_rel0))))

"""
    timoshenko_strain_map(L0) -> Matrix

Linear map from a Timoshenko element's deformation `(len − L0, θ_a, θ_b)` to its strains
`(ε, κx, κy, κz, γy, γz)`: axial strain, twist rate and the two curvatures
`(θ_b − θ_a)/L0`, and the two mean chord-relative rotations `(θ_a + θ_b)/2`.
"""
timoshenko_strain_map(L0) = [
    1/L0 0 0 0 0 0 0
    0 -1/L0 0 0 1/L0 0 0
    0 0 -1/L0 0 0 1/L0 0
    0 0 0 -1/L0 0 0 1/L0
    0 0 0.5 0 0 0.5 0
    0 0 0 0.5 0 0 0.5]

"""
    mean_rotation_rigidity(L0, shear_coeff, EI, GA) -> Real

Rigidity per length of a Timoshenko element's mean chord-relative rotation: the bending
`12·EI/L0²` and the shear `k·GA` in series. With it the element energy is the exact
two-node Timoshenko stiffness.
"""
mean_rotation_rigidity(L0, shear_coeff, EI, GA) =
    1 / (L0^2 / (12 * EI) + 1 / (shear_coeff * GA))

"""
    small_strain_rigidity(rigidity) -> Real

A mode's rigidity at zero strain: the constant itself, or a callable rigidity at zero.
"""
small_strain_rigidity(rigidity::Real) = rigidity
small_strain_rigidity(rigidity) = rigidity(0.0)

"""
    timoshenko_strain_energy(tube, deformation) -> Real

Strain energy [J] of a Timoshenko tube whose run quantities are `tube` at
`deformation = (len − L0, θ_a, θ_b)`: `L0` times the [`strain_energy`](@ref) of each
strain of [`timoshenko_strain_map`](@ref), the mean rotations at their
[`mean_rotation_rigidity`](@ref). The element's restoring wrench is minus its gradient.
"""
function timoshenko_strain_energy(tube, deformation)
    L0 = tube.rest_length
    strains = timoshenko_strain_map(L0) * deformation
    GA = small_strain_rigidity(tube.GA)
    shear_y = mean_rotation_rigidity(L0, tube.shear_coeff,
                                     small_strain_rigidity(tube.EIy), GA)
    shear_z = mean_rotation_rigidity(L0, tube.shear_coeff,
                                     small_strain_rigidity(tube.EIz), GA)
    rigidities = (tube.EA, tube.GJ, tube.EIy, tube.EIz, shear_y, shear_z)
    return L0 * sum(strain_energy.(rigidities, strains))
end

"""
    timoshenko_kinematic_map(frame, len, y_a, D_a, D_b) -> Matrix

Jacobian (7×12) of a Timoshenko element's deformation `(len, θ_a, θ_b)` with respect to
its anchors' motion `(v_a, ω_a, v_b, ω_b)` (world). The element `frame` follows the chord
and body A's y-axis `y_a`; `D_a`, `D_b` are the nodes' [`node_misalignment`](@ref)s.
"""
function timoshenko_kinematic_map(frame, len, y_a, D_a, D_b)
    e1 = frame[:, 1]
    e2 = frame[:, 2]
    e3 = frame[:, 3]
    y_axial = y_a ⋅ e1
    y_transverse = sqrt(1 - y_axial^2)
    # Frame spin, element axes: chord_spin·(v_a − v_b) + roll_spin·ω_a.
    chord_spin = [(y_axial / y_transverse) .* e3'; e3'; -e2'] ./ len
    roll_spin = [(y_a × e3)' ./ y_transverse; zeros(2, 3)]
    blank = zeros(3, 3)
    node_a = rotation_vector_jacobian(D_a) *
             [-chord_spin (frame' .- roll_spin) chord_spin blank]
    node_b = rotation_vector_jacobian(D_b) *
             [-chord_spin -roll_spin chord_spin frame']
    return [-e1' zeros(1, 3) e1' zeros(1, 3); node_a; node_b]
end

"""
    timoshenko_generalized_forces(rigidities, L0, deformation) -> Vector

Gradient of the Timoshenko element energy with respect to `deformation = (len − L0,
θ_a, θ_b)` for the six `rigidities` of the strains of [`timoshenko_strain_map`](@ref),
held at their current values. Linear in `deformation`, so β times the deformation rates
gives the Rayleigh damping forces.
"""
function timoshenko_generalized_forces(rigidities, L0, deformation)
    strain_map = timoshenko_strain_map(L0)
    return L0 .* (strain_map' * (rigidities .* (strain_map * deformation)))
end

"""
    timoshenko_nodal_wrench(formulation, tube_idx, params, frame, len, R_a, R_b, theta_a,
                            theta_b, node_velocity) -> Vector

Restoring wrench `(force_a, moment_a, force_b, moment_b)` (world, at the anchors) of
Timoshenko tube `tube_idx` of the run `params` reads, in its [`TubeFormulation`](@ref).
[`ForceLaws`](@ref): the [`timoshenko_local_wrench`](@ref) at the rigidities of the
current strains, plus Rayleigh damping at the deformation rates. [`StrainEnergy`](@ref):
minus the gradient of [`timoshenko_strain_energy`](@ref), plus Rayleigh damping β times
its generalized forces at the deformation rates. `node_velocity` stacks the anchors'
`(v_a, ω_a, v_b, ω_b)`.
"""
function timoshenko_nodal_wrench(::ForceLaws, tube_idx, params, frame, len, R_a, R_b,
                                 theta_a, theta_b, node_velocity)
    tube = params.tubes[tube_idx]
    L0 = tube.rest_length
    δ = len - L0
    ε, κx, κy, κz, γy, γz = timoshenko_strain_map(L0) * [δ; theta_a; theta_b]
    rigidities = (timoshenko_rigidity(tube_idx, params, :EA, ε),
                  timoshenko_rigidity(tube_idx, params, :GA, γy),
                  timoshenko_rigidity(tube_idx, params, :GA, γz),
                  timoshenko_rigidity(tube_idx, params, :GJ, κx),
                  timoshenko_rigidity(tube_idx, params, :EIy, κy),
                  timoshenko_rigidity(tube_idx, params, :EIz, κz))
    velocity_a, spin_a = node_velocity[1:3], node_velocity[4:6]
    velocity_b, spin_b = node_velocity[7:9], node_velocity[10:12]
    Δv = velocity_b .- velocity_a
    axis = frame[:, 1]
    # Element-frame spin: roll follows node A, tilt is the chord's own rotation
    # rate. Subtracting it leaves deformation rate only, so rigid motion is mute.
    frame_spin = (axis ⋅ spin_a) .* axis .+ (axis × Δv) ./ len
    beta = tube.damping
    stiff = timoshenko_local_wrench(rigidities, L0, tube.shear_coeff, δ, theta_a, theta_b)
    damp = timoshenko_local_wrench(rigidities, L0, tube.shear_coeff, beta * (Δv ⋅ axis),
        beta .* (frame' * (spin_a .- frame_spin)),
        beta .* (frame' * (spin_b .- frame_spin)))
    return reduce(vcat, [frame * (stiff[i] .+ damp[i]) for i in 1:4])
end

function timoshenko_nodal_wrench(::StrainEnergy, tube_idx, params, frame, len, R_a, R_b,
                                 theta_a, theta_b, node_velocity)
    tube = params.tubes[tube_idx]
    L0 = tube.rest_length
    kinematic_map = timoshenko_kinematic_map(frame, len, R_a[:, 2],
        node_misalignment(frame, R_a, collect(tube.R_a_rel0)),
        node_misalignment(frame, R_b, collect(tube.R_b_rel0)))
    deformation = [len - L0; theta_a; theta_b]
    ε, κx, κy, κz = timoshenko_strain_map(L0) * deformation
    GA = timoshenko_rigidity(tube_idx, params, :GA, 0.0)
    shear_coeff = tube.shear_coeff
    rigidities = [timoshenko_rigidity(tube_idx, params, :EA, ε),
        timoshenko_rigidity(tube_idx, params, :GJ, κx),
        timoshenko_rigidity(tube_idx, params, :EIy, κy),
        timoshenko_rigidity(tube_idx, params, :EIz, κz),
        mean_rotation_rigidity(L0, shear_coeff,
                               timoshenko_rigidity(tube_idx, params, :EIy, 0.0), GA),
        mean_rotation_rigidity(L0, shear_coeff,
                               timoshenko_rigidity(tube_idx, params, :EIz, 0.0), GA)]
    rates = kinematic_map * node_velocity
    generalized = timoshenko_generalized_forces(rigidities, L0,
        deformation .+ tube.damping .* rates)
    return -(kinematic_map' * generalized)
end

"""
    timoshenko_element_wrench(tube_idx, params; frame, theta_a, theta_b, force_a, force_b,
        moment_a, moment_b, pos_a, R_a, com_a, com_vel_a, omega_a_w,
        pos_b, R_b, com_b, com_vel_b, omega_b_w)

Corotational Timoshenko element wrench ([`timoshenko_nodal_wrench`](@ref)) of tube
`tube_idx` in its [`TubeFormulation`](@ref), from the two nodes' world poses (`pos`,
`R_b_to_w`, `com`, `com_vel`, world spin `omega_w`). Returns
`(tear_eqs, force_on_a, moment_on_a, force_on_b, moment_on_b)`, the wrench on each node
transported to its COM. `frame`/`theta_a`/`theta_b`/`force_a`/`force_b`/`moment_a`/
`moment_b` are caller-supplied **torn** variables, array slices or standalone ones, so
the reused frame/force subtrees are not re-embedded; `tear_eqs` binds them.
"""
function timoshenko_element_wrench(tube_idx, params;
        frame, theta_a, theta_b, force_a, force_b, moment_a, moment_b,
        pos_a, R_a, com_a, com_vel_a, omega_a_w,
        pos_b, R_b, com_b, com_vel_b, omega_b_w)
    tp = params.tubes[tube_idx]
    Ra = collect(R_a)
    Rb = collect(R_b)
    x_a = collect(pos_a) .+ Ra * collect(tp.anchor_a_b)
    x_b = collect(pos_b) .+ Rb * collect(tp.anchor_b_b)
    frame_expr, len = element_frame_matrix(x_a, x_b, Ra)
    θ_a_expr, θ_b_expr = timoshenko_node_rotations(tp, collect(frame), Ra, Rb)
    ω_a_w = collect(omega_a_w)
    ω_b_w = collect(omega_b_w)
    vel_a = collect(com_vel_a) .+ (ω_a_w × (x_a .- collect(com_a)))
    vel_b = collect(com_vel_b) .+ (ω_b_w × (x_b .- collect(com_b)))
    wrench = timoshenko_nodal_wrench(tube_formulation(params.sam, tube_idx), tube_idx,
        params, collect(frame), len, Ra, Rb, collect(theta_a), collect(theta_b),
        [vel_a; ω_a_w; vel_b; ω_b_w])
    tear_eqs = [
        vec(collect(frame)) ~ vec(frame_expr)
        collect(theta_a) ~ θ_a_expr
        collect(theta_b) ~ θ_b_expr
        collect(force_a) ~ wrench[1:3]
        collect(moment_a) ~ wrench[4:6]
        collect(force_b) ~ wrench[7:9]
        collect(moment_b) ~ wrench[10:12]
    ]
    force_on_a = collect(force_a)
    force_on_b = collect(force_b)
    moment_on_a = (x_a .- collect(com_a)) × force_on_a .+ collect(moment_a)
    moment_on_b = (x_b .- collect(com_b)) × force_on_b .+ collect(moment_b)
    return (; tear_eqs, force_on_a, moment_on_a, force_on_b, moment_on_b)
end

"""
    elastic_tube_deformation(tube, x_a, R_a, x_b, R_b) -> (offset, rotation)

Deformation of an elastic tube whose run quantities are `tube` and whose anchors sit at
`x_a`, `x_b` on bodies of rotation `R_a`, `R_b`: the anchor offset from its rest value in
body A's frame, and the [`rotation_vector`](@ref) of the relative rotation from its rest
value.
"""
elastic_tube_deformation(tube, x_a, R_a, x_b, R_b) =
    (R_a' * (x_b .- x_a) .- collect(tube.rest_offset_a),
     rotation_vector(collect(tube.R_rel0)' * (R_a' * R_b)))

"""
    elastic_tube_strain_energy(tube, deformation) -> Real

Strain energy [J] of an elastic tube whose run quantities are `tube`, with constant
stiffnesses, at
`deformation = (offset, rotation)` ([`elastic_tube_deformation`](@ref)): the
[`strain_energy`](@ref) of each of its six springs. The tube's restoring wrench is minus
its gradient.
"""
function elastic_tube_strain_energy(tube, deformation)
    stiffnesses = (tube.stiffness_axial, tube.stiffness_shear, tube.stiffness_shear,
                   tube.stiffness_torsion, tube.stiffness_bending,
                   tube.stiffness_bending)
    return sum(strain_energy.(stiffnesses, deformation))
end

"""
    elastic_tube_kinematic_map(R_a, R_rel0, R_b, chord) -> Matrix

Jacobian (6×12) of an elastic tube's deformation (anchor offset in body A's
frame, rotation vector) with respect to its anchors' motion `(v_a, ω_a, v_b, ω_b)`
(world), for the anchor-to-anchor `chord` and the rest relative rotation `R_rel0`.
"""
function elastic_tube_kinematic_map(R_a, R_rel0, R_b, chord)
    to_rest = R_rel0' * R_a'
    spin = rotation_vector_jacobian(to_rest * R_b) * to_rest
    blank = zeros(3, 3)
    return [-R_a' (R_a' * cross_matrix(chord)) R_a' blank
            blank -spin blank spin]
end

"""
    elastic_tube_generalized_forces(tube_idx, params, deformation, rates) -> Vector

Restoring force or moment of each of the six springs of elastic tube `tube_idx` of the
run `params` reads, axial, two shear, torsion and two bending, at `deformation`, plus
its Rayleigh damping at the deformation `rates`.
"""
function elastic_tube_generalized_forces(tube_idx, params, deformation, rates)
    beta = params.tubes[tube_idx].damping
    return [tube_stiffness_term(tube_idx, params, kind, deformation[i]) +
            tube_rayleigh_term(tube_idx, params, kind, deformation[i], rates[i], beta)
            for (i, kind) in enumerate((1, 2, 2, 3, 4, 4))]
end

"""
    elastic_tube_wrench_on_b(formulation, tube_idx, params, x_a, R_a, x_b, R_b,
                             anchor_velocity) -> Vector

Restoring `(force, torque)` (world) on body B of elastic tube `tube_idx` of the run
`params` reads, whose anchors sit at `x_a`, `x_b` on bodies of rotation `R_a`, `R_b`, in
its [`TubeFormulation`](@ref). [`ForceLaws`](@ref): each spring's
[`elastic_tube_generalized_forces`](@ref) along body A's axes for the offset and the
rest-rotated axes `R_a·R_rel0` for the rotation, in small rotations.
[`StrainEnergy`](@ref): minus the gradient of [`elastic_tube_strain_energy`](@ref), plus
Rayleigh damping. `anchor_velocity` stacks the anchors' `(v_a, ω_a, v_b, ω_b)`.
"""
function elastic_tube_wrench_on_b(::ForceLaws, tube_idx, params, x_a, R_a, x_b, R_b,
                                  anchor_velocity)
    tube = params.tubes[tube_idx]
    offset, rotation = elastic_tube_deformation(tube, x_a, R_a, x_b, R_b)
    velocity_a, spin_a = anchor_velocity[1:3], anchor_velocity[4:6]
    velocity_b, spin_b = anchor_velocity[7:9], anchor_velocity[10:12]
    rest_axes = R_a * collect(tube.R_rel0)
    # Corotational rate of the offset: subtracting body A's spin keeps a rigid rotation
    # of the pair from registering as a relative anchor velocity.
    offset_rate = R_a' * ((velocity_b .- velocity_a) .- (spin_a × (x_b .- x_a)))
    generalized = elastic_tube_generalized_forces(tube_idx, params, [offset; rotation],
        [offset_rate; rest_axes' * (spin_b .- spin_a)])
    return -[R_a * generalized[1:3]; rest_axes * generalized[4:6]]
end

function elastic_tube_wrench_on_b(::StrainEnergy, tube_idx, params, x_a, R_a, x_b, R_b,
                                  anchor_velocity)
    tube = params.tubes[tube_idx]
    kinematic_map = elastic_tube_kinematic_map(R_a, collect(tube.R_rel0), R_b, x_b .- x_a)
    generalized = elastic_tube_generalized_forces(tube_idx, params,
        vcat(elastic_tube_deformation(tube, x_a, R_a, x_b, R_b)...),
        kinematic_map * anchor_velocity)
    return -(kinematic_map[:, 7:12]' * generalized)
end

"""
    elastic_tube_wrench(tube_idx, params; force_w, torque_w, pos_a, R_a, com_a,
        com_vel_a, omega_a_w, pos_b, R_b, com_b, com_vel_b, omega_b_w)

Lumped 6-DOF restoring wrench of elastic tube `tube_idx` ([`ElasticTubeModel`](@ref)) of
the run `params` reads, in its [`TubeFormulation`](@ref)
([`elastic_tube_wrench_on_b`](@ref)). Returns
`(tear_eqs, force_on_a, moment_on_a, force_on_b, moment_on_b)`, the equal-and-opposite
wrench transported to each COM. `force_w`/`torque_w` are the caller's **torn** world
wrench on body B, array slices or standalone ones as the caller binds them.
"""
function elastic_tube_wrench(tube_idx, params; force_w, torque_w,
        pos_a, R_a, com_a, com_vel_a, omega_a_w,
        pos_b, R_b, com_b, com_vel_b, omega_b_w)
    tp = params.tubes[tube_idx]
    Ra = collect(R_a)
    Rb = collect(R_b)
    ca = collect(com_a)
    cb = collect(com_b)
    pos_anchor_a = collect(pos_a) .+ Ra * collect(tp.anchor_a_b)
    pos_anchor_b = collect(pos_b) .+ Rb * collect(tp.anchor_b_b)
    chord = pos_anchor_b .- pos_anchor_a
    ω_a_w = collect(omega_a_w)
    ω_b_w = collect(omega_b_w)
    vel_anchor_a = collect(com_vel_a) .+ (ω_a_w × (pos_anchor_a .- ca))
    vel_anchor_b = collect(com_vel_b) .+ (ω_b_w × (pos_anchor_b .- cb))
    wrench_b = elastic_tube_wrench_on_b(tube_formulation(params.sam, tube_idx), tube_idx,
        params, pos_anchor_a, Ra, pos_anchor_b, Rb,
        [vel_anchor_a; ω_a_w; vel_anchor_b; ω_b_w])
    tear_eqs = [collect(force_w) ~ wrench_b[1:3]; collect(torque_w) ~ wrench_b[4:6]]
    force_on_b = collect(force_w)
    torque_on_b = collect(torque_w)
    force_on_a = .-force_on_b
    # The massless element spans the anchor offset, so body A also carries the
    # transport couple of the transmitted force; without it the pair is a net torque.
    moment_on_a = (pos_anchor_a .- ca) × force_on_a .- torque_on_b .- chord × force_on_b
    moment_on_b = (pos_anchor_b .- cb) × force_on_b .+ torque_on_b
    return (; tear_eqs, force_on_a, moment_on_a, force_on_b, moment_on_b)
end

"""
    beam_hermite_ride_expressions(tube_idx, params, point_idx; pos_a, R_a, com_a,
        com_vel_a, omega_a_w, pos_b, R_b, com_b, com_vel_b, omega_b_w)

Kinematics of a point riding the corotational cubic-Hermite centerline of tube `tube_idx` of
the run `params` reads at the point's `beam_frac`. From the two end bodies' world poses it
builds the element frame, the two nodes' chord-relative rotations, the transverse Hermite
deflection (+ a frame-carried `beam_offset_b`) and returns `(pos_point, vel_point, sfrac,
ride_velocity)` — the ride position, its rigid-blend velocity, the axial fraction that
splits any force at the point onto the two end bodies (`(1−sfrac)` to A, `sfrac` to B), and
`ride_velocity(p)`: the rigid-blend velocity as a function of a (possibly **torn**) ride
position `p`, so a backend can tear `pos_point` first and avoid re-embedding the heavy
element-frame subtree in the velocity.
"""
function beam_hermite_ride_expressions(tube_idx, params, point_idx;
        pos_a, R_a, com_a, com_vel_a, omega_a_w,
        pos_b, R_b, com_b, com_vel_b, omega_b_w,
        frame = nothing, theta_a = nothing, theta_b = nothing)
    tp = params.tubes[tube_idx]
    Ra = collect(R_a)
    Rb = collect(R_b)
    x_a = collect(pos_a) .+ Ra * collect(tp.anchor_a_b)
    x_b = collect(pos_b) .+ Rb * collect(tp.anchor_b_b)
    frame_expr, beam_len = element_frame_matrix(x_a, x_b, Ra)
    element_frame = frame === nothing ? frame_expr : collect(frame)
    θ_a_expr, θ_b_expr = timoshenko_node_rotations(tp, element_frame, Ra, Rb)
    θ_a = theta_a === nothing ? θ_a_expr : collect(theta_a)
    θ_b = theta_b === nothing ? θ_b_expr : collect(theta_b)
    sfrac = params.points[point_idx].beam_frac
    ec1 = element_frame[:, 1]
    ec2 = element_frame[:, 2]
    ec3 = element_frame[:, 3]
    N2 = beam_len * (sfrac - 2sfrac^2 + sfrac^3)
    N4 = beam_len * (-sfrac^2 + sfrac^3)
    v_defl = N2 * θ_a[3] + N4 * θ_b[3]
    w_defl = -(N2 * θ_a[2] + N4 * θ_b[2])
    x_center = x_a .+ (sfrac * beam_len) .* ec1 .+ v_defl .* ec2 .+ w_defl .* ec3
    pos_point = x_center .+ element_frame * collect(params.points[point_idx].beam_offset_b)
    ω_a_w = collect(omega_a_w)
    ω_b_w = collect(omega_b_w)
    cvel_a = collect(com_vel_a)
    cvel_b = collect(com_vel_b)
    ca = collect(com_a)
    cb = collect(com_b)
    ride_velocity(p) = (1 - sfrac) .* (cvel_a .+ (ω_a_w × (collect(p) .- ca))) .+
        sfrac .* (cvel_b .+ (ω_b_w × (collect(p) .- cb)))
    tear_eqs = Equation[]
    if frame !== nothing
        append!(tear_eqs, vec(collect(frame)) .~ vec(frame_expr))
        append!(tear_eqs, collect(theta_a) .~ θ_a_expr)
        append!(tear_eqs, collect(theta_b) .~ θ_b_expr)
    end
    return (; pos_point, vel_point = ride_velocity(pos_point), sfrac,
            ride_velocity, tear_eqs)
end

"""
    rigid_body_pose_expressions(force_w, moment_w, inertia_p, mass, R_b_to_p,
                                apparent_mass,
                                com_offset_b, com_w, com_vel, Q_p_to_w, ω_p;
                                ω_kinematic, d_ω_p, d_com_w, d_com_vel)

Pure 6-DOF rigid-body derivative and body-frame output expressions (principal
frame). Given the world-frame load at / about the COM
(`force_w`, `moment_w`) and the principal state (`com_w`, `com_vel`, `Q_p_to_w`,
`ω_p` as length-3/4 `Num` vectors), returns a named tuple of expressions: the state
derivatives `d_com_w`/`d_com_vel`/`d_Q`/`d_ω`, the Euler angular accel `α_p`, the
quaternion rate `Q_p_vel`, the COM accel `com_acc`, the principal moment `moment_p`,
and the body-frame outputs `R_p_to_w`, `R_b_to_w`, `pos_w`, `vel_w`, `acc_w`, `ω_b`,
`α_b`, `Q_b_to_w`. The optional integration overrides (`ω_kinematic`, `d_ω_p`,
`d_com_w`, `d_com_vel`) reproduce `fix_sphere`/`STATIC`; left `nothing` the body
integrates freely. `apparent_mass` is the air the body accelerates, its own and what its
wing entrains ([`apply_apparent_mass!`](@ref)): it resists acceleration but has no weight,
so it divides the net force without entering the gravity the caller put into `force_w`.
"""
function rigid_body_pose_expressions(force_w, moment_w, inertia_p, mass, R_b_to_p,
                                     apparent_mass,
                                     com_offset_b, com_w, com_vel, Q_p_to_w, ω_p;
                                     ω_kinematic = nothing, d_ω_p = nothing,
                                     d_com_w = nothing, d_com_vel = nothing)
    skew4(ω) = [
        0 -ω[1] -ω[2] -ω[3]
        ω[1] 0 ω[3] -ω[2]
        ω[2] -ω[3] 0 ω[1]
        ω[3] ω[2] -ω[1] 0
    ]
    quaternion = collect(Q_p_to_w)
    ω = collect(ω_p)
    com = collect(com_w)
    com_velocity = collect(com_vel)
    R_body_to_principal = collect(R_b_to_p)
    com_off = collect(com_offset_b)
    inertia = collect(inertia_p)

    ω_kin = ω_kinematic === nothing ? ω : collect(ω_kinematic)
    quat_norm_gain = 10.0
    quat_norm_error = 1 - sum(quaternion[j]^2 for j in 1:4)
    Q_p_vel = [0.5 * sum(skew4(ω_kin)[i, j] * quaternion[j] for j in 1:4) +
               quat_norm_gain * quat_norm_error * quaternion[i] for i in 1:4]

    R_p_to_w = quaternion_to_rotation_matrix(quaternion)
    moment_p = R_p_to_w' * collect(moment_w)
    α_p = [
        (moment_p[1] + (inertia[2] - inertia[3]) * ω[2] * ω[3]) / inertia[1],
        (moment_p[2] + (inertia[3] - inertia[1]) * ω[3] * ω[1]) / inertia[2],
        (moment_p[3] + (inertia[1] - inertia[2]) * ω[1] * ω[2]) / inertia[3],
    ]
    com_acc = collect(force_w) ./ (mass + apparent_mass)

    R_b_to_w = R_p_to_w * R_body_to_principal
    arm_w = -(R_b_to_w * com_off)
    ω_w = R_p_to_w * ω
    pos_w = com .+ arm_w
    vel_w = com_velocity .+ (ω_w × arm_w)
    acc_w = com_acc .+ ((R_p_to_w * α_p) × arm_w) .+ (ω_w × (ω_w × arm_w))
    ω_b = R_body_to_principal' * ω
    α_b = R_body_to_principal' * α_p
    Q_b_to_w = rotation_matrix_to_quaternion(R_b_to_w)

    return (;
        d_com_w = d_com_w === nothing ? com_velocity : collect(d_com_w),
        d_com_vel = d_com_vel === nothing ? com_acc : collect(d_com_vel),
        d_Q = Q_p_vel,
        d_ω = d_ω_p === nothing ? α_p : collect(d_ω_p),
        α_p, Q_p_vel, com_acc, moment_p,
        R_p_to_w, R_b_to_w, pos_w, vel_w, acc_w, ω_b, α_b, Q_b_to_w)
end

"""
    pulley_len_rate(pulley, pulley_vel)

The rate the rope split travels at: `pulley_vel`, or zero while the pulley is
braked. Both the split's own kinematic equation and the `rest_len_rate` its two
segments feed to [`segment_load_terms`](@ref) read it here, so the rest length a
damper sees moving is exactly the one the split integrates.
"""
pulley_len_rate(pulley, pulley_vel) =
    ifelse(pulley.brake > 0.5, zero(pulley_vel), pulley_vel)

"""
    pulley_split_eqs(pulley_len, pulley_vel, tension_in, line_tension, pulley_mass,
                     pulley, pulley_len_out=nothing)

The rope-split dynamics of a pulley: `D(pulley_len)=pulley_vel`,
`D(pulley_vel)=(tension_in − [`pulley_friction_force`](@ref))/pulley_mass` (the
aggregated `tension_in` being `spring[seg1] − spring[seg2]` and `line_tension`
their mean). A braked pulley holds both derivatives at zero, freezing the split
where it is. Given a `pulley_len_out` variable, `pulley_len` is also exposed
through it so the incident segments read it as their `l0`; the monolith reads the
split state directly and passes none. Used by [`PulleyParticle`](@ref) and
[`pulley_eqs!`](@ref).
"""
function pulley_split_eqs(pulley_len, pulley_vel, tension_in, line_tension,
                          pulley_mass, pulley, pulley_len_out = nothing)
    braked = pulley.brake > 0.5
    accel = (tension_in -
             pulley_friction_force(pulley, pulley_vel, line_tension)) / pulley_mass
    eqs = [
        D(pulley_len) ~ pulley_len_rate(pulley, pulley_vel);
        D(pulley_vel) ~ ifelse(braked, zero(accel), accel);
    ]
    isnothing(pulley_len_out) || push!(eqs, pulley_len_out ~ pulley_len)
    return eqs
end

"""
    pulley_friction_force(pulley, vel, line_tension)

The friction force opposing rope travel `vel` over `pulley` (a `params.pulleys[idx]`
view): `(1 − efficiency) · line_tension`, carrying the sign of the motion through
[`smooth_sign`](@ref) over `friction_epsilon`. Both backends read the fields through
here, so the pulley's friction lives in one place.

`line_tension` is the mean of the two leg tensions, so with both legs equally loaded
this is the `efficiency` definition `T_out = efficiency · T_in` exactly. A slack
pulley is frictionless, and has no tension driving its split either.

`damping · vel` is added on top: not a sheave property, defaults to zero, there to
settle a ringing rope split while debugging.
"""
pulley_friction_force(pulley, vel, line_tension) =
    smooth_sign(vel, pulley.friction_epsilon) *
    (1 - pulley.efficiency) * line_tension + pulley.damping * vel

"""
    wing_frame_columns(zp1, zp2, yp1, yp2; torn_frame=nothing)

The particle-wing body→world rotation columns fitted from the four structural ref
points: `z = normalize(zp2−zp1)`, `x = normalize(normalize(yp2−yp1) × z)`,
`y = z × x`. Returns `(xaxis, yaxis, zaxis)`, each a 3-vector (the columns of
`R_b_to_w`).

A caller that binds each column to its own equation passes the declared 3×3
rotation variable as `torn_frame`; the `x` and `y` expressions then read its `z`
and `x` columns instead of re-embedding those subtrees.
"""
function wing_frame_columns(zp1, zp2, yp1, yp2; torn_frame=nothing)
    zaxis = smooth_normalize(zp2 .- zp1)
    frame = isnothing(torn_frame) ? nothing : collect(torn_frame)
    zref = isnothing(frame) ? zaxis : frame[:, 3]
    xaxis = smooth_normalize(smooth_normalize(yp2 .- yp1) × zref)
    xref = isnothing(frame) ? xaxis : frame[:, 1]
    yaxis = zref × xref
    return xaxis, yaxis, zaxis
end

"""
    wing_frame_rates(zp1, zp2, yp1, yp2, rates, axes)

Time derivatives of the [`wing_frame_columns`](@ref) axes from the reference
points' velocities `rates = (vz1, vz2, vy1, vy2)`. Differentiating the
construction here keeps the frame's angular velocity an observable of `pos`/`vel`,
rather than forcing MTK to differentiate the frame's algebraic equations.
"""
function wing_frame_rates(zp1, zp2, yp1, yp2, rates, axes)
    vz1, vz2, vy1, vy2 = rates
    xaxis, _, zaxis = axes
    z_vec = zp2 .- zp1
    z_rate = unit_vector_rate(z_vec, vz2 .- vz1, zaxis)
    span_vec = yp2 .- yp1
    span_unit = collect(smooth_normalize(span_vec))
    span_rate = unit_vector_rate(span_vec, vy2 .- vy1, span_unit)
    cross_vec = span_unit × zaxis
    cross_rate = span_rate × zaxis .+ span_unit × z_rate
    x_rate = unit_vector_rate(cross_vec, cross_rate, xaxis)
    return x_rate, z_rate × xaxis .+ zaxis × x_rate, z_rate
end

"""
    fitted_frame_omega(zp1, zp2, yp1, yp2, rates, axes)

Body-frame angular velocity [rad/s] of a fitted wing's frame `axes = (x, y, z)`, built
from its reference points by [`wing_frame_columns`](@ref), given the reference points'
velocities `rates = (vz1, vz2, vy1, vy2)`.
"""
fitted_frame_omega(zp1, zp2, yp1, yp2, rates, axes) =
    body_frame_omega(axes, wing_frame_rates(zp1, zp2, yp1, yp2, rates, axes))

"""
    unit_vector_rate(vec, rate, unit)

`d/dt (vec/|vec|)` given `vec`, its rate and its unit vector: the component of
`rate` perpendicular to `unit`, over `|vec|`.
"""
unit_vector_rate(vec, rate, unit) =
    (collect(rate) .- unit .* (unit ⋅ rate)) ./ smooth_norm(vec)

"""
    body_frame_omega(axes, rates)

Body-frame angular velocity `vee(Rᵀ·Ṙ) = [z·ẏ, x·ż, y·ẋ]` of a frame from its
axes and their rates, antisymmetrised so a non-orthonormal drift cannot bias it.
"""
function body_frame_omega(axes, rates)
    xaxis, yaxis, zaxis = axes
    x_rate, y_rate, z_rate = rates
    return [0.5 * (zaxis ⋅ y_rate - yaxis ⋅ z_rate),
            0.5 * (xaxis ⋅ z_rate - zaxis ⋅ x_rate),
            0.5 * (yaxis ⋅ x_rate - xaxis ⋅ y_rate)]
end

# ==================== component `System`s ==================== #
# One per component type; the `KernelBackend` compiles a kernel from each and
# instances it per component. Everything above is the physics they share.

"""
    point_variables()

The variables a point component may declare, as a named tuple: its world `pos`/`vel`
outputs, the summed `force_in`/`mass_in` of its incident segments, their `drag_in`
share, and the observed `total_drag`, `wind_vec` and `net_force`. Each component
lists only the ones it uses — a static point has no `net_force`, carrying no force
input to build one from.
"""
function point_variables()
    vars = @variables begin
        pos(t)[1:3], [output = true]
        vel(t)[1:3], [output = true]
        force_in(t)[1:3], [input = true]
        mass_in(t), [input = true]
        drag_in(t)[1:3], [input = true]
        total_drag(t)[1:3]
        wind_vec(t)[1:3]
        net_force(t)[1:3]
    end
    return (; pos = vars[1], vel = vars[2], force_in = vars[3], mass_in = vars[4],
            drag_in = vars[5], total_drag = vars[6], wind_vec = vars[7],
            net_force = vars[8])
end

"""
    point_wind_eqs(sam, params, idx, io)

Bind `wind_vec` to the point's [`point_wind_source`](@ref) at its own height — the
monolith's `wind_at_point`, scattered into its `wind_vec` — and `total_drag` to the
point's own aerodynamic drag against it plus the share its segments deliver, which
the state getter scatters into its `drag_force`.
"""
function point_wind_eqs(sam, params, idx, io)
    point = params.points[idx]
    height = collect(io.pos)[3]
    apparent = collect(io.wind_vec) .- collect(io.vel)
    own = point_drag_force(apparent, air_density(sam.am, height),
                           point.drag_coeff, point.area)
    return [collect(io.wind_vec) .~ point_wind_source(params, idx)(height);
            collect(io.total_drag) .~ own .+ collect(io.drag_in)]
end

"""
    Particle(sam, params, idx; name)

A free point mass: integrates `pos`/`vel` under the force gathered from its incident
segments, its own drag, gravity and world-frame damping, through the shared
[`point_acceleration`](@ref). Its translational mass is `extra_mass` plus the
incident segments' half-masses (`mass_in`).
"""
function Particle(sam, params, idx; name)
    io = point_variables()
    pars = point_particle_params(params, idx)
    eqs = [dynamic_point_dynamics(sam, io.pos, io.vel, io.force_in,
                                  pars.extra_mass + io.mass_in, pars, io.net_force);
           point_wind_eqs(sam, params, idx, io)]
    vars = [io.pos, io.vel, io.force_in, io.mass_in, io.drag_in, io.total_drag,
            io.wind_vec, io.net_force]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    Anchor(sam, params, idx; name)

A ground-anchored point: `pos` is pinned to `params.points[idx].pos_w` and `vel` is
zero, matching the STATIC branch of `point_eqs!`. Its segments' force and mass still
arrive and are still summed into the observed `net_force` — nothing moves in
response, but that is how the load the anchor carries is read off.
"""
function Anchor(sam, params, idx; name)
    io = point_variables()
    pars = point_particle_params(params, idx)
    eqs = [
        collect(io.pos) .~ collect(params.points[idx].pos_w)
        collect(io.vel) .~ zeros(3)
        collect(io.net_force) .~ point_net_force(sam, collect(io.pos), collect(io.vel),
            collect(io.force_in), pars.extra_mass + io.mass_in, pars.drag_coeff,
            pars.area, pars.wind_source, pars.g_earth)
        point_wind_eqs(sam, params, idx, io)
    ]
    vars = [io.pos, io.vel, io.force_in, io.mass_in, io.drag_in, io.total_drag,
            io.wind_vec, io.net_force]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    rope_mass(sum_len, density, diameter)

The mass `sum_len · ρ · π (d/2)²` of a rope `sum_len` [m] long of `density` [kg/m³]
and `diameter` [m].
"""
rope_mass(sum_len, density, diameter) = sum_len * density * π * (diameter / 2)^2

"""
    pulley_rope_mass(params, pulley_idx, segment_idx)

The [`rope_mass`](@ref) driving a pulley's rope split, built in equation from the
pulley's `sum_len` and one of its segments' material, so it follows the run live.
"""
function pulley_rope_mass(params, pulley_idx, segment_idx)
    segment = params.segments[segment_idx]
    return rope_mass(params.pulleys[pulley_idx].sum_len, segment.density,
                     segment.diameter)
end

"""
    PulleyParticle(sam, params, inputs, idx, pulley_idx, segment_idx; name)

A [`Particle`](@ref) that also owns a pulley's rope split: `D(pulley_len) =
pulley_vel` and `D(pulley_vel) = tension_in / rope_mass − damping · pulley_vel`,
with `tension_in` the imbalance `spring[seg1] − spring[seg2]` its two segments
deliver and `line_in` their mean, which the friction scales with. `pulley_len_out`
exposes the split so those segments read it as their rest length. It damps against
the frame of the wing its `inputs` name through [`wing_frame_damping`](@ref), as
[`WingNodePoint`](@ref) does.
"""
function PulleyParticle(sam, params, inputs, idx, pulley_idx, segment_idx; name)
    io = point_variables()
    extra = @variables begin
        tension_in(t), [input = true]
        line_in(t), [input = true]
        pulley_len_out(t), [output = true]
        pulley_vel_out(t), [output = true]
        pulley_len(t)
        pulley_vel(t)
    end
    frame_damping = wing_frame_damping(params, idx, inputs, io.pos, io.vel)
    tension_in, line_in, pulley_len_out, pulley_vel_out, pulley_len, pulley_vel = extra
    pars = point_particle_params(params, idx)
    eqs = [
        dynamic_point_dynamics(sam, io.pos, io.vel, io.force_in,
                               pars.extra_mass + io.mass_in, pars, io.net_force;
                               frame_damping)
        point_wind_eqs(sam, params, idx, io)
        pulley_split_eqs(pulley_len, pulley_vel, tension_in, line_in,
                         pulley_rope_mass(params, pulley_idx, segment_idx),
                         params.pulleys[pulley_idx], pulley_len_out)
        pulley_vel_out ~ pulley_len_rate(params.pulleys[pulley_idx], pulley_vel)
    ]
    vars = [io.pos, io.vel, io.force_in, io.mass_in, io.drag_in, io.total_drag,
            io.wind_vec, io.net_force, extra..., input_unknowns(inputs)...]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    WinchAnchor(sam, params, winch_idx, idx; name)

Winch `winch_idx` of the run `sam`, reeling at the STATIC point `idx`. It owns the motor
speed `winch_vel` and one `tether_len_k` state per connected tether, each an output its
tether's segments read as their rest length, alongside a `tether_vel_k` output carrying
that length's rate for their dampers. The motor law is [`winch_component`](@ref) reused
verbatim; it reads the tension gathered at the winch point (the vector sum of the
spring forces there, as `winch_eqs!` forms it), the mean tether length, the control
`set_value` and the `brake`, and returns the drum acceleration.
"""
function WinchAnchor(sam, params, winch_idx, idx; name)
    winch = sam.definition.winches[winch_idx]
    count = length(winch.tethers)
    io = point_variables()
    extra = @variables begin
        tension_in(t)[1:3], [input = true]
        winch_vel(t)
        winch_force(t)
        winch_acc(t)
        winch_friction(t)
    end
    lengths = map(1:count) do k
        len_name = Symbol(:tether_len_, k)
        only(@variables $len_name(t), [output = true])
    end
    rates = map(1:count) do k
        vel_name = Symbol(:tether_vel_, k)
        only(@variables $vel_name(t), [output = true])
    end
    tension_in, winch_vel, winch_force, winch_acc, winch_friction = extra
    set_value = make_param(:set_value, 0.0)
    brake = params.winches[winch_idx].brake
    reel = ifelse(brake > 0.5, 0.0, winch_vel)
    motor = winch_component(winch.model.dynamics, sam, winch_idx; name = :motor, params)
    validate_winch_component(motor, winch)
    pars = point_particle_params(params, idx)
    eqs = [
        collect(io.pos) .~ collect(params.points[idx].pos_w)
        collect(io.vel) .~ zeros(3)
        collect(io.net_force) .~ point_net_force(sam, collect(io.pos), collect(io.vel),
            collect(io.force_in), pars.extra_mass + io.mass_in, pars.drag_coeff,
            pars.area, pars.wind_source, pars.g_earth)
        point_wind_eqs(sam, params, idx, io)
        winch_force ~ smooth_norm(collect(tension_in))
        motor.vel ~ winch_vel
        motor.len ~ sum(lengths) / count
        motor.force ~ winch_force
        motor.set_value ~ set_value
        motor.brake ~ brake
        winch_friction ~ motor.friction
        winch_acc ~ ifelse(params.winches[winch_idx].speed_controlled == true,
                           0.0, motor.acc)
        D(winch_vel) ~ ifelse(brake > 0.5, 0.0, winch_acc)
        [rate ~ reel for rate in rates]
        [D(len) ~ reel for len in lengths]
    ]
    vars = [io.pos, io.vel, io.force_in, io.mass_in, io.drag_in, io.total_drag,
            io.wind_vec, io.net_force, extra..., lengths..., rates...]
    return System(eqs, t, vars, [param_unknowns(params); set_value];
                  name, systems = [motor])
end

"""
    segment_variables()

The variables every segment kernel declares, as a named tuple: the force on each
endpoint (positive force-on-point sign), the `half_mass` and `half_drag` each endpoint
carries, and the `spring_force`/`len`/`l0` diagnostics. Mass and drag are one output
each because both endpoints receive the same value; the wiring delivers it twice.
"""
function segment_variables()
    vars = @variables begin
        src_force(t)[1:3], [output = true]
        dst_force(t)[1:3], [output = true]
        half_mass(t), [output = true]
        half_drag(t)[1:3], [output = true]
        spring_force(t)
        len(t)
        l0(t)
    end
    return (; src_force = vars[1], dst_force = vars[2], half_mass = vars[3],
            half_drag = vars[4], spring_force = vars[5], len = vars[6], l0 = vars[7],
            all = vars)
end

"""
    segment_eqs(sam, params, idx, io, inputs, rest_len; with_drag=true,
                rest_len_rate=0.0)

The equations every segment kernel shares: the shared [`segment_load_terms`](@ref)
between the `pos`/`vel` of the points its `inputs` name `src` and `dst`, evaluated at
`rest_len`, bound to the [`segment_variables`](@ref) outputs and diagnostics.
Returns `(eqs, loads, wind_params)`; `loads` carries the scalar and vector spring
tension a pulley or tether segment emits on top of these and `wind_params` the
parameters [`segment_wind_params`](@ref) minted, which the kernel must declare.
`rest_len_rate` is `d(rest_len)/dt` for the kernels whose rest length is driven by
another component's state.
"""
function segment_eqs(sam, params, idx, io, inputs, rest_len; with_drag = true,
                     rest_len_rate = 0.0)
    spring = segment_spring_params(params, idx; with_drag)
    wind_source, wind_params = segment_wind_params(params, idx, with_drag)
    src, dst = inputs.src, inputs.dst
    loads = segment_load_terms(sam, collect(src.pos), collect(src.vel),
        collect(dst.pos), collect(dst.vel), spring.unit_stiffness,
        spring.unit_damping, spring.compression_frac,
        spring.compression_damping_frac, rest_len, spring.diameter,
        spring.density, spring.cd_tether, wind_source;
        with_drag, nonlinear = spring.nonlinear, rest_len_rate)
    eqs = [
        collect(io.src_force) .~ loads.force_on_src
        collect(io.dst_force) .~ loads.force_on_dst
        io.half_mass ~ loads.half_mass
        collect(io.half_drag) .~ loads.half_drag
        io.spring_force ~ loads.spring
        io.len ~ loads.len
        io.l0 ~ rest_len
    ]
    return eqs, loads, wind_params
end

"""
    SpringSegment(sam, params, inputs, idx; name, with_drag=true)

A spring-damper segment at a fixed rest length (`params.segments[idx].rest_length`)
between the points its `inputs` name `src` and `dst`. With
`with_drag = false` it is the drag-free wing-structural link — a distinct compiled
type rather than a zeroed drag coefficient.
"""
function SpringSegment(sam, params, inputs, idx; name, with_drag = true)
    io = segment_variables()
    eqs, _, wind = segment_eqs(sam, params, idx, io, inputs,
                               params.segments[idx].rest_length; with_drag)
    return System(eqs, t, [io.all; input_unknowns(inputs)],
                  [param_unknowns(params); wind]; name)
end

"""
    PulleySegment(sam, params, inputs, idx, pulley_idx; name)

One of a pulley's two segments, between the points its `inputs` name `src` and `dst`.
Its rest length comes from the pulley point's
`pulley_len_out`, read as `rest_len`: the first segment takes it directly, the
second `sum_len − rest_len`, selected by the assembly-set `pulley_side` (`±1`). The
matching `pulley_vel_out` arrives as `rest_vel` and gives the damper the same sign,
so the split it drives also damps it. It emits `pulley_side · spring` as `tension`,
so the pulley point aggregates `spring[seg1] − spring[seg2]`, and half its spring
force as `line`, so the same point aggregates the mean of the two leg tensions for
the friction to scale with.
"""
function PulleySegment(sam, params, inputs, idx, pulley_idx; name)
    io = segment_variables()
    extra = @variables begin
        rest_len(t), [input = true]
        rest_vel(t), [input = true]
        tension(t), [output = true]
        line(t), [output = true]
    end
    rest_len, rest_vel, tension, line = extra
    side = make_param(:pulley_side, 1.0)
    sum_len = params.pulleys[pulley_idx].sum_len
    eqs, loads, wind = segment_eqs(sam, params, idx, io, inputs,
        ifelse(side > 0.0, rest_len, sum_len - rest_len);
        rest_len_rate = ifelse(side > 0.0, rest_vel, -rest_vel))
    push!(eqs, tension ~ side * loads.spring)
    push!(eqs, line ~ 0.5 * loads.spring)
    return System(eqs, t, [io.all; extra; input_unknowns(inputs)],
                  [param_unknowns(params); side; wind]; name)
end

"""
    TetherSegment(sam, params, inputs, idx; name)

A segment of a winched tether, between the points its `inputs` name `src` and `dst`.
Its rest length is the winch's `tether_len_k` output
divided by the assembly-set `segment_count`, and its rate the matching
`tether_vel_k` over the same count, so reeling relaxes the segment instead of
straining it. Both endpoints' spring force are emitted as
`src_tension`/`dst_tension`; the assembly wires only the one at the winch point,
which is how the winch sees the force `winch_eqs!` sums there.
"""
function TetherSegment(sam, params, inputs, idx; name)
    io = segment_variables()
    extra = @variables begin
        rest_len(t), [input = true]
        rest_vel(t), [input = true]
        src_tension(t)[1:3], [output = true]
        dst_tension(t)[1:3], [output = true]
    end
    rest_len, rest_vel, src_tension, dst_tension = extra
    count = make_param(:segment_count, 1.0)
    eqs, loads, wind = segment_eqs(sam, params, idx, io, inputs, rest_len / count;
                                   rest_len_rate = rest_vel / count)
    eqs = [eqs
           collect(src_tension) .~ loads.spring_vec
           collect(dst_tension) .~ .-loads.spring_vec]
    return System(eqs, t, [io.all; extra; input_unknowns(inputs)],
                  [param_unknowns(params); count; wind]; name)
end

"""
    body_variables()

The variables a rigid-body component declares, as a named tuple: the aggregated
`force_in`/`moment_in` at and about its COM, the pose outputs a point riding the
body reads (`pos`, `vel`, `frame` — `R_b_to_w` column-major — `com`, `com_velocity`,
`omega_w`), and the observed `acc`/`orientation`/`omega_b`/`alpha_b` the state getter
scatters into the run or feeds to the reported scalars.
"""
function body_variables()
    vars = @variables begin
        pos(t)[1:3], [output = true]
        vel(t)[1:3], [output = true]
        frame(t)[1:9], [output = true]
        com(t)[1:3], [output = true]
        com_velocity(t)[1:3], [output = true]
        omega_w(t)[1:3], [output = true]
        force_in(t)[1:3], [input = true]
        moment_in(t)[1:3], [input = true]
        acc(t)[1:3]
        orientation(t)[1:4]
        omega_b(t)[1:3]
        alpha_b(t)[1:3]
    end
    return (; pos = vars[1], vel = vars[2], frame = vars[3], com = vars[4],
            com_velocity = vars[5], omega_w = vars[6], force_in = vars[7],
            moment_in = vars[8], acc = vars[9], orientation = vars[10],
            omega_b = vars[11], alpha_b = vars[12], all = vars)
end

"""
    body_integration(params, idx, com_w, com_vel, omega_p, alpha_p, com_acc,
                     orientation_p; frame, frozen=false, wing_frame=nothing)

The four integration overrides `rigid_body_pose_expressions` takes. `fix_sphere`
confines the body to a sphere about the world origin by keeping only the radial part
of its COM velocity and acceleration and dropping the radial part of its spin.
`alpha_p`/`com_acc` are the caller's torn variables, so the overrides can name the
accelerations they correct without a cycle.

Damping is folded in here so both backends share one definition: `angular_damping`
about the body axes on the spin relative to `frame`, the [`small_earth_frame`](@ref) of
the body's wing (its own where it has no parent wing), `world_frame_damping` on the COM
velocity on the world axes, and `body_frame_damping` through the same
[`body_frame_damp_accel`](@ref) a wing node uses — against `frame`, resolved on the parent
wing's axes `wing_frame`. A body with no parent wing (`wing_frame = nothing`) damps its
velocity on its own axes.

`frozen` holds all four derivatives at zero, clamping a body that is integrated but
must not move; a backend that gives such a body no state leaves it `false`. A body not
frozen at build time reads the `fix_static` parameter instead, the same clamp under
runtime control.
"""
function body_integration(params, idx, com_w, com_vel, omega_p, alpha_p, com_acc,
                          orientation_p; frame, frozen=false, wing_frame=nothing)
    body = params.bodies[idx]
    sphere = body.fix_sphere
    spin = collect(omega_p)
    R_b_to_p = collect(body.R_b_to_p)
    relative_spin_b = R_b_to_p' * (spin .- orientation_p' * frame.spin)
    damped = collect(alpha_p) .-
             R_b_to_p * (collect(body.angular_damping) .* relative_spin_b)
    velocity = collect(com_vel)
    R_b_to_w = orientation_p * R_b_to_p
    axes_w, reference = isnothing(wing_frame) ?
        (R_b_to_w, small_earth_frame(nothing, com_w, zeros(3), nothing, nothing)) :
        (wing_frame, frame)
    damped_acc = collect(com_acc) .-
        collect(body.world_frame_damping) .* velocity .-
        body_frame_damp_accel(velocity, body.body_frame_damping, axes_w, reference,
                              com_w)
    axis = collect(smooth_normalize(collect(com_w)))
    axis_p = orientation_p' * axis
    spin_kinematic = ifelse.(sphere == true, remove_along(spin, axis_p), spin)
    spin_rate = ifelse.(sphere == true, remove_along(damped, axis_p), damped)
    com_rate = ifelse.(sphere == true, keep_along(velocity, axis), velocity)
    com_vel_rate = ifelse.(sphere == true, keep_along(damped_acc, axis),
                           damped_acc)
    held = zeros(3)
    held_flag = frozen == true ? true : body.fix_static
    return (; ω_kinematic = ifelse.(held_flag == true, held, spin_kinematic),
            d_ω_p = ifelse.(held_flag == true, held, spin_rate),
            d_com_w = ifelse.(held_flag == true, held, com_rate),
            d_com_vel = ifelse.(held_flag == true, held, com_vel_rate))
end

"""
    RigidBody(sam, params, inputs, idx; name)

Free 6-DOF rigid body: integrates the 13-state principal pose (`com_w`, `com_vel`,
`Q_p_to_w`, `ω_p`) under gravity, the wrench gathered at `force_in`/`moment_in`, the
external wrench (`ext_force_w`/`ext_force_b`/`ext_moment_b`) and its damping,
through [`rigid_body_pose_expressions`](@ref). `fix_sphere` stays a parameter. A
clamped body is [`StaticBody`](@ref) instead.

It damps against the [`flight_frame`](@ref) of the body its `inputs` name `wing`, or
of itself where they name none, about the tether base they name `base`.
"""
function RigidBody(sam, params, inputs, idx; name)
    io = body_variables()
    state = @variables com_w(t)[1:3] com_vel(t)[1:3] Q(t)[1:4] omega_p(t)[1:3]
    torn = @variables alpha_p(t)[1:3] com_acc(t)[1:3]
    com_w, com_vel, Q, omega_p = state
    alpha_p, com_acc = torn
    body = params.bodies[idx]
    orientation_p = quaternion_to_rotation_matrix(collect(Q))
    orientation = orientation_p * collect(body.R_b_to_p)
    gravity = Num[0, 0, -params.set.g_earth * body.total_mass]
    force_w = collect(io.force_in) .+ gravity .+ collect(body.ext_force_w) .+
        orientation * collect(body.ext_force_b)
    moment_w = collect(io.moment_in) .+ orientation * collect(body.ext_moment_b)
    own = (; frame = vec(orientation), com = com_w, com_velocity = com_vel,
           omega_w = orientation_p * collect(omega_p))
    frame = flight_frame(something(inputs.wing, own), inputs.base)
    wing_frame = isnothing(inputs.wing) ? nothing : wing_axes(inputs.wing)
    ex = rigid_body_pose_expressions(force_w, moment_w, body.inertia_principal,
        body.total_mass, body.R_b_to_p, body.apparent_mass + body.entrained_mass,
        body.total_com_offset_b, com_w, com_vel, Q, omega_p;
        body_integration(params, idx, com_w, com_vel, omega_p, alpha_p,
                         com_acc, orientation_p; frame, wing_frame)...)
    eqs = [
        collect(alpha_p) .~ ex.α_p
        collect(com_acc) .~ ex.com_acc
        [D(com_w[i]) ~ ex.d_com_w[i] for i in 1:3]
        [D(com_vel[i]) ~ ex.d_com_vel[i] for i in 1:3]
        [D(Q[i]) ~ ex.d_Q[i] for i in 1:4]
        [D(omega_p[i]) ~ ex.d_ω[i] for i in 1:3]
        collect(io.pos) .~ ex.pos_w
        collect(io.vel) .~ ex.vel_w
        collect(io.frame) .~ vec(ex.R_b_to_w)
        collect(io.com) .~ collect(com_w)
        collect(io.com_velocity) .~ collect(com_vel)
        collect(io.omega_w) .~ ex.R_b_to_w * ex.ω_b
        collect(io.acc) .~ ex.acc_w
        collect(io.orientation) .~ ex.Q_b_to_w
        collect(io.omega_b) .~ ex.ω_b
        collect(io.alpha_b) .~ ex.α_b
    ]
    vars = [io.all; input_unknowns(inputs); state; torn]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    StaticBody(sam, params, idx; name)

Clamped (`STATIC`) rigid body: no state at all, just the fixed pose
`params.bodies[idx]` already holds, with zero velocity and spin. The monolith
freezes such a body by holding its thirteen states at their initial values; here
there is nothing to hold, so the pose is emitted directly. Its `force_in`/`moment_in`
are declared, so joints and ride points may deliver to it, and ignored.
"""
function StaticBody(sam, params, idx; name)
    io = body_variables()
    body = params.bodies[idx]
    orientation = quaternion_to_rotation_matrix(collect(body.Q_b_to_w))
    eqs = [
        collect(io.pos) .~ collect(body.pos_w)
        collect(io.vel) .~ zeros(3)
        collect(io.frame) .~ vec(orientation)
        collect(io.com) .~ collect(body.com_w)
        collect(io.com_velocity) .~ zeros(3)
        collect(io.omega_w) .~ zeros(3)
        collect(io.acc) .~ zeros(3)
        collect(io.orientation) .~ collect(body.Q_b_to_w)
        collect(io.omega_b) .~ zeros(3)
        collect(io.alpha_b) .~ zeros(3)
    ]
    return System(eqs, t, io.all, param_unknowns(params); name)
end

"""
    ride_variables()

The outputs of a point's *kinematics* half, as a named tuple: its world `pos`/`vel`,
its moment `arm` about the COM of the body it rides — or `arm_a`/`arm_b` about the two
end bodies of the beam element it rides — and its `height`. Each component declares
only the ones it uses.
"""
function ride_variables()
    vars = @variables begin
        pos(t)[1:3], [output = true]
        vel(t)[1:3], [output = true]
        arm(t)[1:3], [output = true]
        arm_a(t)[1:3], [output = true]
        arm_b(t)[1:3], [output = true]
        height(t), [output = true]
    end
    return (; pos = vars[1], vel = vars[2], arm = vars[3], arm_a = vars[4],
            arm_b = vars[5], height = vars[6])
end

"""
    RidePoint(sam, params, inputs, idx; name)

The *kinematics* of a `BODY_STATIC` point: the pose of the body its `inputs` name
`pose` in, and its world
`pos`/`vel`, its moment `arm` (`pos − com`) and its `height` out, exactly as
`body_ride_eqs` places it. It is deliberately only half of a ride point — the load
it feeds back to the body is [`RideWrench`](@ref) — because the two halves sit on
opposite sides of
the same dependency chain: the position must be known before the incident segments
can compute their forces, and the force is only known after. One component holding
both would be a cycle; two are a four-layer schedule.
"""
function RidePoint(sam, params, inputs, idx; name)
    pose = inputs.pose
    io = ride_variables()
    orientation = reshape(collect(pose.frame), 3, 3)
    anchor = collect(pose.pos) .+ orientation * collect(params.points[idx].anchor_b)
    lever = anchor .- collect(pose.com)
    eqs = [
        collect(io.pos) .~ anchor
        collect(io.arm) .~ lever
        collect(io.vel) .~ rigid_body_point_velocity(pose, lever)
        io.height ~ anchor[3]
    ]
    vars = [io.pos, io.vel, io.arm, io.height, input_unknowns(inputs)...]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    ride_wrench_variables()

The variables shared by every anchored point's *statics* half, as a named tuple: the
`force_in`/`mass_in`/`drag_in` its segments deliver, and the observed
`total_drag`/`wind_vec`/`net_force`
— the same three [`point_variables`](@ref) declares, so the run reads the same
quantities back whether a point rides something or flies free. Its own `height`,
`vel` and moment arms it reads off its kinematics half ([`ride_variables`](@ref)).
"""
function ride_wrench_variables()
    vars = @variables begin
        force_in(t)[1:3], [input = true]
        mass_in(t), [input = true]
        drag_in(t)[1:3], [input = true]
        total_drag(t)[1:3]
        wind_vec(t)[1:3]
        net_force(t)[1:3]
    end
    return (; force_in = vars[1], mass_in = vars[2], drag_in = vars[3],
            total_drag = vars[4], wind_vec = vars[5], net_force = vars[6], all = vars)
end

"""
    ride_load(sam, params, idx, io, ride; with_gravity) -> (; load, drag, wind, mass)

The world load an anchored point delivers to whatever carries it: the force its
segments deliver, its own aerodynamic drag at the `height` and `vel` of its kinematics
half `ride`, its gravity and its
external force — the monolith's `point_force`. `with_gravity = false` is a point a
rigid body carries, whose mass weighs at that body's COM ([`carrier_body_idx`](@ref)).
Also returns the `drag` and `wind` at the point's own height and its `mass`, its
`extra_mass` plus the segment halves it holds.
"""
function ride_load(sam, params, idx, io, ride; with_gravity)
    point = params.points[idx]
    wind = point_wind_source(params, idx)(ride.height)
    apparent = wind .- collect(ride.vel)
    drag = point_drag_force(apparent, air_density(sam.am, ride.height),
                            point.drag_coeff, point.area)
    mass = point.extra_mass + io.mass_in
    gravity = with_gravity ? Num[0, 0, -params.set.g_earth * mass] : zeros(Num, 3)
    load = collect(io.force_in) .+ drag .+ gravity .+ collect(point.ext_force_w)
    return (; load, drag, wind, mass)
end

"""
    ride_wrench_eqs(io, ride) -> Vector{Equation}

The three observables every anchored point's statics half reports, whatever it
rides: its `total_drag` (its own plus its segments' share), the `wind_vec` at its
own height and its `net_force`. `point_eqs!` writes all three for every point, so
binding them here is what lets the run read the same quantities back on either
backend.
"""
ride_wrench_eqs(io, ride) = [
    collect(io.total_drag) .~ ride.drag .+ collect(io.drag_in)
    collect(io.wind_vec) .~ ride.wind
    collect(io.net_force) .~ ride.load
]

"""
    RideWrench(sam, params, inputs, idx; name, with_gravity=true)

The *statics* of a `BODY_STATIC` point: everything that flows back to its body. It
takes the point's own `height`/`vel`/`arm` from the [`RidePoint`](@ref) its `inputs`
name `ride` and the load
[`ride_load`](@ref) builds, and emits `force_out` and `moment_out = arm ×
force_out` into the body's `force_in`/`moment_in`. `total_drag` is observed, as for
any other point.
"""
function RideWrench(sam, params, inputs, idx; name, with_gravity = true)
    io = ride_wrench_variables()
    vars = @variables begin
        force_out(t)[1:3], [output = true]
        moment_out(t)[1:3], [output = true]
    end
    force_out, moment_out = vars
    load = ride_load(sam, params, idx, io, inputs.ride; with_gravity)
    eqs = [
        collect(force_out) .~ load.load
        collect(moment_out) .~ collect(inputs.ride.arm) × load.load
        ride_wrench_eqs(io, load)
    ]
    return System(eqs, t, [io.all; vars; input_unknowns(inputs)], param_unknowns(params);
                  name)
end

"""
    HermiteRidePoint(sam, params, inputs, idx; name)

The *kinematics* of a point riding a Timoshenko beam's deflected centerline: the poses of
the end bodies its `inputs` name `a` and `b` in, and the point's world `pos`/`vel`, its two
moment arms (`arm_a`/`arm_b`, the offsets from each end body's COM) and its `height` out.
The beam-anchored counterpart of [`RidePoint`](@ref), and split for the same reason; the
placement itself is [`beam_hermite_ride_expressions`](@ref). The velocity is evaluated at
the already-bound `pos` output, so the heavy element-frame subtree is built once.
"""
function HermiteRidePoint(sam, params, inputs, idx; name)
    io = ride_variables()
    ex = beam_hermite_ride_expressions(sam.definition.points[idx].tube, params, idx;
                                       joint_poses(inputs.a, inputs.b)...)
    eqs = [
        collect(io.pos) .~ ex.pos_point
        collect(io.vel) .~ ex.ride_velocity(io.pos)
        collect(io.arm_a) .~ collect(io.pos) .- collect(inputs.a.com)
        collect(io.arm_b) .~ collect(io.pos) .- collect(inputs.b.com)
        io.height ~ io.pos[3]
    ]
    vars = [io.pos, io.vel, io.arm_a, io.arm_b, io.height, input_unknowns(inputs)...]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    HermiteRideWrench(sam, params, inputs, idx; name)

The *statics* of a point riding a Timoshenko beam: the load [`ride_load`](@ref) builds from
the [`HermiteRidePoint`](@ref) its `inputs` name `ride`, split along the element by the
point's axial fraction `beam_frac` — `(1 − s)` onto the first end body and `s` onto the
second — with each half's moment about that body's COM. The beam-anchored counterpart of
[`RideWrench`](@ref).
"""
function HermiteRideWrench(sam, params, inputs, idx; name)
    io = ride_wrench_variables()
    out = joint_wrench_variables()
    ride = inputs.ride
    load = ride_load(sam, params, idx, io, ride; with_gravity = true)
    frac = params.points[idx].beam_frac
    force_a = (1 - frac) .* load.load
    force_b = frac .* load.load
    eqs = [
        collect(out.force_a) .~ force_a
        collect(out.moment_a) .~ collect(ride.arm_a) × force_a
        collect(out.force_b) .~ force_b
        collect(out.moment_b) .~ collect(ride.arm_b) × force_b
        ride_wrench_eqs(io, load)
    ]
    return System(eqs, t, [io.all; out.all; input_unknowns(inputs)],
                  param_unknowns(params); name)
end

"""
    joint_wrench_variables()

The wrench an element delivers to each of its two end bodies, as outputs.
"""
function joint_wrench_variables()
    vars = @variables begin
        force_a(t)[1:3], [output = true]
        moment_a(t)[1:3], [output = true]
        force_b(t)[1:3], [output = true]
        moment_b(t)[1:3], [output = true]
    end
    return (; force_a = vars[1], moment_a = vars[2], force_b = vars[3],
            moment_b = vars[4], all = vars)
end

"""
    joint_poses(a, b)

The poses of the two end bodies whose outputs `a` and `b` hold, in the argument form
the shared joint wrench builders take. The world spin arrives directly as `omega_w`,
so unlike the monolith — which carries `ω_b` and rotates it — there is nothing to
rotate here.
"""
function joint_poses(a, b)
    return (; pos_a = collect(a.pos), R_a = reshape(collect(a.frame), 3, 3),
            com_a = collect(a.com), com_vel_a = collect(a.com_velocity),
            omega_a_w = collect(a.omega_w),
            pos_b = collect(b.pos), R_b = reshape(collect(b.frame), 3, 3),
            com_b = collect(b.com), com_vel_b = collect(b.com_velocity),
            omega_b_w = collect(b.omega_w))
end

"""
    joint_wrench_eqs(io, ex)

Bind a joint component's four wrench outputs from a shared wrench builder's result
`ex`, together with the torn equations it needs.
"""
joint_wrench_eqs(io, ex) = [
    ex.tear_eqs
    collect(io.force_a) .~ ex.force_on_a
    collect(io.moment_a) .~ ex.moment_on_a
    collect(io.force_b) .~ ex.force_on_b
    collect(io.moment_b) .~ ex.moment_on_b
]

"""
    ElasticTubeComponent(sam, params, inputs, idx; name)

Tube `idx` as a lumped 6-DOF spring ([`ElasticTubeModel`](@ref)): reads the poses of the
end bodies its `inputs` name `a` and `b` and emits the restoring wrench on each,
through [`elastic_tube_wrench`](@ref).
"""
function ElasticTubeComponent(sam, params, inputs, idx; name)
    io = joint_wrench_variables()
    torn = @variables joint_force(t)[1:3] joint_torque(t)[1:3]
    ex = elastic_tube_wrench(idx, params; force_w = torn[1], torque_w = torn[2],
                             joint_poses(inputs.a, inputs.b)...)
    return System(joint_wrench_eqs(io, ex), t, [io.all; torn; input_unknowns(inputs)],
                  param_unknowns(params); name)
end

"""
    TimoshenkoTubeComponent(sam, params, inputs, idx; name)

Corotational Timoshenko beam element between the two bodies its `inputs` name `a` and `b`:
reads both poses and emits the restoring wrench on each, through
[`timoshenko_element_wrench`](@ref). The element frame, the two nodes' chord-relative
rotations and the element forces are torn, so the shared frame subtree is built once.
"""
function TimoshenkoTubeComponent(sam, params, inputs, idx; name)
    io = joint_wrench_variables()
    torn = @variables begin
        element_frame(t)[1:3, 1:3]
        theta_a(t)[1:3]
        theta_b(t)[1:3]
        element_force_a(t)[1:3]
        element_force_b(t)[1:3]
        element_moment_a(t)[1:3]
        element_moment_b(t)[1:3]
    end
    ex = timoshenko_element_wrench(idx, params; frame = torn[1], theta_a = torn[2],
        theta_b = torn[3], force_a = torn[4], force_b = torn[5], moment_a = torn[6],
        moment_b = torn[7], joint_poses(inputs.a, inputs.b)...)
    return System(joint_wrench_eqs(io, ex), t, [io.all; torn; input_unknowns(inputs)],
                  param_unknowns(params); name)
end

"""
    body_flap_angle(sam, station_idx, R_main, R_flap)

The signed angle of the flap of station `station_idx` of `sam` from its two flap bodies'
orientations `R_main`, `R_flap`: the angle between their reference chords about the
world hinge axis ([`flap_chord_refs`](@ref), the station's `flap_axis`).
"""
function body_flap_angle(sam, station_idx, R_main, R_flap)
    refs = flap_chord_refs(sam, station_idx)
    axis = collect(run_value(sam, Val(:spanwise_stations), station_idx, Val(:flap_axis)))
    return hinge_angle(collect(R_main) * collect(refs[1]),
                       collect(R_flap) * collect(refs[2]), collect(R_main) * axis)
end

"""
    flap_delta_expression(sam, station_idx, R_main, R_flap)

The signed live deflection δ of the flap of station `station_idx` of `sam`: its
[`body_flap_angle`](@ref) referenced to rest ([`flap_rest_delta`](@ref)). The axis, the
reference chords and the rest angle are frozen rest geometry, so δ is a function of the
two bodies' orientations alone.
"""
flap_delta_expression(sam, station_idx, R_main, R_flap) =
    body_flap_angle(sam, station_idx, R_main, R_flap) - flap_rest_delta(sam, station_idx)

"""
    hinge_angle(vec_a, vec_b, axis)

Signed angle [rad] from `vec_a` to `vec_b` about the unit `axis`, measured between
their components in the plane normal to it. An `atan`, so it holds over the full
polar δ range rather than only near zero. Shared by every form of the flap
deflection — body pair or point triple, Julia or symbolic — so they cannot drift
apart.

The projections are never built: the axial parts drop out of the cross product's
own axial component, and out of the dot product once their product is subtracted.
The two forms agree exactly, and this one is a third of the expression the RHS
would otherwise carry per station.
"""
function hinge_angle(vec_a, vec_b, axis)
    axial_a = vec_a ⋅ axis
    axial_b = vec_b ⋅ axis
    return atan(axis ⋅ (vec_a × vec_b), vec_a ⋅ vec_b - axial_a * axial_b)
end

"""
    point_flap_angle(sam, station_idx, fore, hinge, aft, R_wing)

The angle of the point flap of station `station_idx` of `sam` from three structural
positions: the signed angle the aft segment `hinge`→`aft` makes with the fore segment
`fore`→`hinge` about the hinge axis. Positive is a trailing edge deflected down, the sign
the polars are tabulated on. `R_wing` takes the axis from the wing's frame to the frame
the positions are in, so the same expression reads the live positions at run time and the
initial pose at rest.
"""
point_flap_angle(sam, station_idx, fore, hinge, aft, R_wing) =
    hinge_angle(collect(hinge) .- collect(fore), collect(aft) .- collect(hinge),
                collect(R_wing) *
                collect(run_value(sam, Val(:spanwise_stations), station_idx,
                    Val(:flap_axis))))

"""
    point_flap_delta_expression(sam, station_idx, fore, hinge, aft, R_wing)

Deflection δ [rad] of the point flap of station `station_idx` of `sam`: its
[`point_flap_angle`](@ref) less the rest angle the initial pose holds. Nothing here is a
body: a chord bending over several beam elements still reads a deflection, and it is read
off the very points the aerodynamics is built on rather than off a pair of orientations
standing in for a hinge.
"""
point_flap_delta_expression(sam, station_idx, fore, hinge, aft, R_wing) =
    point_flap_angle(sam, station_idx, fore, hinge, aft, R_wing) -
    flap_rest_delta(sam, station_idx)

"""
    FlapDelta(sam, params, idx; name)

The live flap deflection of a flapped `KINEMATIC` station: its two flap
bodies' orientations in, δ out, through the shared
[`flap_delta_expression`](@ref). Deflection is all such a surface contributes —
it carries no twist DOF of its own — and the wing's aero component reads it per
panel.
"""
function FlapDelta(sam, params, idx; name)
    main = indexed_scalar_variables(:main_frame, 9; input = true)
    flap = indexed_scalar_variables(:flap_frame, 9; input = true)
    delta = flap_variables().delta
    eqs = [delta ~ flap_delta_expression(params.sam, idx, reshape(main, 3, 3),
                                         reshape(flap, 3, 3))]
    return System(eqs, t, [main; flap; delta], param_unknowns(params); name)
end

"""
    PointFlapDelta(sam, params, idx; name)

The live deflection of a point-flap `KINEMATIC` station: its three flap points'
positions and the owning wing's frame in, δ out, through the shared
[`point_flap_delta_expression`](@ref). The point counterpart of [`FlapDelta`](@ref).
"""
function PointFlapDelta(sam, params, idx; name)
    positions = indexed_vector_variables(:point_pos, 3; input = true)
    frame = indexed_scalar_variables(:wing_frame, 9; input = true)
    delta = flap_variables().delta
    eqs = [delta ~ point_flap_delta_expression(params.sam, idx, positions[1],
                                               positions[2], positions[3],
                                               reshape(frame, 3, 3))]
    return System(eqs, t, [positions; frame; delta], param_unknowns(params); name)
end

"""The output of a [`FlapDelta`](@ref) or [`PointFlapDelta`](@ref), as a named tuple:
the flap deflection `delta` [rad]."""
flap_variables() = (; delta = scalar_output(:delta))

"""
    indexed_vector_variables(base, count; input=false) -> Vector

`count` three-component variables named `base_1 … base_count`, declared as inputs or
as outputs. A component whose I/O width follows the model — a wing's aero reads one
position per structural point — needs them named individually, because the wiring
addresses `base_k` as one vector.
"""
function indexed_vector_variables(base::Symbol, count::Int; input = false)
    return map(1:count) do k
        name = Symbol(base, :_, k)
        input ? only(@variables $name(t)[1:3], [input = true]) :
                only(@variables $name(t)[1:3], [output = true])
    end
end

"""
    indexed_scalar_variables(base, count; input=false)

`count` scalar variables named `base_1 … base_count`, declared as inputs or as
outputs. A slot map groups them under `base` exactly as it groups a scalarized
vector, so the wiring still addresses them as one vector — but each is a variable in
its own right, so `mtkcompile` may drop any one nothing reads. A declared *array* is
all-or-nothing to it, and a component that reads only part of a matrix it is handed
needs this: a flap hinge about `[0, 1, 0]` reads six of its nine frame entries.
"""
function indexed_scalar_variables(base::Symbol, count::Int; input = false)
    return map(1:count) do k
        name = Symbol(base, :_, k)
        input ? only(@variables $name(t), [input = true]) :
                only(@variables $name(t), [output = true])
    end
end

"""
    flap_delta_eqs(mode, subsys, delta_of) -> Vector{Equation}

Bind every per-panel `delta` connector of the aero component `subsys` of a wing flown
with aero mode `mode` to the deflection `delta_of` returns for the station that panel
deflects with. A panel mapped to no surface is bound to zero. Empty when the aero
exposes no `delta` connector.
"""
function flap_delta_eqs(mode, subsys, delta_of)
    (hasproperty(subsys, :delta) && subsys.delta !== nothing) ||
        return Equation[]
    panel_map = mode.panel_station
    return [subsys.delta[i] ~ (panel_map[i] == 0 ? 0 : delta_of(panel_map[i]))
            for i in eachindex(panel_map)]
end

"""
    wing_flap_surfaces(sam, wing_idx) -> Vector{Int}

The stations the aero panels of wing `wing_idx` of `sam` deflect with, sorted and unique, or
empty when its aero mode has no per-panel flap coupling. One [`FlapDelta`](@ref)
instance exists per entry. The `0` of an unmapped panel is not a surface and is left
out.
"""
function wing_flap_surfaces(sam, wing_idx)
    mode = sam.aero[wing_idx]
    hasproperty(mode, :panel_station) || return Int[]
    panel_map = mode.panel_station
    (length(panel_map) == length(mode.vsm_aero.panels) &&
     any(!=(0), panel_map)) || return Int[]
    return sort!(unique(filter(!=(0), panel_map)))
end

"""
    station_aero_driven(sam, station_idx) -> Bool

Whether a wing's aero drives the hinge moment of station `station_idx` of `sam`. A `STATIC`
surface with no aero sections has nothing to drive it with, and `station_eqs!` binds
its moment to zero instead.
"""
station_aero_driven(sam, station_idx) =
    !(station_type(sam.definition.spanwise_stations[station_idx]) == STATIC &&
      isempty(run_value(sam, :spanwise_stations, station_idx, :unrefined_section_idxs)))

"""
    particle_wing_aero_wiring(sam, subsys; orientation, origin, positions,
                              velocities, apparent_winds, heights)
        -> (; eqs, force_b, moment_b)

Feed a `PARTICLE_DYNAMICS` wing's aero component: each point's world position and
velocity rotated into the wing frame `orientation` about `origin`, its body-frame
apparent wind, and the [`air_density`](@ref) at its height. `force_b` and `moment_b`
are the body-frame wrench the component's per-point forces sum to, the moment taken
about `origin`. `apparent_winds` and `heights` are supplied by the caller so each
backend passes the variables it already carries rather than the expressions behind
them; `heights` are raw world `z`, since `air_density` applies the ground clamp.
"""
function particle_wing_aero_wiring(sam, subsys; orientation, origin, positions,
                                   velocities, apparent_winds, heights)
    eqs = Equation[]
    for k in eachindex(positions)
        append!(eqs, collect(subsys.point_pos[:, k]) .~
                     collect(orientation' * (collect(positions[k]) .- origin)))
        append!(eqs, collect(subsys.point_vel[:, k]) .~
                     collect(orientation' * collect(velocities[k])))
        append!(eqs, collect(subsys.va[:, k]) .~ collect(apparent_winds[k]))
        push!(eqs, subsys.rho[k] ~ air_density(sam.am, heights[k]))
    end
    force_b = sum(collect(subsys.point_force[:, k]) for k in eachindex(positions))
    moment_b = sum(collect(subsys.point_pos[:, k]) ×
                   collect(subsys.point_force[:, k]) for k in eachindex(positions))
    return (; eqs, force_b, moment_b)
end

"""
    rigid_wing_aero_wiring(sam, subsys, wing_idx; apparent_wind_b, height, frame,
                           omega_b, twist_angles, twist_rates)
        -> (; eqs, force_b, moment_b, twist_moments)

Feed the aero component of `RIGID_DYNAMICS` wing `wing_idx` of the run `sam`: its body-frame
apparent wind, the [`air_density`](@ref) at `height`, its body-to-world `frame` as a
column-major nine-vector, its body-frame angular velocity, and one twist angle and rate
per station it carries. Returns the body-frame wrench and one hinge moment per station,
in the order of [`wing_station_idxs`](@ref); which of those a backend binds is its own
choice ([`station_aero_driven`](@ref)).
"""
function rigid_wing_aero_wiring(sam, subsys, wing_idx; apparent_wind_b, height, frame,
                                omega_b, twist_angles, twist_rates)
    eqs = [collect(subsys.va) .~ collect(apparent_wind_b)
           subsys.rho ~ air_density(sam.am, height)
           vec(collect(subsys.R_b_w)) .~ collect(frame)
           collect(subsys.omega) .~ collect(omega_b)]
    surfaces = wing_station_idxs(sam, wing_idx)
    if !isempty(surfaces)
        eqs = [eqs
               collect(subsys.twist) .~ twist_angles
               collect(subsys.twist_vel) .~ twist_rates]
    end
    twist_moments = [subsys.twist_moment[j] for j in eachindex(surfaces)]
    return (; eqs, force_b = collect(subsys.force),
            moment_b = collect(subsys.moment), twist_moments)
end

"""A scalar input variable named `name`."""
scalar_input(name::Symbol) = only(@variables $name(t), [input = true])

"""
    ParticleWingAero(sam, params, inputs, idx; name)

The live aerodynamic force on a fitted wing's structural points: the world `pos`/`vel`
of each point its `inputs` name `point_k`, the pose of the body they name `wing` and the
deflection `delta` of each station `flap_s` in, the world force on each point out. It builds
each point's apparent wind and height from the pose, feeds the wing's aero component
through [`particle_wing_aero_wiring`](@ref) and rotates the per-point force it
returns back into the world. A frozen mode compiles down to one parameter read per
point; a live mode solves in place. The wing's lumped `aero_force_b`/`aero_moment_b`
are observed.
"""
function ParticleWingAero(sam, params, inputs, idx; name)
    points = wing_points(sam, idx)
    count = length(points)
    readouts = @variables aero_force_b(t)[1:3] aero_moment_b(t)[1:3]
    nodes = [getproperty(inputs, Symbol(:point_, k)) for k in 1:count]
    positions = [node.pos for node in nodes]
    velocities = [node.vel for node in nodes]
    forces = indexed_vector_variables(:point_force, count)
    subsys = aero_component(sam.aero[idx], wing_dynamics(sam, idx), sam, idx;
                            name = :aero, params)
    validate_aero_component(subsys, sam, idx)
    orientation = reshape(collect(inputs.wing.frame), 3, 3)
    origin = collect(inputs.wing.pos)
    heights = [collect(positions[k])[3] for k in 1:count]
    apparent_winds = [orientation' *
                      (point_wind_source(params, points[k])(heights[k]) .-
                       collect(velocities[k]))
                      for k in 1:count]
    wiring = particle_wing_aero_wiring(sam, subsys; orientation, origin, positions,
                                       velocities, apparent_winds, heights)
    eqs = wiring.eqs
    for k in 1:count
        append!(eqs, collect(forces[k]) .~
                     orientation * collect(subsys.point_force[:, k]))
    end
    append!(eqs, collect(readouts[1]) .~ wiring.force_b)
    append!(eqs, collect(readouts[2]) .~ wiring.moment_b)
    flap_delta(surface) = getproperty(inputs, Symbol(:flap_, surface)).delta
    append!(eqs, flap_delta_eqs(sam.aero[idx], subsys, flap_delta))
    vars = [readouts; forces; input_unknowns(inputs)]
    return System(eqs, t, vars, param_unknowns(params); name, systems = [subsys])
end

"""
    AeroInflowPoint(sam, params, inputs, idx; name)

What one structural point contributes to its wing's aerodynamics: the world `pos` and `vel`
of the point its `inputs` name `point` and the pose of the body they name `wing` in; its
body-frame position, apparent wind and air density out ([`inflow_point_variables`](@ref)).
These are exactly the per-point quantities the `PARTICLE_DYNAMICS` branch of `aero_eqs!`
builds, and the only thing that distinguishes point `idx` from any other is the parameter
its [`point_wind_source`](@ref) reads — remapped per instance — so one compiled kernel
serves every aerodynamic point of every wing.
"""
function AeroInflowPoint(sam, params, inputs, idx; name)
    io = inflow_point_variables()
    point, wing = inputs.point, inputs.wing
    position = collect(point.pos)
    orientation = reshape(collect(wing.frame), 3, 3)
    apparent = point_wind_source(params, idx)(position[3]) .- collect(point.vel)
    eqs = [
        collect(io.pos_b) .~ orientation' * (position .- collect(wing.pos))
        collect(io.va_b) .~ orientation' * apparent
        io.rho ~ air_density(sam.am, position[3])
    ]
    return System(eqs, t, [io.pos_b, io.va_b, io.rho, input_unknowns(inputs)...],
                  param_unknowns(params); name)
end

"""
    inflow_point_variables()

The outputs of an [`AeroInflowPoint`](@ref), as a named tuple: the point's body-frame
position `pos_b`, apparent wind `va_b` and air density `rho`.
"""
function inflow_point_variables()
    vars = @variables begin
        pos_b(t)[1:3], [output = true]
        va_b(t)[1:3], [output = true]
        rho(t), [output = true]
    end
    return (; pos_b = vars[1], va_b = vars[2], rho = vars[3])
end

"""
    AeroInflow(; name)

The mean apparent wind and density of one group of aerodynamic points, materialized so
the panels that share it can read it as an output. The averaging itself is the weighted
gather in the [`Wiring`](@ref) — this only turns the gathered input into an output,
which is what lets a wing-wide mean be summed once rather than once per panel.
"""
function AeroInflow(; name)
    gathered = @variables va_in(t)[1:3] [input = true] rho_in(t) [input = true]
    va_in, rho_in = gathered
    io = inflow_variables()
    eqs = [collect(io.va) .~ collect(va_in); io.rho ~ rho_in]
    return System(eqs, t, [gathered; io.va; io.rho], Any[]; name)
end

"""
    inflow_variables()

The outputs of an [`AeroInflow`](@ref), as a named tuple: its group's mean apparent
wind `va` and air density `rho`.
"""
function inflow_variables()
    vars = @variables va(t)[1:3] [output = true] rho(t) [output = true]
    return (; va = vars[1], rho = vars[2])
end

"""
    WagnerLag(sam, params, wing_idx; name)

The wing's two-state Wagner lift lag as one component, holding the states the whole
wing shares and handing every panel the angle-of-attack deficiency to subtract. Its
`va_in` is the wing's mean body-frame apparent wind, gathered over the wing's nodes
by the [`Wiring`](@ref) exactly as [`AeroInflow`](@ref) gathers a panel group's. The
physics is the shared [`wagner_lag_eqs`](@ref), so this emits what a whole-wing
system emits.
"""
function WagnerLag(sam, params, wing_idx; name)
    va_in = only(@variables va_in(t)[1:3] [input = true])
    deficiency = wagner_variables().deficiency
    x_ref, z_ref, chord_ref = wagner_reference_frame(sam, wing_idx)
    eqs, vars, lag, defaults = wagner_lag_eqs(
        wagner_gain_params(params, wing_idx), wagner_rate_params(params, wing_idx),
        collect(va_in), x_ref, z_ref, chord_ref)
    push!(eqs, deficiency ~ lag)
    return System(eqs, t, [va_in; deficiency; vars], param_unknowns(params);
                  name, initial_conditions=defaults)
end

"""The output of a [`WagnerLag`](@ref), as a named tuple: the `deficiency` it hands
every panel."""
wagner_variables() = (; deficiency = scalar_output(:deficiency))

"""
    AeroPanel(sam, params, inputs, wing_idx, panel_idx; name, with_flap)

One refined VSM panel's aerodynamic load: its two sections' leading and trailing edges (each
already the gathered strut interpolation), their apparent wind and density from the inflow
groups its `inputs` name `inflow_a` and `inflow_b`, and the flap deflection of the station
they name `flap` in; its body-frame force and the couple its mode's scatter places
([`scatter_couple`](@ref)) out. The physics is the shared [`panel_force_eqs`](@ref) on a
single column, so the expressions are those a whole-wing system emits for this panel.
`with_flap` selects the `(α, δ)` polars.

A wing with [`flow_curvature_enabled`](@ref) also reads its sections' trailing minus
leading edge apparent wind, the `va` of the groups gathered at
[`strut_pitch_weights`](@ref) its `inputs` name `pitch_a` and `pitch_b`. A wing with
[`wagner_enabled`](@ref) also reads the lag deficiency of the [`WagnerLag`](@ref) they
name `wagner`.
"""
function AeroPanel(sam, params, inputs, wing_idx, panel_idx; name, with_flap)
    mode = sam.aero[wing_idx]
    panel = params.wings[wing_idx].aero.panels[panel_idx]
    corners = @variables begin
        le_a(t)[1:3], [input = true]
        te_a(t)[1:3], [input = true]
        le_b(t)[1:3], [input = true]
        te_b(t)[1:3], [input = true]
    end
    le_a, te_a, le_b, te_b = corners
    loads = @variables force_out(t)[1:3] [output = true] couple_out(t)[1:3] [output = true]
    force_out, couple_out = loads
    inflow_a, inflow_b = inputs.inflow_a, inputs.inflow_b
    pitch_a, pitch_b = inputs.pitch_a, inputs.pitch_b
    delta = with_flap ? inputs.flap.delta : nothing
    lag = isnothing(inputs.wagner) ? 0.0 : inputs.wagner.deficiency
    spanwise = collect(SimFloat, mode.vsm_wing.spanwise_direction)
    scale = 1.0 + mode.aero_scale_chord
    slots = panel_force_slots(1)
    sections = (collect(le_a) .+ collect(panel.le_offset_a),
                collect(te_a) .+ collect(panel.te_offset_a),
                collect(le_b) .+ collect(panel.le_offset_b),
                collect(te_b) .+ collect(panel.te_offset_b))
    flow = (collect(inflow_a.va), collect(inflow_b.va), inflow_a.rho, inflow_b.rho,
            collect(panel.v_ind),
            isnothing(pitch_a) ? nothing : collect(pitch_a.va),
            isnothing(pitch_b) ? nothing : collect(pitch_b.va))
    eqs = panel_force_eqs(slots, 1, sections, flow,
                          (panel.cl, panel.cd, panel.cm),
                          spanwise, scale, panel.chord_weight, delta, lag)
    couple = scatter_couple(mode, slots, 1, panel)
    append!(eqs, collect(force_out) .~ collect(slots.panel_force[:, 1]))
    append!(eqs, collect(couple_out) .~ couple)
    vars = [corners; loads; panel_force_vars(slots); input_unknowns(inputs)]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    AeroPointForce(sam, params, inputs, wing_idx, point_idx; name)

The aerodynamic force on one wing point: its body-frame position from the
[`AeroInflowPoint`](@ref) its `inputs` name `inflow`, the frame of the body they name `wing`
and the panels' gathered body-frame load in; the world force it delivers to the point out,
plus the body-frame force and its moment about the wing origin for the wing's lumped wrench.
Whatever constant the mode adds on top of the panels — a frozen surface traction — enters
here as [`aero_point_offset`](@ref).
"""
function AeroPointForce(sam, params, inputs, wing_idx, point_idx; name)
    io = @variables begin
        force_b_in(t)[1:3], [input = true]
        force(t)[1:3], [output = true]
        force_b(t)[1:3], [output = true]
        moment_b(t)[1:3], [output = true]
    end
    force_b_in, force, force_b, moment_b = io
    offset = aero_point_offset(sam.aero[wing_idx], params, wing_idx, point_idx)
    load = offset === nothing ? collect(force_b_in) :
           collect(force_b_in) .+ collect(offset)
    orientation = reshape(collect(inputs.wing.frame), 3, 3)
    eqs = [
        collect(force_b) .~ load
        collect(force) .~ orientation * collect(force_b)
        collect(moment_b) .~ collect(inputs.inflow.pos_b) × collect(force_b)
    ]
    return System(eqs, t, [io; input_unknowns(inputs)], param_unknowns(params); name)
end

"""
    WingAeroSum(; name)

A wing's lumped aerodynamic wrench: the body-frame force and moment its points deliver,
gathered and observed as `aero_force_b` and `aero_moment_b`. It carries nothing else —
a `PARTICLE_DYNAMICS` wing's loads act on its points, so the wrench is a readout, and
summing it over points rather than panels is what keeps it comparable with
[`ParticleWingAero`](@ref).
"""
function WingAeroSum(; name)
    io = @variables begin
        force_b_in(t)[1:3], [input = true]
        moment_b_in(t)[1:3], [input = true]
        aero_force_b(t)[1:3]
        aero_moment_b(t)[1:3]
    end
    force_b_in, moment_b_in, aero_force_b, aero_moment_b = io
    eqs = [collect(aero_force_b) .~ collect(force_b_in)
           collect(aero_moment_b) .~ collect(moment_b_in)]
    return System(eqs, t, io, Any[]; name)
end

"""
    rigid_body_point_velocity(body, lever)

World velocity of a point rigidly attached to the body whose outputs `body` holds:
`com_velocity + omega_w × lever`, where `lever` is the point's offset from its COM.
"""
rigid_body_point_velocity(body, lever) =
    collect(body.com_velocity) .+ (collect(body.omega_w) × collect(lever))

"""A scalar output variable named `name`."""
scalar_output(name::Symbol) = only(@variables $name(t), [output = true])

"""
    WingAero(sam, params, inputs, idx; name)

The aerodynamic wrench of `RIGID_DYNAMICS` wing `idx` of the run `sam`: the pose of the
body its `inputs` name `pose` and the twist of each station they name `station_s` in,
the world force and the moment about its COM out, plus one twist moment per station it
carries. It builds the wing's apparent wind from that pose, feeds the wing's aero
component through [`rigid_wing_aero_wiring`](@ref), and transports the returned
body-frame wrench to the COM as `create_sys` does. Like
[`ParticleWingAero`](@ref) it is a component of its own: a body's pose does not
depend on the force it receives, so aero after pose and before the body's derivative
is just another schedule layer.
"""
function WingAero(sam, params, inputs, idx; name)
    body_idx = wing_body(sam, idx)
    pose = inputs.pose
    io = @variables begin
        force_out(t)[1:3], [output = true]
        moment_out(t)[1:3], [output = true]
        aero_force_b(t)[1:3]
        aero_moment_b(t)[1:3]
        va_b(t)[1:3]
        wind_vel(t)[1:3]
    end
    force_out, moment_out, aero_force_b, aero_moment_b, va_b, wind_vel = io
    surfaces = wing_station_idxs(sam, idx)
    stations = [getproperty(inputs, Symbol(:station_, surface)) for surface in surfaces]
    moments = [scalar_output(Symbol(:twist_moment_, surface)) for surface in surfaces]
    subsys = aero_component(sam.aero[idx], wing_dynamics(sam, idx), sam, idx;
                            name = :aero, params)
    validate_aero_component(subsys, sam, idx)
    orientation = reshape(collect(pose.frame), 3, 3)
    origin = collect(pose.pos)
    velocity = rigid_body_point_velocity(pose, origin .- collect(pose.com))
    wiring = rigid_wing_aero_wiring(sam, subsys, idx;
        apparent_wind_b = collect(va_b), height = origin[3],
        frame = collect(pose.frame),
        omega_b = orientation' * collect(pose.omega_w),
        twist_angles = [station.twist_angle for station in stations],
        twist_rates = [station.twist_vel for station in stations])
    eqs = [
        collect(wind_vel) .~ wing_wind_source(params, idx)(origin[3])
        collect(va_b) .~ orientation' * (collect(wind_vel) .- velocity .+
                                         collect(params.wings[idx].wind_disturb))
        wiring.eqs
        collect(aero_force_b) .~ wiring.force_b
        collect(aero_moment_b) .~ wiring.moment_b
        collect(force_out) .~ orientation * collect(aero_force_b)
        collect(moment_out) .~ orientation * (collect(aero_moment_b) .+
            (collect(aero_force_b) × collect(params.bodies[body_idx].total_com_offset_b)))
    ]
    append!(eqs, [moments[j] ~ wiring.twist_moments[j] for j in eachindex(surfaces)])
    vars = [io; moments; input_unknowns(inputs)]
    return System(eqs, t, vars, param_unknowns(params); name, systems = [subsys])
end

"""
    StationDOF(sam, params, idx; name)

The added twist degree of freedom of a `DYNAMIC` station: a thin plate hinged
at its leading edge, driven by the aerodynamic moment its wing's aero returns and
the bridle couple its points deliver, restrained by the surface's own stiffness and
damping. Its inertia `⅓·m·L²` takes the mass of those same points as an input, plus
the surface's `body_mass`, so the component reads only its own surface's parameters.
"""
function StationDOF(sam, params, idx; name)
    vars = @variables begin
        aero_moment_in(t), [input = true]
        node_moment_in(t), [input = true]
        node_mass_in(t), [input = true]
    end
    aero_moment_in, node_moment_in, node_mass_in = vars
    io = twist_variables()
    @variables aero_moment(t)
    state = @variables free_twist_angle(t) twist_omega(t)
    surface = params.spanwise_stations[idx]
    twist = station_dynamics(; free_angle = state[1], twist_vel = state[2],
                                   aero_moment = aero_moment_in,
                                   node_moment = node_moment_in,
                                   mass = node_mass_in + surface.body_mass,
                                   chord = surface.chord,
                                   damping = surface.damping,
                                   stiffness = surface.stiffness)
    eqs = [
        io.twist_angle ~ twist.angle
        io.twist_vel ~ state[2]
        D(state[1]) ~ state[2]
        D(state[2]) ~ twist.twist_vel_rate
        aero_moment ~ aero_moment_in
    ]
    return System(eqs, t, [vars; io.twist_angle; io.twist_vel; aero_moment; state],
                  param_unknowns(params); name)
end

"""
    twist_variables()

The outputs of a station's twist, [`StationDOF`](@ref) or [`PrescribedTwist`](@ref), as
a named tuple: its section `twist_angle` [rad] and its rate `twist_vel` [rad/s].
"""
function twist_variables()
    vars = @variables twist_angle(t) [output = true] twist_vel(t) [output = true]
    return (; twist_angle = vars[1], twist_vel = vars[2])
end

"""
    PrescribedTwist(sam, params, idx; name)

A `STATIC` station's prescribed section twist: no state and no inputs, just
the `twist` its parameters hold. It exists so a node reading a twist angle reads one
whether its surface twists dynamically ([`StationDOF`](@ref)) or not.
"""
function PrescribedTwist(sam, params, idx; name)
    aero_moment_in = scalar_input(:aero_moment_in)
    io = twist_variables()
    @variables aero_moment(t)
    eqs = [io.twist_angle ~ params.spanwise_stations[idx].twist
           io.twist_vel ~ 0
           aero_moment ~ aero_moment_in]
    return System(eqs, t, [aero_moment_in; io.twist_angle; io.twist_vel; aero_moment],
                  param_unknowns(params); name)
end

"""
    twist_deformed_offset(params, idx, surface_idx, angle)

The body-frame offset of a wing's structural node, rotated about its surface's
leading edge by the section twist `angle` — the placement `point_eqs!` gives a wing
node whose surface twists. Without a surface (`surface_idx == 0`) it is the node's
own `pos_undeformed_b`.

A full rotation about the (unit) spanwise axis, so a node offset along the span
keeps that offset: a station's nodes need not share one chordwise line, and
dropping the axial term would shrink their spanwise spread by `cos(angle)`.
"""
function twist_deformed_offset(params, idx, surface_idx, angle)
    surface_idx == 0 && return collect(params.points[idx].pos_undeformed_b)
    surface = params.spanwise_stations[surface_idx]
    leading_edge = collect(surface.le_pos)
    axis = collect(surface.y_airf)
    offset = collect(params.points[idx].pos_undeformed_b) .- leading_edge
    return leading_edge .+ cos(angle) .* offset .+
           sin(angle) .* (axis × offset) .+
           (1 - cos(angle)) * (axis ⋅ offset) .* axis
end

"""
    TwistNodePoint(sam, params, inputs, idx; name, surface_idx=0)

The *kinematics* of a structural node on a `RIGID_DYNAMICS` wing: the pose of the body its
`inputs` name `pose` and the twist of the station they name `station` in, its world `pos`,
its moment `arm` about the body COM and its `height` out. Such a node is placed from the
body's COM by a twist-deformed body-frame offset ([`twist_deformed_offset`](@ref)) rather
than by a fixed anchor, and `point_eqs!` gives it no velocity of its own, which is why it is
not a [`RidePoint`](@ref).
"""
function TwistNodePoint(sam, params, inputs, idx; name, surface_idx = 0)
    pose = inputs.pose
    io = ride_variables()
    twist = station_twist(inputs, surface_idx)
    orientation = reshape(collect(pose.frame), 3, 3)
    lever = orientation * twist_deformed_offset(params, idx, surface_idx, twist)
    anchor = collect(pose.com) .+ lever
    eqs = [
        collect(io.pos) .~ anchor
        collect(io.vel) .~ zeros(3)
        collect(io.arm) .~ lever
        io.height ~ anchor[3]
    ]
    vars = [io.pos, io.vel, io.arm, io.height, input_unknowns(inputs)...]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    station_twist(inputs, surface_idx)

The `twist_angle` of the station its `inputs` name `station`, read only for a node on
a station (`surface_idx > 0`); zero for a free node.
"""
station_twist(inputs, surface_idx) =
    surface_idx > 0 ? inputs.station.twist_angle : 0.0

"""
    twist_bridle_couple(surface, pos_b, twist, orientation)

The geometry of the couple a structural node at the body-frame offset `pos_b` exerts
on its twist `surface`'s hinge, at section twist `twist` and body orientation
`orientation` (`R_b_to_w`). Returns `(; axis, offset, arm, direction)`: `axis` along
the surface chord, `offset` from the moment reference `le_pos + moment_frac·chord` to
the node, its chordwise `arm = offset ⋅ axis`, and the world `direction` the twisted
section normal points against. The node's load projected on `direction`, times `arm`,
is the hinge moment it delivers. Used by [`TwistNodeWrench`](@ref) and
[`station_eqs!`](@ref).
"""
function twist_bridle_couple(surface, pos_b, twist, orientation)
    chord = collect(surface.chord)
    axis = collect(smooth_normalize(chord))
    section_normal = sin(twist) .* axis .+
                     cos(twist) .* (axis × collect(surface.y_airf))
    offset = collect(pos_b) .- (collect(surface.le_pos) .+ surface.moment_frac .* chord)
    return (; axis, offset, arm = offset ⋅ axis,
            direction = orientation * (-1 .* section_normal))
end

"""
    TwistNodeWrench(sam, params, inputs, idx; name, surface_idx=0, gated=false)

The *statics* of a structural node on a `RIGID_DYNAMICS` wing, read off the
[`TwistNodePoint`](@ref) its `inputs` name `ride`: the load its segments, its own drag
and its external force deliver — no gravity, because the wing
body already carries the node's mass — the moment that load makes about the body COM
and, when the node belongs to a station, the bridle couple it exerts on that
surface's hinge and the mass it lends to the surface's inertia. `gated` is the wing's
`group_points_moment = false`, which drops an in-surface node's moment on the body.
"""
function TwistNodeWrench(sam, params, inputs, idx; name, surface_idx = 0, gated = false)
    io = ride_wrench_variables()
    vars = @variables begin
        force_out(t)[1:3], [output = true]
        moment_out(t)[1:3], [output = true]
    end
    force_out, moment_out = vars
    load = ride_load(sam, params, idx, io, inputs.ride; with_gravity = false)
    eqs = [
        collect(force_out) .~ load.load
        collect(moment_out) .~ (gated ? zeros(Num, 3) :
                                collect(inputs.ride.arm) × load.load)
        ride_wrench_eqs(io, load)
    ]
    extra = Any[]
    if surface_idx > 0
        point = params.points[idx]
        surface = params.spanwise_stations[surface_idx]
        node_moment = scalar_output(:node_moment)
        node_mass = scalar_output(:node_mass)
        couple = twist_bridle_couple(surface, point.pos_undeformed_b,
                                     station_twist(inputs, surface_idx),
                                     reshape(collect(inputs.pose.frame), 3, 3))
        eqs = [eqs
               node_moment ~ couple.arm * (load.load ⋅ couple.direction)
               node_mass ~ load.mass]
        append!(extra, Any[node_moment, node_mass])
    end
    return System(eqs, t, [io.all; vars; extra; input_unknowns(inputs)],
                  param_unknowns(params); name)
end

"""
    wing_frame_variables()

The reference-point inputs a fitted (`KINEMATIC`) wing body reads: the two z-axis
and two y-axis structural reference positions its frame is built from and their
velocities, plus the origin's position and velocity. Each is a weighted blend of real
points, which the wiring supplies — see [`Wiring`](@ref).
"""
function wing_frame_variables()
    vars = @variables begin
        z1_pos(t)[1:3], [input = true]
        z2_pos(t)[1:3], [input = true]
        y1_pos(t)[1:3], [input = true]
        y2_pos(t)[1:3], [input = true]
        z1_vel(t)[1:3], [input = true]
        z2_vel(t)[1:3], [input = true]
        y1_vel(t)[1:3], [input = true]
        y2_vel(t)[1:3], [input = true]
        origin_pos(t)[1:3], [input = true]
        origin_vel(t)[1:3], [input = true]
    end
    return (; z1_pos = vars[1], z2_pos = vars[2], y1_pos = vars[3],
            y2_pos = vars[4], ref_vels = Tuple(collect.(vars[5:8])),
            origin_pos = vars[9], origin_vel = vars[10], all = vars)
end

"""
    KinematicBody(sam, params, idx; name)

A `KINEMATIC` (particle-wing) body: no state at all. Its orientation is *fitted*
from four structural reference points through the shared
[`wing_frame_columns`](@ref), its spin is that frame's [`fitted_frame_omega`](@ref),
and its origin pose is read from its origin reference point, exactly as the
`KINEMATIC` branch of `wing_eqs!` does. The principal frame is aliased to the body
frame.
"""
function KinematicBody(sam, params, idx; name)
    frame = wing_frame_variables()
    io = body_variables()
    columns = wing_frame_columns(collect(frame.z1_pos), collect(frame.z2_pos),
                                collect(frame.y1_pos), collect(frame.y2_pos))
    orientation = [columns[1][1] columns[2][1] columns[3][1];
                   columns[1][2] columns[2][2] columns[3][2];
                   columns[1][3] columns[2][3] columns[3][3]]
    omega_b = fitted_frame_omega(collect(frame.z1_pos), collect(frame.z2_pos),
        collect(frame.y1_pos), collect(frame.y2_pos), frame.ref_vels, collect.(columns))
    eqs = [
        collect(io.pos) .~ collect(frame.origin_pos)
        collect(io.vel) .~ collect(frame.origin_vel)
        collect(io.frame) .~ vec(orientation)
        collect(io.com) .~ collect(frame.origin_pos)
        collect(io.com_velocity) .~ collect(frame.origin_vel)
        collect(io.omega_w) .~ orientation * omega_b
        collect(io.acc) .~ zeros(3)
        collect(io.orientation) .~ rotation_matrix_to_quaternion(orientation)
        collect(io.omega_b) .~ omega_b
        collect(io.alpha_b) .~ zeros(3)
    ]
    return System(eqs, t, [io.all; frame.all], param_unknowns(params); name)
end

"""
    small_earth_frame(base_w, kite_pos, kite_vel, kite_span, kite_spin)

The small-earth frame of a kite at `kite_pos` [m] moving at `kite_vel` [m/s] about its
tether's base point `base_w` [m]: `z` along `r = kite_pos − base_w`, `y` the kite's
span axis `kite_span` made orthogonal to `z`, and `x = y × z`. Returns its position
`pos` [m] and velocity `vel` [m/s] at the kite, its rotation `spin` [rad/s], which
includes the heading rate the kite's world spin `kite_spin` [rad/s] gives about `z`,
and its radial `stretch = ṙ/|r|` [1/s]. Where the span comes within about 2 degrees of
`z` the heading rate fades to zero, and a kite at its base point gets a frame that
neither turns nor stretches, as does `base_w = nothing`, for a kite no transform moves.
"""
function small_earth_frame(base_w, kite_pos, kite_vel, kite_span, kite_spin)
    pos, vel = collect(kite_pos), collect(kite_vel)
    isnothing(base_w) && return (; pos, vel, spin = zeros(3), stretch = 0.0)
    radius = pos .- collect(base_w)
    radius_sq = max(radius ⋅ radius, 1e-6)
    stretch = (radius ⋅ vel) / radius_sq
    z = radius ./ sqrt(radius_sq)
    z_rate = (vel .- stretch .* radius) ./ sqrt(radius_sq)
    span, spin = collect(kite_span), collect(kite_spin)
    span_z = span ⋅ z
    heading_rate = (spin ⋅ z - span_z * (spin ⋅ span - (span × z) ⋅ z_rate)) /
        max(1 - span_z^2, 1e-3)
    return (; pos, vel, spin = (radius × vel) ./ radius_sq .+ heading_rate .* z,
            stretch)
end

"""
    wing_axes(wing)

The body-to-world rotation of the body whose outputs `wing` holds, from its
column-major `frame`.
"""
wing_axes(wing) = reshape(collect(wing.frame), 3, 3)

"""
    flight_frame(wing, base)

The [`small_earth_frame`](@ref) of the body whose outputs `wing` holds — `frame`, `com`,
`com_velocity` and `omega_w`, as a body supplies them — about the `pos` of its tether's
base point `base`, or `nothing` for a wing no transform moves.
"""
flight_frame(wing, base) =
    small_earth_frame(isnothing(base) ? nothing : base.pos, wing.com, wing.com_velocity,
                      wing_axes(wing)[:, 2], wing.omega_w)

"""
    damping_base_position(base, position_of)

The position [m] of the [`transform_base`](@ref) `base`, `position_of(base)` for a
point: zeros for the world origin, `nothing` for no base.
"""
damping_base_position(base, position_of) =
    isnothing(base) ? nothing : base == 0 ? zeros(3) : collect(position_of(base))

"""
    frame_velocity(frame, pos)

The velocity [m/s] at `pos` [m] of a point fixed in the [`small_earth_frame`](@ref)
`frame`, which stretches radially with the tether: `vel + spin × d + stretch · d` with
`d = pos − frame.pos`.
"""
function frame_velocity(frame, pos)
    offset = collect(pos) .- frame.pos
    return frame.vel .+ frame.spin × offset .+ frame.stretch .* offset
end

"""
    body_frame_damp_accel(vel, body_damp, orientation, frame, pos)

Body-frame damping acceleration `R·(coeff ⊙ (Rᵀ·(vel − v_frame)))` of a point at
`pos`, with `v_frame` the [`frame_velocity`](@ref) there of the frame it damps against.
"""
body_frame_damp_accel(vel, body_damp, orientation, frame, pos) =
    orientation * (collect(body_damp) .*
        (orientation' * (collect(vel) .- frame_velocity(frame, pos))))

"""
    WingNodePoint(sam, params, inputs, idx; name)

A free particle tied to a wing, a node of it or a point of its tether, bridle or KCU
chain ([`damping_wings`](@ref)): the shared [`Particle`](@ref) motion plus the
body-frame damping `point_eqs!` adds for a point that damps against its wing's frame
rather than the world, through [`wing_frame_damping`](@ref). Its aerodynamic force
arrives at `force_in` from [`ParticleWingAero`](@ref), like any other load.
"""
function WingNodePoint(sam, params, inputs, idx; name)
    io = point_variables()
    frame_damping = wing_frame_damping(params, idx, inputs, io.pos, io.vel)
    pars = point_particle_params(params, idx)
    eqs = [dynamic_point_dynamics(sam, io.pos, io.vel, io.force_in,
               pars.extra_mass + io.mass_in, pars, io.net_force; frame_damping);
           point_wind_eqs(sam, params, idx, io)]
    vars = [io.pos, io.vel, io.force_in, io.mass_in, io.drag_in, io.total_drag,
            io.wind_vec, io.net_force, input_unknowns(inputs)...]
    return System(eqs, t, vars, param_unknowns(params); name)
end

"""
    wing_frame_damping(params, idx, inputs, pos, vel) -> accel

The [`body_frame_damp_accel`](@ref) of point `idx` at `pos` moving at `vel` against the
[`flight_frame`](@ref) of the wing its `inputs` name `wing`, about the tether base they
name `base`; zero where they name no wing.
"""
function wing_frame_damping(params, idx, inputs, pos, vel)
    isnothing(inputs.wing) && return zeros(3)
    return body_frame_damp_accel(vel, params.points[idx].body_frame_damping,
                                 wing_axes(inputs.wing),
                                 flight_frame(inputs.wing, inputs.base), pos)
end
