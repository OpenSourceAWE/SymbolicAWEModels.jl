# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Body loads assembly + integration overrides; delegates to `rigid_body_eqs!`.

"""
    body_eqs!(sam, eqs, defaults, params, initial; pos, kwargs...)

Generate the differential equations for each body of the run `sam`, whose points are at
`pos`. Loads are the accumulated tube wrench (`body_force`/`body_moment`, filled by the
tube equations) plus gravity (`-g·total_mass` at the COM) and the external wrench
(`ext_force_w` world, `ext_force_b`/`ext_moment_b` body). `STATIC` bodies are frozen;
the rest integrate through [`body_integration`](@ref), damped against the
[`small_earth_frame`](@ref) of the wing they fly with.
"""
function body_eqs!(
    sam, eqs, defaults, params, initial;
    pos, body_force, body_moment,
    body_com_w, body_com_vel, body_com_acc, body_Q_p_to_w, body_ω_p, body_α_p,
    body_pos_w, body_vel_w, body_acc_w, body_ω_b, body_α_b, body_Q_b_to_w,
    body_R_b_to_w, body_R_p_to_w, body_moment_p, body_Q_p_vel,
)
    for idx in eachindex(sam.definition.bodies)
        # Bind body-frame outputs for every body (mtkcompile may integrate them, not principal).
        defaults = [
            defaults
            bind_initial!(initial.bodies[idx].pos_w, collect(body_pos_w[:, idx]))
            bind_initial!(initial.bodies[idx].vel_w, collect(body_vel_w[:, idx]))
            bind_initial!(initial.bodies[idx].R_b_to_w, body_R_b_to_w[:, :, idx])
        ]
        # KINEMATIC bodies (particle wings) are pose-fitted by wing_eqs!, not here.
        # Their slaved COM can still survive as a tearing iteration variable, so it
        # needs a u0 guess (build_initializeprob=false runs no DAE init to fill it).
        if body_type(sam, idx) == KINEMATIC
            defaults = [
                defaults
                bind_initial!(initial.bodies[idx].com_w, collect(body_com_w[:, idx]))
                bind_initial!(initial.bodies[idx].com_vel, collect(body_com_vel[:, idx]))
            ]
            continue
        end
        mass = params.bodies[idx].total_mass
        R_b_to_w = collect(body_R_b_to_w[:, :, idx])

        # Loads at / about the COM (world frame).
        gravity_w = Num[0, 0, -params.set.g_earth * mass]
        force_w = collect(body_force[:, idx]) .+ gravity_w .+
            collect(params.bodies[idx].ext_force_w) .+
            R_b_to_w * collect(params.bodies[idx].ext_force_b)
        moment_w = collect(body_moment[:, idx]) .+
            R_b_to_w * collect(params.bodies[idx].ext_moment_b)

        parent = parent_body(sam, idx)
        frame = flight_frame(flight_sources(sam, idx, pos;
            body_com_w, body_com_vel, body_R_b_to_w, body_ω_b)...)
        (; ω_kinematic, d_ω_p, d_com_w, d_com_vel) = body_integration(
            params, idx, body_com_w[:, idx], body_com_vel[:, idx],
            body_ω_p[:, idx], body_α_p[:, idx], body_com_acc[:, idx],
            collect(body_R_p_to_w[:, :, idx]); frame,
            frozen=(body_type(sam, idx) == STATIC),
            wing_frame = parent == 0 ? nothing : collect(body_R_b_to_w[:, :, parent]))

        eqs, defaults = rigid_body_eqs!(
            eqs, defaults, idx;
            force_w, moment_w,
            inertia_p=params.bodies[idx].inertia_principal, mass,
            apparent_mass=params.bodies[idx].apparent_mass +
                          params.bodies[idx].entrained_mass,
            R_b_to_p=params.bodies[idx].R_b_to_p,
            com_offset_b=params.bodies[idx].total_com_offset_b,
            com_w=body_com_w, com_vel=body_com_vel,
            Q_p_to_w=body_Q_p_to_w, ω_p=body_ω_p,
            com_acc=body_com_acc, α_p=body_α_p, R_p_to_w=body_R_p_to_w,
            moment_p=body_moment_p, Q_p_vel=body_Q_p_vel,
            R_b_to_w=body_R_b_to_w,
            wing_pos=body_pos_w, wing_vel=body_vel_w, wing_acc=body_acc_w,
            ω_b=body_ω_b, α_b=body_α_b, Q_b_to_w=body_Q_b_to_w,
            initial_com_w=initial.bodies[idx].com_w,
            initial_com_vel=initial.bodies[idx].com_vel,
            initial_Q_p_to_w=initial.bodies[idx].Q_p_to_w,
            initial_ω_p=initial.bodies[idx].ω_p,
            ω_kinematic, d_ω_p, d_com_w, d_com_vel,
        )
    end
    return eqs, defaults
end
