# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
Saddle form relaxation: diamond mesh with fixed boundary nodes
and saddle z-profile, relaxed to equilibrium via dynamic simulation.
"""

using Pkg
if Base.active_project() != joinpath(@__DIR__, "Project.toml")
    Pkg.activate(@__DIR__)
end

using GLMakie
using MakieControlPlots
using KiteUtils: azimuth_east, calc_elevation, init!, next_step!, update_sys_state!,
                 structural_geometry_file
using SymbolicAWEModels
import SymbolicAWEModels: Point  # resolve ambiguity with GLMakie
using LinearAlgebra
using YAML

"""
    load_saddle(yaml_file)

Read the mesh and its parameters from `yaml_file`: the points and segments,
built with the spring, node and simulation values of its `params` block, and
those values as a `Dict`. Every key of `params` is required. With
`prestretch: true`, the rest length of each segment is `PRESTRETCH` times its
length at the start, instead of `rest_length`.
"""
const PRESTRETCH = 0.98  # rest length over start length, with prestretch: true

function load_saddle(yaml_file)
    data = YAML.load_file(yaml_file)
    params = data["params"]
    param(key) = haskey(params, key) ? params[key] :
        error("$yaml_file: params has no $key")
    unit_stiffness, unit_damping, diameter, rest_length,
        compression_frac, default_mass, world_frame_damping =
        (Float64(param(key)) for key in ("unit_stiffness",
            "unit_damping", "diameter", "rest_length",
            "compression_frac", "mass", "world_frame_damping"))
    prestretch = param("prestretch")
    prestretch isa Bool ||
        error("$yaml_file: prestretch must be true or false")
    nodes = data["nodes"]
    one_based = get(data, "one_based", true)

    points = Point[]
    for (i, n) in enumerate(nodes)
        pos = [Float64(n["x"]), Float64(n["y"]),
               Float64(n["z"])]
        is_fixed = get(n, "fixed", false)
        mass = Float64(get(n, "mass", default_mass))
        type = is_fixed ? STATIC : DYNAMIC
        kw = is_fixed ? (; extra_mass=mass) :
            (; extra_mass=mass,
               world_frame_damping=world_frame_damping)
        push!(points, Point(i, pos, type; kw...))
    end

    segments = Segment[]
    for (sid, c) in enumerate(data["connections"])
        pi_idx = Int(c["i"]); pj_idx = Int(c["j"])
        if !one_based
            pi_idx += 1; pj_idx += 1
        end
        l0 = prestretch ? PRESTRETCH * norm(points[pj_idx].pos_ENU -
                                             points[pi_idx].pos_ENU) :
             rest_length
        push!(segments, Segment(sid, pi_idx, pj_idx,
            unit_stiffness, unit_damping, diameter;
            l0, compression_frac))
    end

    return points, segments, params
end

"""
    run_saddle(; yaml_file)

Relax the saddle form of `yaml_file`, by default the `structural_geometry`
named in data/saddle_form/system.yaml.
"""
function run_saddle(; yaml_file=nothing)
    project_dir = dirname(@__DIR__)
    set_data_path(joinpath(project_dir, "data",
                           "saddle_form"))
    set = Settings("system.yaml")
    if isnothing(yaml_file)
        yaml_file = joinpath(get_data_path(),
                             structural_geometry_file("system.yaml"))
    end
    points, segments, params = load_saddle(yaml_file)
    set.v_wind = Float64(params["v_wind"])
    set.g_earth = Float64(params["g_earth"])
    set.l_tether = Float64(params["l_tether"])
    n_steps = Int(params["n_steps"])

    sys = SystemStructure("saddle_form", set;
                          points, segments)
    sam = SymbolicAWEModel(set, sys)
    init!(sam; remake=false)

    logger = Logger(sam, n_steps)
    sys_state = SysState(sam)

    for i in 1:n_steps
        next_step!(sam)
        update_sys_state!(sys_state, sam)
        sys_state.time = i / set.sample_freq
        log!(logger, sys_state)
    end

    save_log(logger, "saddle_form")
    syslog = load_log("saddle_form")
    scene = replay(syslog, sam.sys_struct)
    display(scene)

    fixed = Set(i for (i, p) in enumerate(points)
                if p.type == STATIC)
    disp = [norm(sam.sys_struct.points[i].pos_w .-
                 points[i].pos_ENU)
            for i in eachindex(points) if i ∉ fixed]
    avg = sum(disp) / length(disp)
    @info "Relaxation" max_disp=round(maximum(disp);
        digits=4) avg_disp=round(avg; digits=4)
    return sam
end

sam = run_saddle()
@info "Type 'sam' to inspect the final model."
