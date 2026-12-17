# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_per_point_wind.jl - Wind set per point (PerPointWind)
#
# Verifies:
# 1. A uniform per-point wind reproduces the height profile of a constant law
# 2. A segment's tether drag flies in the mean of its two endpoints' winds
# 3. A wind written between steps reaches that step's own point

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3
using KiteUtils
using LinearAlgebra

# Two free points on a stiff vertical segment: both carry point drag (area,
# drag_coeff) and the segment carries tether drag, so every wind consumer is live.
PER_POINT_WIND_YAML = """
##############################
## Per-Point Wind Test #######
##############################

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
  data:
    - [point_top, [0.0, 0.0, 60.0], DYNAMIC, nothing, nothing, 0.5, 0.0, 0.0, 0.02, 1.0]
    - [point_bottom, [0.0, 0.0, 50.0], DYNAMIC, nothing, nothing, 0.5, 0.0, 0.0, 0.02, 1.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping, compression_frac]
  data:
    - [vert_segment, point_top, point_bottom, 10.0, 4.0, 100000.0, 100.0, 0.1]
"""

"""
Step a fresh model on `wind_mode` and return both points' position and velocity.
`winds` gives the per-point wind written before every step, and `point_drag=false`
zeroes the points' own drag area so only the segment's tether drag acts.
"""
function stepped_state(set, yaml_path, wind_mode; steps = 40, dt = 0.05,
                       winds = nothing, point_drag = true)
    sys, transforms = load_authoring(yaml_path;
        name = "per_point_wind_test", set)
    sam = SymbolicAWEModel(set, sys; transforms, wind_mode)
    test_init!(sam; prn=false)
    points = eachindex(sam.definition.points)
    point_drag || foreach(i -> set_run_value!(sam, :points, i, :area, 0.0), points)
    for _ in 1:steps
        isnothing(winds) || for (i, wind) in zip(points, winds)
            set_run_value!(sam, :points, i, :wind_vec, wind)
        end
        next_step!(sam; dt, vsm_interval=0)
    end
    return [run_value(sam, :points, i, :pos_w) for i in points],
           [run_value(sam, :points, i, :vel_w) for i in points]
end

@testset "Per-point wind tests" begin
    tmpdir = mktempdir()
    yaml_path = joinpath(tmpdir, "per_point_wind_geometry.yaml")
    write(yaml_path, PER_POINT_WIND_YAML)

    data_path_before = get_data_path()
    set_data_path(tmpdir)
    set = beam_settings(; abs_tol=1e-9, rel_tol=1e-9, g_earth=0.0, use_wind_vec=true,
                        wind_vec=[10.0, 0.0, 0.0])
    uniform = [KVec3(set.wind_vec), KVec3(set.wind_vec)]

    # ========================================================================
    # A uniform per-point wind is the constant profile law
    # ========================================================================
    @testset "Uniform per-point wind matches the constant profile" begin
        profile_pos, profile_vel = stepped_state(set, yaml_path, ProfileWind())
        per_point_pos, per_point_vel =
            stepped_state(set, yaml_path, PerPointWind(); winds = uniform)

        for k in eachindex(profile_pos)
            @test per_point_pos[k] ≈ profile_pos[k] rtol=1e-6
            @test per_point_vel[k] ≈ profile_vel[k] rtol=1e-6
        end
        # The wind actually drove the points downwind, so the parity is not a
        # comparison of two systems that both did nothing.
        @test profile_vel[1][1] > 1.0
    end

    # ========================================================================
    # A segment's drag flies in the mean of its endpoints' winds
    # ========================================================================
    @testset "Tether drag takes the mean of the two endpoints" begin
        split = [KVec3(20.0, 0.0, 0.0), KVec3(0.0, 0.0, 0.0)]
        mean_pos, mean_vel = stepped_state(set, yaml_path, PerPointWind();
            winds = uniform, point_drag = false)
        split_pos, split_vel = stepped_state(set, yaml_path, PerPointWind();
            winds = split, point_drag = false)

        for k in eachindex(mean_pos)
            @test split_pos[k] ≈ mean_pos[k] rtol=1e-6
            @test split_vel[k] ≈ mean_vel[k] rtol=1e-6
        end
        @test mean_vel[1][1] > 0.1
        # Only the segment pushes, and it pushes both endpoints alike.
        @test split_vel[1][1] ≈ split_vel[2][1] rtol=1e-6
    end

    # ========================================================================
    # A wind written per point acts at that point
    # ========================================================================
    @testset "Per-point wind drives its own point" begin
        windward = [KVec3(20.0, 0.0, 0.0), KVec3(0.0, 0.0, 0.0)]
        _, vel = stepped_state(set, yaml_path, PerPointWind();
                               steps = 20, winds = windward)
        @test vel[1][1] > vel[2][1]          # the windward point leads
        @test vel[2][1] > 0.0                # dragged along by the segment
        @test vel[1][1] < windward[1][1]     # but not faster than its own wind

        _, reversed = stepped_state(set, yaml_path, PerPointWind();
                                    steps = 20, winds = reverse(windward))
        @test reversed[2][1] > reversed[1][1]
    end

    set_data_path(data_path_before)
end
