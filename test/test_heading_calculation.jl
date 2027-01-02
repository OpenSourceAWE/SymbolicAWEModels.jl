# Copyright (c) 2025 Bart van de Lint, Jelle Poland
# SPDX-License-Identifier: LGPL-3.0-only

"""
Test the heading and the course of a wing.

Both are KiteUtils' `calc_heading` and `calc_course` at the wing's position from its base,
and stay finite, derivatives included, straight above it.

Also places a body through `place!` from a near-vertical CAD pose, where the tether frame
the pose sits in is degenerate, and verifies it lands on the transform's heading.
"""

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

using Test
using LinearAlgebra
using KiteUtils
using SymbolicAWEModels
using SymbolicAWEModels: ForwardDiff, Symbolics, quaternion_to_rotation_matrix,
                         wing_scalar_kinematics
using SymbolicAWEModels.KiteGeometry: calc_R_t_to_w

"""The heading and course [rad] of a wing at `rel_pos` [m] from its base, with the attitude
`R_b_to_w` and the velocity `vel` [m/s]."""
function heading_and_course(rel_pos, R_b_to_w, vel)
    (; heading, course) = wing_scalar_kinematics(; rel_pos,
        R_t_to_w=calc_R_t_to_w(rel_pos), R_v_to_w=Matrix(1.0I, 3, 3), R_b_to_w, vel,
        acc=zeros(3), omega_b=zeros(3), alpha_b=zeros(3), va_b=[1.0, 0.0, 0.0],
        twist_offset=0.0)
    return [heading, course]
end

"""KiteUtils' heading [rad] of the attitude `R_b_to_w` at `rel_pos` [m] from the base."""
kite_utils_heading(R_b_to_w, rel_pos) = KiteUtils.calc_heading(R_b_to_w,
    calc_elevation(rel_pos), azimuth_east(rel_pos); respos=false)

"""The attitude with its nose along `nose` and its z axis along `radial`, unit vectors."""
facing(nose, radial) = hcat(-nose, cross(radial, -nose), radial)

"""The heading [rad] `place!` gives a body authored `dx` [m] beside the vertical through
`base_pos`, for a transform that asks for `target_heading`."""
function placed_heading(set, base_pos, dx, target_heading)
    cad_pos = base_pos + [dx, 0.0, 51.0]
    kite = Body(; name=:kite, pos_ENU=cad_pos, extra_mass=1.0,
                extra_inertia_KA=Matrix(Diagonal(ones(3))))
    points = [Point(; name=:ground, pos_ENU=base_pos, fixed=true),
              Point(; name=:kite_origin, pos_ENU=cad_pos, body=:kite,
                    model=PointModel(; anchor_b=zeros(3)))]
    transforms = [Transform(; name=:main_tf, elevation=deg2rad(70),
                      azimuth=deg2rad(20), heading=target_heading, base_pos,
                      base_point=1, rot_point=[2 => 1.0], body=1, points=[2],
                      bodies=[1])]

    sys = system_definition("near_vertical_heading", set;
        points, bodies=[kite])
    place!(sys, transforms)

    placed = sys.bodies[:kite]
    return kite_utils_heading(quaternion_to_rotation_matrix(placed.Q_KA2ENU),
                              placed.pos_ENU - sys.points[:ground].pos_ENU)
end

@testset "Heading and course" begin
    @testset "are KiteUtils' at any position, attitude and velocity" begin
        vel = [12.0, -7.0, 5.0]
        quaternions = normalize.(([1.0, 2.0, 3.0, 4.0], [3.0, -1.0, 0.5, 2.0]))
        for elevation in deg2rad.(-70:35:70), azimuth in deg2rad.(-170:40:170),
            quaternion in quaternions

            rel_pos = 100 .* [cos(elevation) * cos(azimuth), cos(elevation) * sin(azimuth),
                              sin(elevation)]
            R_b_to_w = quaternion_to_rotation_matrix(quaternion)
            course = KiteUtils.calc_course(vel, elevation, azimuth; respos=false)
            difference = heading_and_course(rel_pos, R_b_to_w, vel) -
                         [kite_utils_heading(R_b_to_w, rel_pos), course]
            @test rem2pi.(difference, RoundNearest) ≈ zeros(2) atol=1e-10
        end
    end

    @testset "are 0° towards zenith and +90° to the right from the ground station" begin
        rel_pos = [80.0, 0.0, 60.0]
        radial = normalize(rel_pos)
        zenith = [-0.6, 0.0, 0.8]
        right = [0.0, -1.0, 0.0]
        for (direction, angle) in ((zenith, 0), (right, π / 2), (-right, -π / 2))
            @test heading_and_course(rel_pos, facing(direction, radial), 20 .* direction) ≈
                  [angle, angle] atol=1e-10
        end
    end

    @testset "are finite with their derivatives straight above the base" begin
        nose = [cos(0.3), sin(0.3), 0.0]
        R_b_to_w = facing(nose, [0.0, 0.0, 1.0])
        vel = 20 .* nose
        angles(state) = heading_and_course(state[1:3], reshape(state[4:12], 3, 3),
                                           state[13:15])
        above = [[0.0, 0.0, 100.0]; vec(R_b_to_w); vel]
        beside = [[1e-5, 0.0, 100.0]; vec(R_b_to_w); vel]
        @test angles(above) ≈ angles(beside) atol=1e-6
        derivatives = ForwardDiff.jacobian(angles, above)
        @test all(isfinite, derivatives)

        state = Symbolics.variables(:state, 1:length(above))
        symbolic_derivatives = Symbolics.jacobian(angles(state), state)
        evaluate = Symbolics.build_function(symbolic_derivatives, state;
                                            expression=Val(false))[1]
        @test evaluate(above) ≈ derivatives atol=1e-10
    end
end

@testset "A body authored near-vertically is placed at its transform's heading" begin
    # `Settings` reads through the process-wide data path; leave it as found.
    prev_data_path = get_data_path()
    set_data_path(joinpath(dirname(@__DIR__), "data", "2plate_kite"))
    set = Settings("system.yaml")
    set_data_path(prev_data_path)

    target_heading = deg2rad(30)
    for base_pos in (zeros(3), [10.0, -5.0, 3.0]), dx in (0.0, 1e-3, -1e-3, 1e-2, -1e-2)
        @test placed_heading(set, base_pos, dx, target_heading) ≈ target_heading atol=1e-10
    end
end
nothing
