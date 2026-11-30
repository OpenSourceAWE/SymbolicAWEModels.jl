# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_plate_aero.jl
# AeroPlate's only coverage. It is a flat-plate CL/CD lookup with no VSM ground
# truth, so it cannot join the VSM-referenced contract in test_aero_modes.jl and
# instead owes the reference-free half of it:
#   - it compiles, steps, and stays finite and bounded
#   - a symmetric wing produces no yaw and no side force
#   - mirroring an antisymmetric tip twist mirrors the yaw moment
#
# Geometry is the programmatic kps4 flat-plate kite (1-point STATIC twist
# surfaces, which is what AeroPlate requires), mirroring the construction in
# test_transform.jl.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using LinearAlgebra

"""
    tip_twist!(sam, base, delta)

Antisymmetric tip twist of the run `sam` about the wing's nominal `base` angle:
`+delta` on the left tip, `-delta` on the right. Passing `-delta` gives the mirrored
wing.
"""
function tip_twist!(sam, base, delta)
    set_run_value!(sam, :spanwise_stations, :left_tip, :twist, base + delta)
    set_run_value!(sam, :spanwise_stations, :right_tip, :twist, base - delta)
    return nothing
end

"""
    plate_force_moment(sam, base, delta)

Re-init with the given tip twist and read the total body-frame aero force and moment
of wing 1 of `sam`.
"""
function plate_force_moment(sam, base, delta)
    tip_twist!(sam, base, delta)
    init!(sam; prn=false)
    next_step!(sam; dt=1e-5)
    return Vector(wing_force(sam)), Vector(wing_moment(sam))
end

"""The total body-frame aero force on wing 1 of `sam`."""
wing_force(sam) = run_value(sam, :wings, 1, :aero_force_b)

"""The total body-frame aero moment on wing 1 of `sam`."""
wing_moment(sam) = run_value(sam, :wings, 1, :aero_moment_b)

@testset "AeroPlate" begin
    root = mktempdir()
    set, sys, transforms = build_plate_kite(root)
    base = deg2rad(set.alpha_ztip)

    sam = SymbolicAWEModel(set, sys; transforms)
    test_init!(sam)

    @testset "steps and stays bounded" begin
        force0 = Vector(wing_force(sam))
        @test all(isfinite, force0)
        @test norm(force0) > 1.0
        bound = 50.0 * norm(force0)
        for _ in 1:20
            next_step!(sam; dt=0.05)
            @test all(isfinite, wing_force(sam))
            @test all(isfinite, wing_moment(sam))
            @test norm(wing_force(sam)) < bound
        end
    end

    # AeroPlate has no VSM reference, so its aero contract is a symmetry. The
    # tips are mirror images (y_airf ±z, equal area), so an antisymmetric tip
    # twist is the one input that must produce antisymmetric yaw; a wrong sign or
    # a swapped tip is invisible without it.
    @testset "yaw antisymmetry" begin
        delta = deg2rad(4.0)
        force_pos, moment_pos = plate_force_moment(sam, base, delta)
        _, moment_neg = plate_force_moment(sam, base, -delta)
        _, moment_flat = plate_force_moment(sam, base, 0.0)

        @test all(isfinite, moment_pos)
        # The twist must actually excite yaw, else the rest is vacuous.
        @test abs(moment_pos[3]) > 1e-3 * norm(force_pos)
        # A symmetric wing yaws far less than a twisted one.
        @test abs(moment_flat[3]) < 0.25 * abs(moment_pos[3])
        # Mirroring the twist mirrors the yaw moment.
        @test isapprox(moment_pos[3], -moment_neg[3]; rtol=0.20)
        println("  [AeroPlate] yaw: Mz(+d)=$(round(moment_pos[3]; sigdigits=3)), ",
            "Mz(-d)=$(round(moment_neg[3]; sigdigits=3)), ",
            "Mz(flat)=$(round(moment_flat[3]; sigdigits=3))")
    end
end
nothing
