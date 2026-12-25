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
using SymbolicAWEModels: KernelBackend, MonolithBackend, create_plate_interpolations
using KiteUtils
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
    end

    @testset "polars of the caller's own keep the row's drag_corr and no shared plate" begin
        polars = create_plate_interpolations(set.alpha_cl, set.cl_list, set.cd_list;
                                             alpha_cd=set.alpha_cd)
        aero = Dict(:plate_wing => AeroPlate(polars...))
        first_plate, second_plate = (SymbolicAWEModel(set, sys; transforms, aero).aero[1]
                                     for _ in 1:2)
        @test first_plate.drag_corr == sys.wings[1].model.drag_corr
        @test first_plate !== second_plate
    end

    @testset "a drag_corr set between steps reaches the next, $(nameof(typeof(backend)))" for
            backend in (MonolithBackend(), KernelBackend())
        live = SymbolicAWEModel(set, sys; transforms, backend)
        test_init!(live; prn=false)
        next_step!(live; dt=1e-5)
        drag() = wind_frame_force(wing_force(live), run_value(live, :wings, 1, :va_b)).drag
        before = drag()
        live.aero[1].drag_corr *= 2
        next_step!(live; dt=1e-5)
        @test drag() > 1.2 * before
    end

    @testset "a station whose chord is oblique to its span turns it rigidly" begin
        tip = sys.spanwise_stations[:right_tip]
        function tip_twisted_force(chord, twist)
            tip.chord, tip.twist = chord, twist
            oblique = SymbolicAWEModel(set, sys; transforms)
            init!(oblique; prn=false)
            next_step!(oblique; dt=1e-5)
            return Vector(wing_force(oblique))
        end
        # The tip's `y_airf` is -z, so its twist leaves the chord's z-component alone.
        twist = deg2rad(20.0)
        twisted = tip_twisted_force([1.0, 0.0, 0.4], twist)
        @test twisted ≈ tip_twisted_force([cos(twist), -sin(twist), 0.4], 0.0) rtol=1e-6
        @test !isapprox(twisted, tip_twisted_force([1.0, 0.0, 0.4], 0.0); rtol=0.01)
    end
end
nothing
