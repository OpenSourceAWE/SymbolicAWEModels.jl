# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_segment_nonlinear.jl - Validate a nonlinear segment spring: `unit_stiffness`
# as a callable force law F(ε) of the axial strain ε = (len − l0)/l0 (returning
# force [N]), as opposed to a constant per-unit stiffness. A mass hangs on one
# vertical segment under gravity; at equilibrium the spring tension balances mg,
# which fixes ε via the supplied law, so the settled length has a closed form.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, KiteGeometry
using KiteUtils
using LinearAlgebra

# Step until the hanging mass is at rest, so the comparison is limited by the
# spring law, not by an unconverged transient.
function settle!(sam, point; dt=0.01, max_steps=8000, vtol=1e-8)
    for _ in 1:max_steps
        next_step!(sam; dt, vsm_interval=0)
        norm(run_value(sam, :points, point, :vel_w)) < vtol && break
    end
end

@testset "Nonlinear segment spring" begin
    tmpdir = mktempdir()
    set_data_path(tmpdir)
    set = beam_settings(; abs_tol=1e-8, rel_tol=1e-8)

    rest_length = 2.0
    mass = 3.0
    damping = 500.0
    diameter = 0.001
    weight = mass * set.g_earth

    # Force law F(ε) = c1·ε [N]; piecewise-linear in ε so the LinearInterpolation
    # is exact, and the strain argument (not a constant) is what's exercised.
    c1 = 3000.0
    knots = collect(-0.05:0.005:0.05)
    force_law = SymbolicAWEModels.LinearInterpolation(c1 .* knots, knots)

    ground = Point(; name=:ground, pos_ENU=KVec3(0.0, 0.0, 0.0), fixed=true)
    hang = Point(; name=:hang, pos_ENU=KVec3(0.0, 0.0, -rest_length), extra_mass=mass)
    spring = KiteGeometry.line_segment(:spring, (:ground, :hang), set;
                                       rest_length=rest_length, diameter,
                                       unit_stiffness=force_law, density=0.0,
                                       model=SegmentSpring(; unit_damping=damping))
    sys = system_definition("segment_nl_test", set;
        points=[ground, hang], segments=[spring])

    @testset "Model setup" begin
        @info "Wiring: one segment with a callable (nonlinear) unit_stiffness."
        @test length(sys.segments) == 1
        unit_stiffness = run_value(SymbolicAWEModel(set, sys), :segments, :spring,
                                   :unit_stiffness)
        @test !(unit_stiffness isa Real)
        @test sys.points[:hang].extra_mass == mass
    end

    sam = SymbolicAWEModel(set, sys)

    @testset "Hanging-mass equilibrium" begin
        test_init!(sam; prn=false)
        settle!(sam, :hang)
        # Tension balances gravity: c1·ε = m·g ⇒ ε = mg/c1, len = l0·(1+ε).
        strain = weight / c1
        expected_z = -rest_length * (1 + strain)
        node_pos = run_value(sam, :points, :hang, :pos_w)
        @info("F(ε)=c1·ε balances mg ⇒ len=l0(1+mg/c1).", measured=node_pos[3],
              expected=expected_z)
        @test node_pos[3] ≈ expected_z rtol=1e-4
        @test abs(node_pos[1]) < 1e-6 && abs(node_pos[2]) < 1e-6
    end

    @testset "Route 2 tether propagation" begin
        tether_len = 3.0
        end_mass = 3.0
        ground2 = Point(; name=:ground, pos_ENU=KVec3(0.0, 0.0, 0.0), fixed=true)
        end_pt = Point(; name=:mass, pos_ENU=KVec3(0.0, 0.0, -tether_len),
                       extra_mass=end_mass)
        points_t = KiteGeometry.Point[ground2, end_pt]
        segments_t0 = KiteGeometry.Segment[]
        line = KiteGeometry.expand_tether!(points_t, segments_t0,
            fill(nothing, length(points_t)), :line, :ground, :mass, 3, set;
            model=KiteGeometry.NoModel(),
            segment_model=SegmentSpring(; unit_damping=200.0),
            diameter=0.005, unit_stiffness=force_law, density=724.0)
        sys_t = system_definition("tether_nl_test", set;
            points=points_t, segments=segments_t0, tethers=[line])

        @info "Route 2 tether: callable unit_stiffness fanned out to every segment."
        @test length(sys_t.segments) == 3
        sam_t = SymbolicAWEModel(set, sys_t)
        stiffnesses = [run_value(sam_t, :segments, k, :unit_stiffness)
                       for k in eachindex(sys_t.segments)]
        @test all(!(stiffness isa Real) for stiffness in stiffnesses)
        @test all(stiffness === force_law for stiffness in stiffnesses)

        test_init!(sam_t; prn=false)
        settle!(sam_t, :mass)
        # Uniform tension ≈ end weight: each segment strains ε = mg/c1, so the
        # whole line stretches to total_l0·(1+ε) (tiny segment mass perturbs it).
        strain = end_mass * set.g_earth / c1
        expected_z = -tether_len * (1 + strain)
        node_z = run_value(sam_t, :points, :mass, :pos_w)[3]
        @info("Hanging tether: total length = l0(1+mg/c1).", measured=node_z,
              expected=expected_z)
        @test node_z ≈ expected_z rtol=5e-3
    end

    rm(tmpdir; recursive=true)
end
nothing
