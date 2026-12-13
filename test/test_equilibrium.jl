# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_equilibrium.jl - find_equilibrium!, the quasi-steady state at a held pose

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KernelBackend, EquilibriumProblem, loads_at!, next_input,
                         generalized_force, kite_load, sync_aero_params!, KiteGeometry
using KiteUtils
using LinearAlgebra
using Base.CoreLogging: NullLogger, with_logger

"""
    kernel_2plate(geometry) -> SymbolicAWEModel

The 2plate kite of the structural `geometry` file on the `KernelBackend`.
"""
function kernel_2plate(geometry)
    sys, set, vsm_set, transforms = load_2plate_sys("2plate_kite"; geometry)
    return SymbolicAWEModel(set, sys; transforms, vsm_set, backend = KernelBackend())
end

"""
    start_at!(sam; elevation, v_wind) -> SymbolicAWEModel

`sam` placed at `elevation` [deg], azimuth and heading zero, in a wind of `v_wind`
[m/s], with its winches braked.
"""
function start_at!(sam; elevation, v_wind)
    sam.set.v_wind = v_wind
    transform = sam.transforms[1]
    transform.elevation = deg2rad(elevation)
    transform.azimuth = 0.0
    transform.heading = 0.0
    place!(sam)
    init!(sam; prn = false)
    foreach(idx -> set_run_value!(sam, :winches, idx, :brake, 1.0),
            eachindex(sam.definition.winches))
    return sam
end

"""Give every point of `sam` the world-frame `damping` [1/s] on all three axes."""
damp_points!(sam, damping) =
    foreach(eachindex(sam.definition.points)) do idx
        set_run_value!(sam, :points, idx, :world_frame_damping, fill(damping, 3))
    end

"""The free point positions of `sam`'s ODE state, one column per point."""
point_positions(sam) =
    reshape(sam.integrator.u[EquilibriumProblem(sam).layout.position], 3, :)

"""The largest distance between matching columns of `a` and `b`."""
largest_distance(a, b) = maximum(norm.(eachcol(a .- b)))

"""
    stretch!(sam, factor)

Move every free point and body of `sam` radially away from the base by `factor`, a
start off the equilibrium that leaves the pose unturned.
"""
function stretch!(sam, factor)
    problem = EquilibriumProblem(sam)
    u = copy(sam.integrator.u)
    positions = reshape(view(u, problem.layout.position), 3, :)
    for position in eachcol(positions)
        position .= problem.base .+ factor .* (position .- problem.base)
    end
    SymbolicAWEModels.settle!(sam, u)
    return sam
end

# `init!` writes the assembled model under the data path; an earlier test file may
# have left it on a directory it has since removed.
data_path = joinpath(mktempdir(), "2plate_kite")
cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path)
set_data_path(data_path)

particle = kernel_2plate("particle_structural_geometry.yaml")
rigid = kernel_2plate("rigid_structural_geometry.yaml")

@testset "find_equilibrium!" begin
    @testset "a hanging kite settles where a long damped run comes to rest" begin
        start_at!(particle; elevation = -90.0, v_wind = 0.0)
        start = point_positions(particle)
        start_state = copy(particle.integrator.u)
        result = find_equilibrium!(particle)
        @test result.converged
        equilibrium = point_positions(particle)
        SymbolicAWEModels.settle!(particle, start_state)
        damp_points!(particle, 2.0)
        for _ in 1:6000
            next_step!(particle; dt = 0.05)
        end
        damp_points!(particle, 0.0)
        @test largest_distance(point_positions(particle), equilibrium) < 2e-3
        @test largest_distance(equilibrium, start) > 0.1
    end

    # At both elevations the rigid kite starts stalled.
    @testset "a $name kite in wind at $(elevation)° settles under the aerodynamics of its \
              own shape" for (name, sam) in (("particle", particle), ("rigid", rigid)),
            elevation in (50.0, 44.0)
        @test sam.aero[1].vsm_solver.is_with_artificial_viscosity
        start_at!(sam; elevation, v_wind = 15.51)
        start = copy(sam.integrator.u)
        @test find_equilibrium!(sam).converged
        plain = point_positions(sam)
        SymbolicAWEModels.settle!(sam, start)
        stretch!(sam, 1.05)
        result = find_equilibrium!(sam)
        @test result.converged
        @test largest_distance(point_positions(sam), plain) < 2e-4
        problem = EquilibriumProblem(sam)
        @test all(iszero, sam.integrator.u[problem.rows])
        resolved = loads_at!(problem, copy(sam.integrator.u), 1e-4)
        @test resolved.residual <= resolved.tolerance
    end

    @testset "a shape the aerodynamics miss is approached in part" begin
        # Attached flow, where a solve takes fewer iterations the less the shape moved.
        start_at!(particle; elevation = 70.0, v_wind = 10.0)
        problem = EquilibriumProblem(particle)
        solved = copy(particle.integrator.u)
        gamma = SymbolicAWEModels.circulation(particle, 1)
        start_gamma = copy(gamma)
        stretch!(particle, 1.05)
        target = copy(particle.integrator.u)
        solver = particle.aero[1].vsm_solver
        (; max_iterations) = solver
        function attempt(solve, cap)
            copyto!(gamma, start_gamma)
            solver.max_iterations = cap
            return with_logger(solve, NullLogger())
        end
        enough = findfirst(1:max_iterations) do cap
            attempt(() -> loads_at!(problem, target, 1e-4).solved, cap)
        end
        u, loads = attempt(enough - 1) do
            SymbolicAWEModels.loads_towards!(problem, solved, target, 1e-4)
        end
        solver.max_iterations = max_iterations
        @test loads.solved
        share = norm(u .- solved) / norm(target .- solved)
        @test 0 < share < 0.51
    end

    @testset "loads of a missed solve are no equilibrium" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        solver = particle.aero[1].vsm_solver
        (; rtol, max_iterations) = solver
        solver.rtol, solver.max_iterations = 0.0, 2
        result = with_logger(NullLogger()) do
            find_equilibrium!(particle; max_rounds = 3)
        end
        solver.rtol, solver.max_iterations = rtol, max_iterations
        @test !result.converged
        @test result.vsm_misses > 0
    end

    @testset "the loads are those of the aerodynamics the refresh worked out" begin
        start_at!(rigid; elevation = 50.0, v_wind = 15.51)
        start = copy(rigid.integrator.u)
        find_equilibrium!(rigid)
        problem = EquilibriumProblem(rigid)
        loads = loads_at!(problem, start, 1e-4)
        sync_aero_params!(rigid.prob.param_sync, rigid.integrator, rigid)
        @test loads.force ≈ generalized_force(problem, start) rtol = 1e-12
    end

    @testset "a structure of bodies alone is judged against their weight" begin
        set = rigid.set
        inertia = Matrix(0.01I, 3, 3)
        bodies = [Body(; name = :root, pos_ENU = zeros(3), extra_mass = 1.0,
                       extra_inertia_KA = inertia, fixed = true),
                  Body(; name = :tip, pos_ENU = [1.0, 0.0, 0.0], extra_mass = 2.0,
                       extra_inertia_KA = inertia)]
        materials = [Material(; name = :breukels2011, law = "breukels2011",
            parameters = KiteGeometry.tube_law_parameters(:breukels2011))]
        tubes = [Tube(; name = :beam, bodies = (:root, :tip), diameter = 0.15,
                      pressure = 3e4, material = :breukels2011,
                      model = TimoshenkoTubeModel(; EA = 1e4, GA = 1500.0, GJ = 50.0,
                          EIy = 100.0, EIz = 100.0, shear_coeff = 5 / 6, damping = 0.05))]
        points = [Point(; name = :base, pos_ENU = zeros(3), fixed = true),
                  Point(; name = :rider, pos_ENU = [1.0, 0.0, 0.0], body = :tip)]
        transform = Transform(; name = :tf, elevation = 0.0, azimuth = 0.0, heading = 0.0,
                              base_pos = zeros(3), base_point = 1, body = 2, bodies = [2],
                              points = [2])
        beam = SymbolicAWEModel(set, system_definition("bodies_alone", set;
            points, bodies, tubes, materials); transforms = [transform],
            backend = KernelBackend())
        test_init!(beam; prn = false)
        @test kite_load(beam) ≈ 3.0 * set.g_earth
        @test find_equilibrium!(beam).converged
    end

    @testset "damping does not move the equilibrium" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        start = copy(particle.integrator.u)
        circulation = copy(particle.sysstate.gamma_distribution)
        find_equilibrium!(particle)
        undamped = point_positions(particle)
        SymbolicAWEModels.settle!(particle, start)
        copyto!(particle.sysstate.gamma_distribution, circulation)
        damp_points!(particle, 5.0)
        find_equilibrium!(particle)
        damp_points!(particle, 0.0)
        @test largest_distance(point_positions(particle), undamped) < 1e-9
    end

    @testset "a coordinate change is the step move takes" begin
        start_at!(rigid; elevation = 50.0, v_wind = 15.51)
        problem = EquilibriumProblem(rigid)
        u = copy(rigid.integrator.u)
        step = 0.01 .* sin.(1:length(problem.inertia))
        target = SymbolicAWEModels.move(problem, u, step)
        change = SymbolicAWEModels.coordinate_change(problem, u, target)
        @test change ≈ step
        @test SymbolicAWEModels.move(problem, u, change) ≈ target
    end

    @testset "the quasi-Newton update finds the fixed point of a diverging linear map" begin
        amplify = [3.0 0.0; 0.0 0.5]
        offset = [1.0, 1.0]
        fixed_point = (I - amplify) \ offset
        inputs, outputs = [zeros(2)], Vector{Float64}[]
        for _ in 1:3
            push!(outputs, amplify * inputs[end] .+ offset)
            push!(inputs, next_input(inputs, outputs))
        end
        @test inputs[end] ≈ fixed_point
    end

    @testset "a pose off its equilibrium reports the moment holding it" begin
        start_at!(particle; elevation = -60.0, v_wind = 0.0)
        result = find_equilibrium!(particle)
        @test result.converged
        problem = EquilibriumProblem(particle)
        g = particle.set.g_earth
        weight_moment = sum(eachindex(particle.definition.points)) do idx
            cross(run_value(particle, :points, idx, :pos_w) .- problem.base,
                  [0.0, 0.0, -run_value(particle, :points, idx, :total_mass) * g])
        end
        @test norm(weight_moment) > 10
        @test result.moment ≈ weight_moment rtol = 1e-5
    end

    @testset "a search cut short says so with what is left" begin
        start_at!(rigid; elevation = 50.0, v_wind = 15.51)
        stretch!(rigid, 1.01)
        result = find_equilibrium!(rigid; max_rounds = 1, max_iterations = 1)
        @test !result.converged
        @test result.rounds == 1 && result.iterations == 1
        @test isfinite(result.residual) && result.residual > 0
    end

    @testset "a model on the monolith backend is refused by name" begin
        sys, set, vsm_set, transforms = load_2plate_sys("2plate_kite")
        monolith = SymbolicAWEModel(set, sys; transforms, vsm_set,
                                    backend = SymbolicAWEModels.MonolithBackend())
        @test_throws "KernelBackend" find_equilibrium!(monolith)
    end
end
