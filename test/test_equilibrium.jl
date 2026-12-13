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
                         refresh_aero!, generalized_force, kite_load, sync_aero_params!,
                         KiteGeometry
using KiteUtils
using LinearAlgebra

"""
    kernel_2plate(geometry) -> SymbolicAWEModel

The 2plate kite of the structural `geometry` file on the `KernelBackend`.
"""
function kernel_2plate(geometry)
    sys, set, vsm_set, transforms = load_2plate_sys("2plate_kite"; geometry)
    return SymbolicAWEModel(set, sys; transforms, vsm_set, backend = KernelBackend())
end

"""
    start_at!(sam; elevation, v_wind, heading=0.0, sparse=true) -> SymbolicAWEModel

`sam` placed at rest at `elevation` and `heading` [deg], azimuth zero, in a wind of
`v_wind` [m/s], with its winches braked and its Jacobian `sparse` or dense.
"""
function start_at!(sam; elevation, v_wind, heading = 0.0, sparse = true)
    sam.set.v_wind = v_wind
    transform = sam.transforms[1]
    transform.elevation = deg2rad(elevation)
    transform.azimuth = 0.0
    transform.heading = deg2rad(heading)
    transform.elevation_vel = transform.azimuth_vel = transform.turn_rate = 0.0
    place!(sam)
    init!(sam; prn = false, sparse)
    foreach(idx -> set_run_value!(sam, :winches, idx, :brake, 1.0),
            eachindex(sam.definition.winches))
    return sam
end

"""
    crosswind!(sam) -> SymbolicAWEModel

`sam` placed across a 10 m/s wind at 30° elevation, its first transform's azimuth rate set
to -1.3 rad/s as the start of a search for its flight.
"""
function crosswind!(sam)
    start_at!(sam; elevation = 30.0, v_wind = 10.0, heading = 90.0)
    sam.transforms[1].azimuth_vel = -1.3
    return sam
end

"""
    flown_shape_change(sam, duration; steering=0.0) -> NamedTuple

Fly `sam` from its state for `duration` [s] in steps of 0.01 s, steered by the moment
`steering` about its tether [N m], and return the largest change of a distance between
two of its kite's points [m], with the tether force and the first wing's aerodynamic
force [N] at the start and averaged over the flight, and the sideslip at the end [rad].
"""
function flown_shape_change(sam, duration; steering = 0.0)
    problem = EquilibriumProblem(sam)
    on_kite = problem.layout.on_kite[1:3:end]
    kite_points(u) = reshape(u[problem.layout.position], 3, :)[:, on_kite]
    distances(points) = [norm(a .- b) for a in eachcol(points), b in eachcol(points)]
    tether_force() = norm(run_value(sam, :winches, 1, :force))
    aero_force() = norm(run_value(sam, :wings, 1, :aero_force_b))
    start = distances(kite_points(sam.integrator.u))
    start_tether, start_aero = tether_force(), aero_force()
    tether, aero = Float64[], Float64[]
    for _ in 1:round(Int, duration / 0.01)
        steer!(sam, steering)
        next_step!(sam; dt = 0.01)
        push!(tether, tether_force())
        push!(aero, aero_force())
    end
    steer!(sam, 0.0)
    flown = distances(kite_points(sam.integrator.u))
    return (; shape_change = maximum(abs.(flown .- start)),
            start_tether, tether = sum(tether) / length(tether), start_aero,
            aero = sum(aero) / length(aero), sideslip = SymbolicAWEModels.sideslip(sam))
end

"""
    early_shape_change(sam, u, spin) -> Float64

The largest change of a distance between two kite points [m] over the first 0.05 s of a
free flight from the shape of `u`, moving rigidly with `spin` about the base [rad/s], under
the aerodynamics of that state.
"""
function early_shape_change(sam, u, spin)
    crosswind!(sam)
    SymbolicAWEModels.settle!(sam, SymbolicAWEModels.in_motion(
        EquilibriumProblem(sam), u, spin))
    refresh_aero!(sam)
    sync_aero_params!(sam.prob.param_sync, sam.integrator, sam)
    return flown_shape_change(sam, 0.05).shape_change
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

    @testset "a $name kite in wind at $(elevation)° settles under the aerodynamics of its \
              own shape" for (name, sam, elevation) in
            (("particle", particle, 50.0), ("rigid", rigid, 50.0), ("rigid", rigid, 44.0))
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
        refresh_aero!(sam)
        sync_aero_params!(sam.prob.param_sync, sam.integrator, sam)
        force = SymbolicAWEModels.generalized_force(problem, sam.integrator.u)
        @test SymbolicAWEModels.largest_load(problem, SymbolicAWEModels.unbalanced(
            problem, sam.integrator.u, force)) <= 1e-4 * SymbolicAWEModels.kite_load(sam)
    end

    @testset "a dense Jacobian finds the state a sparse one does" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        find_equilibrium!(particle)
        dense = start_at!(kernel_2plate("particle_structural_geometry.yaml");
                          elevation = 50.0, v_wind = 15.51, sparse = false)
        @test find_equilibrium!(dense).converged
        @test largest_distance(point_positions(dense), point_positions(particle)) < 1e-6
    end

    @testset "the next time step starts from the state found" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        stretch!(particle, 1.05)
        find_equilibrium!(particle)
        found = point_positions(particle)
        next_step!(particle; dt = 1e-3)
        @test largest_distance(point_positions(particle), found) < 1e-3
    end

    @testset "a state found after a run has passed the problem's end flies on" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        foreach(_ -> next_step!(particle; dt = 0.01), 1:10)
        find_equilibrium!(particle)
        found = point_positions(particle)
        next_step!(particle; dt = 1e-3)
        @test largest_distance(point_positions(particle), found) < 1e-3
    end

    @testset "the $name kite keeps the pose it is held at" for
            (name, sam, flying) in (("flying particle", particle, true),
                                    ("rigid", rigid, false))
        if flying
            crosswind!(sam)
        else
            stretch!(start_at!(sam; elevation = 50.0, v_wind = 15.51), 1.05)
        end
        problem = EquilibriumProblem(sam; flying)
        @test find_equilibrium!(sam; flying).converged
        turn = norm(SymbolicAWEModels.pose_turn(problem, sam.integrator.u)) /
               (SymbolicAWEModels.kite_mass(problem.layout) * problem.distance^2)
        @test turn < 1e-9
    end

    @testset "a kite flying a $path finds its speed and holds its shape in flight" for
            (path, turn_rate) in (("great circle", 0.0), ("turn", 0.3))
        crosswind!(particle)
        result = find_equilibrium!(particle; flying = true, turn_rate)
        @test result.converged
        transform = particle.transforms[1]
        spin = SymbolicAWEModels.KiteGeometry.spherical_spin(transform)
        radial = SymbolicAWEModels.KiteGeometry.radial_direction(transform)
        @test dot(spin, radial) ≈ turn_rate atol = 1e-12
        @test norm(result.velocity) > 10
        @test abs(result.sideslip) < π / 2
        found = copy(particle.integrator.u)
        flown = flown_shape_change(particle, 0.25)
        @test flown.shape_change < 0.05
        @test flown.tether ≈ flown.start_tether rtol = 0.05
        @test flown.aero ≈ flown.start_aero rtol = 0.05
        at_found_speed = early_shape_change(particle, found, spin)
        @test min(early_shape_change(particle, found, 0.8spin),
                  early_shape_change(particle, found, 1.2spin)) > 5at_found_speed
    end

    @testset "steered by the moment it reports, a kite keeps the state it was found" begin
        crosswind!(particle)
        result = find_equilibrium!(particle; flying = true)
        found = copy(particle.integrator.u)
        steered = flown_shape_change(particle, 0.25; steering = result.steering_moment)
        SymbolicAWEModels.settle!(particle, found)
        refresh_aero!(particle)
        sync_aero_params!(particle.prob.param_sync, particle.integrator, particle)
        free = flown_shape_change(particle, 0.25)
        @test steered.shape_change < 0.5free.shape_change
        @test abs(steered.sideslip - result.sideslip) <
              0.5abs(free.sideslip - result.sideslip)
    end

    @testset "the tangent is the force's derivative with the aerodynamic loads held" begin
        stretch!(crosswind!(particle), 1.01)
        problem = EquilibriumProblem(particle; flying = true)
        u = copy(particle.integrator.u)
        loads = loads_at!(problem, u, [0.0, -1.3], 1e-4)
        moving = SymbolicAWEModels.in_motion(problem, u, loads.spin)
        aero = SymbolicAWEModels.aero_load(problem, moving)
        @test norm(aero) > 10
        n, h = length(problem.inertia), 1e-6
        numeric = reduce(hcat, [-(SymbolicAWEModels.generalized_force(problem,
            SymbolicAWEModels.move(problem, u, h .* (1:n .== j)), loads.spin, aero) .-
            loads.force) ./ h for j in 1:n])
        tangent = SymbolicAWEModels.stiffness(problem, u, loads.spin)
        @test norm(tangent .- numeric) < 1e-4 * norm(numeric)
    end

    @testset "world-frame damping does not slow a flying kite" begin
        crosswind!(particle)
        undamped = find_equilibrium!(particle; flying = true).velocity
        crosswind!(particle)
        damp_points!(particle, 5.0)
        damped = find_equilibrium!(particle; flying = true).velocity
        @test all(eachindex(particle.definition.points)) do idx
            run_value(particle, :points, idx, :world_frame_damping) == fill(5.0, 3)
        end
        damp_points!(particle, 0.0)
        @test damped ≈ undamped rtol = 1e-6
    end

    @testset "the loads are those of the aerodynamics the refresh worked out" begin
        start_at!(rigid; elevation = 50.0, v_wind = 15.51)
        start = copy(rigid.integrator.u)
        find_equilibrium!(rigid)
        problem = EquilibriumProblem(rigid)
        loads = loads_at!(problem, start, zeros(2), 1e-4)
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
        find_equilibrium!(particle)
        undamped = point_positions(particle)
        SymbolicAWEModels.settle!(particle, start)
        damp_points!(particle, 5.0)
        find_equilibrium!(particle)
        damp_points!(particle, 0.0)
        @test largest_distance(point_positions(particle), undamped) < 1e-3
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

    @testset "a turn at rest is refused" begin
        @test_throws "flying" find_equilibrium!(particle; turn_rate = 0.1)
    end

    @testset "a search cut short says so with what is left" begin
        start_at!(rigid; elevation = 50.0, v_wind = 15.51)
        stretch!(rigid, 1.01)
        result = find_equilibrium!(rigid; max_rounds = 1, max_iterations = 1)
        @test !result.converged
        @test result.rounds == 1 && result.iterations == 1
        @test isfinite(result.residual) && result.residual > 0
    end

    @testset "a model whose winch may reel is refused by name" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        set_run_value!(particle, :winches, 1, :brake, 0.0)
        @test_throws "brake" find_equilibrium!(particle)
        set_run_value!(particle, :winches, 1, :brake, 1.0)
    end

    @testset "the $branch state found does not depend on the circulation held before" for
            branch in (:stalled, :attached)
        solver = particle.aero[1].vsm_solver
        warm = solver.use_gamma_prev
        solver.use_gamma_prev = true    # each solve from the last, as a simulation runs
        found = map((0.0, 20.0)) do held   # m²/s per panel: the two lead to two answers
            start_at!(particle; elevation = 50.0, v_wind = 15.51)
            SymbolicAWEModels.circulation(particle, 1) .= held
            @test find_equilibrium!(particle; branch).converged
            point_positions(particle)
        end
        @test largest_distance(found...) < 1e-12
        @test solver.use_gamma_prev
        solver.use_gamma_prev = warm
    end

    @testset "an unknown aerodynamic branch is refused by name" begin
        start_at!(particle; elevation = 50.0, v_wind = 15.51)
        @test_throws ":attached or :stalled" find_equilibrium!(particle; branch = :stall)
    end

    @testset "a model on the monolith backend is refused by name" begin
        sys, set, vsm_set, transforms = load_2plate_sys("2plate_kite")
        monolith = SymbolicAWEModel(set, sys; transforms, vsm_set,
                                    backend = SymbolicAWEModels.MonolithBackend())
        @test_throws "KernelBackend" find_equilibrium!(monolith)
    end

    @testset "a model without its Jacobian is refused by name" begin
        no_jacobian = kernel_2plate("particle_structural_geometry.yaml")
        init!(no_jacobian; prn = false, analytic_jacobian = false)
        @test_throws "analytic_jacobian" find_equilibrium!(no_jacobian)
    end
end
