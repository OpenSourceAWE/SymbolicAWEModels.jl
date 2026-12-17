# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_unsteady_aero.jl
# The unsteady corrections a wing carries on top of its steady VSM loading: the
# entrained air its nodes accelerate, the Wagner lag in how its circulation builds,
# and the separation lag in how its flow stalls and reattaches. All are off by
# default, so each is read as the difference between two models rather than
# inferred from a total.
#
# What apparent mass owes:
#   - the thin-plate mass per panel, ρ·π·c²·w/4
#   - all of it on the wing's nodes, spread by the weights that carry the force
#   - weight that does not grow with it
#   - nothing at all when the scale is zero
#
# What the Wagner lag owes:
#   - two states per lag unit, however many panels the unit has
#   - no deficiency in steady flow, so a trimmed wing is untouched
#   - φ(s) = 1 - A₁·exp(-b₁·s) - A₂·exp(-b₂·s) after a step in angle of attack
#   - gains and rates that stay out of the model cache key
#
# What the separation lag owes:
#   - one state per lag unit, starting on the branch its start reaches
#   - a steady start at its panels' mean static separation, flying the VSM solve there
#   - a relaxation rate that goes as 1/separation_chords, tunable without a rebuild
#
# What its stall delay owes:
#   - nothing in steady flow, and a start from there
#   - static separation read at the angle the wing had, so later, while it pitches
#   - a shift that grows with the pitch rate and stays bounded through a jump

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: SciMLBase, VortexStepMethod, wing_points, unsteady_aero,
    panel_apparent_mass, panel_chord_width, wagner_enabled, separation_enabled,
    noncirculatory_enabled,
    model_key, update_run_state!, aero_scatter_entries, apparent_mass_carriers,
    air_density, lag_units, validate_lags
using KiteUtils
using LinearAlgebra
using OrdinaryDiffEqBDF: FBDF
using SymbolicIndexingInterface: variable_index

"""
    build_unsteady_case(root, tag; apparent_mass, wagner, separation, stall_delay, rates,
                        origin)

Fresh data directory, `Settings`, `SystemDefinition`, its placing transforms, VSM settings
and the model's aero choice for the particle-dynamics 2plate kite, flown with the unsteady
corrections set as given, its frame's origin at point `origin`. Each build gets its own
`system_name`, so no two share a compiled model.
"""
function build_unsteady_case(root, tag; apparent_mass=0.0, wagner=NO_LAG,
                             separation=NO_LAG, stall_delay=false, rates=(0.0455, 0.3),
                             origin="kcu")
    data_path = joinpath(root, tag, "2plate_kite")
    mkpath(dirname(data_path))
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path; force=true)
    geometry = joinpath(data_path, "particle_structural_geometry.yaml")
    write(geometry, replace(read(geometry, String),
                            "origin_idx: kcu" => "origin_idx: $origin"))
    set_data_path(data_path)
    set = Settings("system.yaml")
    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml"); data_prefix=false)
    for vsm_wing_settings in vsm_set.wings
        vsm_wing_settings.spanwise_panel_distribution = VortexStepMethod.BILLOWING
        vsm_wing_settings.billowing_percentage = 8.0
    end
    sys, transforms = load_authoring(geometry; name=tag, set)
    unsteady = UnsteadyAero(; apparent_mass, wagner, separation, stall_delay,
                            wagner_rates=rates)
    aero = Dict{Symbol, SymbolicAWEModels.AbstractAeroModel}(
        :main_wing => ContinuousAero(; unsteady))
    return set, sys, transforms, vsm_set, aero
end

"""
    section_problem(model, alpha; separation, lead=0.0, constants...) -> (problem, held, delayed)

The ODE problem of the [`SectionLagModel`](@ref) `model` held at the angle of attack
`alpha` [rad], starting at `separation` with its delayed angle `lead` [rad] behind, and
where its separation and its delayed angle sit in the state. `constants` replaces
`separation_chords` or `stall_delay_chords` [chords].
"""
function section_problem(model, alpha; separation, lead=0.0, constants...)
    system = model.problem.f.sys
    parameters = [system.alpha_mean => alpha, system.amplitude => 0.0]
    append!(parameters, getproperty(system, name) => value for (name, value) in constants)
    problem = SciMLBase.remake(model.problem; p=parameters)
    held = variable_index(problem, system.separation[1])
    delayed = variable_index(problem, system.delayed_alpha[1])
    problem.u0[held] = separation
    problem.u0[delayed] = alpha - lead
    return problem, held, delayed
end

"""
    section_rates(model, alpha; separation, lead=0.0, constants...)

The rates of the separation and of the delayed angle [rad per chord] of the section of
[`section_problem`](@ref), which flies at unit chord and speed.
"""
function section_rates(model, alpha; kwargs...)
    problem, held, delayed = section_problem(model, alpha; kwargs...)
    rates = zero(problem.u0)
    problem.f(rates, problem.u0, problem.p, 0.0)
    return rates[held], rates[delayed]
end

"""Wagner's indicial function at `s` semi-chords, for the wing's own constants."""
wagner_phi(unsteady, s) = 1 - sum(unsteady.wagner_gains[i] *
    exp(-unsteady.wagner_rates[i] * s) for i in 1:2)

@testset verbose=true "Unsteady aero" begin
    root = mktempdir()

    @testset "apparent mass" begin
        set, sys, transforms, vsm_set, aero = build_unsteady_case(root, "am_on";
                                                                  apparent_mass=1.0)
        sam = SymbolicAWEModel(set, sys; transforms, backend=MonolithBackend(), vsm_set,
                               aero)
        # The air goes on the parameters of a running model's integrator.
        test_init!(sam; remake=true)
        mode = sam.aero[1]
        points = wing_points(sam, 1)
        point(i, quantity) = run_value(sam, :points, i, quantity)

        rho = air_density(sam.am, run_value(sam, :wings, 1, :pos_w)[3])
        chord, width = panel_chord_width(mode)
        mass = panel_apparent_mass(mode, rho)
        @test all(mass .> 0)
        @test mass ≈ @. rho * π * chord^2 * width / 4

        # The force weights sum to one per panel, so the nodes get the whole panel.
        weights = zeros(length(mass))
        for (panel, _, force_weight, _) in aero_scatter_entries(mode, sam, 1)
            weights[panel] += force_weight
        end
        @test all(w -> isapprox(w, 1.0; atol=1e-9), weights)

        apply_apparent_mass!(sam)
        @test sum(point(i, :apparent_mass) for i in points) ≈ sum(mass) rtol=1e-9
        @test all(i -> point(i, :apparent_mass) ≥ 0, points)

        # It is inertia, not weight: extra_mass is untouched.
        @test all(i -> point(i, :extra_mass) == 0 ||
                       point(i, :apparent_mass) != point(i, :extra_mass), points)

        # Half the scale is half the air, and zero clears what a previous scale left.
        unsteady_aero(mode).apparent_mass = 0.5
        apply_apparent_mass!(sam)
        @test sum(point(i, :apparent_mass) for i in points) ≈ 0.5 * sum(mass) rtol=1e-9
        unsteady_aero(mode).apparent_mass = 0.0
        apply_apparent_mass!(sam)
        @test all(i -> point(i, :apparent_mass) == 0, points)
    end

    @testset "apparent mass slows the nodes" begin
        # Same force, more inertia: the wing's nodes must accelerate less.
        accels = map((0.0, 1.0)) do scale
            set, sys, transforms, vsm_set, aero = build_unsteady_case(root,
                "am_step_$(scale)"; apparent_mass=scale)
            sam = SymbolicAWEModel(set, sys; transforms, backend=MonolithBackend(), vsm_set,
                                   aero)
            test_init!(sam; remake=true)
            points = wing_points(sam, 1)
            before = [run_value(sam, :points, i, :vel_w) for i in points]
            next_step!(sam)
            update_run_state!(sam.prob, sam.integrator, sam)
            maximum(norm(run_value(sam, :points, i, :vel_w) .- v0)
                    for (i, v0) in zip(points, before))
        end
        @test accels[2] < accels[1]
    end

    @testset "a fitted wing accelerates alike on both backends" begin
        accelerations = map((MonolithBackend(), KernelBackend())) do backend
            set, sys, transforms, vsm_set, aero = build_unsteady_case(root,
                "am_$(nameof(typeof(backend)))"; apparent_mass=1.0, origin="le_center")
            sam = SymbolicAWEModel(set, sys; transforms, backend, vsm_set, aero)
            init!(sam; prn=false, remake=true)
            next_step!(sam; dt=1e-5, vsm_interval=0)
            run_value(sam, :wings, 1, :acc_w)
        end
        @test norm(accelerations[1]) > 0.1
        @test accelerations[1] ≈ accelerations[2] rtol=1e-3
    end

    @testset "carriers: whatever integrates the node" begin
        # A beam node integrates nothing of its own; air left on it would be inert.
        set_data_path(joinpath(dirname(@__DIR__), "data", "2plate_kite"))
        set = Settings("system.yaml")
        inertia = [0.01, 0.01, 0.01]
        node_a = Body(; name=:node_a, pos_ENU=[0.0, 0.0, 0.0], extra_mass=1.0,
                      extra_inertia_KA=Matrix(Diagonal(inertia)), fixed=true)
        node_b = Body(; name=:node_b, pos_ENU=[1.0, 0.0, 0.0], extra_mass=1.0,
                      extra_inertia_KA=Matrix(Diagonal(inertia)))
        materials = [Material(; name=:breukels2011, law="breukels2011",
            parameters=KiteGeometry.tube_law_parameters(:breukels2011))]
        tube = Tube(; name=:tube, bodies=(:node_a, :node_b), diameter=0.1, pressure=3e4,
            material=:breukels2011,
            model=TimoshenkoTubeModel(; EA=1.0e4, GA=1500.0, GJ=50.0, EIy=100.0,
                                      EIz=100.0, shear_coeff=5 / 6, damping=0.05))
        rider = Point(; name=:rider, pos_ENU=[0.25, 0.0, 0.0], tube=:tube)
        anchored = Point(; name=:anchored, pos_ENU=[1.0, 0.0, 0.0], body=:node_b)
        free = Point(; name=:free, pos_ENU=[2.0, 0.0, 0.0])
        beam = system_definition("carrier_test", set;
            points=[rider, anchored, free], bodies=[node_a, node_b],
            tubes=[tube], materials)

        beam_sam = SymbolicAWEModel(nothing, beam)
        point_idx(name) = KiteGeometry.row_index(beam.points, name)
        body_idx(name) = KiteGeometry.row_index(beam.bodies, name)
        # A tube rider is placed by both bodies, split by where it sits.
        carriers = apparent_mass_carriers(beam_sam, point_idx(:rider))
        @test length(carriers) == 2
        @test sum(share for (_, share) in carriers) ≈ 1.0
        frac = run_value(beam_sam, :points, :rider, :beam_frac)
        @test carriers[1][1] == (:bodies, body_idx(tube.bodies[1]))
        @test carriers[1][2] ≈ 1 - frac
        @test carriers[2][2] ≈ frac

        # An anchored node hands everything to its body, a free node keeps it.
        @test apparent_mass_carriers(beam_sam, point_idx(:anchored)) ==
            [((:bodies, body_idx(:node_b)), 1.0)]
        free_carriers = apparent_mass_carriers(beam_sam, point_idx(:free))
        @test free_carriers == [((:points, point_idx(:free)), 1.0)]
    end

    @testset "lags: off by default" begin
        set, sys, _, vsm_set, aero = build_unsteady_case(root, "lag_default")
        sam = SymbolicAWEModel(set, sys; vsm_set, aero)
        mode = sam.aero[1]
        @test !wagner_enabled(mode)
        @test !separation_enabled(mode)
        @test !noncirculatory_enabled(mode)
        @test panel_separation(sam, 1) === nothing
        @test unsteady_aero(mode).apparent_mass == 0.0
    end

    @testset "lags: units" begin
        # A unit is the whole wing or one unrefined section.
        set, sys, _, vsm_set, aero = build_unsteady_case(root, "lag_units";
                                                         wagner=WING_LAG)
        sam = SymbolicAWEModel(set, sys; vsm_set, aero)
        mode = sam.aero[1]
        n_panels = Int(mode.vsm_wing.n_panels)
        @test isempty(lag_units(mode, NO_LAG))
        @test lag_units(mode, WING_LAG) == [collect(1:n_panels)]
        sections = lag_units(mode, SECTION_LAG)
        @test length(sections) == length(unique(mode.vsm_wing.refined_panel_mapping))
        @test sort(reduce(vcat, sections)) == 1:n_panels
        @test all(length(unique(mode.vsm_wing.refined_panel_mapping[unit])) == 1
                  for unit in sections)
    end

    @testset "lags: constants are parameters, not structure" begin
        # Retuning a lag must sync, not rebuild: only the scopes are structure,
        # because they add or remove states.
        set, slow, _, vsm_set, aero = build_unsteady_case(root, "lag_tune";
            wagner=WING_LAG, separation=SECTION_LAG, rates=(0.02, 0.15))
        key(sam) = model_key(sam; sparse=false, analytic_jacobian=false)
        slow_sam = SymbolicAWEModel(set, slow; vsm_set, aero)
        slow_key = key(slow_sam)
        unsteady = unsteady_aero(slow_sam.aero[1])
        unsteady.wagner_rates = [0.0455, 0.3]
        unsteady.wagner_gains = [0.2, 0.4]
        unsteady.separation_chords = 8.0
        unsteady.separation_start = 0.0
        unsteady.stall_delay_chords = 5.0
        unsteady.noncirculatory_chords = 0.1
        @test key(slow_sam) == slow_key

        for (wagner, separation, stall_delay) in ((NO_LAG, SECTION_LAG, false),
                (WING_LAG, WING_LAG, false), (WING_LAG, SECTION_LAG, true))
            other_set, other, _, vsm_set, other_aero = build_unsteady_case(root,
                "lag_tune"; wagner, separation, stall_delay)
            @test key(SymbolicAWEModel(other_set, other; vsm_set, aero=other_aero)) !=
                slow_key
        end
    end

    @testset "lags: refused where a wing cannot carry them" begin
        @test_throws ArgumentError UnsteadyAero(; stall_delay=true)
        set, sys, _, vsm_set, _ = build_unsteady_case(root, "lag_refused")
        direct = SymbolicAWEModel(set, sys; vsm_set,
            aero=Dict{Symbol, SymbolicAWEModels.AbstractAeroModel}(
                :main_wing => AeroDirect()))
        unsteady_aero(direct.aero[1]).separation = WING_LAG
        @test_throws ErrorException validate_lags(direct.aero[1], direct, 1)

        set, sys, _, vsm_set, aero = build_unsteady_case(root, "lag_unsplit";
                                                         separation=WING_LAG)
        sam = SymbolicAWEModel(set, sys; vsm_set, aero)
        panel = sam.aero[1].vsm_aero.panels[1]
        slope = panel.lift_slope
        panel.lift_slope = NaN
        @test_throws ErrorException validate_lags(sam.aero[1], sam, 1)
        panel.lift_slope = slope
        @test validate_lags(sam.aero[1], sam, 1) === nothing

        # Non-circulatory loads need the solver's pitch-rate moment and replace the
        # apparent mass.
        unsteady = unsteady_aero(sam.aero[1])
        unsteady.separation = NO_LAG
        unsteady.noncirculatory = true
        solver = sam.aero[1].vsm_solver
        for (flow_curvature, apparent_mass, refused) in
                ((false, 0.0, true), (true, 1.0, true), (true, 0.0, false))
            solver.flow_curvature = flow_curvature
            unsteady.apparent_mass = apparent_mass
            if refused
                @test_throws ErrorException validate_lags(sam.aero[1], sam, 1)
            else
                @test validate_lags(sam.aero[1], sam, 1) === nothing
            end
        end
    end

    @testset "lags: a wing flies them per section" begin
        # Wagner adds two states per unit, the separation lag one and its stall delay one.
        # At their steady start each unit holds its panels' mean static separation, and
        # the wing's force is the VSM solve's at that separation. The kernel builds its
        # lagged wing in test_aero_modes.jl and test_section_loops.jl.
        set, sys, transforms, vsm_set, aero = build_unsteady_case(root, "lag_section";
            wagner=SECTION_LAG, separation=SECTION_LAG, stall_delay=true)
        sam = SymbolicAWEModel(set, sys; transforms, backend=MonolithBackend(), vsm_set,
                               aero)
        test_init!(sam; remake=true, prn=false)
        mode = sam.aero[1]
        units = lag_units(mode, SECTION_LAG)
        @test length(units) > 1
        slots = sam.prob.lag_slots[1]
        states = [slots.separation; slots.delayed_alpha; vec(slots.wagner)]
        @test length(states) == 4 * length(units)
        @test allunique(states) && all(in(eachindex(sam.integrator.u)), states)
        @test sam.integrator.u[slots.delayed_alpha] ≈
              slots.stall_alpha(sam.integrator) atol = 1e-6
        next_step!(sam; dt=1e-5, vsm_interval=1)
        force = copy(run_value(sam, :wings, 1, :aero_force_b))
        separation = panel_separation(sam, 1)
        VortexStepMethod.solve!(mode.vsm_solver, mode.vsm_aero; separation)
        held_force = (1 + mode.aero_scale_chord) .* mode.vsm_solver.sol.force
        @test norm(force .- held_force) < 0.006 * norm(held_force)
        alphas = mode.vsm_solver.lr.alpha_dist
        for unit in units
            static = sum(VortexStepMethod.static_separation(
                mode.vsm_aero.panels[i], alphas[i]) for i in unit) / length(unit)
            @test separation[first(unit)] ≈ static atol=1e-3
            @test all(separation[unit] .== separation[first(unit)])
        end
        for _ in 1:20
            next_step!(sam)
        end
        @test all(isfinite, sam.integrator.u)
    end

    # A section of the wing at unit chord and speed, through the equations a lag unit emits.
    set, sys, _, vsm_set, aero = build_unsteady_case(root, "lag_section_polar")
    panel = SymbolicAWEModel(set, sys; vsm_set, aero).aero[1].vsm_aero.panels[1]
    static(alpha) = VortexStepMethod.static_separation(panel, alpha)
    delayed_lag = UnsteadyAero(; separation=WING_LAG, stall_delay=true)
    section = section_lag_model(panel, delayed_lag)

    @testset "separation lag: relaxes at the rate its time constant sets" begin
        # Off its static value the separation relaxes as df/ds = (f_st - f)/T per chord
        # travelled; T is a parameter, so one compiled model serves every value.
        for alpha in deg2rad.((5, 12)), chords in (4.0, 8.0)
            steady = static(alpha)
            @test section_rates(section, alpha; separation=steady,
                                separation_chords=chords)[1] ≈ 0 atol = 1e-12
            @test section_rates(section, alpha; separation=steady - 0.2,
                                separation_chords=chords)[1] ≈ 0.2 / chords rtol = 1e-9
        end

        # After a step in angle of attack it closes the gap as exp(-s/T).
        before, after, chords = deg2rad(5), deg2rad(12), 4.0
        problem, held, _ = section_problem(section, after; separation=static(before),
            separation_chords=chords, stall_delay_chords=0.0)
        travel = 0:1.0:8
        solution = SciMLBase.solve(SciMLBase.remake(problem; tspan=(0.0, last(travel))), FBDF();
                                   abstol=1e-10, reltol=1e-8)
        gap = [solution(s)[held] - static(after) for s in travel]
        @test gap ≈ gap[1] .* exp.(-travel ./ chords) rtol = 1e-5
    end

    @testset "stall delay: reads the static separation at the angle chords earlier" begin
        shift = SymbolicAWEModels.stall_angle_shift
        alpha = deg2rad(5)
        # Both directions, and far enough to pass the angle of most attached flow.
        for lead in deg2rad.((-1, -0.5, 0, 0.5, 1, 2))
            separating, following = section_rates(section, alpha; separation=static(alpha),
                                                  lead)
            change = static(alpha - shift(delayed_lag.stall_delay_chords, lead)) -
                     static(alpha)
            @test following ≈ lead / SymbolicAWEModels.STALL_RATE_CHORDS atol = 1e-12
            @test separating ≈ change / delayed_lag.separation_chords atol = 1e-12
        end

        # Between its most attached angle and stall a section pitching up holds on, and
        # one pitching down reattaches later.
        rising = section_rates(section, alpha; separation=static(alpha),
                               lead=deg2rad(0.5))[1]
        falling = section_rates(section, alpha; separation=static(alpha),
                                lead=deg2rad(-0.5))[1]
        @test falling < 0 < rising

        @test shift(7.0, 1e-5) ≈ 7e-5 rtol = 1e-6
        @test shift(7.0, 0.5) < SymbolicAWEModels.STALL_SHIFT_LIMIT + 1e-12
        @test shift(7.0, -0.02) == -shift(7.0, 0.02)
    end

    @testset "Wagner: indicial response" begin
        # φ(0) = 1 - A₁ - A₂, and φ grows monotonically to 1.
        unsteady = SymbolicAWEModels.UnsteadyAero(; wagner=WING_LAG)
        @test wagner_phi(unsteady, 0.0) ≈ 0.5
        @test wagner_phi(unsteady, 1e4) ≈ 1.0 atol=1e-6
        samples = [wagner_phi(unsteady, s) for s in 0:0.5:60]
        @test all(diff(samples) .> 0)

        # The states integrate that response: from the steady start the lag is
        # inert, and a step in α produces a deficiency that decays back to zero.
        gains, rates = unsteady.wagner_gains, unsteady.wagner_rates
        deficiency(alpha, x) = sum(gains[i] * (alpha - rates[i] * x[i]) for i in 1:2)
        steady = [0.1 / rates[i] for i in 1:2]
        @test deficiency(0.1, steady) ≈ 0.0 atol=1e-12

        # Step α 0.1 → 0.2 and march ds; the recovered fraction must track φ.
        x = copy(steady)
        ds = 1e-3
        worst = 0.0
        for step in 0:round(Int, 40 / ds)
            reached = 1 - deficiency(0.2, x) / 0.1
            worst = max(worst, abs(reached - wagner_phi(unsteady, step * ds)))
            x .+= ds .* (0.2 .- rates .* x)
        end
        @test worst < 2e-3
    end
end
