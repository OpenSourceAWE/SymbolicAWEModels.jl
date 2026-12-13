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
#   - a reference frame that is the one VSM gives the panels the lag shifts
#   - two states per lag unit, however many panels the unit has
#   - no deficiency in steady flow, so a trimmed wing is untouched
#   - φ(s) = 1 - A₁·exp(-b₁·s) - A₂·exp(-b₂·s) after a step in angle of attack
#   - gains and rates that stay out of the model cache key
#
# What the separation lag owes:
#   - one state per lag unit, starting on the branch its start reaches
#   - a steady start that is the static wing, up to the unit sharing one value
#   - a relaxation rate that goes as 1/separation_chords, tunable without a rebuild
#
# What its stall delay owes:
#   - nothing in steady flow, and a start from there
#   - static separation read at the angle the wing had, so later, while it pitches
#   - a shift that grows with the pitch rate and stays bounded through a jump
#
# Both lags, at each scope, give the same run on either backend.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: VortexStepMethod, wing_points, unsteady_aero,
    panel_apparent_mass, panel_chord_width, wagner_enabled, separation_enabled,
    model_key, update_run_state!, aero_scatter_entries, apparent_mass_carriers,
    air_density, lag_units, validate_lags
using KiteUtils
using LinearAlgebra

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
        @test panel_separation(sam, 1) === nothing
        @test unsteady_aero(mode).apparent_mass == 0.0
    end

    @testset "lags: units and the Wagner reference frame" begin
        # A unit is the whole wing or one unrefined section; the Wagner lag reads its
        # angle in the frame VSM gives the unit's panels.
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

        panels = mode.vsm_aero.panels
        frame = mode.lag_frame
        @test frame[1:3, 1] ≈ normalize(sum(Vector(panel.x_airf) for panel in panels))
        @test frame[4:6, 1] ≈ normalize(sum(Vector(panel.z_airf) for panel in panels))
        @test frame[7, 1] ≈ sum(panel.chord for panel in panels) / n_panels
        @test all(frame[:, i] == frame[:, 1] for i in 1:n_panels)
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
    end

    @testset "lags: each setting on each backend" begin
        # Wagner adds two states per unit, the separation lag one and its stall delay one.
        # At their steady start neither moves the wing off the static one by more than the
        # units' sharing of one separation costs, and both backends fly the same run. The
        # kernel builds a lagged wing the same way at either scope, so it runs one.
        runs = Dict()
        # The stall delay is on per section and off per wing.
        settings = [(NO_LAG, MonolithBackend()), (WING_LAG, MonolithBackend()),
                    (SECTION_LAG, MonolithBackend()), (NO_LAG, KernelBackend()),
                    (SECTION_LAG, KernelBackend())]
        for (scope, backend) in settings
            set, sys, transforms, vsm_set, aero = build_unsteady_case(root,
                "lag_$(scope)_$(nameof(typeof(backend)))"; wagner=scope,
                separation=scope, stall_delay=scope == SECTION_LAG)
            sam = SymbolicAWEModel(set, sys; transforms, backend, vsm_set, aero)
            test_init!(sam; remake=true, prn=false)
            slots = sam.prob.lag_slots[1]
            if scope == SECTION_LAG
                @test sam.integrator.u[slots.delayed_alpha] ≈
                      slots.stall_alpha(sam.integrator) atol = 1e-6
            else
                @test isempty(slots.delayed_alpha)
            end
            next_step!(sam; dt=1e-5, vsm_interval=1)
            mode = sam.aero[1]
            force = copy(run_value(sam, :wings, 1, :aero_force_b))
            separation = panel_separation(sam, 1)
            if scope != NO_LAG
                # Settled: each unit holds its panels' mean static separation.
                VortexStepMethod.solve!(mode.vsm_solver, mode.vsm_aero; separation)
                alphas = mode.vsm_solver.lr.alpha_dist
                for unit in lag_units(mode, scope)
                    static = sum(VortexStepMethod.static_separation(
                        mode.vsm_aero.panels[i], alphas[i]) for i in unit) / length(unit)
                    @test separation[first(unit)] ≈ static atol=1e-3
                    @test all(separation[unit] .== separation[first(unit)])
                end
            end
            for _ in 1:20
                next_step!(sam)
            end
            runs[(scope, nameof(typeof(backend)))] = (; states=length(sam.integrator.u),
                units=length(lag_units(mode, scope)), force,
                wing_pos=copy(run_value(sam, :wings, 1, :pos_w)))
        end
        for (scope, backend) in keys(runs)
            scope == NO_LAG && continue
            off = runs[(NO_LAG, backend)]
            run = runs[(scope, backend)]
            @test run.states - off.states == (scope == SECTION_LAG ? 4 : 3) * run.units
            @test norm(run.force .- off.force) < 0.02 * norm(off.force)
        end
        @test runs[(WING_LAG, :MonolithBackend)].units == 1
        @test runs[(SECTION_LAG, :MonolithBackend)].units > 1
        for scope in (NO_LAG, SECTION_LAG)
            monolith = runs[(scope, :MonolithBackend)]
            kernel = runs[(scope, :KernelBackend)]
            @test norm(monolith.wing_pos .- kernel.wing_pos) < 1e-2
        end
    end

    @testset "separation lag: relaxes at the rate its time constant sets" begin
        # Off its steady value a unit relaxes as df/dt = (f_st - f)·V/(T·c), so
        # doubling T halves its rate; T is a parameter, so the same compiled model
        # serves both.
        set, sys, transforms, vsm_set, aero = build_unsteady_case(root, "sep_rate";
                                                                  separation=WING_LAG)
        sam = SymbolicAWEModel(set, sys; transforms, backend=MonolithBackend(), vsm_set,
                               aero)
        test_init!(sam; remake=true, prn=false)
        slot = only(sam.prob.lag_slots[1].separation)
        rates = map((4.0, 8.0)) do chords
            unsteady_aero(sam.aero[1]).separation_chords = chords
            integrator = init!(sam; prn=false)
            u = copy(integrator.u)
            du = zero(u)
            integrator.f(du, u, integrator.p, integrator.t)
            steady_rate = du[slot]
            u[slot] -= 0.2
            integrator.f(du, u, integrator.p, integrator.t)
            (steady_rate, du[slot])
        end
        @test abs(rates[1][1]) < 1e-3 * abs(rates[1][2])
        @test rates[1][2] > 0
        @test rates[1][2] / rates[2][2] ≈ 2 rtol=1e-6
    end

    @testset "stall delay: reads the static separation at the angle chords earlier" begin
        set, sys, transforms, vsm_set, aero = build_unsteady_case(root, "stall_delay";
            separation=WING_LAG, stall_delay=true)
        sam = SymbolicAWEModel(set, sys; transforms, backend=MonolithBackend(), vsm_set,
                               aero)
        test_init!(sam; remake=true, prn=false)
        slots = sam.prob.lag_slots[1]
        held, delayed = only(slots.separation), only(slots.delayed_alpha)
        integrator = sam.integrator
        rate(lead) = begin
            u, du = copy(integrator.u), zero(integrator.u)
            u[delayed] -= lead
            integrator.f(du, u, integrator.p, integrator.t)
            (du[held], du[delayed])
        end

        mode = sam.aero[1]
        VortexStepMethod.solve!(mode.vsm_solver, mode.vsm_aero;
                                separation=panel_separation(sam, 1))
        alphas = copy(mode.vsm_solver.lr.alpha_dist)
        unsteady = unsteady_aero(mode)
        static(delay) = sum(VortexStepMethod.static_separation.(
            mode.vsm_aero.panels, alphas .- delay)) / length(alphas)
        shift = SymbolicAWEModels.stall_angle_shift
        speed_over_chord = rate(0.01)[2] / 0.01
        # Both directions, and far enough to pass the angle of most attached flow.
        for lead in deg2rad.((-1, -0.5, 0.5, 1, 2))
            separating, following = rate(lead)
            change = static(shift(unsteady.stall_delay_chords, lead)) - static(0.0)
            @test following ≈ speed_over_chord * lead rtol = 1e-6
            @test separating ≈
                  speed_over_chord / unsteady.separation_chords * change rtol = 0.02
        end

        # Between its most attached angle and stall a wing pitching up holds on, and one
        # pitching down reattaches later.
        steady, rising, falling = rate(0.0), rate(deg2rad(0.5)), rate(deg2rad(-0.5))
        @test falling[1] < 0 < rising[1]
        @test abs(steady[1]) < 1e-3 * rising[1]
        @test abs(steady[2]) < 1e-6 * rising[2]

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
