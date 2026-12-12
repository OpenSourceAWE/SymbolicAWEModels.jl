# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_continuous_modes.jl
# The contract every *continuous* VSM mode owes — currently ContinuousAero and
# AeroPressure — on the particle-dynamics 2plate kite. A continuous mode freezes
# the circulation at each VSM refresh and re-derives the per-panel force
# symbolically every RHS step from the live inflow, so all of them owe:
#   - built mesh maps and a finite, nonzero frozen induced velocity
#   - per-section inflow gathered from that section's own bounding struts, never
#     a wing-wide mean (a wing-wide mean annihilates a rigid rotation exactly and
#     leaves the panels without rate damping)
#   - solve-point parity with a full VSM solve! on the same frozen state
#   - live response to the state between refreshes (aerodynamic damping)
#   - a surviving VSM refresh
#
# A new continuous mode inherits all of it by being added to `cases`. Mode-only
# behaviour lives in test_continuous_aero.jl / test_pressure_aero.jl, and the
# contract shared with the non-continuous modes in test_aero_modes.jl.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
@isdefined(write_pressure_fixture) ||
    include(joinpath(@__DIR__, "pressure_fixture.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: VortexStepMethod, aero_inflow_groups, wing_points,
    freeze_panel_loads!, frozen_panel, frozen_params
using KiteUtils
using LinearAlgebra

"""
    build_continuous_case(case, root)

Fresh data directory, `Settings`, `SystemDefinition`, its placing transforms and
its wings' aero modes for one continuous-mode case. The mode's spanwise
distribution and its own fixture (AeroPressure's synthetic surface aero) are
applied to that copy alone, so no case can disturb another's geometry or model
cache.
"""
function build_continuous_case(case, root)
    data_path = joinpath(root, case.system_name, "2plate_kite")
    mkpath(dirname(data_path))
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path; force=true)
    case.surface_fixture && write_pressure_fixture(data_path)
    set_data_path(data_path)
    set = Settings("system.yaml")
    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml"); data_prefix=false)
    if case.billowing
        for vsm_wing_settings in vsm_set.wings
            vsm_wing_settings.spanwise_panel_distribution =
                VortexStepMethod.BILLOWING
            vsm_wing_settings.billowing_percentage = 8.0
        end
    end
    sys, transforms = load_authoring(
        joinpath(data_path, "particle_structural_geometry.yaml");
        name=case.system_name, set)
    aero = Dict(wing.name => case.make() for wing in sys.wings)
    return set, sys, transforms, vsm_set, aero
end

"""
    rigid_rotation_field(positions, rate)

World-frame velocity every point at `positions` picks up from a rigid rotation
`rate` about their centroid. Its mean over the points is exactly zero, so an inflow
that averages the whole wing cannot see it while a per-section inflow can.
"""
function rigid_rotation_field(positions, rate)
    centroid = sum(positions) / length(positions)
    return [cross(rate, pos - centroid) for pos in positions]
end

"""
    group_means(groups, values)

The weighted mean of `values` each group of [`aero_inflow_groups`](@ref) gathers,
`values` being indexed by the same wing-node column the groups reference.
"""
group_means(groups, values) =
    [sum(weight .* values[column] for (column, weight) in group)
     for group in groups]

@testset "Continuous aero modes" begin
    root = mktempdir()
    # About the wing nodes' centroid: 3 rad/s over the 2plate kite's ~1 m half
    # span is a few m/s against a ~15 m/s inflow.
    roll_rate = [3.0, 0.0, 0.0]
    cases = [
        # Tolerances sit a small factor above the measured values, which the
        # testsets print: parity rel_F 0.024/0.013 and 0.27°/0.11°, roll-rate
        # moment response 0.29/0.22 against 0 for a wing-wide mean inflow.
        (name="ContinuousAero", system_name="continuous_test",
            make=() -> ContinuousAero(), billowing=true, surface_fixture=false,
            parity_rtol=0.04, parity_deg=1.0, roll_response=0.10),
        (name="AeroPressure", system_name="pressure_test",
            make=() -> AeroPressure(), billowing=false, surface_fixture=true,
            parity_rtol=0.04, parity_deg=1.0, roll_response=0.10),
    ]

    for case in cases
        @testset "$(case.name)" begin
            set, sys, transforms, vsm_set, aero = build_continuous_case(case, root)
            sam = SymbolicAWEModel(set, sys; transforms, vsm_set, aero)
            mode = sam.aero[1]
            nodes = wing_points(sam, 1)
            node_positions() = [run_value(sam, :points, i, :pos_w) for i in nodes]
            node_velocity(i) = run_value(sam, :points, i, :vel_w)
            wing_value(quantity) = run_value(sam, :wings, 1, quantity)
            n_panels = length(mode.vsm_aero.panels)

            @testset "mesh maps" begin
                @test size(mode.v_ind) == (3, n_panels)
                @test length(mode.section_left_strut) == n_panels + 1
                @test length(mode.section_left_weight) == n_panels + 1
                @test all(0.0 .<= mode.section_left_weight .<= 1.0)
                n_struts = length(mode.vsm_wing.unrefined_sections)
                @test all(1 .<= mode.section_left_strut .<= n_struts - 1)
            end

            @testset "per-section inflow grouping" begin
                groups, section_group = aero_inflow_groups(mode, sam, 1)
                @test length(groups) == length(mode.section_left_strut)
                @test length(unique(section_group)) == length(groups)
                @test length(unique(groups)) > 1
                @test all(g -> isapprox(sum(last, g), 1.0; atol=1e-10), groups)

                velocity = rigid_rotation_field(node_positions(), roll_rate)
                largest = maximum(norm, velocity)
                @test largest > 1.0
                @test norm(sum(velocity) / length(velocity)) < 1e-10 * largest
                @test maximum(norm, group_means(groups, velocity)) > 0.3 * largest
            end

            test_init!(sam)

            @testset "frozen induced velocity" begin
                @test all(isfinite, mode.v_ind)
                @test norm(mode.v_ind) > 0.0
            end

            # Sync the symbolic forces (computed with the frozen v_ind from the
            # init refresh) into the struct with a near-zero step.
            next_step!(sam; dt=1e-4, vsm_interval=0)
            force_symbolic = wing_value(:aero_force_b)

            # These modes leave the load in the equations; the struct reads it back.
            @testset "per-node force reaches the struct" begin
                @test norm(force_symbolic) > 0.1
                node_force(i) = run_value(sam, :points, i, :aero_force_b)
                @test count(i -> !iszero(node_force(i)), nodes) > 0
                @test isapprox(sum(node_force, nodes), force_symbolic; rtol=1e-8)
            end

            # Every per-panel intermediate must match VSM, not just the span sum:
            # a per-panel error that cancels spanwise is invisible in the total.
            # `panel_force_eqs` is evaluated on the panel's own geometry and
            # inflow, so this checks the equations the model compiles without
            # reading a compiled model, whose variable names are codegen
            # artefacts and which the KernelBackend does not expose at all.
            #
            # The reference circulation is the one VSM's last iteration was handed, since it
            # builds its forces from it; `solver.lr.gamma_new` is already a step past it.
            # Without the viscosity, which every solve starts from zero, a second solve
            # stops on its first iteration, so it is handed what the first one left.
            @testset "per-panel equations reproduce VSM" begin
                solver = mode.vsm_solver
                gamma = copy(solver.sol.gamma_distribution)
                solver.is_with_artificial_viscosity = false
                VortexStepMethod.solve!(solver, mode.vsm_aero)
                freeze_panel_loads!(mode)
                v_ind_reference = copy(mode.v_ind)
                VortexStepMethod.solve!(solver, mode.vsm_aero)
                freeze_panel_loads!(mode)
                mode.v_ind .= v_ind_reference
                @test norm(mode.trailed_force) > 0.0
                panels = mode.vsm_aero.panels
                scale = 1.0 + mode.aero_scale_chord
                @test scale == 1.0
                force_scale = maximum(norm(Vector(solver.sol.f_body_3D[:, i]))
                                      for i in eachindex(panels))
                @test force_scale > 0.1
                names = (:chord, :width, :span_axis, :q_dyn, :chord_axis,
                         :normal_axis, :alpha, :force, :couple)
                worst = Dict(name => 0.0 for name in names)
                record(name, value) = worst[name] = max(worst[name], value)
                for (i, panel) in enumerate(panels)
                    le_1 = collect(panel.LE_point_1)
                    te_1 = collect(panel.TE_point_1)
                    le_2 = collect(panel.LE_point_2)
                    te_2 = collect(panel.TE_point_2)
                    panel_va = collect(panel.va_vec)
                    result = evaluate_panel_equations(
                        (le_1, te_1, le_2, te_2),
                        (panel_va, panel_va, solver.density, solver.density,
                         nothing, nothing),
                        alpha -> (VortexStepMethod.calculate_cl(panel, alpha),
                            VortexStepMethod.calculate_cd_cm(panel, alpha)...),
                        frozen_panel(frozen_params(mode), i), scale)
                    reference_q = 0.5 * solver.density * solver.lr.v_rel_dist[i]^2
                    reference_couple = solver.sol.panel_moment_dist[i] *
                        panel.width / panel.chord .* Vector(panel.z_airf) .+
                        mode.trailed_couple[:, i]
                    record(:chord, abs(result.chord - panel.chord) / panel.chord)
                    record(:width, abs(result.width - panel.width) / panel.width)
                    record(:span_axis, norm(result.y_airf .- Vector(panel.y_airf)))
                    record(:q_dyn, abs(result.q_dyn - reference_q) / reference_q)
                    record(:chord_axis, norm(result.x_airf .- Vector(panel.x_airf)))
                    record(:normal_axis, norm(result.z_airf .- Vector(panel.z_airf)))
                    # The polars are read at this one; the forces turn with the
                    # quarter-chord flow, which `force` checks.
                    record(:alpha, abs(result.alpha - solver.lr.alpha_dist[i]))
                    record(:force, norm(result.force .-
                                        Vector(solver.sol.f_body_3D[:, i])) /
                                   force_scale)
                    record(:couple, norm(result.couple .- reference_couple) /
                                    force_scale)
                end
                println("  [$(case.name)] per-panel: ",
                    join(("$name=$(round(worst[name]; sigdigits=3))"
                          for name in names), ", "))
                for name in (:chord, :width, :span_axis, :chord_axis,
                             :normal_axis, :alpha)
                    @test worst[name] < 1e-14
                end
                @test worst[:q_dyn] < 1e-13
                @test worst[:force] < 1e-13
                @test worst[:couple] < 1e-13
                solver.is_with_artificial_viscosity = true
                solver.sol.gamma_distribution .= gamma
            end

            @testset "solve-point parity with full VSM" begin
                # Reference: full nonlinear solve + calc_forces! on the same panel
                # apparent wind the refresh used. Remaining differences: the
                # per-panel va assignment (nearest strut vs interpolated).
                VortexStepMethod.solve!(mode.vsm_solver, mode.vsm_aero)
                force_reference = vec(sum(mode.vsm_solver.sol.f_body_3D, dims=2))
                @test all(isfinite, force_symbolic)
                @test norm(force_reference) > 1.0
                rel_force = norm(force_symbolic - force_reference) /
                    norm(force_reference)
                cos_angle = dot(force_symbolic, force_reference) /
                    (norm(force_symbolic) * norm(force_reference))
                angle_deg = rad2deg(acos(clamp(cos_angle, -1.0, 1.0)))
                println("  [$(case.name)] solve-point parity: ",
                    "rel_F=$(round(rel_force; sigdigits=3)) ",
                    "(tol $(case.parity_rtol)), ",
                    "dir=$(round(angle_deg; digits=3))° ",
                    "(tol $(case.parity_deg)°)")
                @test rel_force < case.parity_rtol
                @test angle_deg < case.parity_deg
            end

            @testset "per-point apparent wind reaches the panels" begin
                # A rigid rotation about the wing nodes' centroid leaves their mean
                # velocity exactly unchanged, so a wing-wide mean inflow would
                # reproduce the previous moment to the last bit. Per-section inflow
                # turns it into a rate-damping moment.
                v_ind_frozen = copy(mode.v_ind)
                moment_before = wing_value(:aero_moment_b)
                @test norm(moment_before) > 1.0
                rotation = rigid_rotation_field(node_positions(), roll_rate)
                intended = [node_velocity(i) .+ rotation[k] for (k, i) in enumerate(nodes)]
                for (i, velocity) in zip(nodes, intended)
                    set_run_value!(sam, :points, i, :vel_w, velocity)
                end
                init!(sam; lin_vsm=false, prn=false)

                # The rotation only reaches the panels if the re-init actually
                # carried it into the integrator state.
                injected = maximum(norm(node_velocity(i) .- intended[k])
                                   for (k, i) in enumerate(nodes))
                @test injected < 1e-6 * maximum(norm, intended)

                next_step!(sam; dt=1e-6, vsm_interval=0)
                @test mode.v_ind == v_ind_frozen
                @test all(isfinite, wing_value(:aero_moment_b))
                rel_moment = norm(wing_value(:aero_moment_b) - moment_before) /
                    norm(moment_before)
                println("  [$(case.name)] roll-rate moment response: ",
                    "rel_M=$(round(rel_moment; sigdigits=3)) ",
                    "(threshold $(case.roll_response)), injection error ",
                    "$(round(injected; sigdigits=3)) m/s")
                @test rel_moment > case.roll_response
            end

            @testset "aerodynamic damping (live forces, frozen circulation)" begin
                # vsm_interval=0: the circulation is never re-solved. AeroDirect
                # would hold the point forces exactly constant; a continuous mode's
                # forces are live functions of the state and must respond.
                force_before = wing_value(:aero_force_b)
                v_ind_before = copy(mode.v_ind)
                for _ in 1:10
                    next_step!(sam; dt=0.01, vsm_interval=0)
                end
                @test mode.v_ind == v_ind_before
                @test norm(wing_value(:aero_force_b) - force_before) > 1e-6
                @test all(isfinite, wing_value(:aero_force_b))
            end

            @testset "stepping with VSM refresh" begin
                v_ind_before = copy(mode.v_ind)
                for _ in 1:5
                    next_step!(sam; dt=0.01, vsm_interval=1)
                end
                @test mode.v_ind != v_ind_before
                @test all(isfinite, mode.v_ind)
                @test all(isfinite, wing_value(:aero_force_b))
            end
        end
    end

    rm(root; recursive=true, force=true)
end
nothing
