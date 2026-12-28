# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_makie_extension.jl - Tests for the Makie extension
#
# Verifies:
# 1. Multi-system plot creates vector-typed colors (no crash)
# 2. Single-system record produces output file
# 3. Multi-system record produces output file
# 4. Replay single system
# 5. Replay multiple systems
# 6. The replay spring-force checkbox recolours the segments
# 7. Every panel of the log plot shows its series, labels, setpoint and final error

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test

# GLMakie requires OpenGL — skip tests on CI runners without GPU drivers
const GLMAKIE_AVAILABLE = try
    @eval import GLMakie
    @eval import MakieControlPlots
    GLMakie.activate!(; visible=false)
    true
catch e
    @warn "GLMakie not available, skipping Makie extension tests" exception=e
    false
end

if !GLMAKIE_AVAILABLE
    @testset "Makie Extension" begin
        @test true skip=true  # GLMakie unavailable
    end
else

using SymbolicAWEModels
using SymbolicAWEModels: KVec3
using KiteUtils

# ============================================================================
# Minimal 3-point, 2-segment YAML (same pattern as test_segment.jl). Two
# segments, because one carries the lower mass and the other carries both, so
# the spring-force colour ramp has a range to span.
# ============================================================================
MAKIE_TEST_YAML = """
points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping, world_frame_damping,
            area, drag_coeff]
  data:
    - [anchor, [0.0, 0.0, 0.0], STATIC, nothing, nothing,
       0.0, 0.0, 0.0, 0.0, 0.0]
    - [mid_point, [0.0, 0.0, -5.0], DYNAMIC, nothing,
       nothing, 1.0, 0.0, 0.0, 0.0, 0.0]
    - [mass_point, [0.0, 0.0, -10.0], DYNAMIC, nothing,
       nothing, 1.0, 0.0, 0.0, 0.0, 0.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm,
            unit_stiffness, unit_damping, compression_frac]
  data:
    - [seg1, anchor, mid_point, 5.0, 5.0,
       1000.0, 10.0, 0.1]
    - [seg2, mid_point, mass_point, 5.0, 5.0,
       1000.0, 10.0, 0.1]
"""

SETTINGS_YAML = """
system:
    log_file: "data/makie_test"
    g_earth: 9.81

solver:
    solver: "FBDF"
    abs_tol: 0.0001
    rel_tol: 0.0001
    relaxation: 0.6

kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "2plate"
    mass: 0.0

tether:
    cd_tether: 0.0
    unit_damping: 0.0
    unit_stiffness: 0.0
    rho_tether: 724.0
    e_tether: 5.5e10

winch:
    winch_model: "TorqueControlledMachine"
    drum_radius: 0.110
    gear_ratio: 1.0
    inertia_total: 0.024
    f_coulomb: 122.0
    c_vf: 30.6

environment:
    rho_0: 1.225
    v_wind: 0.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [0.0, 0.0, 0.0]
    profile_law: 0
"""

function build_test_syslog(sam, sys, n_steps, dt)
    logger = Logger(sam, n_steps)
    sys_state = SysState(sam)
    for i in 1:n_steps
        next_step!(sam; dt=dt, vsm_interval=0)
        update_sys_state!(sys_state, sam)
        sys_state.time = i * dt
        log!(logger, sys_state)
    end
    save_log(logger, "makie_test_log")
    return load_log("makie_test_log")
end

"""
A log of `n_steps` samples of `sam` with a round value in every plotted quantity: the
wing and all points but the first at (3, 4, 0), angles of whole degrees. Sample `k` is
logged after `change!(state, k)`.
"""
function constant_syslog(change!, sam, n_steps, name)
    logger = Logger(sam, n_steps)
    state = SysState(sam)
    state.X .= 3
    state.Y .= 4
    state.Z .= 0
    state.X[1] = state.Y[1] = 0
    state.vel_kite .= (3, 4, 0)
    state.v_wind_gnd .= (8, 0, 0)
    state.v_app = 20
    state.AoAs .= deg2rad(10)
    state.side_slip = deg2rad(5)
    state.headings .= deg2rad(90)
    state.courses .= deg2rad(45)
    state.elevation = deg2rad(60)
    state.azimuth = deg2rad(-20)
    state.twist_angles .= deg2rad.((1, 2, 3))
    state.turn_rates .= deg2rad.((1, 2, 3))
    state.aero_force_KA_z .= 100
    state.aero_moment_KA_z .= 7
    state.l_tether .= 50
    state.v_reelout .= 1.5
    state.winch_force .= 300
    state.set_torque .= -4
    for k in 1:n_steps
        state.time = 0.1k
        change!(state, k)
        log!(logger, state)
    end
    save_log(logger, name)
    return load_log(name)
end

"""
The panels of a log `figure`: the y-label, the `(label, dashed, last value)` of each
line, and the texts drawn on it.
"""
function panel_contents(figure)
    solid = GLMakie.Makie.to_linestyle(:solid)
    return map(filter(block -> block isa GLMakie.Axis, figure.content)) do axis
        drawn = axis.scene.plots
        lines = [(string(line.label[]), line.linestyle[] != solid, line[1][][end][2])
                 for line in drawn if line isa GLMakie.Lines]
        texts = [only(plot.text[]) for plot in drawn if !(plot isa GLMakie.Lines)]
        (; ylabel=string(axis.ylabel[]), lines, texts)
    end
end

"""
Each panel option as `(option, ylabel, traces, setpoint)`: what it shows for
`constant_syslog`, where a straight path has no turn radius, as `label => value` traces
and a setpoint whose `value` is in the panel's unit.
"""
LOG_PANELS = [
    (:plot_yaw_rate, raw"$\omega \; [°/s]$",
     [raw"$\dot{\psi}$" => 0, raw"$\omega_{b,z}$" => 3], nothing),
    (:plot_turn_rates, "ω_b [°/s]\nturn-rate",
     ["ω_b,x" => 1, "ω_b,y" => 2, "ω_b,z" => 3], nothing),
    (:plot_turn_radius, "turn radius [m]", ["r_turn" => NaN], nothing),
    (:plot_reelout, raw"$v_{ro} \; [m/s]$", [raw"$v_{ro,1}$" => 1.5], nothing),
    (:plot_tether, raw"$l_t \; [m]$", [raw"$l_t$" => 50],
     (key=:l_tether, value=40, label="l_tether ref", error="Δ=10.00 (25.0%)")),
    (:plot_tether_actual, "actual tether length [m]", ["l_tether_actual" => 5], nothing),
    (:plot_aero_force, raw"$F_{a,z} \; [N]$", [raw"$F_{aero,z}$" => 100], nothing),
    (:plot_aero_moment, raw"$M_{a,z} \; [Nm]$", [raw"$M_{aero,z}$" => 7], nothing),
    (:plot_twist, raw"$\beta \; [°]$",
     [raw"$\beta_1$" => 1, raw"$\beta_2$" => 2, raw"$\beta_3$" => 3], nothing),
    (:plot_v_app, raw"$v_a \; [m/s]$", [raw"$v_a$" => 20],
     (key=:v_app, value=25, label="v_app ref", error="Δ=-5.00 (-20.0%)")),
    (:plot_kite_vel, raw"$v_k \; [m/s]$", [raw"$v_k$" => 5],
     (key=:v_kite, value=0, label="|v_kite| ref", error="Δ=5.00 (N/A)")),
    (:plot_aoa, raw"$\alpha \; [°]$", [raw"$\alpha$" => 10],
     (key=:aoa, value=8, label=raw"$\alpha_{ref}$", error="Δ=2.00 (25.0%)")),
    (:plot_sideslip, raw"$\beta \; [°]$", [raw"$\beta$" => 5], nothing),
    (:plot_heading, raw"$\psi, \chi \; [°]$", [raw"$\psi$" => 90, raw"$\chi$" => 45],
     (key=:heading, value=120, label=raw"$\psi_{ref}$", error="Δ=-30.00 (-25.0%)")),
    (:plot_distance, raw"$r \; [m]$", [raw"$r$" => 5], nothing),
    (:plot_cone_angle, raw"$\theta_c \; [°]$", [raw"$\theta_c$" => acosd(0.6)], nothing),
    (:plot_elevation, raw"$\gamma \; [°]$", [raw"$\gamma$" => 60],
     (key=:elevation, value=50, label=raw"$\gamma_{ref}$", error="Δ=10.00 (20.0%)")),
    (:plot_azimuth, raw"$\phi \; [°]$", [raw"$\phi$" => -20],
     (key=:azimuth, value=-10, label=raw"$\phi_{ref}$", error="Δ=-10.00 (-100.0%)")),
    (:plot_wind, raw"$v_w \; [m/s]$", [raw"$v_w$" => 8], nothing),
    (:plot_winch_force, raw"$F_t \; [N]$", [raw"$F_{t,1}$" => 300],
     (key=:winch_force, value=200, label="F_winch ref", error="Δ=100.00 (50.0%)")),
    (:plot_set_values, raw"$\tau \; [Nm]$", [raw"$\tau_1$" => -4], nothing),
]

"The trace `label` of the log named `name`, as `plot` writes it when there are several."
log_label(label, ::Nothing) = label
log_label(label, name) = startswith(label, "\$") ?
    chop(label) * "\\text{ ($name)}\$" : "$label ($name)"

"Blue for `seg1`, red for every other segment."
seg1_blue(segment) = segment.name == :seg1 ? :blue : :red

@testset "Makie Extension" begin
    tmpdir = mktempdir()
    yaml_path = joinpath(tmpdir, "particle_structural_geometry.yaml")
    write(yaml_path, MAKIE_TEST_YAML)
    settings_path = joinpath(tmpdir, "settings.yaml")
    write(settings_path, SETTINGS_YAML)
    system_yaml = "system:\n  sim_settings: settings.yaml\n"
    write(joinpath(tmpdir, "system.yaml"), system_yaml)

    set_data_path(tmpdir)
    set = Settings("system.yaml")

    # Build SAM once (expensive) and reuse
    sys1, transforms = load_authoring(
        yaml_path; name="makie_test_1", set=set)
    sam = SymbolicAWEModel(set, sys1; transforms)
    test_init!(sam)

    # Build SysLog with a few frames
    lg1 = build_test_syslog(sam, sys1, 5, 0.05)

    # Reset and build second log
    test_init!(sam; prn=false)
    lg2 = build_test_syslog(sam, sys1, 5, 0.05)

    # Second SystemDefinition for multi-system tests
    sys2, _ = load_authoring(
        yaml_path; name="makie_test_2", set=set)

    # Runs of both structures set to the first frame for plotting
    run1, run2 = SymbolicAWEModel(set, sys1; transforms), SymbolicAWEModel(set, sys2)
    update_from_sysstate!(run1, lg1.syslog[1])
    update_from_sysstate!(run2, lg2.syslog[1])

    # ================================================================
    # Test 1: Multi-system plot creates vector-typed colors
    # ================================================================
    @testset "Multi-system plot vector colors" begin
        scene = MakieControlPlots.plot([run1, run2]; use_observables=true)
        @test scene isa GLMakie.Scene
    end

    @testset "segment_color takes one colour per segment, or a function of it" begin
        red, blue = GLMakie.to_color(:red), GLMakie.to_color(:blue)
        plots = GLMakie.plot!(GLMakie.Scene(), run1; segment_color=[:red, :blue])
        @test plots[:segment_colors_obs][] == [red, blue]
        plots = GLMakie.plot!(GLMakie.Scene(), run1; segment_color=seg1_blue)
        @test plots[:segment_colors_obs][] == [blue, red]
        @test_throws ArgumentError GLMakie.plot!(GLMakie.Scene(), run1;
            segment_color=[:red])
    end

    # ================================================================
    # Test 2: Single-system record produces output file
    # ================================================================
    @testset "Single-system record" begin
        outfile = joinpath(tmpdir, "single.mp4")
        scene = SymbolicAWEModels.record(
            lg1, run1, outfile; framerate=10)
        @test scene isa GLMakie.Scene
        @test isfile(outfile)
        @test filesize(outfile) > 0
    end

    # ================================================================
    # Test 3: Multi-system record produces output file
    # ================================================================
    @testset "Multi-system record" begin
        outfile = joinpath(tmpdir, "multi.mp4")
        scene = SymbolicAWEModels.record(
            [lg1, lg2], [run1, run2], outfile; framerate=10)
        @test scene isa GLMakie.Scene
        @test isfile(outfile)
        @test filesize(outfile) > 0
    end

    # ================================================================
    # Test 4: Replay single system
    # ================================================================
    @testset "Single-system replay" begin
        scene = replay(lg1, run1)
        @test scene isa GLMakie.Scene
    end

    # ================================================================
    # Test 5: Replay multiple systems
    # ================================================================
    @testset "Multi-system replay" begin
        scene = replay([lg1, lg2], [run1, run2])
        @test scene isa GLMakie.Scene
    end

    # ================================================================
    # Test 6: The replay checkbox colours the segments by spring force
    # ================================================================
    # `run2` never ran the simulation, so the only forces it can colour by are
    # the ones the replayed log put there.
    @testset "Spring force checkbox recolours the replayed segments" begin
        ext = Base.get_extension(SymbolicAWEModels, :SymbolicAWEModelsMakieExt)
        replay(lg2, run2)
        colors = ext.PLOT_SEGMENT_COLORS_OBS[]
        @test allequal(colors[])            # plain segment colour by default

        ext.apply_view_toggle!(:segment_colors_obs, true)
        @test ext.PLOT_FORCE_COLOR[]
        @test !allequal(colors[])           # the two segments differ in tension

        ext.apply_view_toggle!(:segment_colors_obs, false)
        @test !ext.PLOT_FORCE_COLOR[]
        @test allequal(colors[])

        # Starting the replay with the box ticked needs no click.
        replay(lg2, run2; force_color=true)
        @test !allequal(ext.PLOT_SEGMENT_COLORS_OBS[][])

        # Unticking goes back to the colours the replay was given.
        replay(lg2, run2; segment_color=[:red, :blue])
        ext.apply_view_toggle!(:segment_colors_obs, true)
        ext.apply_view_toggle!(:segment_colors_obs, false)
        @test ext.PLOT_SEGMENT_COLORS_OBS[][] ==
            GLMakie.to_color.([:red, :blue])
    end

    @testset "a kite without a wing plots the panels that need none" begin
        figure = MakieControlPlots.plot([run1], [lg1]; plot_wind=true)
        @test count(block -> block isa GLMakie.Axis, figure.content) == 1
    end

    plate_set, plate_sys, plate_transforms = build_plate_kite(mktempdir())
    plate = SymbolicAWEModel(plate_set, plate_sys; transforms=plate_transforms)
    test_init!(plate)

    @testset "a flat-plate wing is drawn, its log plotted within the limits given" begin
        @test length(GLMakie.plot!(GLMakie.Scene(), plate; plot_vsm=true)[:vsm]) == 1

        plate_log = build_test_syslog(plate, plate_sys, 5, 0.05)
        panel(; kwargs...) = only(filter(block -> block isa GLMakie.Axis,
            MakieControlPlots.plot([plate], [plate_log]; plot_default=false,
                                   plot_course=false, kwargs...).content))
        radius_panel = panel(; plot_turn_radius=true, turn_radius_ylims=(0.0, 12.0))
        @test radius_panel.limits[][2] == (0.0, 12.0)
        aoa_panel = panel(; plot_aoa=true, ylims=Dict(:aoa => (-3.0, 15.0)))
        @test aoa_panel.limits[][2] == (-3.0, 15.0)
        @test_throws "No plot sections enabled" panel()

        cone_lines = panel(; plot_cone_angle=true).scene.plots
        wind = plate_log.syslog.v_wind_gnd[1]
        kcu = findfirst(point -> point.name == :kcu, plate_sys.points)
        position = [plate_log.syslog.X[1][kcu], plate_log.syslog.Y[1][kcu],
                    plate_log.syslog.Z[1][kcu]]
        angle = acosd(dot(normalize(wind), normalize(position)))
        @test any(line -> line isa GLMakie.Lines &&
                  isapprox(line[1][][1][2], angle; atol=2.0), cone_lines)
    end

    @testset "every panel shows each log's series, setpoint and final error" begin
        constant_log = constant_syslog(Returns(nothing), plate, 4, "makie_constant_log")
        options = (; (option => true for (option, _...) in LOG_PANELS)...)
        setpoints = Dict(
            setpoint.key =>
                fill(occursin("°", ylabel) ? deg2rad(setpoint.value) : setpoint.value, 4)
            for (_, ylabel, _, setpoint) in LOG_PANELS if !isnothing(setpoint))
        @testset "$(length(names)) logs, setpoints $with_setpoints" for
                names in ([nothing], ["a", "b"]), with_setpoints in (false, true)
            figure = MakieControlPlots.plot(plate, fill(constant_log, length(names));
                suffixes=names, setpoints=with_setpoints ? setpoints : nothing, options...)
            panels = panel_contents(figure)
            @test length(panels) == length(LOG_PANELS)
            for (panel, (_, ylabel, traces, setpoint)) in zip(panels, LOG_PANELS)
                shown = with_setpoints ? setpoint : nothing
                expected = [(label, false, value) for (label, value) in traces]
                isnothing(shown) || push!(expected, (shown.label, true, shown.value))
                @test panel.ylabel == ylabel
                @test [line[1:2] for line in panel.lines] ==
                    [(log_label(label, name), dashed)
                     for name in names for (label, dashed, _) in expected]
                @test [line[3] for line in panel.lines] ≈
                    repeat(last.(expected), length(names)) nans=true rtol=1e-6
                @test panel.texts ==
                    (isnothing(shown) ? [] : [join(fill(shown.error, length(names)), "\n")])
            end
        end
    end

    @testset "a log without turn rates shows those of its orientations" begin
        yawing_log = constant_syslog(plate, 4, "makie_yawing_log") do state, k
            state.turn_rates .= 0
            state.Qw .= cosd(k)
            state.Qx .= state.Qy .= 0
            state.Qz .= sind(k)
        end
        figure = MakieControlPlots.plot(plate, yawing_log; plot_default=false,
                                        plot_turn_rates=true)
        rates = [line[3] for line in only(panel_contents(figure)).lines]
        @test rates ≈ [0, 0, 20] atol=1e-3
    end

    # No teardown: load_log mmaps the Arrow file, and Windows locks a mapped file.
end

end # if GLMAKIE_AVAILABLE
nothing
