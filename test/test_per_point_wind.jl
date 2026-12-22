# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_per_point_wind.jl - Wind set per point (PerPointWind, TurbulentWind)
#
# Verifies:
# 1. A uniform per-point wind reproduces the height profile of a constant law
# 2. A segment's tether drag flies in the mean of its two endpoints' winds
# 3. A wind written between steps reaches that step's own point
# 4. TurbulentWind without turbulence is the profile, upwind elevation included
# 5. TurbulentWind samples the field at each step's start time and positions
# 6. TurbulentWind gives each wing the wind at its own position, and keeps the mean
#    apparent wind, so angle of attack and side slip, of the profile wind
# 7. The wind frame's rotation puts the along-wind axis on the mean wind

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, wind_frame_to_enu
using KiteUtils
using LinearAlgebra
using VortexStepMethod
using Base.CoreLogging: NullLogger, with_logger
using AtmosphericModels: calc_turbulent_wind, set_windfield_path!

# Two free points on a stiff vertical segment: both carry point drag (area,
# drag_coeff) and the segment carries tether drag, so every wind consumer is live.
PER_POINT_WIND_YAML = """
##############################
## Per-Point Wind Test #######
##############################

points:
  headers: [name, pos_cad, type, wing_idx, transform_idx, extra_mass, body_frame_damping, world_frame_damping, area, drag_coeff]
  data:
    - [point_top, [0.0, 0.0, 60.0], DYNAMIC, nothing, nothing, 0.5, 0.0, 0.0, 0.02, 1.0]
    - [point_bottom, [0.0, 0.0, 50.0], DYNAMIC, nothing, nothing, 0.5, 0.0, 0.0, 0.02, 1.0]

segments:
  headers: [name, point_i, point_j, l0, diameter_mm, unit_stiffness, unit_damping, compression_frac]
  data:
    - [vert_segment, point_top, point_bottom, 10.0, 4.0, 100000.0, 100.0, 0.1]
"""

PER_POINT_WIND_SETTINGS = """
system:
    log_file: "data/per_point_wind_test"
    g_earth:     0.0

solver:
    solver: "FBDF"
    # below the 1e-6 parity checked here: the two wind paths take different solver steps
    abs_tol: 1e-9
    rel_tol: 1e-9
    relaxation: 0.6

kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "2plate"
    mass: 0.0

tether:
    cd_tether: 0.958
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
    v_wind: 10.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [10.0, 0.0, 0.0]
    use_wind_vec: true
    profile_law: 0
"""

"""
Step a fresh model on `wind_mode` and return both points' position and velocity.
`winds` gives the per-point wind written before every step, and `point_drag=false`
zeroes the points' own drag area so only the segment's tether drag acts.
"""
function stepped_state(set, yaml_path, wind_mode; steps = 40, dt = 0.05,
                       winds = nothing, point_drag = true)
    sys = load_sys_struct_from_yaml(yaml_path;
        system_name = "per_point_wind_test", set, wind_mode)
    sam = SymbolicAWEModel(set, sys)
    test_init!(sam; prn=false)
    point_drag || foreach(point -> (point.area = 0.0), sam.sys_struct.points)
    for _ in 1:steps
        isnothing(winds) || for (point, wind) in zip(sam.sys_struct.points, winds)
            point.wind_vec .= wind
        end
        next_step!(sam; dt, vsm_interval=0)
    end
    return [copy(point.pos_w) for point in sam.sys_struct.points],
           [copy(point.vel_w) for point in sam.sys_struct.points]
end

"""
Switch `set` to a small turbulent field under an oblique wind with 10° upwind
elevation, and return it.
"""
function turbulent_settings!(set)
    set.use_wind_vec = false
    set.v_wind = 10.0
    set.upwind_dir = -60.0
    set.upwind_elevation = 10.0
    set.use_turbulence = 1.0
    set.grid = [200, 100, 100, 6]
    set.grid_step = 2.0
    set.height_step = 2.0
    set.v_wind_gnds = [10.0]
    set.rel_turbs = [0.5]
    set.i_ref = 0.14
    set.avg_height = 200.0
    set.h_ref = 6.0
    return set
end

"""
The turbulent wind at `pos`: the level wind AtmosphericModels gives in the ENU frame,
rotated about the horizontal cross-wind axis onto the mean wind `set.wind_vec`.
"""
function tilted_turbulent_wind(am, set, pos, t)
    upwind_dir = deg2rad(set.upwind_dir)
    level_wind, _ = calc_turbulent_wind(am, pos, t; upwind_dir, interpolate = true)
    level = normalize([set.wind_vec[1], set.wind_vec[2], 0.0])
    tilted = normalize(set.wind_vec)
    axis = level × tilted
    return level_wind + axis × level_wind +
           axis × (axis × level_wind) / (1 + level ⋅ tilted)
end

"""Load a structure without the messages AtmosphericModels logs on building a field."""
load_quietly(yaml_path; kwargs...) =
    with_logger(() -> load_sys_struct_from_yaml(yaml_path; kwargs...), NullLogger())

@testset "Per-point wind tests" begin
    tmpdir = mktempdir()
    yaml_path = joinpath(tmpdir, "per_point_wind_geometry.yaml")
    write(yaml_path, PER_POINT_WIND_YAML)
    write(joinpath(tmpdir, "settings.yaml"), PER_POINT_WIND_SETTINGS)
    write(joinpath(tmpdir, "system.yaml"), "system:\n  sim_settings: settings.yaml\n")

    data_path_before = get_data_path()
    set_data_path(tmpdir)
    set_windfield_path!(tmpdir)
    set = Settings("system.yaml")
    uniform = [KVec3(set.wind_vec), KVec3(set.wind_vec)]

    # ========================================================================
    # A uniform per-point wind is the constant profile law
    # ========================================================================
    @testset "Uniform per-point wind matches the constant profile" begin
        profile_pos, profile_vel = stepped_state(set, yaml_path, ProfileWind())
        per_point_pos, per_point_vel =
            stepped_state(set, yaml_path, PerPointWind(); winds = uniform)

        for k in eachindex(profile_pos)
            @test per_point_pos[k] ≈ profile_pos[k] rtol=1e-6
            @test per_point_vel[k] ≈ profile_vel[k] rtol=1e-6
        end
        # The wind actually drove the points downwind, so the parity is not a
        # comparison of two systems that both did nothing.
        @test profile_vel[1][1] > 1.0
    end

    # ========================================================================
    # A segment's drag flies in the mean of its endpoints' winds
    # ========================================================================
    @testset "Tether drag takes the mean of the two endpoints" begin
        split = [KVec3(20.0, 0.0, 0.0), KVec3(0.0, 0.0, 0.0)]
        mean_pos, mean_vel = stepped_state(set, yaml_path, PerPointWind();
            winds = uniform, point_drag = false)
        split_pos, split_vel = stepped_state(set, yaml_path, PerPointWind();
            winds = split, point_drag = false)

        for k in eachindex(mean_pos)
            @test split_pos[k] ≈ mean_pos[k] rtol=1e-6
            @test split_vel[k] ≈ mean_vel[k] rtol=1e-6
        end
        @test mean_vel[1][1] > 0.1
        # Only the segment pushes, and it pushes both endpoints alike.
        @test split_vel[1][1] ≈ split_vel[2][1] rtol=1e-6
    end

    # ========================================================================
    # A wind written per point acts at that point
    # ========================================================================
    @testset "Per-point wind drives its own point" begin
        windward = [KVec3(20.0, 0.0, 0.0), KVec3(0.0, 0.0, 0.0)]
        _, vel = stepped_state(set, yaml_path, PerPointWind();
                               steps = 20, winds = windward)
        @test vel[1][1] > vel[2][1]          # the windward point leads
        @test vel[2][1] > 0.0                # dragged along by the segment
        @test vel[1][1] < windward[1][1]     # but not faster than its own wind

        _, reversed = stepped_state(set, yaml_path, PerPointWind();
                                    steps = 20, winds = reverse(windward))
        @test reversed[2][1] > reversed[1][1]
    end

    # ========================================================================
    # The wind-aligned frame is tilted onto the mean wind
    # ========================================================================
    @testset "Wind frame puts the along-wind axis on the mean wind" begin
        for upwind_dir in (-π/2, 0.3, 2.5), upwind_elevation in (0.0, 0.2, -0.1)
            frame = wind_frame_to_enu(upwind_dir, upwind_elevation)
            @test frame' * frame ≈ I
            @test det(frame) ≈ 1.0
            @test frame[:, 1] ≈ wind_vec_from_angles(1.0, upwind_dir, upwind_elevation)
            @test frame[3, 2] == 0.0
            @test frame[3, 3] > 0.0
        end
    end

    # ========================================================================
    # TurbulentWind with the turbulence off flies in the profile wind
    # ========================================================================
    @testset "Turbulent wind without turbulence is the profile, elevation included" begin
        tilted = Settings("system.yaml")
        tilted.use_wind_vec = false
        tilted.upwind_elevation = 10.0
        profile_pos, profile_vel = stepped_state(tilted, yaml_path, ProfileWind())
        turbulent_pos, turbulent_vel =
            stepped_state(tilted, yaml_path, TurbulentWind())

        for k in eachindex(profile_pos)
            @test turbulent_pos[k] ≈ profile_pos[k] rtol=1e-6
            @test turbulent_vel[k] ≈ profile_vel[k] rtol=1e-6
        end
        # The elevated wind pushed the points down, so the tilt was compared.
        @test profile_vel[1][3] < -0.1
    end

    # ========================================================================
    # TurbulentWind samples the field at the start of every step
    # ========================================================================
    @testset "Turbulent wind is sampled at each step's start and held" begin
        turbulent = turbulent_settings!(Settings("system.yaml"))
        sys = load_quietly(yaml_path;
            system_name = "per_point_wind_test", set = turbulent,
            wind_mode = TurbulentWind())
        sam = SymbolicAWEModel(turbulent, sys)
        test_init!(sam; prn=false)
        points = sys.points
        initial_wind = copy(points[1].wind_vec)
        @test !(points[1].wind_vec ≈ points[2].wind_vec)

        for _ in 1:5
            expected = [tilted_turbulent_wind(sys.am, turbulent, point.pos_w,
                                              sam.integrator.t) for point in points]
            next_step!(sam; dt = 0.05, vsm_interval = 0)
            for (point, wind) in zip(points, expected)
                @test point.wind_vec ≈ wind rtol=1e-12
            end
        end
        @test !(points[1].wind_vec ≈ initial_wind)

        # Without the fluctuation what is left is the mean, along the tilted wind:
        # 1e-9 still reads the field, exactly 0 takes the profile law instead.
        for use_turbulence in (1e-9, 0.0)
            turbulent.use_turbulence = use_turbulence
            next_step!(sam; dt = 0.05, vsm_interval = 0)
            for point in points
                @test point.wind_vec ≈ turbulent.wind_vec rtol=1e-6
            end
        end
    end

    # ========================================================================
    # TurbulentWind samples each wing at the wing's own position
    # ========================================================================
    @testset "Turbulent wind reaches wings and keeps their mean apparent wind" begin
        kite_path = joinpath(pkgdir(SymbolicAWEModels), "data", "2plate_kite")
        set_data_path(kite_path)
        turbulent = turbulent_settings!(Settings("system.yaml"))
        turbulent.profile_law = 1
        vsm_set = VortexStepMethod.VSMSettings(
            joinpath(kite_path, "vsm_settings.yaml"); data_prefix=false)
        load_kite(wind_mode) = load_quietly(
            joinpath(kite_path, "particle_structural_geometry.yaml");
            system_name = "per_point_wind_kite", set = turbulent, vsm_set,
            wind_mode, prn = false)
        kite = load_kite(TurbulentWind())
        @test !isempty(kite.wings)

        SymbolicAWEModels.update_turbulent_wind!(kite, 0.3)
        for component in [collect(kite.points); collect(kite.wings)]
            component.pos_w[3] >= 10.0 || continue
            @test component.wind_vec ≈ tilted_turbulent_wind(
                kite.am, turbulent, component.pos_w, 0.3) rtol=1e-12
        end

        profile_kite = load_kite(ProfileWind())
        for use_turbulence in (1e-9, 0.0)
            turbulent.use_turbulence = use_turbulence
            SymbolicAWEModels.init_wind!(kite, turbulent)
            for (wing, profile_wing) in zip(kite.wings, profile_kite.wings)
                @test profile_wing.pos_w[3] > 10.0
                @test wing.va_b ≈ profile_wing.va_b rtol=1e-6
            end
        end
    end

    set_windfield_path!("")
    set_data_path(data_path_before)
end
