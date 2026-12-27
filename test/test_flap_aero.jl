# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_flap_aero.jl — deflecting trailing edge coupled to the continuous pressure
# aero (`AeroPressure`), driven by a real force on the flap.
#
# A STATIC LE body and a DYNAMIC TE (flap) body are hinged at mid-chord; the
# AeroPressure wing's LE/TE points ride the two bodies; a KINEMATIC flap
# station carries δ = the LE→TE hinge angle into the (α, δ) polars. Putting a
# spanwise moment on the TE body deflects the flap — δ changes and the live RHS
# per-panel force responds (δ enters cl/cd/cm every step). Runs both the lumped
# elastic-tube hinge and the distributed Timoshenko-tube beam, with a δ-swept
# POLAR_MATRICES polar so the flap actually bites.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))
using Test
using SymbolicAWEModels
const S = SymbolicAWEModels
using SymbolicAWEModels: VortexStepMethod, SimFloat, has_flap, has_point_flap,
    station_deltas, point_flap_angle, point_flap_delta_expression, flap_rest_delta,
    initial_rotation, item_index, wing_body
using KiteUtils, LinearAlgebra

function write_delta_swept_fixture(data_path)
    afdir = joinpath(data_path, "airfoils"); mkpath(afdir)
    n_half = 11
    x_top = [0.5 * (1 + cos(pi * (k - 1) / (n_half - 1))) for k in 1:n_half]
    thick(x) = 0.6 * (0.2969*sqrt(x) - 0.1260*x - 0.3516*x^2 + 0.2843*x^3 - 0.1015*x^4)
    xs = Float64[]; ys = Float64[]
    for x in x_top; push!(xs, x); push!(ys, thick(x)); end
    for x in reverse(x_top)[2:end]; push!(xs, x); push!(ys, -thick(x)); end
    n_node = length(xs)
    open(joinpath(afdir, "1.dat"), "w") do io
        println(io, "synthetic")
        for k in 1:n_node; println(io, "$(round(xs[k],digits=5)) $(round(ys[k],digits=5))"); end
    end
    alphas = [-30.0, -15.0, 0.0, 15.0, 30.0]
    open(joinpath(afdir, "1_cp.csv"), "w") do io
        println(io, "alpha,delta," * join(["n$(k-1)" for k in 1:n_node], ","))
        for a in alphas
            cp = [(-3.0*ys[k] - 0.05*a*xs[k]) for k in 1:n_node]
            println(io, "$a,0.0," * join(round.(cp, digits=4), ","))
        end
    end
    open(joinpath(afdir, "1_cf.csv"), "w") do io
        println(io, "alpha,delta," * join(["n$(k-1)" for k in 1:n_node], ","))
        for a in alphas; println(io, "$a,0.0," * join(fill(0.006, n_node), ",")); end
    end
    deltas = [-20.0, -10.0, 0.0, 10.0, 20.0]
    open(joinpath(data_path, "polars", "1.csv"), "w") do io
        println(io, "alpha,delta,cl,cd,cm")
        for a in alphas, d in deltas
            cl = 0.09*a + 0.05*d          # strong δ slope so the flap clearly bites
            cd = 0.02 + 0.0004*a^2
            cm = -0.004*d + 0.001*a
            println(io, "$a,$d,$(round(cl,digits=5)),$(round(cd,digits=5)),$(round(cm,digits=5))")
        end
    end
    geom = joinpath(data_path, "aero_geometry.yaml")
    txt = read(geom, String)
    txt = replace(txt,
        "[1, polars, {csv_file_path: \"polars/1.csv\"}]" =>
        "[1, polars, {csv_file_path: \"polars/1.csv\", dat_file: \"airfoils/1.dat\", " *
        "cp_file: \"airfoils/1_cp.csv\", cf_file: \"airfoils/1_cf.csv\"}]")
    write(geom, txt)
end

function struct_yaml(tube_block; point_flap=false)
    mid_row = point_flap ?
        "    - [mid_center, [0.0,  0.0, 2.65], BODY_STATIC, main_wing, " *
        "main_transform, le_body, 0.1, 0.0, 0.0]\n" : ""
    flap_header, flap_value = point_flap ?
        ("flap_points", "[le_center, mid_center, te_center]") :
        ("flap_bodies", "[le_body, te_body]")
    station_block =
        "  headers: [name, wing, type, points, $(flap_header), flap_axis]\n" *
        "  data:\n" *
        "    - [left, main_wing, KINEMATIC, [le_left, te_left], nothing, nothing]\n" *
        "    - [center, main_wing, KINEMATIC, [le_center, te_center], " *
        "$(flap_value), [0.0, 1.0, 0.0]]\n" *
        "    - [right, main_wing, KINEMATIC, [le_right, te_right], nothing, nothing]"
    """
variables:
  dyneema:
    youngs_modulus: 55.0e9
    damping_per_stiffness: 0.00077
    density: 724.0
points:
  headers: [name, pos_cad, type, wing_idx, transform_idx, body, extra_mass, area, drag_coeff]
  data:
    - [le_left,   [-0.5, 1.0, 2.0], BODY_STATIC, main_wing, main_transform, le_body, 0.1, 0.0, 0.0]
    - [te_left,   [0.5,  1.0, 2.3], BODY_STATIC, main_wing, main_transform, te_body, 0.1, 0.0, 0.0]
    - [le_center, [-0.5, 0.0, 2.5], BODY_STATIC, main_wing, main_transform, le_body, 0.1, 0.0, 0.0]
    - [te_center, [0.5,  0.0, 2.8], BODY_STATIC, main_wing, main_transform, te_body, 0.1, 0.0, 0.0]
    - [le_right,  [-0.5,-1.0, 2.0], BODY_STATIC, main_wing, main_transform, le_body, 0.1, 0.0, 0.0]
    - [te_right,  [0.5, -1.0, 2.3], BODY_STATIC, main_wing, main_transform, te_body, 0.1, 0.0, 0.0]
$(mid_row)    - [kcu,       [0.0,  0.0, 0.0],   DYNAMIC, main_wing, main_transform, nothing, 1.0, 0.1, 1.0]
    - [ground,    [0.0,  0.0,-20.0],  STATIC,  main_wing, main_transform, nothing, 0.0, 0.0, 0.0]
segments:
  headers: [name, point_i, point_j, l0, diameter_mm, youngs_modulus, damping_per_stiffness, density, compression_frac]
  data:
    - [bridle_le, le_center, kcu, nothing, 1.0, dyneema, 0.010]
    - [bridle_te, te_center, kcu, nothing, 1.0, dyneema, 0.010]
tethers:
  headers: [name, start_point, end_point, n_segments, youngs_modulus,
            damping_per_stiffness, density, diameter_mm,
            init_stretched_length]
  data:
    - [main_tether, kcu, ground, 4, dyneema, 1.0, 20.0]
winches:
  headers: [name, tether_idxs, winch_point]
  data:
    - [main_winch, [main_tether], ground]
bodies:
  headers: [name, pos, type, transform_idx, extra_mass, inertia_principal]
  data:
    - [le_body, [-0.5, 0.0, 2.17], STATIC,  main_transform, 0.5, [0.05, 0.05, 0.05]]
    - [te_body, [0.5,  0.0, 2.47], DYNAMIC, main_transform, 0.5, [0.05, 0.05, 0.05]]
$(tube_block)stations:
$(station_block)
wings:
  data:
    - name: main_wing
      dynamics_type: PARTICLE_DYNAMICS
      origin_idx: kcu
      z_ref_points: [kcu, le_center]
      y_ref_points: [le_right, le_left]
transforms:
  data:
    - name: main_transform
      elevation: 50
      azimuth: 0.0
      heading: 0.0
      wing_idx: main_wing
      base_pos: [0.0, 0.0, 0.0]
      base_point_idx: ground
"""
end

ELASTIC_TUBE = """tubes:
  headers: [name, bodies, diameter, pressure, law, model, anchor_a, anchor_b, stiffness_axial, stiffness_shear, stiffness_torsion, stiffness_bending, damping]
  data:
    - [flap_hinge, [le_body, te_body], 0.1, 30000.0, breukels2011, elastic, [0.5, 0.0, 0.15], [-0.5, 0.0, -0.15], 100000.0, 100000.0, 20.0, 6.0, 0.05]
"""
TIMOSHENKO_TUBE = """tubes:
  headers: [name, bodies, diameter, pressure, law, model, anchor_a, anchor_b, EA, GA, GJ, EIy, EIz, damping]
  data:
    - [flap_beam, [le_body, te_body], 0.1, 30000.0, breukels2011, timoshenko, [0.45, 0.0, 0.135], [-0.45, 0.0, -0.135], 100000.0, 50000.0, 20.0, 6.0, 6.0, 0.05]
"""

function build_flap_model(data_path, tube_block; point_flap=false, kwargs...)
    write(joinpath(data_path, "particle_flap_geometry.yaml"),
          struct_yaml(tube_block; point_flap))
    set_data_path(data_path)
    set = Settings("system.yaml")
    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml"); data_prefix=false)
    sys, transforms = load_authoring(
        joinpath(data_path, "particle_flap_geometry.yaml");
        name="flap_press_test", set)
    aero = Dict(wing.name => AeroPressure() for wing in sys.wings)
    return SymbolicAWEModel(set, sys; transforms, aero, kwargs..., vsm_set), sys
end

flap_angle(sam) = station_deltas(sam)[item_index(sam, :spanwise_stations, :center)]

@testset "point flap geometry" begin
    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path; force=true)
    write(joinpath(data_path, "particle_flap_geometry.yaml"),
          replace(struct_yaml(ELASTIC_TUBE; point_flap=true),
                  "y_ref_points: [le_right, le_left]" =>
                  "y_ref_points: [te_right, le_left]"))
    set_data_path(data_path)
    set = Settings("system.yaml")
    sys, transforms = load_authoring(
        joinpath(data_path, "particle_flap_geometry.yaml"); name="flap_geometry", set)
    # Bend the chord at the hinge, so the flap rests at an angle.
    sys.points[:mid_center].pos_ENU = collect(sys.points[:mid_center].pos_ENU) .+
        initial_rotation(sys.wings[:main_wing]) * [0.0, 0.0, 0.05]
    sam = SymbolicAWEModel(nothing, sys; transforms)
    station = item_index(sam, :spanwise_stations, :center)
    frame = Matrix{Float64}(LinearAlgebra.I, 3, 3)
    fore = [0.0, 0.0, 0.0]
    hinge = [0.5, 0.0, 0.0]
    aft_at(angle) = hinge .+ 0.5 .* [cos(angle), 0.0, -sin(angle)]
    for angle in (0.0, deg2rad(7.5), -deg2rad(12.0), deg2rad(35.0))
        @test point_flap_angle(sam, station, fore, hinge, aft_at(angle), frame) ≈ angle
    end
    # positive δ is a trailing edge deflected down, which is the polars' own sign
    @test point_flap_angle(sam, station, fore, hinge, hinge .+ [0.5, 0.0, -0.05],
                           frame) > 0
    # the rest angle is subtracted, so a cambered chord still reads zero at rest
    @test abs(flap_rest_delta(sam, station)) > deg2rad(1)
    rest = [collect(sys.points[name].pos_ENU) for name in (:le_center, :mid_center,
                                                           :te_center)]
    R_body = initial_rotation(sys.bodies[wing_body(sam, 1)])
    R_wing = initial_rotation(sys.wings[:main_wing])
    @test abs(point_flap_delta_expression(sam, station, rest..., R_wing)) > 1e-4
    @test point_flap_delta_expression(sam, station, rest..., R_body) ≈ 0 atol=1e-12
    # a segment out of the airfoil plane is projected onto it, not refused
    @test point_flap_delta_expression(sam, station, rest[1], rest[2],
        rest[3] .+ R_body * [0.0, 0.3, 0.0], R_body) ≈ 0 atol=1e-12

    sam.definition.spanwise_stations[:center].model.flap_points = [:le_center, :te_center]
    @test_throws "flap needs exactly 3 flap points" SymbolicAWEModels.validate_station_modes(sam)
    rm(tmpdir; recursive=true)
end

@testset "flap + continuous pressure aero" begin
    pkg_root = dirname(@__DIR__)
    for (label, tube_block) in (("elastic", ELASTIC_TUBE), ("timoshenko", TIMOSHENKO_TUBE))
        @testset "$label tube" begin
            tmpdir = mktempdir()
            data_path = joinpath(tmpdir, "2plate_kite")
            cp(joinpath(pkg_root, "data", "2plate_kite"), data_path; force=true)
            write_delta_swept_fixture(data_path)
            sam, sys = build_flap_model(data_path, tube_block)
            mode = sam.aero[1]
            @test mode isa AeroPressure
            @test has_flap(sys.spanwise_stations[:center])
            @test any(!=(0), mode.panel_station)

            test_init!(sam; prn=false)
            # A spanwise moment on the TE body deflects the flap about the mid-chord
            # hinge. Compare a +moment settle vs a −moment settle: δ swings, and the
            # live RHS aero force responds because δ enters cl/cd/cm every step.
            function settle_with_moment(moment)
                set_run_value!(sam, :bodies, :te_body, :ext_moment_b, [0.0, moment, 0.0])
                for _ in 1:700; next_step!(sam; dt=0.005, vsm_interval=1); end
                return flap_angle(sam), run_value(sam, :wings, 1, :aero_force_b)
            end
            δ0, F0 = settle_with_moment(0.0)     # aero-only flap equilibrium
            δ1, F1 = settle_with_moment(25.0)    # a strong spanwise moment on the TE
            @test all(isfinite, F0) && all(isfinite, F1)

            println("$label: δ0=$(round(rad2deg(δ0),digits=2))° δ1=$(round(rad2deg(δ1),digits=2))° ",
                    "|F0|=$(round(norm(F0),digits=2)) |F1-F0|=$(round(norm(F1-F0),digits=2))")
            @test abs(δ1 - δ0) > deg2rad(3)               # the flap actually deflected
            @test norm(F1 - F0) > 0.02 * norm(F0)         # aero responded to δ
            rm(tmpdir; recursive=true)
        end
    end
    println("flap + continuous pressure aero: OK")
end

# The same hinge read off three chord points instead of two body orientations, on
# the kernel backend — no flap bodies are named, so nothing but the points carries
# δ into the polars. Kernel rather than monolith because that is the assembly the
# point kernel wires, and the cases above already cover the monolith one.
@testset "point flap drives the polars" begin
    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path; force=true)
    write_delta_swept_fixture(data_path)
    sam, sys = build_flap_model(data_path, ELASTIC_TUBE;
                                point_flap=true, backend=KernelBackend())
    station = sys.spanwise_stations[:center]
    @test has_point_flap(station)
    @test isnothing(station.flap_bodies)
    @test any(!=(0), sam.aero[1].panel_station)

    test_init!(sam; prn=false)
    @test abs(flap_angle(sam)) < deg2rad(1)   # the as-placed pose is δ = 0
    function settle_with_moment(moment)
        set_run_value!(sam, :bodies, :te_body, :ext_moment_b, [0.0, moment, 0.0])
        for _ in 1:700; next_step!(sam; dt=0.005, vsm_interval=1); end
        return flap_angle(sam), run_value(sam, :wings, 1, :aero_force_b)
    end
    δ0, F0 = settle_with_moment(0.0)
    δ1, F1 = settle_with_moment(25.0)
    @test all(isfinite, F0) && all(isfinite, F1)
    println("point flap: δ0=$(round(rad2deg(δ0),digits=2))° ",
            "δ1=$(round(rad2deg(δ1),digits=2))° ",
            "|F1-F0|=$(round(norm(F1-F0),digits=2))")
    @test abs(δ1 - δ0) > deg2rad(3)
    @test norm(F1 - F0) > 0.02 * norm(F0)
    rm(tmpdir; recursive=true)
    println("point flap drives the polars: OK")
end
nothing
