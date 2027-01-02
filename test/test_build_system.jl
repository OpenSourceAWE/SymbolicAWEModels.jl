# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

using KiteGeometry: KiteGeometry, Body, Point, Tether, Winch, line_segment, load_authoring,
                    to_yaml
using KiteUtils: Settings
using LinearAlgebra
using SymbolicAWEModels, Test

const BASE = joinpath(REPO, "data", "base", "system.yaml")
const KITE = joinpath(REPO, "data", "2plate_kite", "system.yaml")
const GRAVITY = 9.81                  # [m/s²]
const LINE = (; diameter=0.004, unit_stiffness=614600.0)

base_settings() = Settings(abspath(BASE))
build(name, set; rows...) =
    build_system(system_definition(name, set; rows...), project_file(BASE, "sim_settings"))

"""A mass of 1 kg hung 50 m below a fixed point, on a tether if `reeled`."""
function pendulum(; reeled=false)
    set = base_settings()
    points = [Point(; name=:anchor, pos_ENU=zeros(3), fixed=true),
              Point(; name=:mass, pos_ENU=[0, 0, -50], extra_mass=1.0)]
    segments = [line_segment(:spring, (:anchor, :mass), set; LINE...,
                             model=SegmentSpring(; unit_damping=473.0))]
    reeled || return build("pendulum", set; points, segments)
    tethers = [Tether(; name=:main, segments=[:spring])]
    winches = [Winch(; name=:winch, tethers=[:main], winch_point=:anchor, gear_ratio=1.0,
                     drum_radius=0.11,
                     model=WinchModel(; coulomb_friction=122.0, viscous_coefficient=30.6,
                                      inertia_total=0.024))]
    return build("reeled", set; points, segments, tethers, winches)
end

@testset "the rows of a definition become the components of a system" begin
    system = pendulum(; reeled=true)
    @test component_names(system, "points") == ["anchor", "mass"]
    @test system.segments["spring"].unit_stiffness ≈ LINE.unit_stiffness
    @test system.segments["spring"].unit_damping ≈ 473
    @test system.winches["winch"].drum_radius ≈ 0.11
    @test system.winches["winch"].coulomb_friction ≈ 122
end

@testset "a mass left to fall falls as gravity says" begin
    set = base_settings()
    system = build("fall", set; points=[Point(; name=:mass, pos_ENU=[0, 0, 100],
                                              extra_mass=1.0)])
    model = Model(system)
    model.run.abs_tol = model.run.rel_tol = 1e-8
    duration, n_steps = 1.0, 20
    states = simulate!(model, nothing, nothing, zeros(0, n_steps), duration / n_steps)
    height = part(model, states[:, end], "x.pos")[3]
    @test height ≈ 100 - GRAVITY * duration^2 / 2 rtol = 1e-5
end

@testset "a constant torque reels a tether in" begin
    model = Model(pendulum(; reeled=true))
    states = simulate!(model, nothing, nothing, fill(-20.0, 1, 40), 0.05)
    before = only(part(model, state(model), "x.tether_len"))
    @test only(part(model, states[:, end], "x.tether_len")) < before - 0.1
end

@testset "a kite from its authoring file is the one its placed document describes" begin
    definition, _ = load_authoring(project_file(KITE, "structural_geometry");
                                   set=Settings(abspath(KITE)))
    converted = convert_settings(read(project_file(KITE, "sim_settings"), String),
                                 to_yaml(definition))
    folder = mktempdir()
    structure, settings = joinpath(folder, "kite.yml"), joinpath(folder, "settings.yml")
    write(structure, converted.structure)
    write(settings, converted.settings)
    of_document = read_system(structure, settings;
                              aero_geometry=project_file(KITE, "aero_geometry"),
                              vsm_settings=project_file(KITE, "vsm_settings"))
    here = Model(build_system(KITE); vortex=VortexSettings(build_system(KITE)))
    there = Model(of_document; vortex=VortexSettings(of_document))
    @test state(here) == state(there)
    @test parameters(here) == parameters(there)
end

@testset "the kite of two plates stands at its elevation and flies" begin
    system = build_system(KITE)
    system.winches["main_winch"].brake = true
    model = Model(system; vortex=VortexSettings(system))
    elevation(x) = rad2deg(only(evaluate(model, x, nothing, "elevation")["elevation"]))
    @test elevation(state(model)) ≈ 50 atol = 1e-6
    states = simulate!(model, nothing, nothing, zeros(1, 20), 0.05)
    @test all(isfinite, states)
    @test only(evaluate(model, states[:, end], nothing, "winch_force")["winch_force"]) > 0
end
