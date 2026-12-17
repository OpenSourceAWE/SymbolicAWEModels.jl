# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_flutter.jl
# The unsteady aerodynamics against the classical flutter benchmarks, each with the Wagner
# lag and the non-circulatory loads on and no induced velocity, as those theories have it:
#   - Theodorsen's lift and moment on a section in plunge and in pitch, amplitude and
#     phase, over the reduced frequencies of a kite
#   - the flutter speed and frequency of two typical sections, whichever body carries the
#     wing's frame and on either backend
#   - the natural frequencies and the flutter point of Goland's cantilever wing
# The models run at the thin airfoil's lift slope of 2π, which is the one the theories use.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using LinearAlgebra
using SymbolicAWEModels
using SymbolicAWEModels: air_density, KiteGeometry, EquilibriumLayout, quaternion_turn

@isdefined(THEODORSEN) || include(joinpath(@__DIR__, "section_loop_data.jl"))
include(joinpath(dirname(@__DIR__), "examples", "goland_wing.jl"))

"""The corrections a flutter calculation needs."""
FLUTTER_AERO = UnsteadyAero(; wagner=SECTION_LAG, noncirculatory=true)

SEMI_CHORD = 0.5        # [m]
SECTION_SPAN = 2.0      # [m]
PITCH_FREQUENCY = 20.0  # uncoupled, in vacuum [rad/s]

"""
Typical sections: the mass ratio `m/(πρb²)`, the elastic axis and the centre of mass aft of
mid-chord and of the axis [semi-chords], the squared radius of gyration about the axis
[semi-chords²] and the uncoupled plunge to pitch frequency ratio, each with the flutter
speed `V/(b·ω_α)` and frequency `ω/ω_α` of Theodorsen's theory. The first is the standard
case of NACA Report 496 as Perry (2015), NASA/TP-2015-218765, recomputes it; the second is
computed from the exact `C(k)`.
"""
TYPICAL_SECTIONS = (
    naca496=(; mass_ratio=10.0, axis=-0.4, mass_offset=0.2, gyration=0.25,
             frequency_ratio=0.5, flutter=(1.7326, 0.7546)),
    heavy=(; mass_ratio=20.0, axis=-0.2, mass_offset=0.1, gyration=0.24,
           frequency_ratio=0.4, flutter=(2.1839, 0.6490)))

"""
    typical_section(case; frame_on_section=false, backend=KernelBackend())

A rigid wing of one panel on a plunge and a pitch spring, the typical section `case` of
[`TYPICAL_SECTIONS`](@ref). The points that give the wing its body frame stand still, or
move with the section with `frame_on_section`.
"""
function typical_section(case; frame_on_section=false, backend=KernelBackend())
    directory = mktempdir()
    leading_x = -SEMI_CHORD * (1 + case.axis)
    trailing_x = SEMI_CHORD * (1 - case.axis)
    span_positions = [SECTION_SPAN / 2, -SECTION_SPAN / 2]
    data_path = get_data_path()
    set_data_path(directory)
    vsm_set = strip_wing_files(directory, span_positions, leading_x, trailing_x)
    set = Settings("system.yaml")
    set.g_earth = 0.0
    set.temp_ref = 15.0

    mass = case.mass_ratio * π * 1.225 * SEMI_CHORD^2 * SECTION_SPAN
    mass_offset = case.mass_offset * SEMI_CHORD
    axis_inertia = mass * case.gyration * SEMI_CHORD^2
    plunge_stiffness = mass * (case.frequency_ratio * PITCH_FREQUENCY)^2
    pitch_stiffness = axis_inertia * PITCH_FREQUENCY^2
    inertia = Matrix(Diagonal([axis_inertia - mass * mass_offset^2, 100axis_inertia,
                               100axis_inertia]))
    bodies = [
        Body(; name=:ground, pos_ENU=zeros(3), Q_KA2ENU=SPANWISE, extra_mass=1.0,
             extra_inertia_KA=Matrix(1.0I, 3, 3), fixed=true),
        Body(; name=:section, pos_ENU=[mass_offset, 0, 0], Q_KA2ENU=SPANWISE,
             extra_mass=mass, extra_inertia_KA=inertia,
             model=BodyModel(; com_offset_b=[0, -mass_offset, 0])),
        Body(; name=:main_wing, pos_ENU=zeros(3), extra_mass=0.0,
             extra_inertia_KA=Matrix(1.0I, 3, 3))]
    materials = [Material(; name=:breukels2011, law="breukels2011",
                          parameters=KiteGeometry.tube_law_parameters(:breukels2011))]
    tubes = [Tube(; name=:springs, bodies=(:ground, :section), diameter=0.1, pressure=3e4,
                  material=:breukels2011,
                  model=ElasticTubeModel{SymbolicAWEModels.ForceLaws}(;
                      stiffness_axial=1e4plunge_stiffness, stiffness_shear=plunge_stiffness,
                      stiffness_torsion=pitch_stiffness,
                      stiffness_bending=1e4pitch_stiffness, damping=0.0,
                      anchor_a=zeros(3), anchor_b=zeros(3)))]
    frame = frame_on_section ? (; body=:section) : (; fixed=true)
    points = [Point(; name=Symbol(edge, side), pos_ENU=[x, span_positions[side], 0],
                    body=:section, extra_mass=0.0)
              for side in 1:2 for (edge, x) in ((:leading_, leading_x),
                                                (:trailing_, trailing_x))]
    append!(points, [Point(; name, pos_ENU, extra_mass=0.0, frame...)
                     for (name, pos_ENU) in (:origin => [0, 0, 0], :below => [0, 0, -1],
                                             :outboard => [0, 1, 0])])
    stations = [SpanwiseStation(; name=Symbol(:station_, side), wing=:main_wing,
                    points=[Symbol(:leading_, side), Symbol(:trailing_, side)],
                    model=StationModel(; type="STATIC", moment_frac=0.5 * (1 + case.axis)))
                for side in 1:2]
    wing = KiteGeometry.Wing(; name=:main_wing, pos_ENU=zeros(3), body=:main_wing,
        model=WingModel(; dynamics_type="PARTICLE_DYNAMICS", origin_idx=:origin,
                        z_ref_points=[:below, :origin], y_ref_points=[:origin, :outboard]))
    definition = system_definition("typical_section", set; points, materials, bodies, tubes,
                                   spanwise_stations=stations, wings=[wing])
    sam = SymbolicAWEModel(set, definition; vsm_set, backend,
                           aero=Dict(:main_wing => ContinuousAero(; unsteady=FLUTTER_AERO)))
    set_data_path(data_path)
    return sam
end

"""Flutter speed `V/(b·ω_α)` and frequency `ω/ω_α` of the typical section `sam`."""
section_flutter(sam) =
    flutter_point(sam, 10.0:2.0:30.0) ./ (SEMI_CHORD * PITCH_FREQUENCY, PITCH_FREQUENCY)

"""
    theodorsen_loads(k, circulation, axis, speed, density, plunge, pitch) -> (lift, moment)

The lift upwards and the nose-up moment about `axis` per unit span of a flat plate at
reduced frequency `k`, where Theodorsen's function is `circulation`,
with amplitudes `plunge` [m, down] and `pitch` [rad] (NACA 496).
"""
function theodorsen_loads(k, circulation, axis, speed, density, plunge, pitch)
    b = SEMI_CHORD
    rate = im * k * speed / b
    normal = speed * pitch + rate * plunge + b * (0.5 - axis) * rate * pitch
    circulatory = 2π * density * speed * b * circulation * normal
    entrained = π * density * b^2
    lift = circulatory + entrained * (rate^2 * plunge + speed * rate * pitch -
                                      b * axis * rate^2 * pitch)
    moment = b * (axis + 0.5) * circulatory + entrained * (b * axis * rate^2 * plunge -
        speed * b * (0.5 - axis) * rate * pitch - b^2 * (1 / 8 + axis^2) * rate^2 * pitch)
    return lift, moment
end

"""
    harmonic_loads(sam, speed, k; plunge=0.0, pitch=0.0) -> (lift, moment)

The lift upwards and the nose-up moment about the centre of mass per unit span of the
[`typical_section`](@ref) `sam` as it moves harmonically at reduced frequency `k` in wind of
`speed` [m/s], with amplitudes `plunge` [m, down] and `pitch` [rad] about that centre. They
are read off the model's own Jacobian: what it adds to the accelerations of still air, with
the aerodynamic states in their harmonic response to the motion.
"""
function harmonic_loads(sam, speed, k; plunge=0.0, pitch=0.0)
    start_in_wind!(sam, 1e-4)
    springs = state_jacobian(sam)
    start_in_wind!(sam, speed)
    jacobian = state_jacobian(sam)
    layout = EquilibriumLayout(sam)
    rate = im * k * speed / SEMI_CHORD
    inertia = layout.inertia[:, 1]
    spanwise = argmin(inertia)
    turn = [axis == spanwise ? pitch : 0.0 for axis in 1:3]

    motion = zeros(ComplexF64, size(jacobian, 1))
    motion[layout.position[3]] = -plunge
    motion[layout.velocity[3]] = -plunge * rate
    motion[layout.quaternion[:, 1]] = quaternion_turn(
        sam.integrator.u[layout.quaternion[:, 1]]) * turn
    motion[layout.spin[:, 1]] = turn .* rate

    slots = only(sam.prob.lag_slots)
    states = [vec(slots.wagner); slots.delayed_motion]
    response = (rate * I - jacobian[states, states]) \ (jacobian[states, :] * motion)
    acceleration = (jacobian .- springs) * motion
    acceleration .+= jacobian[:, states] * response
    lift = layout.mass[3] * acceleration[layout.velocity[3]]
    moment = inertia[spanwise] * acceleration[layout.spin[spanwise, 1]]
    return lift / SECTION_SPAN, moment / SECTION_SPAN
end

@testset "Flutter" begin
    sam = typical_section(TYPICAL_SECTIONS.naca496)

    @testset "lift and moment of a section in harmonic motion" begin
        (; axis, mass_offset) = TYPICAL_SECTIONS.naca496
        speed = 10.0
        density = air_density(sam.am, 0.0)
        for (k, circulation) in THEODORSEN, motion in ((; plunge=0.01), (; pitch=0.01))
            (; plunge, pitch) = merge((; plunge=0.0, pitch=0.0), motion)
            expected = theodorsen_loads(k, circulation, axis + mass_offset, speed, density,
                                        plunge, pitch)
            loads = harmonic_loads(sam, speed, k; plunge, pitch)
            for (load, reference) in zip(loads, expected)
                @test abs(load / reference) ≈ 1 atol = 0.055
                @test rad2deg(angle(load / reference)) ≈ 0 atol = 3
            end
        end
    end

    @testset "typical sections" begin
        for (case, model) in (TYPICAL_SECTIONS.naca496 => sam,
                TYPICAL_SECTIONS.heavy => typical_section(TYPICAL_SECTIONS.heavy),
                TYPICAL_SECTIONS.naca496 => typical_section(TYPICAL_SECTIONS.naca496;
                    frame_on_section=true, backend=MonolithBackend()))
            speed, frequency = section_flutter(model)
            @test speed ≈ case.flutter[1] rtol = 0.01
            @test frequency ≈ case.flutter[2] rtol = 0.01
        end
    end

    @testset "Goland's cantilever wing" begin
        # In vacuum 7.66, 15.23, 38.8 and 55.3 Hz, and strip theory at 1.225 kg/m³ flutters
        # at 135 to 138 m/s and 69.3 to 70.7 rad/s.
        wing = goland_wing(FLUTTER_AERO; n_tubes=12)
        start_in_wind!(wing, 1e-4)
        frequencies = sort(filter(>(1), imag.(eigvals(state_jacobian(wing))))) ./ 2π
        @test frequencies[1:4] ≈ [7.66, 15.23, 38.8, 55.3] rtol = 0.02
        speed, frequency = flutter_point(wing, 120.0:10.0:150.0)
        @test speed ≈ 137.2 rtol = 0.01
        @test frequency ≈ 70.0 rtol = 0.02

        # At 1.02 kg/m³ strip theory gives 146.7 m/s and 69.7 rad/s, on the safe side of
        # the 160 to 174 m/s of three-dimensional codes.
        wing.set.rho_0 = 1.02
        speed, frequency = flutter_point(wing, 120.0:10.0:180.0)
        @test speed ≈ 146.7 rtol = 0.01
        @test frequency ≈ 69.7 rtol = 0.02
        @test speed < 160
    end

    @testset "a clamped root takes none of the entrained air" begin
        wing = goland_wing(UnsteadyAero(; apparent_mass=1.0); n_tubes=1)
        start_in_wind!(wing, 10.0)
        entrained = air_density(wing.am, 0.0) * π * GOLAND_WING.chord^2 / 4 *
                    GOLAND_WING.semispan
        @test run_value(wing, :bodies, :node_1, :apparent_mass) ≈ entrained / 2 rtol = 1e-6
    end
end
