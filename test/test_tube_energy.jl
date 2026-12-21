# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_tube_energy.jl - A tube of the StrainEnergy formulation exerts minus the gradient
# of its strain energy, for both tube models, at finite rotations. The gradient is taken
# by automatic differentiation of the energy, so the wrench formula is checked against
# its definition rather than against a second formula. Also: a tube whose bodies are
# turned against each other at rest restores along its rest-rotated axes, in either
# formulation.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

using Test
using SymbolicAWEModels
using KiteUtils
using LinearAlgebra
using SymbolicAWEModels: ForwardDiff, KiteGeometry, TUBE_QUANTITIES, cross_matrix,
    element_frame_matrix, timoshenko_node_rotations, timoshenko_strain_energy,
    timoshenko_nodal_wrench, elastic_tube_deformation, elastic_tube_strain_energy,
    elastic_tube_wrench_on_b

"""
The run quantities of a tube of `model` between body `a` and body `b` placed apart, its
x- and y-axes along `axes_b`, as the run reads them, and that view of the run:
`(tube, params)`.
"""
function placed_tube(model; axes_b=([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]))
    data_path_before = get_data_path()
    set_data_path(joinpath(dirname(@__DIR__), "data", "2plate_kite"))
    set = Settings("system.yaml")
    set_data_path(data_path_before)
    inertia = Matrix(Diagonal([0.01, 0.01, 0.01]))
    bodies = [Body(; name=:a, pos_ENU=[0.0, 0.0, 0.0], extra_mass=1.0,
                   extra_inertia_KA=inertia),
              Body(; name=:b, pos_ENU=[1.0, 0.2, 0.1], extra_mass=1.0,
                   extra_inertia_KA=inertia,
                   Q_KA2ENU=frame_quaternion_xy(axes_b...))]
    materials = [Material(; name=:breukels2011, law="breukels2011",
                          parameters=KiteGeometry.tube_law_parameters(:breukels2011))]
    tubes = [Tube(; name=:tube, bodies=(:a, :b), diameter=0.15, pressure=3e4,
                  material=:breukels2011, model)]
    sam = SymbolicAWEModel(set, system_definition("tube_energy", set; materials, bodies,
                                                  tubes))
    tube = (; (quantity => run_value(sam, :tubes, 1, quantity)
               for quantity in keys(TUBE_QUANTITIES))...)
    return tube, (; sam, tubes=[tube])
end

"""`R` turned by the spin `φ` to first order, which is all a gradient at `φ = 0` sees."""
turned(φ, R) = (I + cross_matrix(φ)) * R

# A deformed pose: each node displaced and turned by up to 0.3 rad from rest.
ANCHOR_A = [0.01, -0.02, 0.03]
ANCHOR_B = [1.05, 0.1, 0.25]
ROTATION_A = exp(cross_matrix([0.2, -0.1, 0.3]))
ROTATION_B = exp(cross_matrix([-0.3, 0.25, 0.1]))

"""Gradient of `energy(x_a, R_a, x_b, R_b)` in the anchors' `(x_a, φ_a, x_b, φ_b)`."""
pose_gradient(energy) = ForwardDiff.gradient(motion -> energy(
    ANCHOR_A .+ motion[1:3], turned(motion[4:6], ROTATION_A),
    ANCHOR_B .+ motion[7:9], turned(motion[10:12], ROTATION_B)), zeros(12))

@testset "Strain-energy tube wrenches are minus their energy's gradient" begin
    @testset "Timoshenko tube with Breukels laws" begin
        bending = tube_saturating_bending_law(0.075, 0.3)
        tube, params = placed_tube(TimoshenkoTubeModel{StrainEnergy}(; EA=1e4, GA=1500.0,
            GJ=tube_torsion_law(0.075, 0.3), EIy=bending, EIz=bending,
            shear_coeff=TUBE_SHEAR_COEFF))
        function energy(x_a, R_a, x_b, R_b)
            frame, len = element_frame_matrix(x_a, x_b, R_a)
            θ_a, θ_b = timoshenko_node_rotations(tube, frame, R_a, R_b)
            return timoshenko_strain_energy(tube, [len - tube.rest_length; θ_a; θ_b])
        end
        frame, len = element_frame_matrix(ANCHOR_A, ANCHOR_B, ROTATION_A)
        θ_a, θ_b = timoshenko_node_rotations(tube, frame, ROTATION_A, ROTATION_B)
        wrench = timoshenko_nodal_wrench(StrainEnergy(), 1, params, frame, len,
                                         ROTATION_A, ROTATION_B, θ_a, θ_b, zeros(12))
        gradient = pose_gradient(energy)
        @test maximum(abs, wrench .+ gradient) < 1e-12 * maximum(abs, gradient)
    end

    @testset "Elastic tube" begin
        tube, params = placed_tube(ElasticTubeModel{StrainEnergy}(; stiffness_axial=1e4,
            stiffness_shear=3e3, stiffness_torsion=50.0, stiffness_bending=80.0))
        energy(x_a, R_a, x_b, R_b) = elastic_tube_strain_energy(tube,
            vcat(elastic_tube_deformation(tube, x_a, R_a, x_b, R_b)...))
        wrench_b = elastic_tube_wrench_on_b(StrainEnergy(), 1, params, ANCHOR_A,
                                            ROTATION_A, ANCHOR_B, ROTATION_B, zeros(12))
        gradient_b = pose_gradient(energy)[7:12]
        @test maximum(abs, wrench_b .+ gradient_b) < 1e-12 * maximum(abs, gradient_b)
    end
end

@testset "A $(nameof(F)) elastic tube twisted at rest restores along its rest axes" for F in
        (ForceLaws, StrainEnergy)
    # Body B sits turned a quarter turn about z against body A. Turned further about the
    # world x-axis, it is bent about its own y-axis, and the restoring torque on it is
    # about the world x-axis, not about body A's y-axis.
    stiffness_bending = 80.0
    rest_rotation = [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0]
    tube, params = placed_tube(ElasticTubeModel{F}(; stiffness_axial=1e4,
        stiffness_shear=3e3, stiffness_torsion=50.0, stiffness_bending);
        axes_b=(rest_rotation[:, 1], rest_rotation[:, 2]))
    angle = 0.01
    rotation_b = exp(cross_matrix([angle, 0.0, 0.0])) * rest_rotation
    x_b = [1.0, 0.2, 0.1]
    wrench_b = elastic_tube_wrench_on_b(F(), 1, params, zeros(3), Matrix(1.0I, 3, 3),
                                        x_b, rotation_b, zeros(12))
    @test norm(wrench_b[1:3]) < 1e-12
    @test wrench_b[4:6] ≈ [-stiffness_bending * sin(angle), 0.0, 0.0] atol=1e-4
end
nothing
