# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_tube_energy.jl - A tube's restoring wrench is minus the gradient of its strain
# energy, for both tube models, at finite rotations. The gradient is taken by
# automatic differentiation of the energy, so the wrench formula is checked against
# its definition rather than against a second formula.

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
    elastic_tube_kinematic_map, tube_stiffness_term

"""
The run quantities of a tube of `model` between two bodies placed apart, as the run reads
them, and that view of the run: `(tube, params)`.
"""
function placed_tube(model)
    data_path_before = get_data_path()
    set_data_path(joinpath(dirname(@__DIR__), "data", "2plate_kite"))
    set = Settings("system.yaml")
    set_data_path(data_path_before)
    inertia = Matrix(Diagonal([0.01, 0.01, 0.01]))
    bodies = [Body(; name=:a, pos_ENU=[0.0, 0.0, 0.0], extra_mass=1.0,
                   extra_inertia_KA=inertia),
              Body(; name=:b, pos_ENU=[1.0, 0.2, 0.1], extra_mass=1.0,
                   extra_inertia_KA=inertia)]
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

@testset "Tube wrenches are minus their energy's gradient" begin
    @testset "Timoshenko tube with Breukels laws" begin
        bending = tube_bending_law(0.075, 0.3)
        tube, params = placed_tube(TimoshenkoTubeModel(; EA=1e4, GA=1500.0,
            GJ=tube_torsion_law(0.075, 0.3), EIy=bending, EIz=bending,
            shear_coeff=TUBE_SHEAR_COEFF))
        function energy(x_a, R_a, x_b, R_b)
            frame, len = element_frame_matrix(x_a, x_b, R_a)
            θ_a, θ_b = timoshenko_node_rotations(tube, frame, R_a, R_b)
            return timoshenko_strain_energy(tube, [len - tube.rest_length; θ_a; θ_b])
        end
        frame, len = element_frame_matrix(ANCHOR_A, ANCHOR_B, ROTATION_A)
        θ_a, θ_b = timoshenko_node_rotations(tube, frame, ROTATION_A, ROTATION_B)
        wrench = timoshenko_nodal_wrench(1, params, frame, len, ROTATION_A, ROTATION_B,
                                         θ_a, θ_b, zeros(12))
        gradient = pose_gradient(energy)
        @test maximum(abs, wrench .+ gradient) < 1e-12 * maximum(abs, gradient)
    end

    @testset "Elastic tube" begin
        tube, params = placed_tube(ElasticTubeModel(; stiffness_axial=1e4,
            stiffness_shear=3e3, stiffness_torsion=50.0, stiffness_bending=80.0))
        energy(x_a, R_a, x_b, R_b) = elastic_tube_strain_energy(tube,
            vcat(elastic_tube_deformation(tube, x_a, R_a, x_b, R_b)...))
        deformation = vcat(elastic_tube_deformation(tube, ANCHOR_A, ROTATION_A,
                                                    ANCHOR_B, ROTATION_B)...)
        generalized = [tube_stiffness_term(1, params, kind, deformation[i])
                       for (i, kind) in enumerate((1, 2, 2, 3, 4, 4))]
        wrench = -(elastic_tube_kinematic_map(ROTATION_A, tube.R_rel0, ROTATION_B,
                                              ANCHOR_B .- ANCHOR_A)' * generalized)
        gradient = pose_gradient(energy)
        @test maximum(abs, wrench .+ gradient) < 1e-12 * maximum(abs, gradient)
    end
end
nothing
