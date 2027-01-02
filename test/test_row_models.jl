# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

using KiteGeometry: KiteGeometry, wing_spec
using LinearAlgebra
using SymbolicAWEModels, Test, YAML

const ROW_MODELS = Dict("points" => PointModel, "segments" => SegmentSpring,
                        "spanwise_stations" => StationModel, "pulleys" => PulleyModel,
                        "tethers" => TetherModel, "winches" => WinchModel,
                        "wings" => WingModel, "bodies" => BodyModel,
                        "tubes" => TubeModel{:timoshenko})

@testset "a row model has every column that the engine declares for its block" begin
    columns = YAML.load(schema_text("structure_columns"))["columns"]
    for (block, M) in ROW_MODELS
        declared = setdiff(Symbol.(keys(columns[block])), [:model])
        @test Set(fieldnames(M)) == Set(declared)
        @test all(isnothing(getfield(M(), name)) for name in fieldnames(M))
    end
end

@testset "a tube is a Timoshenko beam unless its model says otherwise" begin
    @test TubeModel(; damping=0.1) isa TubeModel{:timoshenko}
    @test TubeModel{:elastic}(; damping=0.1).damping == 0.1
end

@testset "matrices and named tuples become what a document holds" begin
    inertia = [2.0 0.1 0.0; 0.1 3.0 0.0; 0.0 0.0 4.0]
    @test WingModel(; unit_inertia=inertia).unit_inertia ==
          [[2.0, 0.1, 0.0], [0.1, 3.0, 0.0], [0.0, 0.0, 4.0]]
    winch = WinchModel(; dynamics=(; model="TorqueWinch"))
    @test winch.dynamics == Dict("model" => "TorqueWinch")
end

@testset "a wing's inertia is the same matrix from its rows and from its six numbers" begin
    inertia = [2.0 0.1 0.2; 0.1 3.0 0.3; 0.2 0.3 4.0]
    of_rows = wing_spec(WingModel(; unit_inertia=inertia))
    of_numbers = wing_spec(WingModel(; unit_inertia=[2.0, 3.0, 4.0, 0.1, 0.2, 0.3]))
    @test of_rows.unit_inertia == inertia
    @test of_numbers.unit_inertia == inertia
    @test isnothing(wing_spec(WingModel()).unit_inertia)
end

@testset "a wing of points is one of particles" begin
    @test wing_spec(WingModel(; dynamics_type="PARTICLE_DYNAMICS", origin_idx=1,
                              z_ref_points=(1, 2), y_ref_points=(3, 4))).particle
    @test !wing_spec(WingModel(; dynamics_type="RIGID_DYNAMICS")).particle
    @test !wing_spec(WingModel()).particle
end
