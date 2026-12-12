# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

include("section_loop_data.jl")

@testset "Section lift loops" begin
    @testset "Wagner lag follows Jones's frequency response, near Theodorsen's" begin
        unsteady = UnsteadyAero(; wagner=WING_LAG)
        model = section_lag_model(linear_panel(), unsteady)
        for (k, theodorsen) in THEODORSEN
            response = wagner_response(model, k)
            @test response ≈ jones(unsteady, k) atol = 1e-4
            @test abs(response - theodorsen) < 0.017
        end
    end

    @testset "lift loops of a NACA 0012 in pitch oscillation through stall" begin
        panel = glasgow_static_panel()
        for (run, _) in GLASGOW_RUNS
            measured = glasgow_run(run).alpha
            fit = pitch_fit(measured)
            sine = fit.alpha_mean .+ fit.amplitude .* sin.(fit.phases)
            @test maximum(abs, sine .- measured) < deg2rad(0.5)
        end
        # RMS lift error per run in GLASGOW_RUNS order: 10° ± 8°, then 15° ± 8°, each at
        # k ≈ 0.01, 0.05, 0.10, 0.15.
        expected = [
            UnsteadyAero() =>
                [0.2041, 0.4, 0.459, 0.3954, 0.212, 0.479, 0.6973, 0.8523],
            UnsteadyAero(; wagner=WING_LAG) =>
                [0.1952, 0.3624, 0.4239, 0.2702, 0.1964, 0.4573, 0.7075, 0.8859],
            UnsteadyAero(; separation=WING_LAG) =>
                [0.1699, 0.25, 0.2752, 0.1733, 0.165, 0.2903, 0.4121, 0.5163],
            UnsteadyAero(; wagner=WING_LAG, separation=WING_LAG) =>
                [0.1626, 0.2212, 0.2715, 0.1419, 0.151, 0.2584, 0.4145, 0.5393]]
        for (unsteady, errors) in expected
            model = section_lag_model(panel, unsteady)
            @test glasgow_loop_errors(model)[1] ≈ errors atol = 0.003
        end
    end

    @testset "a fitted time constant removes part of the NACA 0012 lift error" begin
        panel = glasgow_static_panel()
        # Errors in GLASGOW_RUNS order; time constants in chords.
        expected = [
            (; wagner=NO_LAG, shared=10, each=[14, 10, 19, 50, 12, 8, 9, 13],
               shared_errors=[0.1348, 0.17, 0.1878, 0.098, 0.1201, 0.2094, 0.3124, 0.4029],
               each_errors=[0.1292, 0.17, 0.1772, 0.0849, 0.1163, 0.2027, 0.3113, 0.4001]),
            (; wagner=WING_LAG, shared=8, each=[12, 8, 9, 6, 11, 8, 8, 9],
               shared_errors=[0.1404, 0.1874, 0.2426, 0.1395, 0.1212, 0.1904, 0.345, 0.4701],
               each_errors=[0.1329, 0.1874, 0.2423, 0.1372, 0.114, 0.1904, 0.345, 0.469])]
        for case in expected
            unsteady = UnsteadyAero(; case.wagner, separation=WING_LAG)
            fit = separation_chords_fit(section_lag_model(panel, unsteady))
            @test abs(fit.shared - findfirst(==(case.shared), FIT_CHORDS)) <= 1
            @test maximum(abs, fit.each .- indexin(case.each, FIT_CHORDS)) <= 1
            @test fit.errors[:, fit.shared] ≈ case.shared_errors atol = 0.003
            @test [fit.errors[run, i] for (run, i) in enumerate(fit.each)] ≈
                  case.each_errors atol = 0.003
        end
    end

    @testset "what no time constant removes from the NACA 0012 lift error" begin
        panel = glasgow_static_panel()
        @test free_separation_errors(panel) ≈
              [0.0051, 0.026, 0.0461, 0.0506, 0.0208, 0.0581, 0.1012, 0.0965] atol = 0.003
        @test static_loop_errors() ≈
              [0.1497, 0.3578, 0.4532, 0.402, 0.1643, 0.451, 0.6784, 0.8373] atol = 0.003
        model = section_lag_model(panel, UnsteadyAero(; wagner=WING_LAG,
                                                      separation=WING_LAG))
        _, loops = glasgow_loop_errors(model; separation_chords=8)
        shares = [excess_lift_share(loop, glasgow_run(run))
                  for (loop, (run, _)) in zip(loops, GLASGOW_RUNS)]
        @test shares ≈ [0.02, 0.12, 0.08, 0.30, 0.01, 0.43, 0.57, 0.73] atol = 0.02
    end
end
