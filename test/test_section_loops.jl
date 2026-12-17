# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

include("section_loop_data.jl")
include("pitching_wing.jl")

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

    @testset "every measured loop is a pitch sine" begin
        for set in LOOP_SETS, run in measured_loops(set)
            sine = run.case.alpha_mean .+ run.case.amplitude .* sin.(run.phases)
            @test rms_error(sine, run.alpha) < deg2rad(0.35)
        end
    end

    @testset "lift loops of a NACA 0012 in pitch oscillation through stall" begin
        set = LOOP_SETS.glasgow_naca0012
        panel = static_panel(set)
        # RMS lift error per run in the set's order: 10° ± 8°, then 15° ± 8°, each at
        # k ≈ 0.01, 0.05, 0.10, 0.15.
        expected = [
            UnsteadyAero() =>
                [0.2041, 0.4, 0.459, 0.3954, 0.212, 0.479, 0.6973, 0.8523],
            UnsteadyAero(; wagner=WING_LAG) =>
                [0.1952, 0.3624, 0.4239, 0.2702, 0.1964, 0.4573, 0.7075, 0.8859],
            UnsteadyAero(; separation=WING_LAG) =>
                [0.1699, 0.25, 0.2752, 0.1733, 0.165, 0.2903, 0.4121, 0.5163],
            UnsteadyAero(; wagner=WING_LAG, separation=WING_LAG) =>
                [0.1626, 0.2212, 0.2715, 0.1419, 0.151, 0.2584, 0.4145, 0.5393],
            UnsteadyAero(; wagner=WING_LAG, separation=WING_LAG, stall_delay=true) =>
                [0.132, 0.072, 0.142, 0.1, 0.113, 0.091, 0.154, 0.222]]
        for (unsteady, errors) in expected
            model = section_lag_model(panel, unsteady)
            @test loop_errors(model, set)[1] ≈ errors atol = 0.003
        end
    end

    @testset "a fitted time constant removes part of the NACA 0012 lift error" begin
        set = LOOP_SETS.glasgow_naca0012
        panel = static_panel(set)
        # Errors in the set's order; time constants in chords.
        expected = [
            (; wagner=NO_LAG, shared=10, each=[14, 10, 19, 50, 12, 8, 9, 13],
               shared_errors=[0.1348, 0.17, 0.1878, 0.098, 0.1201, 0.2094, 0.3124, 0.4029],
               each_errors=[0.1292, 0.17, 0.1772, 0.0849, 0.1163, 0.2027, 0.3113, 0.4001]),
            (; wagner=WING_LAG, shared=8, each=[12, 8, 9, 6, 11, 8, 8, 9],
               shared_errors=[0.1404, 0.1874, 0.2426, 0.1395, 0.1212, 0.1904, 0.345, 0.4701],
               each_errors=[0.1329, 0.1874, 0.2423, 0.1372, 0.114, 0.1904, 0.345, 0.469])]
        for case in expected
            unsteady = UnsteadyAero(; case.wagner, separation=WING_LAG)
            fit = separation_chords_fit(section_lag_model(panel, unsteady), set)
            @test abs(fit.shared - findfirst(==(case.shared), FIT_CHORDS)) <= 1
            @test maximum(abs, fit.each .- indexin(case.each, FIT_CHORDS)) <= 1
            @test fit.errors[:, fit.shared] ≈ case.shared_errors atol = 0.003
            @test [fit.errors[run, i] for (run, i) in enumerate(fit.each)] ≈
                  case.each_errors atol = 0.003
        end
    end

    @testset "what no time constant removes from the NACA 0012 lift error" begin
        set = LOOP_SETS.glasgow_naca0012
        panel = static_panel(set)
        @test free_separation_errors(panel, set) ≈
              [0.0051, 0.026, 0.0461, 0.0506, 0.0208, 0.0581, 0.1012, 0.0965] atol = 0.003
        @test static_loop_errors(set) ≈
              [0.1497, 0.3578, 0.4532, 0.402, 0.1643, 0.451, 0.6784, 0.8373] atol = 0.003
        model = section_lag_model(panel, UnsteadyAero(; wagner=WING_LAG,
                                                      separation=WING_LAG))
        _, loops = loop_errors(model, set; separation_chords=8)
        shares = excess_lift_share.(loops, measured_loops(set))
        @test shares ≈ [0.02, 0.12, 0.08, 0.30, 0.01, 0.43, 0.57, 0.73] atol = 0.02
    end

    @testset "the stall delay's constants are the best of their grid on one set" begin
        set = LOOP_SETS.glasgow_naca0012
        delayed = UnsteadyAero(; wagner=WING_LAG, separation=WING_LAG, stall_delay=true)
        model = section_lag_model(static_panel(set), delayed)
        error_at(separation_chords, stall_delay_chords) = shared_error(
            loop_errors(model, set; separation_chords, stall_delay_chords)[1])
        fitted = error_at(delayed.separation_chords, delayed.stall_delay_chords)
        for (chords, delay) in ((2, 7), (3, 7), (2.5, 6), (2.5, 8))
            @test fitted < error_at(chords, delay)
        end
    end

    @testset "lift error of the separation lag and the stall delay on every section" begin
        # Error over all runs of a set: the polar without lags, both lags, both lags at the
        # time constant fitted on the first set, both lags with the stall delay fitted on
        # it, and the separation free at every sample.
        expected = (; glasgow_naca0012=(0.507, 0.300, 0.256, 0.135, 0.060),
                    glasgow_naca0015=(0.379, 0.221, 0.207, 0.107, 0.049),
                    ames_slow=(0.583, 0.362, 0.352, 0.258, 0.120),
                    ames_fast=(0.407, 0.247, 0.303, 0.308, 0.091),
                    piziali_naca0015=(0.372, 0.249, 0.214, 0.127, 0.041),
                    glasgow_naca0021=(0.279, 0.180, 0.175, 0.108, 0.017),
                    osu_s809=(0.240, 0.163, 0.158, 0.138, 0.032))
        lags = (; wagner=WING_LAG, separation=WING_LAG)
        choices = (UnsteadyAero(), UnsteadyAero(; lags...),
                   UnsteadyAero(; lags..., separation_chords=8),
                   UnsteadyAero(; lags..., stall_delay=true))
        for (name, set) in pairs(LOOP_SETS)
            panel = static_panel(set)
            errors = [shared_error(loop_errors(section_lag_model(panel, unsteady), set)[1])
                      for unsteady in choices]
            push!(errors, shared_error(free_separation_errors(panel, set)))
            @test errors ≈ collect(expected[name]) atol = 0.003
        end
    end

    @testset "only the thinner section's static stall depends on the way it is reached" begin
        # Lift on the way up less that on the way down, in quarter degrees.
        hysteresis = static_hysteresis(LOOP_SETS.glasgow_naca0012)
        band = hysteresis.alpha[hysteresis.excess .> 0.2]
        @test extrema(band) == (14.0, 15.75)
        @test length(band) == 8
        @test maximum(hysteresis.excess) ≈ 0.51 atol = 0.01
        @test maximum(static_hysteresis(LOOP_SETS.glasgow_naca0021).excess) < 0.2
    end

    @testset "a polar without a zero-lift angle is refused" begin
        panel = section_panel(deg2rad.(0:20), range(0.1, 1.2; length=21))
        @test_throws "never rises through zero" section_lag_model(panel,
            UnsteadyAero(; separation=WING_LAG))
    end

    @testset "lift loops along a finite wing in pitch oscillation" begin
        # Error at y/Y = 0.25, 0.475, 0.8, 0.9, 0.966, 0.986 and 0.995, per run. One build
        # serves both lags: a stall delay of zero chords shifts no angle, which leaves the
        # separation lag at the time constant it has without one.
        sam = pitching_wing_model(mktempdir(), UnsteadyAero(; wagner=SECTION_LAG,
            separation=SECTION_LAG, stall_delay=true))
        unsteady = SymbolicAWEModels.unsteady_aero(sam.aero[1])
        fitted = (unsteady.separation_chords, unsteady.stall_delay_chords)
        expected = [
            (UnsteadyAero().separation_chords, 0.0) =>
                [0.139 0.087 0.075 0.050 0.063 0.118 0.489
                 0.163 0.117 0.087 0.058 0.076 0.151 0.553
                 0.220 0.210 0.119 0.095 0.122 0.189 0.584
                 0.241 0.237 0.127 0.104 0.136 0.204 0.596],
            fitted =>
                [0.105 0.042 0.066 0.043 0.059 0.117 0.489
                 0.139 0.075 0.064 0.045 0.070 0.150 0.553
                 0.126 0.109 0.067 0.069 0.108 0.184 0.581
                 0.139 0.120 0.072 0.076 0.121 0.198 0.591]]
        for ((separation_chords, stall_delay_chords), errors) in expected
            unsteady.separation_chords = separation_chords
            unsteady.stall_delay_chords = stall_delay_chords
            @test wing_loop_errors(sam)[1] ≈ errors atol = 0.02
        end
    end
end
