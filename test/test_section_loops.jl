# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

include("section_loop_data.jl")

"""
    THEODORSEN

Theodorsen's function `C(k) = F + iG` at reduced frequencies `k = ωc/(2V)`, evaluated from
the Bessel-function form in Theodorsen (1935), NACA Report 496, p. 8.
"""
const THEODORSEN = [0.05 => 0.9090 - 0.1306im, 0.1 => 0.8319 - 0.1723im,
                    0.2 => 0.7276 - 0.1886im, 0.5 => 0.5979 - 0.1507im]

"Jones's two-term approximation of Theodorsen's function at reduced frequency `k`."
jones(unsteady, k) = 1 - sum(unsteady.wagner_gains[i] * im * k /
                             (im * k + unsteady.wagner_rates[i]) for i in 1:2)

@testset "Section lift loops" begin
    @testset "Wagner lag follows Jones's frequency response, near Theodorsen's" begin
        unsteady = UnsteadyAero(; wagner=WING_LAG)
        slope = 2π
        alphas = deg2rad.(-30:30)
        model = section_lag_model(section_panel(alphas, slope .* alphas), unsteady)
        phases = range(0, 2π; length=129)[1:128]
        for (k, theodorsen) in THEODORSEN
            amplitude = deg2rad(1)
            case = (; alpha_mean=0.0, amplitude, reduced_frequency=k)
            loop = section_lift_loop(model, case; cycles=ceil(Int, 60k) + 6, phases)
            response = first_harmonic(loop.cl ./ slope, phases, amplitude)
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
            @test glasgow_loop_errors(panel, unsteady)[1] ≈ errors atol = 0.003
        end
    end
end
