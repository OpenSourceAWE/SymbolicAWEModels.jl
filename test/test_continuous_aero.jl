# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_continuous_aero.jl
# What is ContinuousAero's alone, on the particle-dynamics 2plate kite:
# - the BILLOWING spanwise distribution is required, and its absence is reported
# - the quarter-chord strut couple: each panel's load reaches its bounding
#   struts as 0.75·force + couple at the LE station and 0.25·force − couple at
#   the TE station, so the force splits 3:1 and the couple cancels
# - the model bin name and hash tell apart builds whose polar interpolant or winch
#   dynamics types differ, which the compiled problem bakes in
#
# The contract ContinuousAero shares with AeroPressure is in
# test_continuous_modes.jl, and the one it shares with every aero mode in
# test_aero_modes.jl.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: VortexStepMethod, aero_scatter_entries,
    aero_section_columns
using KiteUtils
using LinearAlgebra

"""
    load_continuous_sys(data_path, set; billowing, remove_nan=true)

`SystemDefinition` for the particle 2plate kite, its VSM settings and its wings'
aero modes, each a [`ContinuousAero`](@ref), with the VSM spanwise distribution
either left at the file's `SPLIT_PROVIDED` or switched to `BILLOWING`, and the polars
extrapolated (`remove_nan`) or not.
"""
function load_continuous_sys(data_path, set; billowing, remove_nan=true)
    vsm_set = VortexStepMethod.VSMSettings(
        joinpath(data_path, "vsm_settings.yaml"); data_prefix=false)
    for vsm_wing_settings in vsm_set.wings
        vsm_wing_settings.remove_nan = remove_nan
        billowing || continue
        vsm_wing_settings.spanwise_panel_distribution = VortexStepMethod.BILLOWING
        vsm_wing_settings.billowing_percentage = 8.0
    end
    sys, _ = load_authoring(
        joinpath(data_path, "particle_structural_geometry.yaml");
        name="continuous_test", set)
    aero = Dict(wing.name => ContinuousAero() for wing in sys.wings)
    return sys, vsm_set, aero
end

"""
    model_key(sam)

The model bin name and structure hash the run `sam` is cached under.
"""
model_key(sam) =
    (SymbolicAWEModels.get_model_name(sam), SymbolicAWEModels.structure_hash(sam))

@testset "ContinuousAero" begin
    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), data_path; force=true)
    set_data_path(data_path)
    set = Settings("system.yaml")

    @testset "BILLOWING is required" begin
        sys, vsm_set, aero = load_continuous_sys(data_path, set; billowing=false)
        @test_throws ErrorException SymbolicAWEModel(set, sys; vsm_set, aero)
    end

    sys, vsm_set, aero = load_continuous_sys(data_path, set; billowing=true)
    sam = SymbolicAWEModel(set, sys; vsm_set, aero)
    mode = sam.aero[1]
    n_panels = length(mode.vsm_aero.panels)

    @testset "quarter-chord strut couple" begin
        column = aero_section_columns(sam, 1)
        leading = Set(k for ((_, station), k) in column if station === :LE)
        trailing = Set(k for ((_, station), k) in column if station === :TE)
        entries = aero_scatter_entries(mode, sam, 1)
        @test !isempty(entries)
        for panel in 1:n_panels
            reached = [e for e in entries if e[1] == panel]
            @test !isempty(reached)
            @test all(e -> e[2] in leading || e[2] in trailing, reached)
            le_force = sum(e[3] for e in reached if e[2] in leading)
            te_force = sum(e[3] for e in reached if e[2] in trailing)
            @test isapprox(le_force, 0.75; atol=1e-10)
            @test isapprox(te_force, 0.25; atol=1e-10)
            @test isapprox(sum(e[4] for e in reached), 0.0; atol=1e-10)
        end
    end

    @testset "model bin name and hash follow the aero-mode and winch-dynamics types" begin
        rebuilt, _, rebuilt_aero = load_continuous_sys(data_path, set; billowing=true)
        @test model_key(SymbolicAWEModel(set, rebuilt; vsm_set, aero=rebuilt_aero)) ==
              model_key(sam)
        raw_sys, raw_vsm_set, raw_aero = load_continuous_sys(
            data_path, set; billowing=true, remove_nan=false)
        unextrapolated = SymbolicAWEModel(set, raw_sys; vsm_set=raw_vsm_set, aero=raw_aero)
        @test typeof(unextrapolated.aero[1]) != typeof(mode)
        @test all(model_key(unextrapolated) .!= model_key(sam))
        torque_winch = rebuilt.winches[1]
        kept = (field => getfield(torque_winch.model, field)
                for field in fieldnames(WinchModel) if field !== :dynamics)
        cascaded = WinchModel(; kept..., dynamics=CascadedLengthWinch(;
            v_max=8.0, position_gain=1.0, velocity_gain=1.0))
        rebuilt.winches[1] = Winch(torque_winch.name, torque_winch.tethers,
            torque_winch.winch_point, torque_winch.gear_ratio, torque_winch.drum_radius,
            cascaded)
        @test all(model_key(SymbolicAWEModel(set, rebuilt; vsm_set, aero=rebuilt_aero)) .!=
                  model_key(sam))
    end

    rm(tmpdir; recursive=true, force=true)
end
nothing
