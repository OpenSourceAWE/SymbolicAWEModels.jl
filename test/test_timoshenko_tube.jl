# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_timoshenko_tube.jl - Validate the corotational Timoshenko tube (the
# element of a 2-node Timoshenko beam) against closed-form beam theory. One tube
# connects node A (clamped, STATIC) to node B (free, DYNAMIC); a constant external
# load is applied and the settled equilibrium is compared to the analytic result.
#
# 1. Transverse tip load: δ = PL³/3EI + PL/(kGA). The shear term (second) is what
#    distinguishes Timoshenko from Euler-Bernoulli, so we also assert the measured
#    deflection exceeds the Euler-only value.
# 2. Axial load: δ = PL/EA.
# 3. Torsion moment: φ = TL/GJ.
# 4. Nonlinear rigidities: callable EA(ε)/EIy(κ) softening laws, compared to the
#    self-consistent closed-form equilibrium of the force laws and the closed-form
#    minimum of the element energy (proves the strain/curvature argument is passed
#    and the effective-rigidity convention is right).

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

@isdefined(test_init!) || include(joinpath(@__DIR__, "util.jl"))

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, KiteGeometry
using KiteUtils
using LinearAlgebra

SETTINGS_YAML = """
system:
    log_file: "data/timoshenko_test"
    g_earth: 0.0
solver:
    solver: "FBDF"
    abs_tol: 1.0e-8
    rel_tol: 1.0e-8
kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "timoshenko_test"
    mass: 0.0
tether:
    cd_tether: 0.958
    unit_damping: 0.0
    unit_stiffness: 0.0
    rho_tether: 724.0
    e_tether: 5.5e10
winch:
    winch_model: "TorqueControlledMachine"
    drum_radius: 0.110
    gear_ratio: 1.0
    inertia_total: 0.024
    f_coulomb: 122.0
    c_vf: 30.6
environment:
    rho_0: 1.225
    v_wind: 0.0
    upwind_dir: -90.0
    upwind_elevation: 0.0
    wind_vec: [0.0, 0.0, 0.0]
    profile_law: 0
"""

# Step until the free body is at rest (static equilibrium), so the comparison is
# limited by the element model, not by an unconverged transient.
function settle!(sam, body; dt=0.01, max_steps=6000, vtol=1e-8)
    for _ in 1:max_steps
        next_step!(sam; dt, vsm_interval=0)
        (norm(run_value(sam, :bodies, body, :vel_w)) < vtol &&
         norm(run_value(sam, :bodies, body, :ω_b)) < vtol) && break
    end
end

@testset "Timoshenko tube element" begin
    pkg_root = dirname(@__DIR__)
    tmpdir = mktempdir()
    data_path = joinpath(tmpdir, "2plate_kite")
    cp(joinpath(pkg_root, "data", "2plate_kite"), data_path; force=true)
    write(joinpath(data_path, "settings.yaml"), SETTINGS_YAML)
    write(joinpath(data_path, "system.yaml"),
        "system:\n  sim_settings: settings.yaml\n")
    set_data_path(data_path)
    set = Settings("system.yaml")

    beam_length = 1.0
    EI = 100.0; GA = 1500.0; EA = 1.0e4; GJ = 50.0; kshear = 5 / 6
    inertia = [0.01, 0.01, 0.01]
    materials = [Material(; name=:breukels2011, law="breukels2011",
                          parameters=KiteGeometry.tube_law_parameters(:breukels2011))]

    nodeA = Body(; name=:nodeA, pos_ENU=[0.0, 0.0, 0.0], extra_mass=1.0,
                 extra_inertia_KA=Matrix(Diagonal(inertia)), fixed=true)
    nodeB = Body(; name=:nodeB, pos_ENU=[beam_length, 0.0, 0.0], extra_mass=1.0,
                 extra_inertia_KA=Matrix(Diagonal(inertia)))
    tube = Tube(; name=:tube, bodies=(:nodeA, :nodeB), diameter=0.1, pressure=3e4,
        material=:breukels2011,
        model=TimoshenkoTubeModel(; EA, GA, GJ, EIy=EI, EIz=EI, shear_coeff=kshear,
                                  damping=0.05))
    sys = system_definition("timoshenko_test", set; materials,
        bodies=[nodeA, nodeB], tubes=[tube])

    @testset "Model setup" begin
        @test length(sys.tubes) == 1
        @test sys.tubes[:tube].bodies[1] == 1
        @test sys.tubes[:tube].bodies[2] == 2
        @test run_value(SymbolicAWEModel(set, sys), :tubes, :tube, :rest_length) ≈
              beam_length
    end

    sam = SymbolicAWEModel(set, sys)
    tip(quantity) = run_value(sam, :bodies, :nodeB, quantity)
    load_tip!(quantity, value) = set_run_value!(sam, :bodies, :nodeB, quantity, value)

    @testset "Transverse tip load (Timoshenko vs Euler)" begin
        load = 5.0
        test_init!(sam; prn=false)
        load_tip!(:ext_force_w, [0.0, 0.0, load])
        load_tip!(:ext_moment_b, zeros(3))
        settle!(sam, :nodeB)
        timoshenko = load * beam_length^3 / (3 * EI) +
                     load * beam_length / (kshear * GA)
        euler = load * beam_length^3 / (3 * EI)
        @test tip(:pos_w)[3] ≈ timoshenko rtol=0.002  # floor: corotational nonlinearity
        @test tip(:pos_w)[3] > euler + 0.5 * (timoshenko - euler)  # shear active
        @test norm(run_value(sam, :bodies, :nodeA, :pos_w)) < 1e-9  # clamped end fixed
    end

    @testset "Axial load" begin
        load = 20.0
        test_init!(sam; prn=false)
        load_tip!(:ext_force_w, [load, 0.0, 0.0])
        load_tip!(:ext_moment_b, zeros(3))
        settle!(sam, :nodeB)
        expected = load * beam_length / EA
        @test tip(:pos_w)[1] - beam_length ≈ expected rtol=1e-4
        @test abs(tip(:pos_w)[3]) < 1e-6
    end

    @testset "Torsion moment" begin
        torque = 1.0
        test_init!(sam; prn=false)
        load_tip!(:ext_force_w, zeros(3))
        load_tip!(:ext_moment_b, [torque, 0.0, 0.0])
        settle!(sam, :nodeB)
        R_b_to_w = SymbolicAWEModels.quaternion_to_rotation_matrix(tip(:Q_b_to_w))
        twist = asin(clamp(R_b_to_w[3, 2], -1.0, 1.0))
        @test twist ≈ torque * beam_length / GJ rtol=5e-4
        load_tip!(:ext_moment_b, zeros(3))
    end

    @testset "Axial load authored on the tip's row before init!" begin
        load = 20.0
        sam.definition.bodies[:nodeB].ext_force_w = [load, 0.0, 0.0]
        sam.definition.bodies[:nodeB].ext_moment_b = zeros(3)
        test_init!(sam; prn=false)
        @test tip(:ext_force_w) == [load, 0.0, 0.0]
        settle!(sam, :nodeB)
        @test tip(:pos_w)[1] - beam_length ≈ load * beam_length / EA rtol=1e-4
        @test abs(tip(:pos_w)[3]) < 1e-6
        sam.definition.bodies[:nodeB].ext_force_w = nothing
        sam.definition.bodies[:nodeB].ext_moment_b = nothing
    end

    # Nonlinear rigidities: each callable returns the effective rigidity at the
    # current strain/curvature (the inflated-tube/Breukels convention). Softening
    # laws EA(ε)=EA0-aε, EIy(κ)=EI0-bκ make the equilibrium self-consistent, which
    # is solvable in closed form so the comparison stays exact.
    EA0 = 1.0e4; axial_slope = 4.0e5
    EI0 = 100.0; bend_slope = 400.0
    eps_knots = collect(-0.02:0.001:0.02)
    kappa_knots = collect(-0.12:0.005:0.12)
    EA_law = SymbolicAWEModels.LinearInterpolation(
        EA0 .- axial_slope .* abs.(eps_knots), eps_knots)
    EIy_law = SymbolicAWEModels.LinearInterpolation(
        EI0 .- bend_slope .* abs.(kappa_knots), kappa_knots)

    nodeA2 = Body(; name=:nodeA, pos_ENU=[0.0, 0.0, 0.0], extra_mass=1.0,
                  extra_inertia_KA=Matrix(Diagonal(inertia)), fixed=true)
    nodeB2 = Body(; name=:nodeB, pos_ENU=[beam_length, 0.0, 0.0], extra_mass=1.0,
                  extra_inertia_KA=Matrix(Diagonal(inertia)))
    # κ = PL/(2·EI_eff), EI_eff = EI0 - bend_slope·κ ⇒ quadratic, larger root. The force
    # laws stiffen the shear at the current rigidities, δ = PL³/3EI_eff + PL/kGA. The
    # energy stiffens the mean rotation at the zero-curvature ones, kγ⁻¹ = L²/12EI0 +
    # 1/kGA, so δ = κL²/2 + PL³/12EI0 + PL/kGA.
    bending_tip(::Type{ForceLaws}, load, EI_eff) =
        load * beam_length^3 / (3 * EI_eff) + load * beam_length / (kshear * GA)
    bending_tip(::Type{StrainEnergy}, load, EI_eff) =
        load * beam_length / (2 * EI_eff) * beam_length^2 / 2 +
        load * beam_length^3 / (12 * EI0) + load * beam_length / (kshear * GA)

    for formulation in (ForceLaws, StrainEnergy)
        tube_nl = Tube(; name=:tube, bodies=(:nodeA, :nodeB), diameter=0.1, pressure=3e4,
            material=:breukels2011,
            model=TimoshenkoTubeModel{formulation}(; EA=EA_law, GA, GJ, EIy=EIy_law,
                                                   EIz=EI, shear_coeff=kshear,
                                                   damping=0.05))
        sys_nl = system_definition("timoshenko_test", set; materials,
            bodies=[nodeA2, nodeB2], tubes=[tube_nl])
        sam_nl = SymbolicAWEModel(set, sys_nl)
        tip_nl(quantity) = run_value(sam_nl, :bodies, :nodeB, quantity)
        load_tip_nl!(quantity, value) =
            set_run_value!(sam_nl, :bodies, :nodeB, quantity, value)

        @testset "$(nameof(formulation)): nonlinear axial (callable rigidity)" begin
            @test !(run_value(sam_nl, :tubes, :tube, :EA) isa Real)
            load = 20.0
            test_init!(sam_nl; prn=false)
            load_tip_nl!(:ext_force_w, [load, 0.0, 0.0])
            load_tip_nl!(:ext_moment_b, zeros(3))
            settle!(sam_nl, :nodeB)
            # P = EA_eff·ε with EA_eff = EA0 - axial_slope·ε ⇒ quadratic, larger root.
            EA_eff = (EA0 + sqrt(EA0^2 - 4 * axial_slope * load)) / 2
            expected = load / EA_eff
            @test tip_nl(:pos_w)[1] - beam_length ≈ expected rtol=1e-3
            @test expected > load / EA0                          # softer than linear
        end

        @testset "$(nameof(formulation)): nonlinear bending (callable rigidity)" begin
            load = 5.0
            test_init!(sam_nl; prn=false)
            load_tip_nl!(:ext_force_w, [0.0, 0.0, load])
            load_tip_nl!(:ext_moment_b, zeros(3))
            settle!(sam_nl, :nodeB)
            EI_eff = (EI0 + sqrt(EI0^2 - 2 * bend_slope * load * beam_length)) / 2
            linear = load * beam_length^3 / (3 * EI0) +
                     load * beam_length / (kshear * GA)
            @test tip_nl(:pos_w)[3] ≈ bending_tip(formulation, load, EI_eff) rtol=5e-3
            @test tip_nl(:pos_w)[3] > linear                        # softer than linear
        end

        @testset "$(nameof(formulation)): a law set on a run holds until a reset" begin
            load = 5.0
            stiff_law = curvature -> 2 * EIy_law(curvature)  # another Julia type
            test_init!(sam_nl; prn=false)
            load_tip_nl!(:ext_force_w, [0.0, 0.0, load])
            load_tip_nl!(:ext_moment_b, zeros(3))
            settle!(sam_nl, :nodeB)
            soft_tip = tip_nl(:pos_w)[3]
            set_run_value!(sam_nl, :tubes, :tube, :EIy, stiff_law)
            SymbolicAWEModels.sync_aero_params!(sam_nl.prob.param_sync,
                                                sam_nl.integrator, sam_nl)
            @test run_value(sam_nl, :tubes, :tube, :EIy) === stiff_law
            @test_throws "a number and a law" set_run_value!(sam_nl, :tubes, :tube, :EIy,
                                                            EI0)
            settle!(sam_nl, :nodeB)
            @test tip_nl(:pos_w)[3] < 0.7 * soft_tip
            validate_rhs_allocs(sam_nl)
            test_init!(sam_nl; prn=false)
            @test run_value(sam_nl, :tubes, :tube, :EIy) === EIy_law
        end
    end

    rm(tmpdir; recursive=true)
end
nothing
