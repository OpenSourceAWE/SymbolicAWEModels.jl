# SPDX-FileCopyrightText: 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# test_deserialization.jl - Deserialization and settings sync tests
#
# Verifies that after loading a cached .bin model modified settings propagate
# through deserialized models.

using Pkg
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    Pkg.activate(@__DIR__)
end

using Test
using SymbolicAWEModels
using SymbolicAWEModels: KVec3, VortexStepMethod, KiteGeometry, SerializedModel,
    model_key, load_serialized_model!,
    WindFactorReader, default_sparse, default_analytic_jacobian
using KiteUtils
using LinearAlgebra
using Serialization
using Serialization: AbstractSerializer

"""The keyword arguments `init!` compiles the model of `sam` with by default."""
default_flags(sam) = (; sparse=default_sparse(sam.backend),
                      analytic_jacobian=default_analytic_jacobian(sam.backend))

"""A bin at `path` holding no compiled model, only the key of `sam`'s and `callables`."""
write_bin(path, sam; callables=Pair{Any, Any}[]) =
    serialize(path, SerializedModel(; key=model_key(sam; default_flags(sam)...), callables))

@testset "a type enters the key under its full name" begin
    type = KiteGeometry.Point{PointModel}
    @test String(copy(SymbolicAWEModels.type_text(type))) ==
          "KiteGeometry.Point{SymbolicAWEModels.PointModel};"
end

@testset "two anonymous functions enter the key under names of their own" begin
    laws = (strain -> strain, strain -> 2strain)
    @test !=(SymbolicAWEModels.type_text.(typeof.(laws))...)
end

"""Whether `changed` takes the bin of the model compiled for `built`."""
function reuses_bin(built, changed; callables=Pair{Any, Any}[])
    path = tempname()
    write_bin(path, built; callables)
    key = model_key(changed; default_flags(changed)...)
    return load_serialized_model!(changed, path, key; prn=false)
end

"""`model` with the fields `changes` replaced."""
with_fields(model; changes...) = typeof(model)(;
    (name => getfield(model, name) for name in fieldnames(typeof(model)))..., changes...)

"""The code key of a builder `probe_builder` defined by `source` in the package."""
function probe_key(source)
    include_string(SymbolicAWEModels, source)
    builder = @invokelatest getglobal(SymbolicAWEModels, :probe_builder)
    return @invokelatest SymbolicAWEModels.code_key((builder,), Any[])
end

@testset "the code key follows the code a model is built by" begin
    source = """
        const PROBE_NAMES = [:drag, :lift]
        probe_equation(x) = map(y -> 2.0 * y, x)
        probe_stepping(x) = x
        function probe_builder(x; scale=1.0)
            @debug "building"
            return scale .* probe_equation(x), PROBE_NAMES
        end
        """
    key = probe_key(source)
    same_code(edit) = probe_key(replace(source, edit)) == key
    @test probe_key(source) == key
    @testset "a comment, a moved line or code it never calls keeps the key" begin
        @test probe_key("# a comment\n\n" * source) == key
        @test same_code("(x) = x\n" => "(x) = map(y -> y + 1, x)\n")
    end
    @testset "an edit to a called function, closure, default or constant changes it" begin
        @test !same_code("2.0" => "3.0")
        @test !same_code("scale=1.0" => "scale=2.0")
        @test !same_code(":lift" => ":moment")
        @test probe_key(source) == key
    end
end

@testset "another session gives the same code key" begin
    key = """
        using SymbolicAWEModels
        bytes2hex(SymbolicAWEModels.code_key(SymbolicAWEModels.MODEL_BUILDERS,
            Any[SymbolicAWEModels.KernelBackend, AeroPlate, TorqueWinch]))
        """
    session = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project())`
    @test readchomp(`$session -e "print(begin $key end)"`) ==
          include_string(@__MODULE__, key)
end

"""Run `check` by `call` while the package holds the method `source` defines for `types`."""
function with_method(check, source, types=(Nothing,); call=invokelatest)
    method = only(methods(include_string(SymbolicAWEModels, source), types))
    try
        return call(check)
    finally
        Base.delete_method(method)
    end
end

const DESER_YAML = """
points:
  headers: [name, pos_cad, type, wing_idx, transform_idx,
            extra_mass, body_frame_damping,
            world_frame_damping, area, drag_coeff]
  data:
    - [test_point, [0.0, 0.0, 100.0], DYNAMIC, nothing,
       nothing, 1.0, 0.0, 0.0, 0.5, 1.0]
"""

@testset "Deserialization Tests" begin
    tmpdir = mktempdir()

    yaml_path = joinpath(tmpdir, "deser_geometry.yaml")
    write(yaml_path, DESER_YAML)

    settings_yaml = """
system:
    log_file: "data/2plate"
    g_earth: 9.81
solver:
    solver: "FBDF"
    abs_tol: 0.01
    rel_tol: 0.01
    relaxation: 0.6
kite:
    model: ""
    foil_file: "ram_air_kite/ram_air_kite_foil.dat"
    physical_model: "2plate"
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
    settings_path = joinpath(tmpdir, "settings.yaml")
    write(settings_path, settings_yaml)

    system_yaml = """
system:
  sim_settings: settings.yaml
"""
    system_path = joinpath(tmpdir, "system.yaml")
    write(system_path, system_yaml)

    set_data_path(tmpdir)

    @testset "two models on one structure keep their own run settings" begin
        set_a, set_b = Settings("system.yaml"), Settings("system.yaml")
        set_a.g_earth, set_a.v_wind = 0.0, 0.0
        set_b.g_earth, set_b.v_wind = 9.81, 0.0
        sys, transforms = load_authoring(
            yaml_path; name="deser_test_1", set=set_a)
        sam_a = SymbolicAWEModel(set_a, sys; transforms)
        sam_b = SymbolicAWEModel(set_b, sys; transforms, wind_mode=PerPointWind())
        @test sam_a.set === set_a
        @test sam_b.set === set_b
        # A model's settings are mutated in place, never replaced.
        @test_throws ErrorException (sam_a.set = set_b)
        @test sam_a.set === set_a
        @test sam_a.wind_mode isa ProfileWind
        @test sam_b.wind_mode isa PerPointWind

        fall_velocity = map((sam_a, sam_b)) do sam
            init!(sam; prn=false)
            for _ in 1:10
                next_step!(sam; dt=0.01, vsm_interval=0)
            end
            run_value(sam, :points, :test_point, :vel_w)[3]
        end
        @test abs(fall_velocity[1]) < 1e-6
        @test fall_velocity[2] < -0.5
    end

    @testset "Deserialized model uses current settings" begin
        # Build and cache a model with zero wind
        set1 = Settings("system.yaml")
        set1.g_earth = 0.0
        set1.v_wind = 0.0
        sys1, transforms = load_authoring(
            yaml_path; name="deser_test_2", set=set1)
        sam1 = SymbolicAWEModel(set1, sys1; transforms)
        init!(sam1; remake=true, prn=false)

        # Simulate - no gravity, no wind → stationary
        for _ in 1:10
            next_step!(sam1; dt=0.01, vsm_interval=0)
        end
        vel_no_grav = run_value(sam1, :points, :test_point, :vel_w)
        @test norm(vel_no_grav) < 1e-6

        # Now create a new SAM with gravity enabled,
        # loading from the same .bin cache
        set2 = Settings("system.yaml")
        set2.g_earth = 9.81
        set2.v_wind = 0.0
        sys2, transforms = load_authoring(
            yaml_path; name="deser_test_2", set=set2)
        sam2 = SymbolicAWEModel(set2, sys2; transforms)
        # remake=false → loads from cache
        init!(sam2; remake=false, prn=false)

        @test sam2.set === set2
        @test sam2.set.g_earth == 9.81

        # Simulate - with gravity, point should accelerate
        for _ in 1:10
            next_step!(sam2; dt=0.01, vsm_interval=0)
        end
        vel_with_grav = run_value(sam2, :points, :test_point, :vel_w)
        # Z velocity should be negative (falling in NED)
        @test vel_with_grav[3] < -0.5
    end

    @testset "Cached PARTICLE model applies per-point aero" begin
        plate_src = joinpath(dirname(@__DIR__), "data", "2plate_kite")
        plate_dir = joinpath(mktempdir(), "2plate_kite")
        cp(plate_src, plate_dir; force=true)
        set_data_path(plate_dir)
        refine_yaml = joinpath(plate_dir,
            "particle_structural_geometry.yaml")
        vsm_set = VortexStepMethod.VSMSettings(
            joinpath(plate_dir, "vsm_settings.yaml"); data_prefix=false)

        function build_refine(; remake, lift=0.0)
            set = Settings("system.yaml")
            set.g_earth = 0.0
            sys, transforms = load_authoring(refine_yaml;
                name="deser_refine", set)
            transforms[1].elevation += lift
            KiteGeometry.place!(sys, transforms)
            sys.winches[:main_winch].brake = true
            sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
            init!(sam; remake, remake_vsm=false, prn=false)
            for _ in 1:5
                next_step!(sam; dt=0.05, vsm_interval=1)
            end
            sam
        end

        sam_fresh = build_refine(; remake=true)
        # The bin the cached model reads was written by a model placed elsewhere.
        sam_lifted = build_refine(; remake=true, lift=0.2)
        sam_cached = build_refine(; remake=false)
        @test sam_lifted.serialized_model.key == sam_cached.serialized_model.key
        @test run_value(sam_lifted, :points, :kcu, :pos_w) ≉
              run_value(sam_cached, :points, :kcu, :pos_w)

        nodes = [i for i in eachindex(sam_fresh.definition.points)
                 if run_value(sam_fresh, :points, i, :is_wing_node)]
        node_values(sam, quantity) = [run_value(sam, :points, i, quantity) for i in nodes]

        # wind is on → aero is non-trivial (test is meaningful)
        @test sum(norm, node_values(sam_cached, :aero_force_b)) > 1.0
        # cache load must apply the same aero as a fresh build
        node_gap(quantity) = maximum(norm.(node_values(sam_fresh, quantity) .-
                                           node_values(sam_cached, quantity)))
        @test node_gap(:force) < 1e-2
        @test node_gap(:pos_w) < 1e-4

        @testset "a frozen point force stays fixed in its wing's frame" begin
            frozen_b = node_values(sam_cached, :aero_force_b)
            frozen_w = node_values(sam_cached, :aero_force)
            for _ in 1:5
                next_step!(sam_cached; dt=0.05, vsm_interval=0)
            end
            @test maximum(norm.(node_values(sam_cached, :aero_force_b) .- frozen_b)) < 1e-4
            @test maximum(norm.(node_values(sam_cached, :aero_force) .- frozen_w)) > 1e-3
        end

        @testset "init! keeps the model's one VSM engine" begin
            vsm_wing = sam_cached.aero[1].vsm_wing
            place!(sam_cached)
            init!(sam_cached; remake=false, prn=false)
            @test sam_cached.aero[1].vsm_wing === vsm_wing
        end

        @testset "a run's model key holds while it runs" begin
            @test model_key(sam_cached; default_flags(sam_cached)...) ==
                  sam_cached.serialized_model.key
        end

        @testset "init! with remake_vsm takes the bin of the engine it remade" begin
            curved = VortexStepMethod.VSMSettings(
                joinpath(plate_dir, "vsm_settings.yaml"); data_prefix=false)
            curved.solver_settings.flow_curvature = !vsm_set.solver_settings.flow_curvature
            set = Settings("system.yaml")
            sys, transforms = load_authoring(refine_yaml; name="deser_remake", set)
            remade = SymbolicAWEModel(set, sys; transforms, vsm_set=curved)
            sam = SymbolicAWEModel(set, sys; transforms, vsm_set)
            key = model_key(remade; default_flags(remade)...)
            write_bin(joinpath(get_data_path(), SymbolicAWEModels.get_model_name(sam, key)),
                      remade)
            sam.vsm_set = curved
            init!(sam; remake_vsm=true, create_prob=false, prn=false)
            @test isnothing(sam.full_sys)
        end

        @testset "a log holds a wing's pose at its body's slot and frame" begin
            logged = SysState(sam_fresh; precision=Float64)
            body = SymbolicAWEModels.wing_body(sam_fresh, 1)
            slot = sam_fresh.topology.slots.bodies[body]
            @test [logged.X[slot], logged.Y[slot], logged.Z[slot]] ≈
                  run_value(sam_fresh, :bodies, body, :pos_w)
            @test norm(run_value(sam_fresh, :bodies, body, :pos_w)) > 1.0
            @test collect(logged.orients[body]) ≈
                  run_value(sam_fresh, :bodies, body, :Q_b_to_w)
        end

        @testset "a logged point force reaches a run that does not solve the aero" begin
            restored = build_refine(; remake=false)
            update_from_sysstate!(restored, SysState(sam_fresh; precision=Float64))
            init!(restored; remake=false, remake_vsm=false, lin_vsm=false, prn=false)
            @test maximum(norm.(node_values(restored, :aero_force) .-
                                node_values(sam_fresh, :aero_force))) < 1e-4
        end
    end
    @testset "A bin is taken only for the model it was compiled from" begin
        set_data_path(tmpdir)
        function point_model(edit=identity; backend=SymbolicAWEModels.MonolithBackend())
            set = Settings("system.yaml")
            sys, transforms = load_authoring(yaml_path; name="deser_test_1", set)
            edit(sys)
            return SymbolicAWEModel(set, sys; transforms, backend)
        end
        function winch_model(dynamics)
            set = Settings("system.yaml")
            points = KiteGeometry.Point[
                Point(; name=:mass, pos_ENU=[0.0, 0.0, -100.0], extra_mass=5.0),
                Point(; name=:anchor, pos_ENU=[0.0, 0.0, 0.0], fixed=true)]
            segments = KiteGeometry.Segment[]
            tethers = [KiteGeometry.expand_tether!(points, segments, fill(nothing, 2),
                :line, :mass, :anchor, 1, set; model=KiteGeometry.NoModel(),
                segment_model=SegmentSpring())]
            winches = [Winch(; name=:winch, tethers=[:line], winch_point=:anchor,
                             model=WinchModel(; dynamics))]
            sys = system_definition("deser_winch", set; points, segments, tethers,
                                    winches)
            return SymbolicAWEModel(set, sys)
        end
        plate_dir = joinpath(mktempdir(), "2plate_kite")
        cp(joinpath(dirname(@__DIR__), "data", "2plate_kite"), plate_dir)
        vsm_set = VortexStepMethod.VSMSettings(joinpath(plate_dir, "vsm_settings.yaml");
                                               data_prefix=false)
        function plate_model(edit=(sys, transforms) -> nothing;
                             backend=SymbolicAWEModels.MonolithBackend())
            set_data_path(plate_dir)
            set = Settings("system.yaml")
            sys, transforms = load_authoring(
                joinpath(plate_dir, "particle_structural_geometry.yaml");
                name="deser_refine", set)
            edit(sys, transforms)
            return SymbolicAWEModel(set, sys; transforms, vsm_set, backend)
        end
        edit_wing(; changes...) = (sys, _) ->
            (sys.wings[1].model = with_fields(sys.wings[1].model; changes...))

        @testset "an unchanged structure reuses the bin" begin
            @test reuses_bin(point_model(), point_model())
            @test reuses_bin(plate_model(), plate_model())
        end
        @testset "a changed run value reuses the bin" begin
            heavier = point_model(sys -> sys.points[1].extra_mass = 2.0)
            @test reuses_bin(point_model(), heavier)
        end
        @testset "another placement reuses the bin" begin
            lifted = plate_model() do sys, transforms
                transforms[1].elevation += 0.2
                KiteGeometry.place!(sys, transforms)
            end
            @test reuses_bin(plate_model(), lifted)
        end
        @testset "a model placed from another base point keeps a bin of its own" begin
            name(sam) = SymbolicAWEModels.get_model_name(sam,
                model_key(sam; default_flags(sam)...))
            from_kcu = plate_model() do sys, transforms
                transforms[1].base_point = KiteGeometry.row_index(sys.points, :kcu)
            end
            @test name(from_kcu) != name(plate_model())
        end
        @testset "edited code refuses the bin only of a model built by it" begin
            for backend in (SymbolicAWEModels.MonolithBackend(),
                            SymbolicAWEModels.KernelBackend())
                path = tempname()
                write_bin(path, point_model(; backend))
                function takes_bin()
                    sam = point_model(; backend)
                    key = model_key(sam; default_flags(sam)...)
                    return load_serialized_model!(sam, path, key; prn=false)
                end
                equation = "ground_wind_vec(::Nothing) = nothing"
                @test !with_method(takes_bin, equation)
                @testset "a call begun before the edit keys the code it runs" begin
                    @test with_method(equation; call=check -> check()) do
                        takes_bin() && !invokelatest(takes_bin)
                    end
                end
                @test !with_method(takes_bin, """
                    Serialization.serialize(::Serialization.AbstractSerializer,
                                            ::Val{:probe}) = nothing
                    serialize
                    """, (AbstractSerializer, Val{:probe}))
                @test with_method(takes_bin, "next_step!(::Nothing) = nothing")
                @test with_method(takes_bin,
                    "aero_component(::AeroPlate) = nothing", (AeroPlate,))
                @test takes_bin()
            end
        end
        @testset "a changed structure refuses the bin" begin
            @test !reuses_bin(point_model(), point_model(sys -> sys.points[1].fixed = true))
        end
        @testset "a winch's dynamics model refuses the bin of another" begin
            torque = winch_model(TorqueWinch())
            cascaded = winch_model(CascadedLengthWinch(; v_max=2.0, position_gain=3.0,
                                                       velocity_gain=4.0))
            @test reuses_bin(torque, winch_model(TorqueWinch()))
            @test !reuses_bin(torque, cascaded)
        end
        @testset "a wing's aero_scale_chord refuses the bin of another" begin
            @test !reuses_bin(plate_model(), plate_model(edit_wing(; aero_scale_chord=0.1)))
        end
        @testset "a point's damping set or not refuses the other's kernel bin" begin
            kernel = SymbolicAWEModels.KernelBackend()
            undamped = point_model(; backend=kernel) do sys
                sys.points[1].model.body_frame_damping = nothing
            end
            @test !reuses_bin(point_model(; backend=kernel), undamped)
        end
        @testset "group_points_moment refuses the other's kernel bin" begin
            kernel = SymbolicAWEModels.KernelBackend()
            grouped = something(plate_model().definition.wings[1].model.group_points_moment,
                                false)
            @test !reuses_bin(plate_model(; backend=kernel),
                              plate_model(edit_wing(; group_points_moment=!grouped);
                                          backend=kernel))
        end
        @testset "a point's wing edited after the model was made refuses the bin" begin
            built, edited = plate_model(), plate_model()
            edited.definition.points[:steering_left].model.wing_idx = nothing
            @test !reuses_bin(built, edited)
        end
        @testset "a callable parameter of another type refuses the bin" begin
            sam = point_model()
            wind_factor = typeof(WindFactorReader()(sam))
            @test reuses_bin(sam, point_model();
                             callables=[WindFactorReader() => wind_factor])
            @test !reuses_bin(sam, point_model(); callables=[WindFactorReader() => Float64])
        end
    end

    @testset "init! keeps the Jacobian options it was asked for" begin
        set_data_path(tmpdir)
        set = Settings("system.yaml")
        sys, transforms = load_authoring(yaml_path; name="deser_test_1", set)
        sam = SymbolicAWEModel(set, sys; transforms)
        init!(sam; sparse=false, prn=false)
        init!(sam; sparse=true, prn=false)
        @test !isnothing(sam.prob.prob.f.jac_prototype)
        init!(sam; sparse=false, prn=false)
        @test isnothing(sam.prob.prob.f.jac_prototype)
    end

    @testset "a bin built without a problem gives a later run its own values" begin
        set_data_path(tmpdir)
        function falling_point(g_earth)
            set = Settings("system.yaml")
            set.g_earth, set.v_wind = g_earth, 0.0
            sys, transforms = load_authoring(yaml_path; name="deser_test_3", set)
            return SymbolicAWEModel(set, sys; transforms)
        end
        init!(falling_point(0.0); remake=true, create_prob=false, create_lin_prob=true,
              prn=false)
        sam = falling_point(9.81)
        init!(sam; prn=false)
        for _ in 1:10
            next_step!(sam; dt=0.01, vsm_interval=0)
        end
        @test run_value(sam, :points, :test_point, :vel_w)[3] < -0.5
    end
end
