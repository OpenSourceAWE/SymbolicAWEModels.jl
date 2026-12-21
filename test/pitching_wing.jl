# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Helpers of test_section_loops.jl and scripts/section_loop_figures.jl: the rectangular
# NACA 0015 wing of Piziali (1994), NASA TM-4632, flown as a model with lags per section.

using KiteUtils
using LinearAlgebra

isdefined(@__MODULE__, :LOOP_SETS) || include("section_loop_data.jl")

"The stations `y/Y` of the semispan at which Piziali measured the section lift."
const WING_STATIONS = [0.250, 0.475, 0.800, 0.900, 0.966, 0.986, 0.995]

"""
Where the model's sections lie, as `y/Y` of the semispan, [`WING_STATIONS`](@ref) among
them; each panel between two of them has lags of its own.
"""
const WING_CUTS = [0.083, 0.250, 0.475, 0.640, 0.800, 0.900, 0.966, 0.986, 0.995, 1.0]

"""
    WING_RUNS

The round-tip, tripped pitch runs of the wing, and their reduced frequency `ωc/(2V)`: 13°
± 4°, then 15° ± 4°. Reynolds number 1.95·10⁶, Mach 0.29, aspect ratio 10 with the wall as
the plane of symmetry.
"""
const WING_RUNS = ["R0332" => 0.038, "R0336" => 0.038, "R0337" => 0.095, "R0338" => 0.134]

"""
    measured_wing_loop(file) -> (; alpha, cl, phases, case)

One of [`WING_RUNS`](@ref): `cl[sample, station]` of [`WING_STATIONS`](@ref) at the angles
`alpha` [rad] and pitch phases [rad], and the pitch `case` without its frequency.
"""
function measured_wing_loop(file)
    path = joinpath(@__DIR__, "data", "piziali_naca0015", "$file.csv")
    table = readdlm(path, ',', Float64; skipstart=1)
    fit = pitch_fit(deg2rad.(table[:, 2]), deg2rad.(table[:, 1]))
    return (; alpha=deg2rad.(table[:, 2]), cl=table[:, 3:end], fit.phases,
            case=(; fit.alpha_mean, fit.amplitude))
end

"""
    pitching_wing_model(dir, unsteady; speed=20.0) -> SymbolicAWEModel

The wing of [`WING_RUNS`](@ref) at unit chord, its nodes fixed, in a wind of `speed`
[m/s], with the measured two-dimensional static lift on every panel and the lags
`unsteady`. Its files are written to `dir`.
"""
function pitching_wing_model(dir, unsteady; speed=20.0)
    cuts = 5 .* [reverse(WING_CUTS); -WING_CUTS]
    n = length(cuts)
    write(joinpath(dir, "system.yaml"), """
    system:
        sim_settings: "settings.yaml"
        structural_geometry: "structure.yaml"
        aero_geometry: "aero_geometry.yaml"
        vsm_settings: "vsm_settings.yaml"
    """)
    for name in ("settings.yaml", "vsm_settings.yaml")
        cp(joinpath(dirname(@__DIR__), "data", "2plate_kite", name), joinpath(dir, name))
    end
    static = read_lift(LOOP_SETS.piziali_naca0015, "static_2d")
    writedlm(joinpath(dir, "polar.csv"),
        [["alpha" "Cd" "Cl" "Cm"];
         [rad2deg.(static.alpha) zero(static.cl) static.cl zero(static.cl)]], ',')
    rows(format) = join((format(i, y) for (i, y) in enumerate(cuts)), "\n")
    write(joinpath(dir, "aero_geometry.yaml"), """
    wing_sections:
      headers: [airfoil_id, LE_x, LE_y, LE_z, TE_x, TE_y, TE_z]
      data:
    $(rows((_, y) -> "    - [1, -0.25, $y, 0.0, 0.75, $y, 0.0]"))
    wing_airfoils:
      alpha_range: [-20, 20, 0.5]
      reynolds: 1.95e6
      headers: [airfoil_id, type, info_dict]
      data:
        - [1, polars, {csv_file_path: "polar.csv"}]
    """)
    write(joinpath(dir, "structure.yaml"), """
    points:
      headers: [name, pos_cad, type, wing_idx, extra_mass]
      data:
        - [origin, [0.0, 0.0, 0.0], STATIC, main_wing, 0.0]
        - [below, [0.0, 0.0, -1.0], STATIC, main_wing, 0.0]
    $(rows((i, y) -> "    - [le_$i, [-0.25, $y, 0.0], STATIC, main_wing, 0.1]\n" *
                     "    - [te_$i, [0.75, $y, 0.0], STATIC, main_wing, 0.1]"))
    stations:
      headers: [name, point_idxs, type, moment_frac, damping]
      data:
    $(rows((i, _) -> "    - [s_$i, [le_$i, te_$i], STATIC, 0.75, 50.0]"))
    wings:
      data:
        - name: main_wing
          dynamics_type: PARTICLE_DYNAMICS
          stations: [$(join(("s_$i" for i in 1:n), ", "))]
          origin_idx: origin
          z_ref_points: [below, origin]
          y_ref_points: [le_$n, le_1]
    """)
    data_path_before = get_data_path()
    set_data_path(dir)
    set = Settings("system.yaml")
    set.v_wind = speed
    vsm_set = VortexStepMethod.VSMSettings(joinpath(dir, "vsm_settings.yaml");
                                           data_prefix=false)
    vsm_wing = only(vsm_set.wings)
    vsm_wing.n_panels = n - 1
    vsm_wing.spanwise_panel_distribution = VortexStepMethod.BILLOWING
    vsm_wing.billowing_percentage = 0.0
    sys, transforms = load_authoring(joinpath(dir, "structure.yaml"); name="pitching_wing",
                                     set)
    sam = SymbolicAWEModel(set, sys; transforms, vsm_set, backend=KernelBackend(),
                           aero=Dict(:main_wing => ContinuousAero(; unsteady)))
    set_data_path(data_path_before)
    return sam
end

"""
    pitch_wing!(sam, case; cycles=3, steps=144) -> (; phases, cl)

Pitch the inflow of a [`pitching_wing_model`](@ref) as `α = alpha_mean +
amplitude·sin(ω·t)` from `case = (; alpha_mean, amplitude, reduced_frequency)`, angles in
[rad], refreshing the VSM solve at each of `steps` steps a cycle: the lift
`cl[step, station]` carried by the nodes at [`WING_STATIONS`](@ref), which is the mean of
the two panels meeting there, and the pitch phase [rad] of each step in the
last of `cycles` cycles.
"""
function pitch_wing!(sam, case; cycles=3, steps=144)
    set = sam.set
    incline!(phase) = set.upwind_elevation =
        -rad2deg(case.alpha_mean + case.amplitude * sin(phase))
    incline!(0.0)
    init!(sam; prn=false, analytic_jacobian=false)
    cuts = indexin(WING_STATIONS, WING_CUTS)
    force(node) = run_value(sam, :points, node, :aero_force)
    phases = 2π .* (1:steps) ./ steps
    cl = zeros(steps, length(cuts))
    dt = π / (case.reduced_frequency * set.v_wind * steps)
    for cycle in 1:cycles, step in 1:steps
        incline!(phases[step])
        next_step!(sam; dt)
        lift = cross(normalize(set.wind_vec), [0.0, 1.0, 0.0])
        for (column, cut) in enumerate(cuts)
            section = length(WING_CUTS) + 1 - cut
            width = 5 * (WING_CUTS[cut + 1] - WING_CUTS[cut - 1]) / 2
            carried = force(Symbol(:le_, section)) + force(Symbol(:te_, section))
            cl[step, column] = dot(carried, lift) /
                               (0.5 * set.rho_0 * set.v_wind^2 * width)
        end
    end
    return (; phases, cl)
end

"""
    wing_loop_errors(sam; runs=WING_RUNS) -> (errors, loops)

The root mean square lift error `errors[run, station]` of a [`pitching_wing_model`](@ref)
against `runs`, some of [`WING_RUNS`](@ref), at [`WING_STATIONS`](@ref), and the loops of
[`pitch_wing!`](@ref) themselves.
"""
function wing_loop_errors(sam; runs=WING_RUNS)
    errors = zeros(length(runs), length(WING_STATIONS))
    loops = map(runs) do (file, reduced_frequency)
        pitch_wing!(sam, (; measured_wing_loop(file).case..., reduced_frequency))
    end
    for (run, ((file, _), loop)) in enumerate(zip(runs, loops))
        measured = measured_wing_loop(file)
        steps = length(loop.phases)
        for station in eachindex(WING_STATIONS)
            at_phase(phase) = begin
                position = mod2pi(phase) / 2π * steps
                step = floor(Int, position)
                before, after = loop.cl[mod1(step, steps), station],
                                loop.cl[mod1(step + 1, steps), station]
                before + (position - step) * (after - before)
            end
            errors[run, station] = rms_error(at_phase.(measured.phases),
                                             measured.cl[:, station])
        end
    end
    return errors, loops
end
