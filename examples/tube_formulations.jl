# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

# Compare the two tube formulations on a 1 m cantilever of twenty Timoshenko tubes, an
# inflated tube of 75 mm radius at 0.3 bar clamped at one end and loaded at the other:
#   - `timoshenko`: forces from force laws (ForceLaws), the default;
#   - `timoshenko_energy`: forces as minus the gradient of the strain energy
#     (StrainEnergy), as in awegroup/Billow.
# Each runs with the Breukels bending fit (`tube_bending_law`), and the energy
# formulation also with Billow's saturating Breukels law (`tube_saturating_bending_law`).
# The reference is the tube Breukels' correlation was fitted to: the tip deflection of a
# 1 m inflated cantilever under the same load. Prints a markdown table and saves
# `tube_formulations.png`: the tip deflection of each against the load.

using Pkg
if Base.active_project() != joinpath(@__DIR__, "Project.toml")
    Pkg.activate(@__DIR__)
end

using LinearAlgebra
using CairoMakie
using KiteUtils: init!, next_step!
using SymbolicAWEModels
using SymbolicAWEModels: KiteGeometry, breukels_tip_force_coefficients

radius = 0.075      # [m]
pressure_bar = 0.3  # [bar]
n_tubes = 20
beam_length = 1.0   # [m]
tip_loads = [5.0, 10.0, 20.0, 30.0, 35.0]  # [N], below the fit's collapse moment over 1 m

set_data_path(joinpath(dirname(@__DIR__), "data", "beam"))
set = Settings("system.yaml")
set.g_earth = 0.0

"""Tip deflection [m] of Breukels' 1 m cantilever under `load` [N], from its curve."""
function breukels_deflection(load)
    asymptote, slope = breukels_tip_force_coefficients(radius, pressure_bar)
    return -asymptote / slope * log(1 - load / asymptote)
end

"""The cantilever as a model of `formulation` with the bending law `bending`."""
function cantilever(formulation, bending, name)
    EA, GA, _, _ = tube_linear_rigidities(radius, pressure_bar)
    torsion = tube_torsion_law(radius, pressure_bar)
    inertia = Matrix(Diagonal([0.01, 0.01, 0.01]))
    bodies = [Body(; name=Symbol("node_$i"), pos_ENU=[i * beam_length / n_tubes, 0, 0],
                   extra_mass=0.2, extra_inertia_KA=inertia, fixed=i == 0)
              for i in 0:n_tubes]
    materials = [Material(; name=:breukels2011, law="breukels2011",
                          parameters=KiteGeometry.tube_law_parameters(:breukels2011))]
    tubes = [Tube(; name=Symbol("tube_$i"),
                  bodies=(Symbol("node_$(i - 1)"), Symbol("node_$i")),
                  diameter=2radius, pressure=pressure_bar * 1e5, material=:breukels2011,
                  model=TimoshenkoTubeModel{formulation}(; EA, GA, GJ=torsion,
                      EIy=bending, EIz=bending, shear_coeff=TUBE_SHEAR_COEFF,
                      damping=0.05))
             for i in 1:n_tubes]
    return SymbolicAWEModel(set, system_definition(name, set; materials, bodies, tubes))
end

"""Tip deflection [m] of `sam` settled under each of `tip_loads` [N]."""
function tip_deflections(sam)
    tip = Symbol("node_$n_tubes")
    return map(tip_loads) do load
        sam.definition.bodies[tip].ext_force_w = [0.0, 0.0, -load]
        init!(sam; prn=false)
        for _ in 1:20_000
            next_step!(sam; dt=0.01, vsm_interval=0)
            norm(run_value(sam, :bodies, tip, :vel_w)) < 1e-9 && break
        end
        -run_value(sam, :bodies, tip, :pos_w)[3]
    end
end

cases = [
    ("Force laws, Breukels fit", ForceLaws, tube_bending_law(radius, pressure_bar)),
    ("Strain energy, Breukels fit", StrainEnergy, tube_bending_law(radius, pressure_bar)),
    ("Strain energy, saturating Breukels", StrainEnergy,
     tube_saturating_bending_law(radius, pressure_bar)),
]
reference = breukels_deflection.(tip_loads)
deflections = [tip_deflections(cantilever(formulation, bending, "tube_formulations_$i"))
               for (i, (_, formulation, bending)) in enumerate(cases)]

millimetres(x) = string(round(1e3 * x; digits=2))
println("| Tip load [N] | Breukels' cantilever [mm] | ",
        join(first.(cases), " [mm] | "), " [mm] |")
println("|", repeat(" --- |", length(cases) + 2))
for (i, load) in enumerate(tip_loads)
    println("| $load | ", millimetres(reference[i]), " | ",
            join([millimetres(deflection[i]) for deflection in deflections], " | "), " |")
end

figure = Figure(; size=(640, 420))
axis = Axis(figure[1, 1]; xlabel="tip deflection [mm]", ylabel="tip load [N]",
            title="1 m inflated cantilever, r = $(1e3radius) mm, $pressure_bar bar")
reference_loads = range(0, last(tip_loads); length=100)
lines!(axis, 1e3 .* breukels_deflection.(reference_loads), reference_loads; color=:black,
       label="Breukels' cantilever")
markers = (:circle, :xcross, :rect)
for ((label, _, _), deflection, marker) in zip(cases, deflections, markers)
    scatterlines!(axis, 1e3 .* deflection, tip_loads; label, marker, markersize=12)
end
axislegend(axis; position=:rb)
save("tube_formulations.png", figure)
figure
