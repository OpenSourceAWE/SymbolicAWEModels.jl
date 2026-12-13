# Tube formulations

An inflated tube, a [`TimoshenkoTubeModel`](@ref) beam element or an [`ElasticTubeModel`](@ref) spring, takes its forces in one of two formulations. Each tube chooses its own, so both can run on the same structure.

| | Force laws (default) | Strain energy |
| --- | --- | --- |
| Structure document, `model` column | `timoshenko`, `elastic` | `timoshenko_energy`, `elastic_energy` |
| Julia | `TimoshenkoTubeModel(; EA, ...)` | `TimoshenkoTubeModel{StrainEnergy}(; EA, ...)` |
| Type parameter | [`ForceLaws`](@ref) | [`StrainEnergy`](@ref) |

```yaml
tubes:
  headers: [name, bodies, diameter, pressure, law, model, damping]
  data:
    - [strut, [nodeA, nodeB], 0.12, 30000.0, breukels2011, timoshenko_energy, 0.05]
```

Both read the same rigidities: numbers, a tube material's law, or callables such as [`tube_bending_law`](@ref). A [`TubeRigidityLaw`](@ref) is defined once, by its strain energy per length; its moment is that energy's derivative.

## Force laws

Each mode's force or moment is its rigidity, evaluated at the mode's current strain or curvature, times that strain. A Timoshenko element couples transverse displacement to rotation through the consistent two-node stiffness, with the shear reduction `Φ = 12·EI/(k·GA·L²)` taken at the current rigidities. Node rotations enter as small rotations. Damping is Rayleigh damping, `β` times the same stiffness at the deformation rates.

## Strain energy

The element has a strain energy, and its forces and moments on the two bodies are minus the gradient of that energy, as in awegroup/Billow. For a Timoshenko element of rest length `L₀`:

```math
U = L_0 \left[ \psi_{EA}(\varepsilon) + \psi_{GJ}(\kappa_x) + \psi_{EI_y}(\kappa_y) + \psi_{EI_z}(\kappa_z) + \tfrac{1}{2} k_{\gamma,y}\, \gamma_y^2 + \tfrac{1}{2} k_{\gamma,z}\, \gamma_z^2 \right]
```

with `ψ` each mode's energy per length ([`SymbolicAWEModels.strain_energy`](@ref)), `κ = (θ_b − θ_a)/L₀` the twist rate and curvatures, and `γ = (θ_a + θ_b)/2` the mean rotation of the two nodes against the chord. That mean rotation is stiffened at the zero-strain rigidities, `1/k_γ = L₀²/12EI + 1/kGA`, which makes the energy the exact two-node Timoshenko stiffness for constant rigidities. The gradient is taken at finite node rotations. An elastic tube's energy is the sum of its six springs' energies. Damping is `β` times the energy's generalized forces at the deformation rates, mapped to the bodies by the same kinematics as the forces.

With constant rigidities and small rotations the two formulations give the same forces. They part where a rigidity depends on its strain, since the force laws then stiffen the shear coupling at the current bending rigidity, and where the rotations are large.

## Comparison on an inflated cantilever

A 1 m cantilever of twenty Timoshenko tubes, 75 mm radius at 0.3 bar, clamped at one end, settled under a tip load. The reference is the tube Breukels' correlation was fitted to: an inflated 1 m cantilever of the same radius and pressure. [`tube_saturating_bending_law`](@ref) is Breukels' curve itself, as awegroup/Billow uses it; [`tube_bending_law`](@ref) is a linear-then-power-law fit to it. Run `examples/tube_formulations.jl` to reproduce the table.

| Tip load [N] | Breukels' cantilever [mm] | Force laws, Breukels fit [mm] | Strain energy, Breukels fit [mm] | Strain energy, saturating Breukels [mm] |
| --- | --- | --- | --- | --- |
| 5 | 7.30 | 6.94 | 6.94 | 7.19 |
| 10 | 15.42 | 13.87 | 13.87 | 14.96 |
| 20 | 35.13 | 27.60 | 27.60 | 32.69 |
| 30 | 62.43 | 41.89 | 41.89 | 54.65 |
| 35 | 81.37 | 59.08 | 59.09 | 68.07 |

With the same law the two formulations agree to 0.01 mm on this beam. What moves the result is the bending law. The saturating law has Breukels' own initial stiffness and saturation moment and deflects at most 17% less than his cantilever up to 35 N; the fit, stiff just above its knee, deflects up to 33% less. The loads stop below 36.2 N, where the fit's collapse moment is reached at the root and the deflection depends on how many elements carry it.
