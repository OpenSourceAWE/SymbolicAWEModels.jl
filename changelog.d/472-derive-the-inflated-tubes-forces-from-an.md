### Added

- Tubes can take their forces from a strain energy: the row models `timoshenko_energy` and `elastic_energy`, or `TimoshenkoTubeModel{StrainEnergy}` and `ElasticTubeModel{StrainEnergy}` in Julia, apply minus the gradient of the element's energy at finite rotations, as awegroup/Billow does. The default formulation (`ForceLaws`, the row models `timoshenko` and `elastic`) keeps its forces and results.
- `tube_saturating_bending_law`: Breukels' tip-force curve itself as a bending law, `M = M_c·(1 − exp(−EI0·κ/M_c))`, beside the fit `tube_bending_law`. Every `TubeRigidityLaw` is defined by its energy (`strain_energy`), and its moment is the energy's derivative.
- Example `tube_formulations.jl` and a docs page comparing the two formulations on an inflated cantilever.

### Fixed

- BREAKING: An elastic tube whose two bodies are turned against each other at rest restores its rotation about the rest-rotated axes, not about the first body's axes. A tube without that rest turn is unchanged.
