### Changed

- The saddle example (`examples/saddle_form.jl`) reads all its parameters from the `params` block of `data/saddle_form/saddle_gridsize<g>.yaml`: the springs, the rest length, the node mass and damping, gravity, wind, tether length and number of steps. It takes the file from `structural_geometry` in `data/saddle_form/system.yaml`. With `prestretch: true` in `params`, each spring's rest length is 0.98 times its length at the start, instead of `rest_length`. The YAML files and `data/saddle_form/settings.yaml` keep only the values that are read.

### Fixed

- The saddle example measures the displacement before the replay; measured after it, the example reported 0.0016 m instead of 0.1956 m.
- `bin/run_julia` (the `jl` alias) no longer exits silently, with no Julia started, when `bin/setup_env` finds no libglib artifact. An empty entry in `JULIA_DEPOT_PATH` now means `~/.julia`, as it does for Julia.
