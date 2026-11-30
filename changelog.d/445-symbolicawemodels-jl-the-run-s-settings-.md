### Changed

- BREAKING: The run's settings are the model's: a structure holds no `set`, `am` or `wind_mode`.
- `SymbolicAWEModel(set, sys; transforms, wind_mode)` holds its run settings, read as `sam.set`, `sam.am` and `sam.wind_mode`.
- BREAKING: `wind_mode` moved from the structure and its loader to `SymbolicAWEModel`.
- The model's `set` need not be the structure's, so one structure serves models with different settings.
