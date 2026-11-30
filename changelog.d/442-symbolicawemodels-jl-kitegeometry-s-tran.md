### Changed

- BREAKING: Transforms are KiteGeometry's `Transform`, held by the model, not the structure.
- BREAKING: `load_authoring` returns `(sys, transforms)`; `SymbolicAWEModel(set, sys; transforms)` takes them; `sam.transforms` reads them.
- `place!(sys, transforms)` places a structure with KiteGeometry's `place_transforms!`.
- `reposition!(sam)` turns a running state with KiteGeometry's `reposition!`.
- A Julia-built transform names its base point, turned point or body, and the points and bodies it moves, by index (a tether's inner points included).
- BREAKING: `Point`, `Body` and the wing constructors no longer take `transform`.
- A structure holds no transforms; `system_definition` places with none.
- The model cache key no longer lists transforms and carries each wing's transform base point: every cached model with a transform or a wing recompiles once.
