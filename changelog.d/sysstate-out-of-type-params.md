### Changed

- A second model of another size builds faster in the same session: `init!` and most code that takes a model is compiled once, not once per number of points and segments. For the 78-state saddle form after a smaller one, on Julia 1.14 with the precompile workload and a cached model, the build takes 3.0 s instead of 6.7 s on the `MonolithBackend`, and 0.7 s instead of 4.8 s on the `KernelBackend`.
- `SymbolicAWEModel` has no type parameter for its `SysState` any more, so the type of `sam.sysstate` is not inferred. Code that reads it in a hot loop should pass `sam.sysstate` to a function as an argument.
- Cached models written before this change do not load: each one warns and recompiles once.
