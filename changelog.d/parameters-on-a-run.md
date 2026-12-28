### Fixed

- `set_run_value!` takes a law of any Julia type for a tube's rigidity or a segment's stiffness, on both backends; the `KernelBackend` refused every law (`EIy is not a parameter of this model`). Written to a run, it holds until the next `init!` or fresh `reinit!`, as a number does.
