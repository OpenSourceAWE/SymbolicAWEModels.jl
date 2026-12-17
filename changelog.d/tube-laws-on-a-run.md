### Fixed

- `set_run_value!` takes a tube's rigidity that is a callable law, such as a Comer-Levy `EIy`, on the `KernelBackend`; it refused it with `EIy is not a parameter of this model`. A law written to the run holds until the next `init!` or fresh `reinit!`, as a number does.
