### Fixed

- `init!(sam; sparse=false)` steps on the `KernelBackend`: it factorized the dense Jacobian with KLU and stopped on the first implicit step with `type Nothing has no field nzval`. `default_linsolve` takes `sparse` as its second argument.
