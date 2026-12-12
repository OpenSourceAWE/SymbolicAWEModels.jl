### Fixed

- On the `KernelBackend` with `analytic_jacobian=false`, the solver differentiates the right-hand side twelve partials per pass again, as in v0.20.0; it took one partial per pass, which made a step of the V3 particle kite about 1.7 times slower. A model cached by an earlier build of this version keeps the old pass until it is rebuilt with `init!(sam; remake=true)`.
