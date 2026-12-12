### Fixed

- A VSM solver set not to warm-start (`use_gamma_prev: false`) solves each step from its initial circulation, as in v0.20; every solve started from the run's last circulation, which past stall can stop the solve converging.
