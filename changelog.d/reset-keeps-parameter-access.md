### Fixed

- A fresh `reinit!` no longer rebuilds the access to every parameter it validates: the access is kept for the model's problem and each is built from one index of the compiled parameters. On BeyondTheSim's crosswind kite on the monolith backend each `reinit!` took about 43 s, nearly all of it in `validate_run`.
