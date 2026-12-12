### Changed

- A value meant to outlast `init!` or a fresh `reinit!`, such as a winch's brake, is written to the model's definition (`sam.definition.winches[1].brake = true`); `set_run_value!` changes the live run only until the next reset.
