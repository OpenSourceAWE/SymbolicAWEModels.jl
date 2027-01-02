### Fixed

- A model without wind (`v_wind: 0`) no longer evaluates the wind profile law at every point and segment on each call of its right-hand side. Wind switched on between steps still reaches the next step.
