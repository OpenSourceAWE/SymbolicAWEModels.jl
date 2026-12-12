### Fixed

- A change to the model's settings between steps, such as `sam.set.g_earth` or `sam.set.wind_vec`, reaches the next step; the run kept the values of the last `init!` or `reinit!`.
