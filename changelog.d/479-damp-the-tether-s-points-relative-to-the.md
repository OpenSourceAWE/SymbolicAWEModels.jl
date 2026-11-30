### Added

- The free points of a wing's tether, bridle and KCU chain that set a `body_frame_damping` damp it against the small-earth frame their wing's nodes damp against, turn at the kite's heading rate and radial stretch included, on the wing's axes. Each point keeps its own coefficient; set it on a tether's generated points with `set_body_frame_damping`. A free point belongs to a wing when the segments it hangs on lead, past no winch or fixed point, to that wing and no other.

### Changed

- BREAKING: A free point of no wing that sets a non-zero `body_frame_damping`, which was ignored, now stops the model build with an error. A free point of a wing's chain that sets one, also ignored before, is now damped, and every cached model with such a damped chain recompiles once.
