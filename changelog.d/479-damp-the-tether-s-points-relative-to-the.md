### Changed

- BREAKING: A wing's `body_frame_damping` also damps the free points of its tether, bridle and KCU chain, with the wing's own coefficient, against the small-earth frame its nodes damp against, turn at the kite's heading rate included. A free point belongs to a wing when the segments it hangs on lead, without passing a winch or a fixed point, to that wing and no other; a point of no wing is not damped this way. Models whose wing sets a non-zero `body_frame_damping` give different results, and every cached model with such a chain recompiles once.
