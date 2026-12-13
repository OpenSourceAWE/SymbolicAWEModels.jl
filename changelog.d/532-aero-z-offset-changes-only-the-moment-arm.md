### Fixed

- A rigid wing's `aero_z_offset` changes the arm of the aerodynamic force about the centre of mass and nothing else. On a turning body it also changed the wind its panels see, and so the force and each station's twist moment: with 1 m, by up to 4 % and 6 % at 0.5 to 0.7 rad/s on the 2-plate kite. A run without an offset is unchanged.
- `AeroDirect` on a rigid wing holds each station at its twist moment in N·m. It held the bare coefficient, some 340 times too small on the 2-plate kite, so the stations twisted under the bridle loads alone. Every `AeroDirect` run of a rigid wing with `DYNAMIC` stations changes.
