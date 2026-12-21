### Fixed

- BREAKING: A segment's spring and damper act per unit rest length, as in KiteModels: `F = unit_stiffness·(len − l0)/l0 − unit_damping/l0·spring_vel`. They acted per unit current length, so a segment's tension could never exceed `unit_stiffness`, however far it was stretched, and a slack segment grew stiffer the more it was compressed. This also holds for a nonlinear `force_law`, whose strain is now `(len − l0)/l0`. Near its rest length a segment behaves as before; a stretched or slack one differs (#555).
