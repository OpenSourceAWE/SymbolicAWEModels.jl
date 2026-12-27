### Fixed

- A rigid wing whose row gives no `com` or `unit_inertia` takes them from the `.obj` mesh `set.model` names again, as the YAML tutorial says; since `ObjAdapter` went, such a wing had no inertia of its own and its centre sat at the bare centroid of its frame points. `unit_inertia_from_obj(path)`, exported again, gives a mesh's centre and per-unit-mass inertia. The mesh's inertia is now the exact one of its triangles, where v0.20.0 put each triangle's area at its corners, which overstated the inertia of a coarse mesh.
- A rigid wing's `aero_z_offset` moves its aerodynamic panels alone, as documented; it also moved the point each spanwise station twists about. On RamAirKite's kite, which sets 1 m, that changed the bridle geometry and so the line forces and the steering response.
