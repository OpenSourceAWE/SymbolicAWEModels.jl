# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
    membrane_eqs!(sam, eqs, params; pos, vel, membrane_force)

Append the force on each corner of each membrane of the run `sam`,
[`membrane_corner_forces`](@ref) of its corners' `pos` and `vel`, to `eqs` as
`membrane_force[:, corner, k]` for its `k`-th membrane.
"""
function membrane_eqs!(sam, eqs, params; pos, vel, membrane_force)
    for (k, face) in enumerate(sam.topology.membranes)
        corners = sam.definition.canopy_faces[face].points
        forces = membrane_corner_forces(params, face,
            [collect(pos[:, idx]) for idx in corners],
            [collect(vel[:, idx]) for idx in corners])
        for corner in 1:3
            eqs = [eqs; collect(membrane_force[:, corner, k]) .~ forces[:, corner]]
        end
    end
    return eqs
end
