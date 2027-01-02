# Copyright (c) 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
    system_definition(name, set; ignore_l0=false, rows...)

KiteGeometry's `SystemDefinition` named `name` of `rows`, a vector for each block that the
system has: `points`, `segments`, `materials`, `spanwise_stations`, `pulleys`, `tethers`,
`winches`, `wings`, `canopy_faces`, `bodies` and `tubes`. `set` are the `Settings` of
KiteUtils that the rows are completed from. With `ignore_l0` every segment's rest length is
its length as placed.
"""
function system_definition(name, set::Settings; points, ignore_l0=false, rows...)
    definition = SystemDefinition(; metadata=Metadata(; name, n_points=length(points)),
                                  points, rows...)
    complete_wings!(definition, set)
    return KiteGeometry.place!(definition; ignore_l0)
end

"""
    build_system(definition, settings; tape=nothing, conditions=nothing, mesh...)

The `System` of SymAWECasADi that `definition`, a `SystemDefinition` of KiteGeometry,
describes, with what the KiteUtils settings file at the path `settings` says of it and of
its flight ([`convert_settings`](@ref), which also explains the depower `tape`).
`conditions` are those of [`System`](@ref) and `mesh` the `aero_geometry` and
`vsm_settings` of [`add_mesh!`](@ref).
"""
function build_system(definition::SystemDefinition, settings; tape=nothing,
                      conditions=nothing, mesh...)
    converted = convert_settings(read(settings, String), to_yaml(definition); tape)
    system = System(converted.structure, converted.settings; conditions)
    return isempty(mesh) ? system : add_mesh!(system; mesh...)
end

"""
    build_system(project; tape=nothing, conditions=nothing)

The `System` of the files that the project file at the path `project` names: an authoring
file of KiteGeometry as `structural_geometry`, a settings file of KiteUtils as
`sim_settings`, and for a wing its `aero_geometry` and `vsm_settings`.
"""
function build_system(project; tape=nothing, conditions=nothing)
    definition, _ = load_authoring(project_file(project, "structural_geometry");
                                   set=Settings(abspath(project)))
    system = build_system(definition, project_file(project, "sim_settings"); tape,
                          conditions)
    return add_mesh!(system, project)
end
