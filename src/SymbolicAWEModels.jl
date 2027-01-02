# Copyright (c) 2025 Bart van de Lint and Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
Kites and other airborne wind energy systems, built from the rows or the authoring files of
KiteGeometry.jl and flown by SymAWECasADi, whose functions this package hands on.
"""
module SymbolicAWEModels

using KiteGeometry: KiteGeometry, AbstractModel, Metadata, SystemDefinition, WeightedRefs,
                    WingSpec, complete_wings!, load_authoring, register_model!, to_yaml
using KiteUtils: Settings
using Pkg: Pkg
using Reexport: @reexport
using TOML: TOML
using YAML: YAML
@reexport using SymAWECasADi

export PointModel, SegmentSpring, StationModel, PulleyModel, TetherModel, WinchModel,
       WingModel, BodyModel, TubeModel
export system_definition, build_system, init_module

include("row_models.jl")
include("build_system.jl")
include("init_module.jl")

__init__() = register_row_models()

end
