# SPDX-FileCopyrightText: 2026 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

using KiteGeometry: KiteGeometry, load_authoring, to_json
using KiteUtils: Settings, SysLog
using SymbolicAWEModels, Test

@testset "a log on file carries the definition of its kite" begin
    project = joinpath(REPO, "data", "2plate_kite", "system.yaml")
    definition, _ = load_authoring(project_file(project, "structural_geometry");
                                   set=Settings(abspath(project)))
    model = Model(build_system(definition, project_file(project, "sim_settings")))
    log = keep_log!(model, SysLog)
    start!(model)
    foreach(_ -> step!(model), 1:3)
    syslog = SysLog(model, log)
    syslog.metadata["topology"] = to_json(definition)
    path = joinpath(mktempdir(), "flight.arrow")
    save_log(path, syslog)
    read_back = load_log(SysLog, path)
    @test length(read_back.syslog) == length(syslog.syslog) >= 3
    @test to_json(KiteGeometry.definition(read_back)) == to_json(definition)
end
