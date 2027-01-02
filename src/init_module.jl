# Copyright (c) 2025 Bart van de Lint and Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
    copy_folder(name; force=false)

Copy the folder `name` of this package into the working directory. A file that is there
already is replaced only with `force`.
"""
function copy_folder(name; force=false)
    source = joinpath(pkgdir(@__MODULE__), name)
    for (root, _, files) in walkdir(source), file in files
        target = joinpath(name, relpath(joinpath(root, file), source))
        isfile(target) && !force && continue
        mkpath(dirname(target))
        cp(joinpath(root, file), target; force)
        chmod(target, 0o664)
    end
    return nothing
end

"""Copy the example scripts into `examples` of the working directory."""
copy_examples(; force=false) = copy_folder("examples"; force)

"""Copy the command line scripts into `bin` of the working directory."""
function copy_bin(; force=false)
    copy_folder("bin"; force)
    foreach(file -> chmod(file, 0o775), readdir("bin"; join=true))
    return nothing
end

"""Copy the data of the examples into `data` of the working directory."""
copy_data(; force=false) = copy_folder("data"; force)

"""The packages that the examples use beside this one."""
function get_example_packages()
    project = TOML.parsefile(joinpath(pkgdir(@__MODULE__), "examples", "Project.toml"))
    return sort!(filter(!=("SymbolicAWEModels"), collect(keys(project["deps"]))))
end

"""
    init_module(; force=false, add_pkg=true)

Copy the data and the examples into the folders `data` and `examples` of the working
directory, and add the packages that the examples use to the active project unless
`add_pkg` is false. A file that is there already is replaced only with `force`.
"""
function init_module(; force=false, add_pkg=true)
    copy_data(; force)
    copy_examples(; force)
    add_pkg || return nothing
    missing_packages = setdiff(get_example_packages(), keys(Pkg.project().dependencies))
    isempty(missing_packages) || Pkg.add(missing_packages)
    return nothing
end
