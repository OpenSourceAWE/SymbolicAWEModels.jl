# Copyright (c) 2025 Bart van de Lint and Uwe Fechner
# SPDX-License-Identifier: LGPL-3.0-only

"""
    copy_examples()

Copy all example scripts to the folder "examples"
(it will be created if it doesn't exist).
"""
function copy_examples(; force=false)
    src_data_path = joinpath(@__DIR__, "..", "examples")
    dst_data_path = abspath(joinpath(pwd(), "examples"))
    copy_dir(src_data_path, dst_data_path; force)
end

"""
    copy_bin()

Copy all example scripts to the folder "bin"
(it will be created if it doesn't exist).
"""
function copy_bin(; force=false)
    src_data_path = joinpath(@__DIR__, "..", "bin")
    dst_data_path = abspath(joinpath(pwd(), "bin"))
    copy_dir(src_data_path, dst_data_path; force)
end

"""
    copy_data()

Copy all data scripts to the folder "data"
(it will be created if it doesn't exist).
"""
function copy_data(; force=false)
    src_data_path = joinpath(@__DIR__, "..", "data")
    dst_data_path = abspath(joinpath(pwd(), "data"))
    copy_dir(src_data_path, dst_data_path; force)
end

"""
    copy_dir(src_dir, dst_dir)

Copies all files from `src_dir` to `dst_dir`.
Overwrites existing files if force=true.
Creates `dst_dir` if it does not exist.
"""
function copy_dir(src_dir::AbstractString, dst_dir::AbstractString; force=false)
    if !isdir(dst_dir)
        mkdir(dst_dir)
    end
    for file in readdir(src_dir)
        src_file = joinpath(src_dir, file)
        dst_file = joinpath(dst_dir, file)
        if force || (isfile(src_file) && !isfile(dst_file))
            cp(src_file, dst_file; force=true)
            chmod(dst_file, 0o774)
        elseif isdir(src_file)
            copy_dir(src_file, dst_file; force)
        end
    end
end

"""
    get_example_packages()

Get the list of packages from examples/Project.toml, excluding SymbolicAWEModels itself.
This ensures init_module installs the correct dependencies for running examples.
"""
function get_example_packages()
    examples_project_path = joinpath(@__DIR__, "..", "examples", "Project.toml")
    if !isfile(examples_project_path)
        @warn "examples/Project.toml not found, using default package list"
        return ["KiteUtils", "GLMakie"]
    end

    examples_project = TOML.parsefile(examples_project_path)
    deps = get(examples_project, "deps", Dict())
    # Exclude SymbolicAWEModels itself (it's already in the user's project)
    return sort([name for name in keys(deps) if name != "SymbolicAWEModels"])
end

"""
    init_module(; force=false, add_pkg=true)

Initialize the module in the current working directory.

This function performs the following actions:

- Copies all files from the module's `data` directory to the current working directory's `data` folder (`pwd()/data`). Existing files in the destination are NOT overwritten unless `force=true`.
- Copies all example scripts from the module to the current working directory's `examples` folder (`pwd()/examples`). The folder is created if it does not exist. Existing files are NOT overwritten unless `force=true`.
- Installs all required packages if they are not already installed. This occurs only if `add_pkg=true` (default). The packages are automatically determined from `examples/Project.toml`.

# Keyword Arguments
- `force::Bool=false`: If `true`, existing files in the destination directories will be overwritten. If `false` (default), existing files will be preserved.
- `add_pkg::Bool=true`: If `true` (default), installs required packages if they are not already present. If `false`, package installation is skipped.
"""
function init_module(; force=false, add_pkg=true)
    copy_data(; force)
    copy_examples(; force)

    if add_pkg
        # Install required packages if not already present
        pkgs = get_example_packages()
        println("Installing example dependencies: ", join(pkgs, ", "))
        for pkg in pkgs
            if !(pkg in keys(Pkg.project().dependencies))
                Pkg.add(pkg)
            end
        end
    end

    println("Initialization complete! Examples and data files are prepared in the current directory.")
end
