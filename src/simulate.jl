# Copyright (c) 2025 Bart van de Lint
# SPDX-License-Identifier: LGPL-3.0-only

"""
    sim!(sam, set_values; dt, total_time, vsm_interval, prn, torque_damp)

Run a generic simulation with a matrix of control inputs.

# Arguments
- `sam::SymbolicAWEModel`: Initialized AWE model.
- `set_values::Matrix{Float64}`: Control torque offsets [Nm]
  per step. Rows = steps, columns = winches.

# Keywords
- `dt`: Time step [s]. Default `1/sam.set.sample_freq`.
- `total_time`: Simulation duration [s]. Default 10.0.
- `vsm_interval`: Steps between VSM updates. Default 3.
- `prn`: Print performance summary. Default true.
- `torque_damp`: Share of the previous step's holding torque kept in each step's, between
  0 and 1. Default 0.9.

# Returns
- `SysLog`: A log of the complete simulation.
"""
function sim!(
    sam::SymbolicAWEModel,
    set_values::Matrix{Float64};
    dt=1/sam.set.sample_freq,
    total_time=10.0,
    vsm_interval=3,
    prn=true,
    torque_damp=0.9,
)
    steps = Int(round(total_time / dt))
    if size(set_values, 1) != steps
        error("The number of rows in set_values ($(size(set_values, 1))) must match the number of simulation steps ($steps).")
    end

    logger = Logger(sam, steps+1)
    sys_state = SysState(sam)
    sys_state.time = 0.0

    if prn
        @info "Starting simulation..."
    end
    step_time = 0.0
    vsm_time = 0.0
    integ_time = 0.0
    set_torques = similar(set_values)

    steady_torque = calc_steady_torque(sam)

    elapsed = @elapsed for step in 1:steps
        t = step * dt

        steady_torque = torque_damp * steady_torque + (1-torque_damp) * calc_steady_torque(sam)
        set_torques[step, :] = steady_torque .+ set_values[step, :]

        try
            step_time += @elapsed next_step!(sam;
                                             set_values=set_torques[step, :],
                                             dt, vsm_interval=vsm_interval)
            integ_time += sam.t_step
            vsm_time += sam.t_vsm
            if step < steps ÷ 2
                step_time, integ_time, vsm_time = 0.0, 0.0, 0.0
            end
        catch exception
            if exception isa
                    Union{AssertionError, VortexStepMethod.SolveFailure}
                if prn
                    @warn "Crashed at t=$t"
                end
                break
            else
                rethrow(exception)
            end
        end
        update_sys_state!(sys_state, sam)
        sys_state.time = t
        log!(logger, sys_state)
    end

    mkpath(get_data_path())
    save_log(logger, "tmp_run")

    if prn
        lines = [
            "Performance Summary:",
            @sprintf("%-12s | %-12s | %-10s", "Component", "Speedup (×)", "Total Time"),
            "-------------|--------------|------------",
            @sprintf("%-12s | %12.2f | %10.2f", "Simulation", total_time / elapsed / 2, elapsed),
            @sprintf("%-12s | %12.2f | %10.2f", "Step",       total_time / step_time / 2, step_time),
            @sprintf("%-12s | %12.2f | %10.2f", "Integrator", total_time / integ_time / 2, integ_time),
            @sprintf("%-12s | %12.2f | %10.2f", "VSM",        total_time / vsm_time / 2, vsm_time)
        ]
        @info join(lines, "\n")
    end

    return load_log("tmp_run")
end

"""
    sim_reposition!(sam; dt, total_time, reposition_interval_s, target_elevation,
                    target_azimuth, target_heading, prn)

Run a simulation that periodically resets the kite's elevation and azimuth.

This function simulates the AWE model and, at a specified time interval, calls
`reposition!` to reposition the kite to a target elevation and azimuth. It logs
the entire simulation and returns a `SysLog`.

# Arguments
- `sam::SymbolicAWEModel`: Initialized AWE model.

# Keywords
- `dt::Float64`: Time step [s]. Defaults to `1/sam.set.sample_freq`.
- `total_time::Float64`: Total simulation duration [s]. Defaults to 20.0.
- `reposition_interval_s::Float64`: The interval in seconds at which to reset the pose. Defaults to 5.0.
- `target_elevation::Float64`: The target elevation in rad for repositioning. Defaults to deg2rad(45.0).
- `target_azimuth::Float64`: The target azimuth in rad for repositioning. Defaults to 0.0.
- `target_heading::Float64`: The target heading in rad for repositioning. Defaults to 0.0.
- `prn::Bool`: If true, prints status messages during the simulation. Defaults to true.

# Returns
- `SysLog`: A log of the complete simulation.
"""
function sim_reposition!(
    sam::SymbolicAWEModel;
    dt=1/sam.set.sample_freq,
    total_time=20.0,
    reposition_interval_s=5.0,
    target_elevation=deg2rad(45.0),
    target_azimuth=0.0,
    target_heading=0.0,
    prn=true
)
    # 1. --- Initialization ---
    steps = Int(round(total_time / dt))
    reposition_interval_steps = Int(round(reposition_interval_s / dt))
    set_values = zeros(Float64, steps, length(sam.definition.winches))
    vsm_interval = round(Int, 1 / dt)
    
    logger = Logger(sam, steps+1)
    sys_state = SysState(sam)
    sys_state.time = 0.0
    log!(logger, sys_state)

    if prn
        println("--- Starting simulation with periodic repositioning ---")
        println("Total time: $(total_time)s, Reposition interval: $(reposition_interval_s)s")
    end

    # 2. --- Simulation Loop ---
    time = @elapsed for step in 1:steps
        t = step * dt
        
        # Hold the kite in place by countering the tether forces with winch torques
        set_values[step, :] = calc_steady_torque(sam)
        
        # --- Repositioning Logic ---
        if step > 1 && (step - 1) % reposition_interval_steps == 0
            if prn
                println("\n>>> Time: $(round(t, digits=2))s. Repositioning kite...")
                println(">>> Target Elevation: $(rad2deg(target_elevation))°,"*
                        " Target Azimuth: $(rad2deg(target_azimuth))°")
            end
            
            # Update the transform with the new target pose
            transform = sam.transforms[1]
            transform.elevation = target_elevation
            transform.azimuth = target_azimuth
            transform.heading = target_heading

            reposition!(sam)
            
            # Reinitialize the solver to handle the state discontinuity
            if sam.prob isa ProbWithAttributes
                SymbolicAWEModels.reinit!(sam, sam.integrator)
            end
            next_step!(sam; dt=dt, set_values=set_values[step, :], vsm_interval)

            if prn
                updated_elevation_deg = rad2deg(run_value(sam, :wings, 1, :elevation))
                updated_azimuth_deg = rad2deg(run_value(sam, :wings, 1, :azimuth))
                updated_heading_deg = rad2deg(run_value(sam, :wings, 1, :heading))
                println(">>> Pose updated." *
                        " Elevation: $(round(updated_elevation_deg, digits=2))°, " *
                        " Azimuth: $(round(updated_azimuth_deg, digits=2))°, " *
                        " Heading: $(round(updated_heading_deg, digits=2))°.\n")
            end
        else
            # --- Normal simulation step ---
            next_step!(sam; dt=dt, set_values=set_values[step, :], vsm_interval)
        end
        
        # Log the state at the current time step
        update_sys_state!(sys_state, sam)
        sys_state.time = t
        log!(logger, sys_state)
    end

    if prn
        println("--- Simulation Finished ---")
        println("Runtime: $time")
        println("Times realtime: $(dt*steps/time)")
    end

    # Save and return the log
    mkpath(get_data_path())
    save_log(logger, "tmp_reposition_run")
    return load_log("tmp_reposition_run")
end
