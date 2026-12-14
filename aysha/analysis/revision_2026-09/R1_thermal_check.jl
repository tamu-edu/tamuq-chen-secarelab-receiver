# R1 thermal accounting and bias sensitivity checks.
# Run from the repository root with Julia 1.12.6 and --project=.
# This includes receiver_reduction.jl in definition-only mode and writes only
# to R1_thermal_outputs/; it never runs the production reduction.

begin # libraries and safe reduction definitions
    using CSV, DataFrames, Statistics, Printf, Roots
    global RECEIVER_REDUCTION_INCLUDE_ONLY = true
    include("receiver_reduction.jl")
    global RECEIVER_REDUCTION_INCLUDE_ONLY = false
end

begin # paths and selected heating runs
    raw_dir = normpath(joinpath(@__DIR__, "..", "RAW"))
    out_dir = joinpath(@__DIR__, "R1_thermal_outputs")
    mkpath(out_dir)
    runs = HEATING
    windows = (60.0, 120.0, 240.0) # seconds ending at each same logger end time
end

begin # steady-window sensitivity
    window_rows = NamedTuple[]
    drift_rows = NamedTuple[]
    for window in windows
        rows = NamedTuple[]
        for (ID, (filename, irradiance)) in runs
            data = load_data(raw_dir, filename)
            time = data["t"]
            flow = tail_mean(data["flow"], time; window)
            ambient = tail_mean(data["Tamb"], time; window)
            temperatures = Dict(sensor => tail_mean(data[sensor], time; window) for sensor in SENSORS)
            mass_flow = RHO_STD * flow / 60000.0
            Tw = sum(WTS[sensor] * temperatures[sensor] for sensor in wall_sensor_order)
            push!(rows, (ID=ID, Io_kWm2=irradiance/1e3, q_slpm=flow, Tamb=ambient,
                         Q_nom_W=irradiance*A_FRT,
                         mdot_gs=mass_flow*1e3, Tw_K=Tw, T2_ss=temperatures["T2"],
                         T3_ss=temperatures["T3"], T8_ss=temperatures["T8"],
                         T9_ss=temperatures["T9"], T10_ss=temperatures["T10"],
                         T11_ss=temperatures["T11"], T12_ss=temperatures["T12"]))
            for (sensor, signal) in (("T2", data["T2"]), ("T3", data["T3"]), ("Tw", wall_temperature(data)))
                selected = time .>= time[end] - window
                fit = linear_fit(time[selected], signal[selected])
                push!(drift_rows, (ID=ID, Io_kWm2=irradiance/1e3, window_s=window,
                                   sensor=sensor, slope_K_s=fit.slope,
                                   drift_K=fit.slope*window,
                                   start_end_change_K=signal[last(findall(selected))]-signal[first(findall(selected))]))
            end
        end
        steady = DataFrame(rows)
        groups = dimensionless(steady)
        pooled = power_law_fit(groups.Re, groups.Nu)
        grouped = grouped_powerlaw(groups, :Re, :Nu)
        groups.NTU_corr = [solve_N(row) for row in eachrow(groups)]
        profile_pooled = power_law_fit(groups.Re, groups.NTU_corr)
        profile_grouped = grouped_powerlaw(groups, :Re, :NTU_corr)
        push!(window_rows, (window_s=window, pooled_exponent=pooled.exponent,
                            pooled_r2=pooled.r2, grouped_exponent=grouped["exponent"],
                            grouped_stderr=grouped["stderr"], grouped_r2=grouped["r2"],
                            Nprof_pooled_exponent=profile_pooled.exponent,
                            Nprof_grouped_exponent=profile_grouped["exponent"],
                            Nprof_grouped_stderr=profile_grouped["stderr"],
                            Re_min=minimum(groups.Re), Re_max=maximum(groups.Re),
                            flux_kWm2=NaN, flux_exponent=NaN, flux_r2=NaN))
        for group in groupby(groups, :Io_kWm2)
            fit = power_law_fit(group.Re, group.Nu)
            push!(window_rows, (window_s=window, pooled_exponent=NaN, pooled_r2=NaN,
                                grouped_exponent=NaN, grouped_stderr=NaN, grouped_r2=NaN,
                                Nprof_pooled_exponent=NaN, Nprof_grouped_exponent=NaN,
                                Nprof_grouped_stderr=NaN, Re_min=minimum(group.Re),
                                Re_max=maximum(group.Re), flux_kWm2=group.Io_kWm2[1],
                                flux_exponent=fit.exponent, flux_r2=fit.r2))
        end
    end
    CSV.write(joinpath(out_dir, "window_exponents.csv"), DataFrame(window_rows))
    CSV.write(joinpath(out_dir, "end_window_drifts.csv"), DataFrame(drift_rows))
end

begin # hypothetical flow-dependent T3 bias
    # b(Re)=A*ln(Re/Re_mid)/half_log_span; A is the observed-sensor bias
    # amplitude at each pooled-Re endpoint. Corrected T3 is observed T3 - b.
    base = reduce_steady(raw_dir, runs)
    base_groups = dimensionless(base)
    logRe = log.(base_groups.Re)
    log_mid = (minimum(logRe)+maximum(logRe))/2
    half_span = (maximum(logRe)-minimum(logRe))/2
    function profile_exponent_with_bias(amplitude_K; grouped=true)
        corrected = copy(base)
        bias = amplitude_K .* ((logRe .- log_mid) ./ half_span)
        corrected.T3_ss .-= bias
        candidate = dimensionless(corrected)
        # A scenario is outside the physical model when it implies an outlet
        # hotter than its wall reference (eps >= 1) or non-positive Nu.
        all(isfinite, candidate.Nu) && all(candidate.Nu .> 0) &&
            all(candidate.eps .< 1) || return NaN
        candidate.NTU_corr = [solve_N(row) for row in eachrow(candidate)]
        fit = grouped ? grouped_powerlaw(candidate, :Re, :NTU_corr)["exponent"] :
                        power_law_fit(candidate.Re, candidate.NTU_corr).exponent
        return fit
    end
    bias_rows = NamedTuple[]
    for amp in (-25.0, 0.0, 25.0, 40.0, 50.0)
        push!(bias_rows, (endpoint_amplitude_K=amp, low_Re_bias_K=-amp,
                          high_Re_bias_K=amp,
                          Nprof_grouped_exponent=profile_exponent_with_bias(amp),
                          Nprof_pooled_exponent=profile_exponent_with_bias(amp; grouped=false)))
    end
    # Search only within physically admissible hypothetical scenarios.
    exponent0 = profile_exponent_with_bias(0.0)
    global critical = NaN
    global previous_amplitude = 0.0
    global previous_exponent = exponent0
    for amplitude in 5.0:5.0:250.0
        current_exponent = profile_exponent_with_bias(amplitude)
        if !isfinite(current_exponent)
            break
        end
        if previous_exponent * current_exponent <= 0
            global critical = find_zero(profile_exponent_with_bias,
                                        (previous_amplitude, amplitude), Bisection())
            break
        end
        global previous_amplitude, previous_exponent = amplitude, current_exponent
    end
    CSV.write(joinpath(out_dir, "T3_flow_bias_scenarios.csv"), DataFrame(bias_rows))
    open(joinpath(out_dir, "T3_flow_bias_critical.txt"), "w") do io
        println(io, "Zero-bias grouped exponent: ", exponent0)
        println(io, "Critical endpoint-amplitude (if found): ", critical, " K")
        isnan(critical) && println(io, "No zero crossing occurs before at least one run becomes physically inadmissible (eps >= 1).")
        println(io, "Bias is a hypothetical flow-correlated observed-T3 offset; endpoint values are +/- amplitude, with independent flux intercepts in grouped regression.")
    end
end

println("Wrote thermal checks to ", out_dir)
