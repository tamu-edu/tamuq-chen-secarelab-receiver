# Independent cooling-window sensitivity check for the R1 response.
# Run from the revision directory with Julia 1.12.6 and --project=.
# Uses receiver_reduction.jl definitions in include-only mode; writes only to R1_cooling_outputs/.

begin # libraries and shared reduction definitions
    using CSV
    using DataFrames
    using Statistics
    global RECEIVER_REDUCTION_INCLUDE_ONLY = true
    include(joinpath(@__DIR__, "receiver_reduction.jl"))
end

begin # input paths and fixed sensitivity cases
    raw_dir = normpath(joinpath(@__DIR__, "..", "RAW"))
    out_dir = joinpath(@__DIR__, "R1_cooling_outputs")
    mkpath(out_dir)
    archived_eigen = CSV.read(joinpath(@__DIR__, "outputs", "eigenvalues.csv"), DataFrame)
    cooling_ids = ["C69", "C80", "C81"]
    cooling_rows = archived_eigen[(archived_eigen.phase .== "cool") .& in.(archived_eigen.ID, Ref(cooling_ids)), :]
    sort!(cooling_rows, :ID)
    @assert nrow(cooling_rows) == 3
    late_fractions = (0.4, 0.5, 0.6)
    threshold_K = 5.0
    t95_df1 = 12.706204736
end

begin # small OLS and reciprocal-slope uncertainty calculation
    function ols_summary(x, y; t95=12.706204736)
        n = length(x)
        fit = linear_fit(x, y)
        sxx = sum((x .- mean(x)).^2)
        sse = sum(abs2, fit.residual)
        slope_se = sqrt((sse / (n - 2)) / sxx)
        slope_ci = (fit.slope - t95 * slope_se, fit.slope + t95 * slope_se)
        reciprocal_ci = slope_ci[1] > 0 ? (1 / slope_ci[2], 1 / slope_ci[1]) : nothing
        return (n=n, dof=n-2, slope=fit.slope, intercept=fit.intercept,
                r2=fit.r2, slope_se=slope_se, slope_ci_lo=slope_ci[1],
                slope_ci_hi=slope_ci[2], C_eff=1 / fit.slope,
                C_ci_lo=reciprocal_ci === nothing ? NaN : reciprocal_ci[1],
                C_ci_hi=reciprocal_ci === nothing ? NaN : reciprocal_ci[2],
                reciprocal_ci_finite=reciprocal_ci !== nothing)
    end
end

begin # raw cooling-window refits and per-sensor spread
    rows = NamedTuple[]
    for (fraction, ID, filename) in ((f, id, file) for f in late_fractions for (id, file) in COOLING)
        data = load_data(raw_dir, filename)
        time = data["t"]
        ambient = tail_mean(data["Tamb"], time)
        window = time .> (1 - fraction) * time[end]
        lambdas = Float64[]
        for sensor in COOL_SENS
            excess = data[sensor] .- ambient
            selected = window .& (excess .> threshold_K)
            if count(selected) >= 20
                push!(lambdas, -linear_fit(time[selected], log.(excess[selected])).slope)
            end
        end
        @assert !isempty(lambdas) "$ID: no eligible sensors for late fraction $fraction"
        push!(rows, (late_fraction=fraction, ID=ID, sensors_used=length(lambdas),
                     lambda_mean=mean(lambdas), lambda_sd=std(lambdas; corrected=false),
                     lambda_min=minimum(lambdas), lambda_max=maximum(lambdas),
                     sensor_spread_pct=100 * (maximum(lambdas)-minimum(lambdas))/mean(lambdas),
                     sensor_cv_pct=100 * std(lambdas; corrected=false)/mean(lambdas)))
    end
    window_df = DataFrame(rows)
    CSV.write(joinpath(out_dir, "cooling_window_refits.csv"), window_df)
end

begin # estimator effects at fixed archived exchange values
    estimate_rows = NamedTuple[]
    for fraction in late_fractions
        these = window_df[window_df.late_fraction .== fraction, :]
        merged = leftjoin(cooling_rows[:, [:ID, :x, :x_matched]], these, on=:ID)
        pooled = ols_summary(merged.x, merged.lambda_mean; t95=t95_df1)
        matched = ols_summary(merged.x_matched, merged.lambda_mean; t95=t95_df1)
        push!(estimate_rows, (late_fraction=fraction, estimator="pooled epsilon",
                              C_eff=pooled.C_eff, K_loss=pooled.intercept/pooled.slope,
                              r2=pooled.r2, slope=pooled.slope, slope_se=pooled.slope_se,
                              slope_ci_lo=pooled.slope_ci_lo, slope_ci_hi=pooled.slope_ci_hi,
                              C_ci_lo=pooled.C_ci_lo, C_ci_hi=pooled.C_ci_hi,
                              reciprocal_CI_finite=pooled.reciprocal_ci_finite))
        push!(estimate_rows, (late_fraction=fraction, estimator="matched epsilon",
                              C_eff=matched.C_eff, K_loss=matched.intercept/matched.slope,
                              r2=matched.r2, slope=matched.slope, slope_se=matched.slope_se,
                              slope_ci_lo=matched.slope_ci_lo, slope_ci_hi=matched.slope_ci_hi,
                              C_ci_lo=matched.C_ci_lo, C_ci_hi=matched.C_ci_hi,
                              reciprocal_CI_finite=matched.reciprocal_ci_finite))
    end
    estimator_df = DataFrame(estimate_rows)
    CSV.write(joinpath(out_dir, "cooling_estimator_sensitivity.csv"), estimator_df)
end

begin # confidence interval and heating-window dependency from archived values
    primary = ols_summary(cooling_rows.x_matched, cooling_rows.lam; t95=t95_df1)
    pooled_primary = ols_summary(cooling_rows.x, cooling_rows.lam; t95=t95_df1)
    archived = JSON3.read(read(joinpath(@__DIR__, "outputs", "results.json"), String))
    heating = archived["heating_window_sensitivity"]
    println("matched OLS: ", primary)
    println("pooled OLS: ", pooled_primary)
    println("heating windows:")
    for item in heating
        println((item["u_lo"], item["u_hi"], item["C_eff"], item["K_loss"], item["r2"]))
    end
    println("cooling window refits:")
    show(stdout, MIME("text/plain"), window_df); println()
    println("cooling estimator sensitivity:")
    show(stdout, MIME("text/plain"), estimator_df); println()
    println("Wrote cooling-window and estimator tables to ", out_dir)
end


