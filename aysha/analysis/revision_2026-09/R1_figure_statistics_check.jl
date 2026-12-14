using CSV
using DataFrames
using JSON3
using LinearAlgebra
using Statistics

"""Compute log-linear OLS fitted-mean 95% confidence bands from archived points."""

const ROOT = @__DIR__
const OUT = joinpath(ROOT, "R1_figure_statistics_outputs")
mkpath(OUT)

groups = CSV.read(joinpath(ROOT, "outputs", "groups.csv"), DataFrame)
report = JSON3.read(read(joinpath(ROOT, "outputs", "results.json"), String), Dict{String,Any})
groups.Nprof = Float64.(report["ntu_profile"]["NTU_corr"])
sort!(groups, :ID)

# The script's grouped regressions use one common slope and one intercept for
# each irradiance group.  t critical values are for two-sided 95% intervals.
tcrit = Dict("pooled" => 2.160368, "grouped" => 2.200985) # df=13, 11
summary = NamedTuple[]
bands = NamedTuple[]
regrid = collect(range(21.0, 102.0; length=60))

function add_fit!(name, ycol; grouped=false)
    y = log.(Float64.(groups[!, ycol]))
    x = log.(Float64.(groups.Re))
    fluxes = [456, 304, 256]
    if grouped
        X = hcat([Float64.(groups.Io_kWm2 .== f) for f in fluxes]..., x)
        beta_names = ["intercept_456", "intercept_304", "intercept_256", "slope"]
        tkey = "grouped"
        df = length(y) - size(X, 2)
    else
        X = hcat(ones(length(x)), x)
        beta_names = ["intercept", "slope"]
        tkey = "pooled"
        df = length(y) - 2
    end
    beta = X \ y
    residual = y - X * beta
    mse = sum(abs2, residual) / df
    cov = mse .* inv(X' * X)
    for i in eachindex(beta)
        for j in eachindex(beta)
            push!(summary, (fit=name, beta_i=beta_names[i], beta_j=beta_names[j],
                            estimate_i=beta[i], estimate_j=beta[j], covariance=cov[i,j],
                            residual_sd=sqrt(mse), df=df, t95=tcrit[tkey]))
        end
    end
    for f in (grouped ? fluxes : [0])
        rows = grouped ? findall(groups.Io_kWm2 .== f) : collect(eachindex(x))
        for Re in regrid
            xp = log(Re)
            if grouped
                v = Float64.(fluxes .== f)
                z = vcat(v, xp)
            else
                z = [1.0, xp]
            end
            mu = dot(z, beta)
            se_mu = sqrt(dot(z, cov * z))
            lo, hi = exp(mu - tcrit[tkey] * se_mu), exp(mu + tcrit[tkey] * se_mu)
            push!(bands, (fit=name, group=grouped ? string(f) : "pooled", Re=Re,
                          fitted=exp(mu), lower95=lo, upper95=hi, log_se_mean=se_mu,
                          n=length(rows), df=df, confidence="95% fitted-mean; log OLS"))
        end
    end
end

add_fit!("Nu_pooled", :Nu)
add_fit!("Nu_grouped_common_slope", :Nu; grouped=true)
add_fit!("Nprof_pooled", :Nprof)
add_fit!("Nprof_grouped_common_slope", :Nprof; grouped=true)
CSV.write(joinpath(OUT, "R1_figure_statistics_bands.csv"), DataFrame(bands))
CSV.write(joinpath(OUT, "R1_figure_statistics_covariance.csv"), DataFrame(summary))
println("Wrote covariance and fitted-mean band tables to ", OUT)


