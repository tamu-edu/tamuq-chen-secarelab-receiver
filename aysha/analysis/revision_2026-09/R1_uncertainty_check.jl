"""Isolated uncertainty sensitivity check; writes only to R1_uncertainty_outputs."""

using CSV, DataFrames, Statistics, Random

const RECEIVER_REDUCTION_INCLUDE_ONLY = true
include(joinpath(@__DIR__, "receiver_reduction.jl"))

const N_SENS = 4000
const SENS_SEED = 20260902
const RAW_DIR = normpath(joinpath(@__DIR__, "..", "RAW"))
const OUT_DIR = joinpath(@__DIR__, "R1_uncertainty_outputs")
mkpath(OUT_DIR)

# Standardized draws for the bounded IEC tolerance: Gaussian or unit-variance
# rectangular. The run-drift and all non-TC errors remain Gaussian.
standard_tolerance_draw(rng, distribution) = distribution == :normal ?
    randn(rng) : sqrt(3) * (2 * rand(rng) - 1)

# Closed-form update of dTg/d(z/L)=N(Tw-Tg) over one linear-wall segment.
# This is the exact solution for the source's piecewise-linear wall profile.
function Tg_exit_exact(N, row; rear="const", front="const")
    z_nodes = [0.0, Z_WALL["T8"] / L_REC, Z_WALL["T12"] / L_REC,
               Z_WALL["T11"] / L_REC, 1.0]
    Tg = Float64(row.Tamb)
    for (z_left, z_right) in zip(z_nodes[1:end-1], z_nodes[2:end])
        delta_z = z_right - z_left
        Tw_left = wall_profile(row, z_left; rear, front)
        Tw_right = wall_profile(row, z_right; rear, front)
        wall_slope = (Tw_right - Tw_left) / delta_z
        decay = exp(-N * delta_z)
        one_minus_decay = -expm1(-N * delta_z)
        Tg = Tg * decay + Tw_left * one_minus_decay +
             wall_slope * (delta_z - one_minus_decay / N)
    end
    return Tg
end

solve_N_exact(row; T3_offset=0.0, rear="const", front="const") =
    find_zero(N -> Tg_exit_exact(N, row; rear, front) - (row.T3_ss + T3_offset),
              (1e-4, 120.0), Roots.Brent())

steady = reduce_steady(RAW_DIR, HEATING)
groups = dimensionless(steady)
eigenvalues = DataFrame(CSV.File(joinpath(@__DIR__, "outputs", "eigenvalues.csv")))
selected_eigenvalues = eigenvalues[in.(eigenvalues.phase, Ref(("cool", "heat"))), :]

# Validate the exact linear-segment integration against the original 400-step
# Heun solution on every nominal run and 20 randomized temperature realizations.
function validate_exact_integrator(data, seed)
    exact_nominal = [solve_N_exact(row) for row in eachrow(data)]
    heun_nominal = [solve_N(row) for row in eachrow(data)]
    nominal_solver_difference = maximum(abs.(exact_nominal .- heun_nominal))
    nominal_beta_difference = abs(power_law_fit(data.Re, exact_nominal).exponent -
                                  power_law_fit(data.Re, heun_nominal).exponent)
    validation_rng = MersenneTwister(seed)
    random_solver_difference = 0.0
    random_beta_difference = 0.0
    for _ in 1:20
        perturbed = copy(data)
        for sensor in ("T8", "T12", "T11", "T3")
            perturbed[!, Symbol(sensor, "_ss")] .+= 2.0 .* randn(validation_rng, nrow(perturbed))
        end
        perturbed.Tamb .+= 0.5 .* randn(validation_rng, nrow(perturbed))
        perturbed.Tw_K = sum(WTS[s] .* perturbed[!, Symbol(s, "_ss")]
                             for s in wall_sensor_order)
        exact_draw = [solve_N_exact(row) for row in eachrow(perturbed)]
        heun_draw = [solve_N(row) for row in eachrow(perturbed)]
        random_solver_difference = max(random_solver_difference,
                                       maximum(abs.(exact_draw .- heun_draw)))
        random_beta_difference = max(random_beta_difference,
            abs(power_law_fit(perturbed.Re, exact_draw).exponent -
                power_law_fit(perturbed.Re, heun_draw).exponent))
    end
    return (nominal_solver_difference=nominal_solver_difference,
            nominal_beta_difference=nominal_beta_difference,
            random_solver_difference=random_solver_difference,
            random_beta_difference=random_beta_difference)
end
solver_check = validate_exact_integrator(groups, SENS_SEED)
@assert solver_check.nominal_solver_difference < 1e-4
@assert solver_check.nominal_beta_difference < 1e-5
@assert solver_check.random_solver_difference < 1e-4
@assert solver_check.random_beta_difference < 1e-5
CSV.write(joinpath(OUT_DIR, "solver_validation.csv"), DataFrame(
    check=["nominal 15-run set", "20 randomized 15-run draws"],
    max_abs_N_difference=[solver_check.nominal_solver_difference,
                          solver_check.random_solver_difference],
    max_abs_beta_difference=[solver_check.nominal_beta_difference,
                             solver_check.random_beta_difference],
))

# Construct controlled variants by transforming the exact source function.
# This keeps all unrelated error terms and estimators identical to the source.
source = replace(read(joinpath(@__DIR__, "receiver_reduction.jl"), String), "\r\n" => "\n")
start_match = findfirst("function monte_carlo(", source)
@assert !isnothing(start_match)
start = first(start_match)
return_match = findnext("return DataFrame(rows)", source, start)
@assert !isnothing(return_match)
stop_match = findnext("\n    end", source, last(return_match))
@assert !isnothing(stop_match)
stop = last(stop_match)
body = source[start:stop]
body = replace(body, "function monte_carlo(ss, eigenvalues; n=40, seed=20260902, rho=1.0)" =>
    "function monte_carlo_sensitivity(ss, eigenvalues; n=40, seed=20260902, rho=1.0, tolerance_divisor=TOL_COVERAGE, propagate_ambient=false)")
body = replace(body, "function monte_carlo(" => "function monte_carlo_sensitivity(")
body = replace(body, "tolerance_divisor=TOL_COVERAGE, propagate_ambient=false)" =>
    "tolerance_divisor=TOL_COVERAGE, tolerance_distribution=:normal, propagate_ambient=false)")
body = replace(body, "TOL_COVERAGE" => "tolerance_divisor")
body = replace(body, "tolerance_divisor=tolerance_divisor" => "tolerance_divisor=TOL_COVERAGE")
body = replace(body, "[solve_N(row) for row in eachrow(groups)]" =>
    "[solve_N_exact(row) for row in eachrow(groups)]")
body = replace(body, "./\n            TOL_COVERAGE for sensor in SENSORS" => "./\n            tolerance_divisor for sensor in SENSORS")
body = replace(body, "sensor_draw[\"Tamb\"] = randn(rng)" => """
            sensor_draw["Tamb"] = standard_tolerance_draw(rng, tolerance_distribution) # legacy ambient tolerance draw
            tamb_calibration = 0.0
            tamb_steady_drift = zeros(nrow(ss))
            tamb_eigen_drift = zeros(nrow(eigenvalues))
            if propagate_ambient
                # T15/T16 have distinct fixed calibration biases, shared across
                # every record; their 0.5 K run drifts are independent by run.
                tamb_nominal = mean(ss.Tamb)
                tamb_tol = max(1.5, 0.004 * abs(tamb_nominal - 273.15)) / tolerance_divisor
                bias15, bias16 = tamb_tol * randn(rng), tamb_tol * randn(rng)
                tamb_calibration = (bias15 + bias16) / 2
                tamb_steady_drift .= 0.25 .* randn(rng, nrow(ss)) .+ 0.25 .* randn(rng, nrow(ss))
                drift_by_id = Dict(id => 0.25 * randn(rng) + 0.25 * randn(rng)
                                   for id in unique(eigenvalues.ID))
                tamb_eigen_drift .= [drift_by_id[id] for id in eigenvalues.ID]
            end""")
body = replace(body, "perturbed.Tw_K = sum(WTS[s] .* perturbed[!, Symbol(s, \"_ss\")]" => """perturbed.Tamb = ss.Tamb .+ tamb_calibration .+ tamb_steady_drift
            perturbed.Tw_K = sum(WTS[s] .* perturbed[!, Symbol(s, "_ss")]""")
body = replace(body, "sensor_draw[sensor] = randn(rng)" =>
    "sensor_draw[sensor] = standard_tolerance_draw(rng, tolerance_distribution)")
body = replace(body, "bias15, bias16 = tamb_tol * randn(rng), tamb_tol * randn(rng)" =>
    "bias15, bias16 = tamb_tol * standard_tolerance_draw(rng, tolerance_distribution), tamb_tol * standard_tolerance_draw(rng, tolerance_distribution)")
body = replace(body, "temperature_shift = sensor_draw[\"Tamb\"] .* ambient_tolerance .+\n                                sensor_draw[\"T3\"] .* outlet_tolerance .+\n                                0.5 .* randn(rng, nrow(eig)) .+\n                                0.5 .* randn(rng, nrow(eig))" => """if propagate_ambient
                eig.Tamb_e .= eig.Tamb_e .+ tamb_calibration .+ tamb_eigen_drift
                temperature_shift = sensor_draw["T3"] .* outlet_tolerance .+
                                    0.5 .* randn(rng, nrow(eig))
            else
                temperature_shift = sensor_draw["Tamb"] .* ambient_tolerance .+
                                    sensor_draw["T3"] .* outlet_tolerance .+
                                    0.5 .* randn(rng, nrow(eig)) .+
                                    0.5 .* randn(rng, nrow(eig))
            end""")
body = replace(body, "return DataFrame(rows)" => "return DataFrame(rows), samples")
include_string(@__MODULE__, body, "receiver_reduction.jl:monte_carlo_sensitivity")
@assert occursin("standard_tolerance_draw(rng, tolerance_distribution)", body)
@assert !occursin("sensor_draw[sensor] = randn(rng)", body)
@assert !occursin("tolerance_divisor=tolerance_divisor", body)
@assert occursin("solve_N_exact(row)", body)

function save_case(label, divisor, distribution, ambient)
    summary, samples = monte_carlo_sensitivity(steady, selected_eigenvalues;
        n=N_SENS, seed=SENS_SEED, rho=1.0,
        tolerance_divisor=divisor, tolerance_distribution=distribution,
        propagate_ambient=ambient)
    CSV.write(joinpath(OUT_DIR, label * "_summary.csv"), summary)
    long = DataFrame(quantity=String[], draw=Int[], value=Float64[])
    for (quantity, values) in samples, (draw, value) in enumerate(values)
        push!(long, (quantity, draw, value))
    end
    CSV.write(joinpath(OUT_DIR, label * "_samples.csv"), long)
    return summary
end

legacy_normal = save_case("legacy_normal", 2.0, :normal, false)
archived = DataFrame(CSV.File(joinpath(@__DIR__, "outputs", "uncertainty.csv")))
archived = archived[archived.rho_mfc .== 1.0, :]
parity_rows = NamedTuple[]
for row in eachrow(legacy_normal)
    reference = archived[archived.quantity .== row.quantity, :]
    @assert nrow(reference) == 1
    value_delta = row.value - reference.value[1]
    sd_delta = row.sd - reference.sd[1]
    push!(parity_rows, (quantity=row.quantity,
                        archive_value=reference.value[1], exact_value=row.value,
                        value_delta=value_delta,
                        archive_sd=reference.sd[1], exact_sd=row.sd,
                        sd_delta=sd_delta))
    # All estimators except profile-corrected NTU are mathematically identical;
    # that exponent uses exact instead of 400-step Heun integration and is
    # expected to differ by the validated discretization error.
    @assert abs(value_delta) < 1e-4
    @assert abs(sd_delta) < 1e-4
end
CSV.write(joinpath(OUT_DIR, "legacy_archive_parity.csv"), DataFrame(parity_rows))

rectangular_legacy = save_case("rectangular_legacy", sqrt(3), :rectangular, false)
normal_ambient = save_case("normal_ambient", 2.0, :normal, true)
rectangular_ambient = save_case("rectangular_ambient", sqrt(3), :rectangular, true)

println("Sensitivity checks complete: $OUT_DIR")
