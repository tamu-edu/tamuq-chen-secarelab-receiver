"""
R2-4 two-path sensitivity for the heated receiver.

    julia --project=. flow_sensitivity.jl [raw_dir] [output_dir]

Anchor a uniform axial core conductance at the highest total flow of each
irradiance, then invert the mixed-outlet enthalpy for the bypass fraction in
each run. Treat the bypass temperature and high-flow bypass fraction as
scenario inputs. Read only the logger files and write separate R2-4 results.
"""

let previous = isdefined(@__MODULE__, :RECEIVER_REDUCTION_INCLUDE_ONLY) ?
               getfield(@__MODULE__, :RECEIVER_REDUCTION_INCLUDE_ONLY) : false
    global RECEIVER_REDUCTION_INCLUDE_ONLY = true
    try
        include(joinpath(@__DIR__, "R1_receiver_reduction.jl"))
    finally
        global RECEIVER_REDUCTION_INCLUDE_ONLY = previous
    end
end

length(ARGS) <= 2 || error("Usage: flow_sensitivity.jl [raw_dir] [output_dir]")
raw_dir = isempty(ARGS) ? normpath(joinpath(@__DIR__, "..", "RAW")) : abspath(ARGS[1])
out_dir = length(ARGS) < 2 ? joinpath(@__DIR__, "R1_flow_sensitivity_outputs") : abspath(ARGS[2])

const BYPASS_PREHEAT_K = (0.0, 50.0, 100.0)
const ANCHOR_BYPASS_FRACTIONS = (0.0, 0.10)
const WALL_ZETA = [0.0; wall_positions ./ L_REC; 1.0]
const ENTHALPY_ABS_TOL = 1e-5 # J/kg

# Retain every bracketed root, including the endpoints. Integrating a
# nonuniform wall can make the core outlet non-monotone in conductance.
function bracketed_roots(residual, grid)
    values = residual.(grid)
    roots = Float64[]
    for i in eachindex(grid)
        value = values[i]
        if abs(value) <= ENTHALPY_ABS_TOL
            push!(roots, grid[i])
        elseif i < length(grid) && abs(values[i + 1]) > ENTHALPY_ABS_TOL &&
               signbit(value) != signbit(values[i + 1])
            push!(roots, find_zero(residual, (grid[i], grid[i + 1]), Roots.Brent()))
        end
    end
    return roots
end

wall_nodes(row) = [wall_profile(row, z) for z in WALL_ZETA]
heat_capacity_rate(row) = (row.mdot_gs / 1000) * cp_air(row.Tg_bar) # W/K, before splitting

function core_exit(row, wall, conductance, fraction)
    N = conductance / ((1 - fraction) * heat_capacity_rate(row))
    return piecewise_exit(N, row.Tamb, WALL_ZETA, wall)
end

function mixed_enthalpy(row, wall, G, fraction, bypass_enthalpy)
    fraction == 1 && return bypass_enthalpy # limit of vanishing core flow
    core_enthalpy = h_gas(row.Tamb, core_exit(row, wall, G, fraction))
    return (1 - fraction) * core_enthalpy + fraction * bypass_enthalpy
end

# Laminar core friction proxy from the R1 pressure model, evaluated with the
# fitted core flow and its own axial gas temperature rather than with DP1.
function core_friction_mbar(row, G, fraction)
    fraction == 1 && return 0.0
    N = G / ((1 - fraction) * heat_capacity_rate(row))
    z, temperature = Tg_profile(N, row; steps=max(400, ceil(Int, N)))
    mass_flux = (1 - fraction) * row.mdot_gs / (1000 * N_CH * A_CH)
    return PO_SQUARE * mass_flux * R_AIR / (200 * D_H^2 * P_STD) *
           trapz(z, mu_air(temperature) .* temperature)
end

function infer_bypass(row, anchor, anchor_fraction, preheat, G)
    entry = (irradiance_kWm2=row.Io_kWm2, run=row.ID, anchor_run=anchor.ID,
             anchor_fraction=anchor_fraction, bypass_preheat_K=preheat,
             core_G_W_K=G, total_slpm=row.q_slpm, measured_outlet_K=row.T3_ss)
    roots = Float64[]
    if !ismissing(G)
        wall = wall_nodes(row)
        target = h_gas(row.Tamb, row.T3_ss)
        bypass_enthalpy = h_gas(row.Tamb, row.Tamb + preheat)
        residual(fraction) = mixed_enthalpy(row, wall, G, fraction, bypass_enthalpy) - target
        roots = bracketed_roots(residual, range(0.0, 1.0; length=401))
        single_error = core_exit(row, wall, G, 0.0) - row.T3_ss
        max_residual = isempty(roots) ? missing : maximum(abs.(residual.(roots)))
    else
        single_error = missing
        max_residual = missing
    end
    # When the inverse is ambiguous, keep the roots and leave the hydraulic
    # comparison undefined for that run.
    fraction = length(roots) == 1 ? only(roots) : missing
    status = ismissing(G) ? "anchor_infeasible" :
             isempty(roots) ? "no_bypass_solution" :
             length(roots) == 1 ? "unique" : "multiple_bypass_solutions"
    return merge(entry, (status=status, root_count=length(roots), roots=join(roots, ";"),
        bypass_fraction=fraction, bypass_slpm=fraction * row.q_slpm,
        no_bypass_outlet_error_K=single_error, max_enthalpy_residual_J_kg=max_residual,
        core_friction_mbar=ismissing(fraction) ? missing : core_friction_mbar(row, G, fraction)))
end

function pressure_order_reversals(rows)
    usable = [r for r in rows if !ismissing(r.bypass_fraction)]
    # A fixed passive clearance requires bypass flow to rise with pressure.
    # Count reversed pairs using the calculated friction proxy.
    return sum((a.core_friction_mbar > b.core_friction_mbar + 1e-6 &&
                a.bypass_slpm < b.bypass_slpm - 1e-6 for a in usable, b in usable); init=0)
end

println("Reducing the heating logger files for the R2-4 bypass sensitivity ...")
groups = dimensionless(reduce_steady(raw_dir, HEATING))
sort!(groups, [:Io_kWm2, :q_slpm]; rev=[true, false])
case_rows = NamedTuple[]
summary_rows = NamedTuple[]

for group in groupby(groups, :Io_kWm2)
    anchor = last(eachrow(group))
    wall = wall_nodes(anchor)
    anchor_target = h_gas(anchor.Tamb, anchor.T3_ss)
    for fraction in ANCHOR_BYPASS_FRACTIONS, preheat in BYPASS_PREHEAT_K
        bypass_enthalpy = h_gas(anchor.Tamb, anchor.Tamb + preheat)
        anchor_residual(N) = (1 - fraction) * h_gas(anchor.Tamb,
            piecewise_exit(N, anchor.Tamb, WALL_ZETA, wall)) + fraction * bypass_enthalpy - anchor_target
        anchor_roots = bracketed_roots(anchor_residual, exp.(range(log(1e-8), log(1e5); length=1601)))
        G = isempty(anchor_roots) ? missing : first(anchor_roots) * (1 - fraction) * heat_capacity_rate(anchor)
        rows = [infer_bypass(row, anchor, fraction, preheat, G) for row in eachrow(group)]
        append!(case_rows, rows)
        fractions = collect(skipmissing([r.bypass_fraction for r in rows]))
        push!(summary_rows, (irradiance_kWm2=anchor.Io_kWm2, anchor_run=anchor.ID,
            anchor_fraction=fraction, bypass_preheat_K=preheat, core_G_W_K=G,
            anchor_root_count=length(anchor_roots),
            min_bypass_fraction=isempty(fractions) ? missing : minimum(fractions),
            max_bypass_fraction=isempty(fractions) ? missing : maximum(fractions),
            lowest_flow_run=first(rows).run, lowest_flow_fraction=first(rows).bypass_fraction,
            highest_flow_fraction=last(rows).bypass_fraction,
            runs_with_unique_solution=length(fractions),
            no_solution_runs=join([r.run for r in rows if r.root_count == 0], ";"),
            multiple_solution_runs=join([r.run for r in rows if r.root_count > 1], ";"),
            pressure_order_reversals=pressure_order_reversals(rows),
            pressure_order_reversals_without_anchor=pressure_order_reversals(rows[1:end-1])))
    end
end

mkpath(out_dir)
CSV.write(joinpath(out_dir, "bypass_by_run.csv"), DataFrame(case_rows))
summary = DataFrame(summary_rows)
CSV.write(joinpath(out_dir, "bypass_summary.csv"), summary)
show(select(summary, :irradiance_kWm2, :anchor_fraction, :bypass_preheat_K,
            :lowest_flow_fraction, :max_bypass_fraction, :runs_with_unique_solution,
            :pressure_order_reversals_without_anchor); allrows=true, allcols=true)
println("\nWrote R2-4 flow sensitivity results to ", out_dir)
