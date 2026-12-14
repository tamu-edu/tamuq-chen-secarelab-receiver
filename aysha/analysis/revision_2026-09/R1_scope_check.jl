# Numerical scope check for the R1 fixed-conductance/profile discussion.
# Run from this directory with:
#   julia --project=. R1_scope_check.jl

using CSV
using DataFrames
using Statistics
using Printf

begin # Inputs and fixed geometry copied from receiver_reduction.jl
    data = CSV.read(joinpath(@__DIR__, "outputs", "groups.csv"), DataFrame)
    L_REC = 0.137                 # receiver length [m]
    z_nodes = [0.011, 0.058, 0.107] # T8, T12, T11 axial locations [m]
    n_scan = 3201
    N_scan = exp.(range(log(1e-8), log(1e5); length=n_scan))
    profiles = [(rear=rear, front=front)
                for rear in ("const", "half", "linear")
                for front in ("const", "linear")]
end

begin # The wall interpolation and Heun integration match the reduction routines
    function wall_profile(row, zeta; rear="const", front="const")
        z = zeta * L_REC
        temperatures = [row.T8_ss, row.T12_ss, row.T11_ss]
        if z <= z_nodes[1]
            wall = temperatures[1]
        elseif z >= z_nodes[3]
            wall = temperatures[3]
        else
            i = searchsortedlast(z_nodes, z)
            f = (z - z_nodes[i]) / (z_nodes[i + 1] - z_nodes[i])
            wall = temperatures[i] + f * (temperatures[i + 1] - temperatures[i])
        end
        rear_slope = (row.T11_ss - row.T12_ss) / (z_nodes[3] - z_nodes[2])
        front_slope = (row.T12_ss - row.T8_ss) / (z_nodes[2] - z_nodes[1])
        rear == "linear" && z > z_nodes[3] &&
            return row.T11_ss + rear_slope * (z - z_nodes[3])
        rear == "half" && z > z_nodes[3] &&
            return row.T11_ss + 0.5 * rear_slope * (z - z_nodes[3])
        front == "linear" && z < z_nodes[1] &&
            return row.T8_ss - front_slope * (z_nodes[1] - z)
        return wall
    end

    function Tg_exit(N, row; rear="const", front="const", steps=400)
        Tg = Float64(row.Tamb)
        dz = 1 / steps
        for index in 0:(steps - 1)
            left = index * dz
            right = (index + 1) * dz
            k1 = N * (wall_profile(row, left; rear, front) - Tg)
            k2 = N * (wall_profile(row, right; rear, front) - (Tg + dz * k1))
            Tg += dz * (k1 + k2) / 2
        end
        return Tg
    end

    function Tg_exit(N, row, wall_values; steps=400)
        Tg = Float64(row.Tamb)
        dz = 1 / steps
        for index in 1:steps
            left_wall, right_wall = wall_values[index], wall_values[index + 1]
            k1 = N * (left_wall - Tg)
            k2 = N * (right_wall - (Tg + dz * k1))
            Tg += dz * (k1 + k2) / 2
        end
        return Tg
    end

    # Exact segment update for the same continuous ODE when wall temperature
    # is piecewise linear. This avoids explicit-Heun instability at high N.
    function Tg_exit_piecewise(N, row; rear="const", front="const")
        zeta_nodes = [0.0; z_nodes ./ L_REC; 1.0]
        wall_nodes = [wall_profile(row, zeta; rear, front) for zeta in zeta_nodes]
        Tg = Float64(row.Tamb)
        for i in 1:(length(zeta_nodes) - 1)
            dz = zeta_nodes[i + 1] - zeta_nodes[i]
            slope = (wall_nodes[i + 1] - wall_nodes[i]) / dz
            offset = slope / N
            Tg = wall_nodes[i + 1] - offset +
                 (Tg - wall_nodes[i] + offset) * exp(-N * dz)
        end
        return Tg
    end

    function bisect_root(f, left, right; tolerance=1e-11, max_iterations=120)
        fleft = f(left)
        for _ in 1:max_iterations
            middle = (left + right) / 2
            fmiddle = f(middle)
            if abs(fmiddle) < 1e-10 || (right - left) < tolerance * max(1.0, middle)
                return middle
            end
            if signbit(fleft) == signbit(fmiddle)
                left, fleft = middle, fmiddle
            else
                right = middle
            end
        end
        return (left + right) / 2
    end

    function positive_roots(row, profile; steps=400)
        residual(N) = Tg_exit_piecewise(N, row; profile...) - row.T3_ss
        values = residual.(N_scan)
        brackets = Tuple{Float64,Float64}[]
        for i in 1:(length(N_scan) - 1)
            if isfinite(values[i]) && isfinite(values[i + 1]) &&
               signbit(values[i]) != signbit(values[i + 1])
                push!(brackets, (N_scan[i], N_scan[i + 1]))
            end
        end
        roots = [bisect_root(residual, a, b) for (a, b) in brackets]
        return unique(roots), brackets
    end

    function heun_root_near(row, profile, N_reference; steps=400)
        wall_values = [wall_profile(row, index / steps; profile...)
                       for index in 0:steps]
        residual(N) = Tg_exit(N, row, wall_values; steps) - row.T3_ss
        left, right = 0.8 * N_reference, 1.2 * N_reference
        signbit(residual(left)) == signbit(residual(right)) &&
            error("Heun root did not bracket near exact root: $(row.ID), $(profile)")
        return bisect_root(residual, left, right)
    end

    function loglog_slope(x, y)
        lx, ly = log.(Float64.(x)), log.(Float64.(y))
        return sum((lx .- mean(lx)) .* (ly .- mean(ly))) /
               sum(abs2, lx .- mean(lx))
    end
end

begin # Scan all positive N for every run and all six wall extrapolations
    rows_out = NamedTuple[]
    summaries = NamedTuple[]
    for profile in profiles
        root_counts = Int[]
        N400_primary = Float64[]
        N800_primary = Float64[]
        N_exact_primary = Float64[]
        Re_primary = Float64[]
        N_upper = Float64[]
        Re_upper = Float64[]
        for row in eachrow(data)
            roots_exact, _ = positive_roots(row, profile; steps=400)
            push!(root_counts, length(roots_exact))
            if length(roots_exact) > 1
                push!(N_upper, last(roots_exact))
                push!(Re_upper, row.Re)
            end
            primary_exact = isempty(roots_exact) ? missing : first(roots_exact)
            primary = ismissing(primary_exact) ? missing :
                heun_root_near(row, profile, primary_exact; steps=400)
            primary800 = ismissing(primary_exact) ? missing :
                heun_root_near(row, profile, primary_exact; steps=800)
            push!(rows_out, (profile="$(profile.rear)_$(profile.front)", ID=row.ID,
                Re=row.Re, roots_exact=join([@sprintf("%.9g", root) for root in roots_exact], ";"),
                root_count=length(roots_exact),
                max_abs_residual=isempty(roots_exact) ? missing :
                    maximum(abs(Tg_exit_piecewise(root, row; profile...) - row.T3_ss)
                            for root in roots_exact),
                N_first_exact=primary_exact,
                N_first_400=primary, N_first_800=primary800,
                delta_first=ismissing(primary) || ismissing(primary800) ? missing :
                    abs(primary800 - primary)))
            if !ismissing(primary) && !ismissing(primary800)
                push!(N400_primary, primary)
                push!(N800_primary, primary800)
                push!(N_exact_primary, primary_exact)
                push!(Re_primary, row.Re)
            end
        end
        beta400 = length(N400_primary) >= 2 ? loglog_slope(Re_primary, N400_primary) : NaN
        beta800 = length(N800_primary) >= 2 ? loglog_slope(Re_primary, N800_primary) : NaN
        beta_exact = length(N_exact_primary) >= 2 ?
            loglog_slope(Re_primary, N_exact_primary) : NaN
        beta_upper = length(N_upper) >= 2 ? loglog_slope(Re_upper, N_upper) : NaN
        push!(summaries, (profile="$(profile.rear)_$(profile.front)",
            runs=length(root_counts), zero_roots=count(==(0), root_counts),
            one_root=count(==(1), root_counts), multiple_roots=count(>(1), root_counts),
            fitted_runs=length(N400_primary), exponent_400=beta400,
            exponent_800=beta800, exponent_exact=beta_exact,
            exponent_delta=abs(beta800-beta400),
            upper_branch_runs=length(N_upper), exponent_upper_subset=beta_upper,
            max_N_delta=isempty(N400_primary) ? NaN : maximum(abs.(N800_primary .- N400_primary))))
    end
    output_dir = joinpath(@__DIR__, "R1_scope_outputs")
    mkpath(output_dir)
    CSV.write(joinpath(output_dir, "R1_scope_roots.csv"), DataFrame(rows_out))
    CSV.write(joinpath(output_dir, "R1_scope_summary.csv"), DataFrame(summaries))
    println("Wrote scope scan outputs to ", output_dir)
    show(DataFrame(summaries); allrows=true, allcols=true)
    println()
end
