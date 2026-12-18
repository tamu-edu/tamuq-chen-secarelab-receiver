"""
Figures 3--7 and S1 for the SiC volumetric-receiver manuscript. R1 revision.
Run R1_receiver_reduction.jl first to prepare the R1 figure inputs.

    julia --project=. R1_make_figures.jl --out R1_outputs --fig figures
"""

begin # libraries and shared reduction equations
    using CSV
    using DataFrames
    using GLM
    using JSON3
    using Printf
    using PythonPlot
    using PythonPlot.PythonCall: pyconvert
    using Statistics

    # Import the reduction equations without launching the reduction. This flag
    # is needed because VS Code executes Julia files through `include`.
    let previous = isdefined(@__MODULE__, :RECEIVER_REDUCTION_INCLUDE_ONLY) ?
                   getfield(@__MODULE__, :RECEIVER_REDUCTION_INCLUDE_ONLY) : false
        global RECEIVER_REDUCTION_INCLUDE_ONLY = true
        try
            include(joinpath(@__DIR__, "R1_receiver_reduction.jl"))
        finally
            global RECEIVER_REDUCTION_INCLUDE_ONLY = previous
        end
    end

    plt = PythonPlot
    mpl = PythonPlot.matplotlib
end

begin # plotting constants
    FIGURE_DPI = 300
    FIGURE_WIDTH_IN = 2126 / FIGURE_DPI # 180 mm at the output resolution
    series_color = Dict(
        456 => "#1f4e79",
        304 => "#c1666b",
        256 => "#8f9779",
    )
    flux_levels = Tuple(round.(Int, FLUXES ./ 1e3))

    cooling_color = Dict(
        "C69" => "#1f4e79",
        "C80" => "#c1666b",
        "C81" => "#8f9779",
    )
    cooling_flow = COOLING_FLOWS

    reference_color = Dict(
        "front wall only" => "#7a3b2e",
        "mid wall only" => "#c1666b",
        "wall quadrature" => "#1f4e79",
        "interior probes" => "#8f9779",
        "rear wall only" => "#3f5c3a",
        "wall+interior mean" => "#6b7f9e",
    )
    reference_order = (
        "front wall only",
        "mid wall only",
        "wall quadrature",
        "wall+interior mean",
        "interior probes",
        "rear wall only",
    )
end

begin # execution paths
    MAKE_FIGURES_RUN = !isdefined(@__MODULE__, :MAKE_FIGURES_INCLUDE_ONLY) ||
                       !getfield(@__MODULE__, :MAKE_FIGURES_INCLUDE_ONLY)

    if MAKE_FIGURES_RUN
        let options = Dict(
                "out" => joinpath(@__DIR__, "R1_outputs"),
                "fig" => joinpath(@__DIR__, "figures"),
            ), position = 1
            while position <= length(ARGS)
                argument = ARGS[position]
                startswith(argument, "--") || error("unknown argument: $argument")
                if occursin('=', argument)
                    key, value = split(argument[3:end], '='; limit=2)
                    options[key] = value
                else
                    position == length(ARGS) && error("missing value for $argument")
                    options[argument[3:end]] = ARGS[position + 1]
                    position += 1
                end
                position += 1
            end
            global out_dir = abspath(options["out"])
            global fig_dir = abspath(options["fig"])
        end

        mkpath(fig_dir)
        println("Running R1_make_figures.jl")
        println("  reduction archive: ", out_dir)
        println("  figures:           ", fig_dir)
        flush(stdout)
    end
end

begin # manuscript plotting style
    if MAKE_FIGURES_RUN
        mpl.rcParams.update(Dict(
            "font.size" => 9,
            "axes.titlesize" => 9,
            "axes.labelsize" => 11,
            "xtick.labelsize" => 11,
            "ytick.labelsize" => 11,
            "legend.fontsize" => 11,
            "legend.title_fontsize" => 11,
            "axes.spines.top" => false,
            "axes.spines.right" => false,
            "axes.linewidth" => 0.8,
            "xtick.major.width" => 0.8,
            "ytick.major.width" => 0.8,
            "figure.dpi" => 110,
            "savefig.dpi" => FIGURE_DPI,
            "lines.markeredgewidth" => 0,
            "font.family" => "sans-serif",
            "mathtext.default" => "regular",
        ))
    end

    function panel_letter(axis, letter)
        axis.text(
            0, 1.02, letter;
            transform=axis.transAxes,
            fontsize=10,
            fontweight="bold",
            va="bottom",
            ha="left",
        )
    end

    function finish_figure(figure, path; layout_rect=(0, 0, 1, 1), w_pad=1.08)
        if !isnothing(layout_rect)
            figure.tight_layout(; rect=layout_rect, w_pad)
        end
        figure.savefig(path; dpi=FIGURE_DPI)
        plt.close()
        println("wrote ", basename(path))
    end

    function suppress_minor_labels(axis; x=true, y=false)
        x && axis.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        y && axis.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    end
end

begin # figure inputs from the R1 reduction
    if MAKE_FIGURES_RUN
        report = JSON3.read(
            read(joinpath(out_dir, "results.json"), String),
            Dict{String,Any},
        )
        haskey(report, "similarity_scaling") || error("Run R1_receiver_reduction.jl for this archive")
        groups = CSV.read(joinpath(out_dir, "groups.csv"), DataFrame)
        eigenvalues = CSV.read(joinpath(out_dir, "eigenvalues.csv"), DataFrame)
        cooling_data = CSV.read(joinpath(out_dir, "cooling_decays.csv"), DataFrame)
        master_curves = CSV.read(joinpath(out_dir, "master_curves.csv"), DataFrame)
        reference_points = CSV.read(joinpath(out_dir, "reference_points.csv"), DataFrame)
        pressure_drop = CSV.read(joinpath(out_dir, "pressure_drop.csv"), DataFrame)
    end
end

begin # small data-selection helpers
    function flux_subset(groups, flux)
        selected = groups[isapprox.(groups.Io_kWm2, flux), :]
        sort!(selected, :q_slpm)
        return selected
    end
    # GLM includes the full coefficient covariance in these pointwise
    # confidence intervals for the mean log response.
    function pooled_powerlaw_band(reynolds, response, grid)
        model = lm(hcat(ones(length(reynolds)), log.(reynolds)), log.(response))
        interval = predict(model, hcat(ones(length(grid)), log.(grid)); interval=:confidence)
        return (fitted=exp.(interval.prediction), lower=exp.(interval.lower),
                upper=exp.(interval.upper), exponent=coef(model)[2])
    end
end

begin # Figure 3: steady temperature field
    if MAKE_FIGURES_RUN
        figure, axes = plt.subplots(1, 3; figsize=(FIGURE_WIDTH_IN, 3.25), sharey=true)
        for (axis, flux) in zip(axes, flux_levels)
            data = flux_subset(groups, flux)
            for (column, marker) in
                ((:T8_ss, "o"), (:T12_ss, "s"), (:T11_ss, "^"), (:T3_ss, "o"))
                gas_temperature = column == :T3_ss
                axis.plot(
                    data.q_slpm, data[!, column]; # .- 273.15; correct to [K]
                    color=series_color[flux], marker=marker, ls="-", ms=3.8, lw=1.1,
                    mfc=gas_temperature ? "none" : series_color[flux],
                    mec=series_color[flux], mew=gas_temperature ? 1.0 : 0.0,
                )
            end
            axis.set_xlabel(raw"$q$ [sL min$^{-1}$]")
        end
        axes[0].set_ylabel(raw"Steady temperature [K]")

        handles = [
            mpl.lines.Line2D(
                [], [];
                color="0.3", marker=marker, ls="-", ms=3.8,
                mfc=fill_color, mec="0.3", mew=edge_width, lw=1.1,
            )
            for (marker, fill_color, edge_width) in
                (("o", "0.3", 0.0), ("s", "0.3", 0.0),
                 ("^", "0.3", 0.0), ("o", "none", 1.0))
        ]
        axes[2].legend(
            handles,
            ["T8, wall 11mm", "T12, wall 58mm", "T11, wall 107mm", "T3, gas outlet"];
            frameon=false, loc="upper right", handlelength=1.,
        )
        for (axis, letter) in zip(axes, ("a", "b", "c"))
            panel_letter(axis, letter)
        end
        finish_figure(figure, joinpath(fig_dir, "R1_fig3_steady_field.png"))
    end
end

begin # Figure 5: apparent Nusselt number and transfer units (legacy output filename)
    if MAKE_FIGURES_RUN
        apparent = report["nusselt"]
        exponent = Float64(apparent["exponent"])
        reynolds_line = range(extrema(groups.Re)...; length=120)

        figure, axes = plt.subplots(1, 2; figsize=(FIGURE_WIDTH_IN, 3.35))
        Nu_axis, NTU_axis = axes

        for flux in flux_levels
            data = flux_subset(groups, flux)
            Nu_axis.plot(
                data.Re, data.Nu, "o";
                color=series_color[flux], ms=4.5,
                label=string(flux, raw" kW m$^{-2}$"),
            )
        end

        grouped = apparent["grouped"]
        grouped_exponent = Float64(grouped["exponent"])
        for flux in flux_levels
            data = flux_subset(groups, flux)
            local_reynolds = collect(range(
                minimum(data.Re),
                maximum(data.Re);
                length=40,
            ))
            grouped_prefactor = Float64(grouped["prefactors"][string(flux)])
            Nu_axis.plot(
                local_reynolds,
                grouped_prefactor .* local_reynolds .^ grouped_exponent,
                "-";
                color=series_color[flux], lw=1.5, zorder=2,
            )
        end
        Nu_band = pooled_powerlaw_band(groups.Re, groups.Nu, reynolds_line)
        isapprox(Nu_band.exponent, exponent; atol=1e-10) || error("Pooled Nu slope differs from archive")
        Nu_axis.fill_between(
            reynolds_line, Nu_band.lower, Nu_band.upper;
            color="0.35", alpha=0.24, lw=0, zorder=1,
        )
        Nu_axis.plot(
            reynolds_line, Nu_band.fitted, "--";
            color="0.25", lw=1.2, zorder=2.2,
        )
        Nu_axis.axhspan(2.976, 3.608; color="0.85", zorder=0)
        Nu_axis.axhline(3.091; ls="--", color="0.55", lw=1.4)
        Nu_axis.set_xscale("log")
        Nu_axis.set_yscale("log")
        Nu_axis.set_xlim(20, 110)
        Nu_axis.set_ylim(0.02, 6.5)
        Nu_axis.set_xticks([25, 50, 100])
        Nu_axis.set_xticklabels(["25", "50", "100"])
        suppress_minor_labels(Nu_axis)
        Nu_axis.set_xlabel(raw"Nominal Reynolds number, $Re_{\rm nom}$")
        Nu_axis.set_ylabel(raw"Apparent Nusselt number, $Nu$")
        Nu_axis.text(22, 3.8, raw"$Nu_{H2}=3.09$"; color="0.35", va="bottom")
        fit_handles = [
            mpl.lines.Line2D([], []; color="0.25", ls=style, lw=1.4)
            for style in ("-", "--")
        ]
        flux_handles, flux_labels = Nu_axis.get_legend_handles_labels()
        fit_labels = [
            @sprintf("Grouped \$Re_{\\rm nom}^{%.3f}\$", grouped_exponent),
            @sprintf("Pooled \$Re_{\\rm nom}^{%.3f}\$", exponent),
        ]
        Nu_axis.legend(
            vcat(collect(flux_handles), fit_handles),
            vcat(collect(flux_labels), fit_labels);
            loc="upper left", bbox_to_anchor=(0, 0.85), frameon=false,
            handlelength=1.4, labelspacing=0.28,
        )

        groups.NTU_corr = Float64.(report["ntu_profile"]["NTU_corr"])
        corrected_exponent = Float64(report["ntu_profile"]["exponent"])
        NTU_band = pooled_powerlaw_band(groups.Re, groups.NTU_corr, reynolds_line)
        isapprox(NTU_band.exponent, corrected_exponent; atol=1e-10) ||
            error("Pooled profile-inferred transfer-unit slope differs from archive")
        for flux in flux_levels
            data = flux_subset(groups, flux)
            NTU_axis.plot(
                data.Re, data.NTU, "o";
                mfc="none", mec=series_color[flux], ms=4.5, mew=1.0,
            )
            NTU_axis.plot(
                data.Re, data.NTU_corr, "o";
                color=series_color[flux], ms=4.5,
            )
        end
        NTU_axis.fill_between(
            reynolds_line, NTU_band.lower, NTU_band.upper;
            color="0.25", alpha=0.24, lw=0, zorder=1,
        )
        NTU_axis.plot(
            reynolds_line, NTU_band.fitted, "-";
            color="0.25", lw=1.6,
            label=@sprintf("Pooled \$Re_{\\rm nom}^{%+.3f}\$", corrected_exponent),
        )
        NTU_axis.plot(
            reynolds_line,
            1.31 .* (reynolds_line ./ 72.5) .^ -1.0,
            "--";
            color="0.55", lw=1.4, label=raw"Fixed conductance $Re_{\rm nom}^{-1}$",
        )
        NTU_axis.set_xscale("log")
        NTU_axis.set_yscale("log")
        NTU_axis.set_xlim(20, 110)
        NTU_axis.set_ylim(0.28, 3.0)
        NTU_axis.set_xticks([25, 50, 100])
        NTU_axis.set_xticklabels(["25", "50", "100"])
        NTU_axis.set_yticks([0.5, 1, 2])
        NTU_axis.set_yticklabels(["0.5", "1", "2"])
        suppress_minor_labels(NTU_axis; y=true)
        NTU_axis.set_xlabel(raw"Nominal Reynolds number, $Re_{\rm nom}$")
        NTU_axis.set_ylabel(raw"Transfer units, $N$")
        for (face_color, label) in (("0.3", raw"$N_{\rm prof}$"), ("none", raw"$NTU_{\rm app}$"))
            NTU_axis.plot([], [], "o"; mfc=face_color, mec="0.3", ms=4.5, mew=1, label)
        end
        NTU_axis.legend(; loc="lower left", frameon=false, handlelength=1.5, labelspacing=0.28)

        panel_letter(Nu_axis, "a")
        panel_letter(NTU_axis, "b")
        finish_figure(figure, joinpath(fig_dir, "R1_fig5_inversion_ltne.png"))
    end
end

begin # Figure 4: temperature inversion and probe deficits (legacy output filename)
    if MAKE_FIGURES_RUN
        figure, axes = plt.subplots(1, 3; figsize=(FIGURE_WIDTH_IN, 3.4))
        flow_axis, effectiveness_axis, deficit_axis = axes
        effectiveness_axis.sharey(flow_axis)
        effectiveness_axis.tick_params(; labelleft=false)
        crossing_effectiveness = Float64[]

        for flux in flux_levels
            data = flux_subset(groups, flux)
            crossing = report["crossings"][string(flux)]
            q_value = get(crossing, "q_local", nothing)
            eps_value = get(crossing, "eps_local", nothing)
            q_local = isnothing(q_value) ? NaN : Float64(q_value)
            eps_local = isnothing(eps_value) ? NaN : Float64(eps_value)

            flow_axis.plot(
                data.q_slpm, data.I_vol, "o-";
                color=series_color[flux], ms=4, lw=1.1,
            )
            effectiveness_axis.plot(
                data.eps, data.I_vol, "o";
                color=series_color[flux], ms=4.5, label=string(flux, raw" kW m$^{-2}$"),
            )
            deficit_axis.plot(
                data.Re, data.Lam107, "o-";
                color=series_color[flux], ms=4, lw=1.1,
            )
            deficit_axis.plot(
                data.Re, data.Lam58, "s--";
                color=series_color[flux], ms=3.4, lw=1.0, mfc="white",
                mec=series_color[flux], mew=1.0,
            )

            if isfinite(q_local)
                flow_axis.plot([q_local], [0], "^"; color=series_color[flux], ms=7, zorder=5)
            end
            if isfinite(eps_local)
                effectiveness_axis.plot(
                    [eps_local], [0], "^";
                    color=series_color[flux], ms=7, zorder=5,
                )
                push!(crossing_effectiveness, eps_local)
            end
        end

        flow_axis.axhline(0; color="0.6", lw=0.8, zorder=0)
        effectiveness_axis.axhline(0; color="0.6", lw=0.8, zorder=0)
        flow_axis.set_xlabel(raw"$q$ [sL min$^{-1}$]")
        flow_axis.set_ylabel(raw"$T_{12}-T_8$ [K]")

        if !isempty(crossing_effectiveness)
            lower = minimum(crossing_effectiveness)
            upper = maximum(crossing_effectiveness)
            effectiveness_axis.axvspan(lower, upper; color="0.85", zorder=0)
            effectiveness_axis.text(
                0.5 * (lower + upper), 0.97, raw"$\varepsilon^*$";
                transform=effectiveness_axis.get_xaxis_transform(),
                ha="center", va="top", color="0.3",
            )
        end
        effectiveness_axis.set_xlabel(raw"Effectiveness, $\varepsilon$")
        figure.legend(; loc="upper center", ncol=3, frameon=false, handlelength=0.8)

        deficit_axis.set_xlabel(raw"Nominal $Re_{\rm nom}$")
        deficit_axis.set_ylabel(raw"Probe deficit, $\Lambda$")
        deficit_axis.text(26, 0.092, raw"$\Lambda_{107}$"; ha="left", color="0.25")
        deficit_axis.text(90, 0.040, raw"$\Lambda_{58}$"; ha="right", color="0.45")

        for (axis, letter) in zip(axes, ("a", "b", "c"))
            panel_letter(axis, letter)
        end
        figure.tight_layout(; rect=(0, 0, 1, 0.91), w_pad=0.3)
        # The shared ordinate lets the first two panels use the space
        # that panel (c) needs for its own ordinate and tick labels.
        left, bottom, width, height = pyconvert(NTuple{4,Float64}, flow_axis.get_position().bounds)
        middle, _, middle_width, _ = pyconvert(NTuple{4,Float64}, effectiveness_axis.get_position().bounds)
        gap = middle - (left + width)
        extra_width = max(0, gap - 0.04) / 2
        flow_axis.set_position((left, bottom, width + extra_width, height))
        effectiveness_axis.set_position((middle - extra_width, bottom,
                                         middle_width + extra_width, height))
        finish_figure(figure, joinpath(fig_dir, "R1_fig4_assembly_limitation.png"); layout_rect=nothing)
    end
end

begin # Figure 6: transient eigenvalue identification
    if MAKE_FIGURES_RUN
        figure, axes = plt.subplots(1, 3; figsize=(FIGURE_WIDTH_IN, 3.6))
        cooling_axis, eigenvalue_axis, collapse_axis = axes
        cooling_styles = Dict("C69" => "-", "C80" => "--", "C81" => ":")

        for run_group in groupby(cooling_data, :ID)
            ID = String(first(run_group.ID))
            for sensor_group in groupby(run_group, :sensor)
                cooling_axis.semilogy(
                    sensor_group.t ./ 60,
                    max.(sensor_group.theta, 1e-2);
                    color=cooling_color[ID], ls=cooling_styles[ID], lw=0.9, alpha=0.75,
                )
            end
        end
        cooling_axis.set_xlabel("Time [min]")
        cooling_axis.set_ylabel(raw"Normalised excess, $\theta/\theta_0$")
        cooling_axis.set_ylim(1e-1, 1.4)
        cooling_axis.set_xlim(0, 105)
        cooling_axis.set_yticks([0.1, 0.2, 0.5, 1.0])
        cooling_axis.set_yticklabels(["0.1", "0.2", "0.5", "1"])
        suppress_minor_labels(cooling_axis; x=false, y=true)
        for ID in ("C69", "C80", "C81")
            cooling_axis.plot(
                [], [];
                color=cooling_color[ID], ls=cooling_styles[ID], lw=1.4,
                label=string(cooling_flow[ID]),
            )
        end
        cooling_axis.legend(; title=raw"sL min$^{-1}$", loc="upper right", frameon=false,
                            handlelength=1.8)

        identification_series = (
            ("cool", "o", "#1f4e79", "cooling_matched_eps"),
            ("heat", "s", "#c1666b", "heating_deep"),
            ("heat6", "^", "#8f9779", "heating_all6"),
        )
        for (phase, marker, color, key) in identification_series
            selected = eigenvalues[
                (eigenvalues.phase .== phase) .& .!ismissing.(eigenvalues.lam),
                :,
            ]
            lambda = Float64.(selected.lam)
            x_values = phase == "cool" ? Float64.(selected.x_matched) : Float64.(selected.x)
            if phase == "cool"
                eigenvalue_axis.plot(
                    Float64.(selected.x), lambda .* 1e3, marker;
                    mfc="none", mec=color, ms=4.2, mew=1.0,
                )
            end
            eigenvalue_axis.plot(
                x_values, lambda .* 1e3, marker;
                color=color, ms=4.2,
            )

            exchange = collect(range(0.04, 0.32; length=20))
            fit = report["identification"][key]
            eigenvalue_axis.plot(
                exchange,
                (exchange .+ Float64(fit["K_loss"])) ./ Float64(fit["C_eff"]) .* 1e3,
                "-";
                color=color, lw=1.2,
            )
        end
        eigenvalue_axis.set_xlabel(raw"$\varepsilon\,\dot m c_p$ [W K$^{-1}$]")
        eigenvalue_axis.set_ylabel(raw"$\lambda$ [$10^{-3}$ s$^{-1}$]")
        eigenvalue_handles = [
            mpl.lines.Line2D(
                [], []; ls="none", marker, ms=4.5, mfc=face, mec=color, mew=1,
            )
            for (marker, color, face) in
                (("o", "#1f4e79", "#1f4e79"), ("o", "#1f4e79", "none"),
                 ("s", "#c1666b", "#c1666b"), ("^", "#8f9779", "#8f9779"))
        ]
        figure.legend(
            eigenvalue_handles, ["Matched cooling", "Pooled cooling", "Deep + T3", "All six"];
            loc="upper center", ncol=2,
            frameon=false, handlelength=0.8, labelspacing=0.28, columnspacing=0.9,
        )

        for (signal, line_style, color, label) in
            (("wall", "-", "0.35", "Wall"), ("gas", "--", "#c1666b", "Gas outlet"))
            signal_data = master_curves[master_curves.signal .== signal, :]
            for run_group in groupby(signal_data, :ID)
                collapse_axis.plot(
                    run_group.tstar, run_group.theta, line_style;
                    color=color, lw=0.6, alpha=0.8,
                )
            end
            collapse_axis.plot([], [], line_style; color, lw=1.4, label)
        end
        collapse_axis.set_xlim(0, 2.2)
        collapse_axis.set_ylim(0, 1.08)
        collapse_axis.set_xlabel(raw"Rescaled time, $t^*$")
        collapse_axis.set_ylabel(raw"Normalised rise, $\theta^*$")
        collapse_axis.legend(; loc="lower right", frameon=false, handlelength=1.7)

        for (axis, letter) in zip(axes, ("a", "b", "c"))
            panel_letter(axis, letter)
        end
        finish_figure(
            figure, joinpath(fig_dir, "R1_fig6_transient_identification.png");
            layout_rect=(0, 0, 1, 0.84), w_pad=0.65,
        )
    end
end

begin # Figure 7: consequences of under-instrumentation
    if MAKE_FIGURES_RUN
        reynolds_line = range(extrema(groups.Re)...; length=120)
        figure, axes = plt.subplots(1, 2; figsize=(FIGURE_WIDTH_IN, 4.0),
                                   width_ratios=(1, 1.18))
        reference_axis, capacitance_axis = axes

        legend_labels = ("Front wall", "Mid-wall", "Wall mean", "Wall + interior",
                         "Interior", "Rear wall")
        for (reference, label) in zip(reference_order, legend_labels)
            data = reference_points[reference_points.reference .== reference, :]
            fit = power_law_fit(data.Re, data.Nu)
            reference_axis.plot(
                data.Re, data.Nu, "o";
                color=reference_color[reference], ms=3.2, alpha=0.7,
            )
            reference_axis.plot(
                reynolds_line,
                fit.prefactor .* reynolds_line .^ fit.exponent,
                "-";
                color=reference_color[reference], lw=1.5,
                label=label,
            )
        end
        reference_axis.axhline(3.091; ls="--", color="0.55", lw=1.2, label="Laminar duct")
        reference_axis.set_xscale("log")
        reference_axis.set_yscale("log")
        reference_axis.set_xlim(20, 112)
        reference_axis.set_ylim(0.012, 9.0)
        reference_axis.set_xticks([25, 50, 100])
        reference_axis.set_xticklabels(["25", "50", "100"])
        suppress_minor_labels(reference_axis)
        reference_axis.set_xlabel(raw"Nominal Reynolds number, $Re_{\rm nom}$")
        reference_axis.set_ylabel(raw"Apparent Nusselt number, $Nu$")
        reference_axis.legend(; loc="upper left", bbox_to_anchor=(0.1, 1.15), frameon=false,
                              ncol=2, handlelength=1.0, columnspacing=0.7, fontsize=9)

        # cooling_matched_eps is the primary determination of Table 4 and was
        # missing from this panel; the former leftmost bar is the pooled one
        identification_keys = ("cooling_matched_eps", "cooling", "heating_deep",
                               "heating_all6", "joint")
        labels = ["Matched\ncooling", "Pooled\ncooling", "Deep\n+ T3",
                  "All six", "Joint\nfit"]
        values = [Float64(report["identification"][key]["C_eff"])
                  for key in identification_keys]
        colors = ["#1f4e79", "#4a7fb0", "#c1666b", "#8f9779", "0.35"]
        positions = collect(0:4)
        capacitance_axis.vlines(positions, zeros(5), values; color=colors, lw=1.2)
        for (position, value, color) in zip(positions, values, colors)
            capacitance_axis.plot([position], [value], "o"; ms=8, color=color, zorder=4)
            capacitance_axis.text(
                position, value + 16, @sprintf("%.0f", value);
                ha="center", fontsize=9, color="0.2",
            )
        end

        window_values = [Float64(item["C_eff"])
                         for item in report["heating_window_sensitivity"]]
        lower, upper = extrema(window_values)
        capacitance_axis.plot(
            [2, 2], [lower, upper];
            lw=6, color="#c1666b", alpha=0.25,
            solid_capstyle="butt", zorder=1,
        )
        monolith = report["monolith"]
        capacitance_axis.axhspan(
            Float64(monolith["C_monolith_600K"]),
            Float64(monolith["C_monolith_900K"]);
            color="0.8", zorder=0, label="Bare monolith",
        )
        capacitance_axis.set_xticks(positions)
        capacitance_axis.set_xticklabels(labels; fontsize=9)
        capacitance_axis.set_xlim(-0.28, 4.28)
        capacitance_axis.set_ylim(0, 345)
        capacitance_axis.set_ylabel(raw"Effective capacitance, $C_{\rm eff}$ [J K$^{-1}$]")
        capacitance_axis.legend(
            ; loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=false, handlelength=1.4, fontsize=10
        )

        panel_letter(reference_axis, "a")
        panel_letter(capacitance_axis, "b")
        finish_figure(figure, joinpath(fig_dir, "R1_fig7_under_instrumentation.png"))
    end
end

begin # Figure S1: pressure drop against the composite monolith prediction
    if MAKE_FIGURES_RUN
        figure, axes = plt.subplots(1, 2; figsize=(FIGURE_WIDTH_IN, 3.35))
        drop_axis, share_axis = axes

        for flux in flux_levels
            data = flux_subset(pressure_drop, flux)
            drop_axis.plot(
                data.q_slpm, data.dp1_mbar;
                color=series_color[flux], marker="o", ls="-", ms=4.0, lw=1.2,
                mfc=series_color[flux], mec=series_color[flux], mew=0.0,
            )
            drop_axis.plot(
                data.q_slpm, data.dp_mono_mbar;
                color=series_color[flux], marker="s", ls="--", ms=3.4, lw=1.0,
                mfc="white", mec=series_color[flux], mew=1.0,
            )
        end
        accuracy = Float64(report["pressure_drop"]["accuracy_mbar"])
        drop_axis.axhspan(-accuracy, accuracy; color="0.86", zorder=0)
        drop_axis.set_xlabel(raw"$q$ [sL min$^{-1}$]")
        drop_axis.set_ylabel(raw"Differential pressure [mbar]")

        flux_handles = [
            mpl.lines.Line2D([], []; color=series_color[flux], lw=2.2)
            for flux in flux_levels
        ]
        figure.legend(
            flux_handles, [string(flux, raw" kW m$^{-2}$") for flux in flux_levels];
            loc="upper center", ncol=3, frameon=false, handlelength=1.3,
        )
        drop_axis.plot([], [], "o-"; color="0.3", ms=4, lw=1.2, label="Measured DP1")
        drop_axis.plot(
            [], [], "s--";
            color="0.3", ms=3.4, lw=1, mfc="white", mew=1, label="Monolith",
        )
        drop_axis.legend(; frameon=false, loc="upper left", handlelength=1.7,
                         labelspacing=0.2, borderaxespad=0.2)

        # Term-by-term composition of the prediction at the highest metered
        # flow of the campaign, where the minor losses are largest.
        headline = pressure_drop[argmax(pressure_drop.q_slpm), :]
        term_labels = ["Core friction", "Thermal\nacceleration", "Face\ncontraction",
                       "Hydrodynamic\nentrance"]
        term_shares = 100 .* [headline.dp_fric_mbar, headline.dp_mom_mbar,
                              headline.dp_in_mbar, headline.dp_dev_mbar] ./
                      headline.dp_mono_mbar
        positions = collect(reverse(0:(length(term_shares) - 1)))
        share_axis.barh(
            positions, term_shares;
            color=[series_color[flux_levels[1]], "0.45", "0.62", "0.78"], height=0.6,
        )
        for (position, share) in zip(positions, term_shares)
            share_axis.text(share + 1.5, position, @sprintf("%.1f%%", share);
                            va="center", fontsize=9)
        end
        share_axis.set_yticks(positions)
        share_axis.set_yticklabels(term_labels)
        share_axis.set_xlabel("Share of predicted drop [%]")
        share_axis.set_xlim(0, 112)
        share_axis.set_xticks([0, 25, 50, 75, 100])

        for (axis, letter) in zip(axes, ("a", "b"))
            panel_letter(axis, letter)
        end
        finish_figure(
            figure, joinpath(fig_dir, "R1_figS1_pressure_drop.png");
            layout_rect=(0, 0, 1, 0.88),
        )
    end
end

begin # author-supplied apparatus montage and completion
    if MAKE_FIGURES_RUN
        println("wrote R1 plots for Figures 3--7 and S1 to ", fig_dir)
    end
end
