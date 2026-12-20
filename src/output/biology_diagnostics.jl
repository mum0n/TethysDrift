"""
    src/output/biology_diagnostics.jl

Cohort-level diagnostics for the larval biology that the main figure set did not cover.

The particle-tracking model computes several quantities that were previously only embedded in the
interactive HTML payload and never drawn as a figure, which made the stage model hard to check:

- `cohort_molt_fraction` — the fraction of the cohort that has completed each transition, on the
  same 0-to-1 scale as the per-larva developmental quantiles;
- `degree_days_timeseries` — the thermal time each larva accumulated within its current stage,
  which is the x-axis on which every stage transition is defined;
- `temperatures` — the temperature history the larvae were advected through;
- `survival_probability` and `stage_survival` — cohort survival and the fraction alive at each
  stage transition;
- the resolved `molt_schedule` — the three threshold CDFs themselves.

Together these let the stage model be verified from the output rather than inferred from it.
"""

using CairoMakie
using CairoMakie: Figure, Axis, heatmap!, lines!, scatter!, hlines!, vlines!, band!,
                  Legend, hist!, barplot!, text!
# The larval state machine lives in this package, at `biology/larval_behavior.jl`.
# Those names are used directly.
using Statistics: mean, var

const _STAGE_ORDER = (:zoea1, :zoea2, :megalopa, :instar1_settled)
const _STAGE_COLORS = (:dodgerblue, :darkorange, :mediumseagreen, :crimson)

"""
    plot_molt_progression(trajs; output_path, title)

Diagnostic for the quantile/CDF stage model: how the cohort advances through Zoea I -> Zoea II ->
Megalopa -> Instar I over the simulated period.

# Panels
1. **Cohort transition fractions** — `cohort_molt_fraction` against time, one curve per
   transition, on a 0-to-1 axis. This is the fraction of the cohort that has COMPLETED each
   transition, read from the stage each larva reached.
2. **Realised stage composition** — the fraction of the cohort in each stage over time, as stacked
   bands. Panel 1 is the running count of the same thing: a cohort fraction that has completed a
   transition matches the fraction of larvae at or beyond that stage.
3. **Developmental quantile spread** — molting degree-day against developmental quantile `u` for a
   sample of particles, with the resolved schedule's mean thresholds marked. Confirms the
   ordering (small `u` moults early) and the shape of the distribution.

The thresholds marked in panel 3 are read from the run's own resolved schedule, so the figure
describes the model that ran rather than a set of numbers written into the plotting code.

# Inputs
- `trajs`: Trajectory NamedTuple from `track_larval_cohort`.
- `output_path`: PNG path, or `nothing` to skip saving.
"""
function plot_molt_progression(
    trajs::NamedTuple;
    output_path::Union{Nothing, AbstractString} = "outputs/mole_progression.png",
    title::AbstractString = "Stage Progression: Cohort Fractions and Realised Composition",
    n_sample::Int = 120
)
    times = [t / 86400.0 for t in trajs.times]
    n_t = length(times)
    n_p = size(trajs.lons, 1)
    cm = hasproperty(trajs, :cohort_molt_fraction) ? trajs.cohort_molt_fraction : nothing
    fig = Figure(size = (1400, 450), fontsize = 12)
    labels = ["Zoea I → Zoea II", "Zoea II → Megalopa", "Megalopa → Instar I"]

    # Panel 1: the fraction of the cohort that has completed each transition
    ax1 = Axis(fig[1, 1],
               title = isnothing(cm) ? "No cohort transition record" :
                       "Cohort transition fraction (completed)",
               xlabel = "Time (days)", ylabel = "Fraction of cohort completed",
               limits = (0, isempty(times) ? 1 : times[end], 0, 1))
    if !isnothing(cm)
        for k in 1:3
            size(cm, 1) >= k || break
            lines!(ax1, times, cm[k, :], color = _STAGE_COLORS[k], linewidth = 2.5,
                   label = labels[k])
        end
    end
    Legend(fig[1, 2], ax1; position = :rt)

    # Panel 2: realised stage composition, stacked
    ax2 = Axis(fig[1, 3], title = "Realised stage composition",
               xlabel = "Time (days)", ylabel = "Fraction of cohort", limits = (0, isempty(times) ? 1 : times[end], 0, 1))
    stage_frac = zeros(length(_STAGE_ORDER), n_t)
    for j in 1:n_t, s in _STAGE_ORDER
        stage_frac[findfirst(==(s), _STAGE_ORDER), j] = count(==(s), view(trajs.stages, :, j)) / n_p
    end
    lower = zeros(n_t)
    for i in eachindex(_STAGE_ORDER)
        band!(ax2, times, lower, lower .+ stage_frac[i, :], color = _STAGE_COLORS[i],
              alpha = 0.75, label = String(_STAGE_ORDER[i]))
        lower = lower .+ stage_frac[i, :]
    end
    Legend(fig[1, 4], ax2; position = :rt)

    # Panel 3: molting degree-day against developmental quantile
    has_sched = hasproperty(trajs, :molt_schedule) && trajs.molt_schedule !== nothing &&
                length(trajs.molt_schedule) == 3
    thrs = has_sched ? molt_mean_thresholds(trajs.molt_schedule) :
           molt_mean_thresholds(molt_schedule())
    thr_label = join([string(round(t, digits = 1)) for t in thrs], " / ")
    ax3 = Axis(fig[1, 5],
               title = has_sched ? "Molt threshold vs quantile (dashed: mean $thr_label °C·d)" :
                                   "Molt threshold vs quantile (no schedule recorded)",
               xlabel = "Developmental quantile u", ylabel = "Molt degree-day")
    if has_sched
        sched = trajs.molt_schedule
        us = range(0.02, 0.98, length = 60)
        for k in 1:3
            lines!(ax3, us, [threshold(sched[k], u) for u in us],
                   color = _STAGE_COLORS[k], linewidth = 2, label = labels[k])
        end
        for thr in thrs
            hlines!(ax3, [thr], color = (:grey, 0.5), linestyle = :dash)
        end
        Legend(fig[1, 6], ax3; position = :rt)
    end

    isnothing(output_path) || (mkpath(dirname(output_path)); save(output_path, fig))
    return fig
end

"""
    plot_degree_day_growth(trajs; output_path, title)

Thermal degree-days accumulated by each larva, against time, with the stage thresholds marked.

This is the x-axis of the whole stage model — every transition is defined on it — so a run whose
curves stay flat has larvae that never develop, and one whose curves diverge is doing so because
larvae saw different temperatures.

The accumulation is PER STAGE and resets at each ecdysis, so a curve that reaches a threshold and
drops back to zero is a larva that has MOULTED, not one that lost its thermal history. The
thresholds marked are read from the run's own resolved schedule.

# Inputs
- `trajs`: Trajectory NamedTuple.
- `output_path`: PNG path, or `nothing`.
"""
function plot_degree_day_growth(
    trajs::NamedTuple;
    output_path::Union{Nothing, AbstractString} = "outputs/degree_day_growth.png",
    title::AbstractString = "Degree-Day Accumulation Within Stage",
    n_sample::Int = 200
)
    times = [t / 86400.0 for t in trajs.times]
    dds = trajs.degree_days_timeseries
    n_p = size(dds, 1)
    fig = Figure(size = (1200, 500), fontsize = 12)

    has_sched = hasproperty(trajs, :molt_schedule) && trajs.molt_schedule !== nothing &&
                length(trajs.molt_schedule) == 3
    thrs = has_sched ? molt_mean_thresholds(trajs.molt_schedule) :
           molt_mean_thresholds(molt_schedule())
    thr_label = join([string(round(t, digits = 1)) for t in thrs], " / ")

    ax1 = Axis(fig[1, 1],
               title = "Degree-day within stage, cohort mean (dashed: $thr_label °C·d)",
               xlabel = "Time (days)", ylabel = "Degree-day (°C·d)")
    idx = unique(round.(Int, range(1, n_p, length = min(n_sample, n_p))))
    for p in idx
        lines!(ax1, times, @view(dds[p, :]), color = (:steelblue, 0.25), linewidth = 0.8)
    end
    for (thr, lab) in zip(thrs, ("Z I→II", "II→M", "M→I"))
        hlines!(ax1, [thr], color = (:crimson, 0.55), linestyle = :dash, label = lab)
    end
    lines!(ax1, times, [mean(@view dds[:, j]) for j in axes(dds, 2)],
           color = :black, linewidth = 3, label = "cohort mean")
    axislegend(ax1; position = :rt)

    # Panel 2: the thermal forcing the larvae actually saw
    ax2 = Axis(fig[1, 2], title = "Temperature history", xlabel = "Time (days)",
               ylabel = "Temperature (°C)")
    temps = trajs.temperatures
    for p in idx
        lines!(ax2, times, @view(temps[p, :]), color = (:darkorange, 0.2), linewidth = 0.8)
    end
    lines!(ax2, times, [mean(@view temps[:, j]) for j in axes(temps, 2)],
           color = :black, linewidth = 3)

    # Panel 3: distribution of final accumulated degree-days
    ax3 = Axis(fig[1, 3], title = "Final within-stage degree-day per larva",
               xlabel = "Degree-day (°C·d)", ylabel = "Larvae")
    final_dd = [dds[p, end] for p in 1:n_p]
    hist!(ax3, final_dd; bins = min(40, max(10, n_p ÷ 4)), color = :steelblue)
    for thr in thrs
        vlines!(ax3, [thr], color = (:crimson, 0.5), linestyle = :dash)
    end

    isnothing(output_path) || (mkpath(dirname(output_path)); save(output_path, fig))
    return fig
end

"""
    plot_survival_curves(trajs; output_path, title)

Population-level survival diagnostics.

# Panels
1. **Survival probability** — `survival_probability` per larva over time, plus the cohort mean. In
   stochastic mode the curves are step functions (an individual dies once and stays dead); in
   mean-field mode they decay smoothly and every larva shares one curve.
2. **Settlement and mortality outcome** — how the cohort ended, as a single stacked bar. Distinguishes
   settled, still pelagic, and dead, which no other figure reports directly.
3. **Stage-transition survival** — `stage_survival`, the fraction of each cohort still alive at the
   moment it changed stage, as a bar per transition. A large drop at a transition indicates
   stage-specific mortality not captured by the background rate.

# Inputs
- `trajs`: Trajectory NamedTuple.
- `output_path`: PNG path, or `nothing`.
"""
function plot_survival_curves(
    trajs::NamedTuple;
    output_path::Union{Nothing, AbstractString} = "outputs/survival_curves.png",
    title::AbstractString = "Survival, Settlement and Stage-Transition Mortality"
)
    times = [t / 86400.0 for t in trajs.times]
    surv = trajs.survival_probability
    n_p = size(surv, 1)
    fig = Figure(size = (1300, 450), fontsize = 12)

    # Panel 1: survival curves
    ax1 = Axis(fig[1, 1], title = "Survival probability", xlabel = "Time (days)",
               ylabel = "Survival probability", limits = (0, isempty(times) ? 1 : times[end], 0, 1))
    idx = unique(round.(Int, range(1, n_p, length = min(200, n_p))))
    for p in idx
        lines!(ax1, times, @view(surv[p, :]), color = (:seagreen, 0.15), linewidth = 0.8)
    end
    lines!(ax1, times, [mean(@view surv[:, j]) for j in axes(surv, 2)],
           color = :black, linewidth = 3, label = "cohort mean")
    Legend(fig[1, 2], ax1; position = :rt)

    # Panel 2: final disposition of the cohort. `settlement_status` records the terminal
    # settlement outcome, not mortality: a larva that died in the water column keeps
    # `:pelagic` and is distinguished by `alive`. The categories below are disjoint and
    # sum to one, so no fate is relabelled as another.
    ax2 = Axis(fig[1, 3], title = "Final cohort disposition", ylabel = "Fraction of cohort")
    st = [trajs.settlement_status[p] for p in 1:n_p]
    alive = hasproperty(trajs, :alive) ? trajs.alive : fill(true, n_p)
    # One category per particle, in priority order, so the fractions are disjoint
    # and sum to one even when a status is missing (`:unknown`).
    category = Vector{Symbol}(undef, n_p)
    for p in 1:n_p
        category[p] = if st[p] == :settled_successful
            :settled
        elseif st[p] == :settled_unsuitable
            :unsuitable
        elseif st[p] == :off_domain
            :offdomain
        elseif !alive[p]
            :dead
        elseif st[p] == :pelagic
            :pelagic
        else
            :other
        end
    end
    cat_order = [:settled, :unsuitable, :offdomain, :dead, :pelagic, :other]
    vals = [count(==(c), category) / n_p for c in cat_order]
    barplot!(ax2, 1:length(cat_order), vals,
             color = [:crimson, :darkorange, :grey40, :black, :steelblue, :purple],
             width = 0.6)
    ax2.xticks = (1:length(cat_order),
                  ["settled", "unsuitable", "off-domain", "dead", "pelagic", "unknown"])

    # Panel 3: fraction of the cohort that has completed each transition. The
    # per-particle `stage_survival` is not a per-transition quantity, so it cannot be
    # drawn as one bar per transition; the cohort transition fractions can.
    cm = hasproperty(trajs, :cohort_molt_fraction) ? trajs.cohort_molt_fraction : nothing
    vals3 = (!isnothing(cm) && size(cm, 2) >= 1) ? Float64.(cm[:, end]) : Float64[]
    ax3 = Axis(fig[1, 4],
               title = isempty(vals3) ? "No stage transitions recorded" :
                       "Fraction of cohort completing each transition",
               ylabel = "Completed fraction")
    ylims!(ax3, 0, 1.05)
    if !isempty(vals3)
        barplot!(ax3, 1:length(vals3), vals3, color = :darkorange, width = 0.6)
        ax3.xticks = (1:length(vals3), ["Z I→II", "II→M", "M→I"][1:length(vals3)])
    end

    isnothing(output_path) || (mkpath(dirname(output_path)); save(output_path, fig))
    return fig
end
