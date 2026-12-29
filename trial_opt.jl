
using Test
using Symbolics
using Unitful
using CairoMakie

# ============================================================
# Disease model
# ============================================================

const REFERENCE_TIME = 1.0u"d"

function h0(t,z,a,b,c)
    exp(a + ustrip(NoUnits, b*t) + c*z) / REFERENCE_TIME
end

function H0(t,z,a,b,c)
    if iszero(b)
        return exp(a + c*z) * ustrip(NoUnits, t/REFERENCE_TIME)
    end

    exp(a + c*z) *
        expm1(ustrip(NoUnits, b*t)) /
        ustrip(NoUnits, b*REFERENCE_TIME)
end

S0(t,z,a,b,c) = exp(-H0(t,z,a,b,c))

ϕ(z) = exp(-z^2 / 2) / sqrt(2π)


# ============================================================
# Numerical integration
# ============================================================

function simpson(f, lo, hi, n)
    n > 0 && iseven(n) ||
        throw(ArgumentError("n must be positive and even"))

    Δ = (hi - lo) / n
    x(i) = lo + i * Δ

    acc = zero(f(lo))

    for i in 0:2:n-2
        acc += Δ/3 * (
            f(x(i)) +
            4f(x(i+1)) +
            f(x(i+2))
        )
    end

    return acc
end


# ============================================================
# Population survival
# ============================================================

function population_S0(t,a,b,c; lo=-6.0, hi=6.0, n=128)
    f(z) = S0(t,z,a,b,c) * ϕ(z)
    simpson(f,lo,hi,n)
end

S1(t,z,a,b,c,β) = S0(t/β,z,a,b,c)

function population_S1(t,a,b,c,β; kwargs...)
    population_S0(t/β,a,b,c; kwargs...)
end


# ============================================================
# Selective mortality
# ============================================================

function survivor_frailty(t,z,a,b,c)
    S0(t,z,a,b,c) * ϕ(z) / population_S0(t,a,b,c)
end

function survivor_expectation(g,t,a,b,c;
                              lo=-6.0, hi=6.0, n=128)

    f(z) = g(z) * S0(t,z,a,b,c) * ϕ(z)

    numerator = simpson(f,lo,hi,n)

    denominator = population_S0(
        t,a,b,c; lo=lo,hi=hi,n=n
    )

    numerator / denominator
end


function expected_frailty_of_survivors(t,a,b,c)
    f(z) = z
    survivor_expectation(f,t,a,b,c)
end

expected_frailty_of_treated_survivors(t,a,b,c,β) = expected_frailty_of_survivors(t/β,a,b,c)

function variance_frailty_of_survivors(t,a,b,c)
    f(z) = z^2

    survivor_expectation(f,t,a,b,c) -
        expected_frailty_of_survivors(t,a,b,c)^2
end




# ============================================================
# Population hazards and hazard ratios
# ============================================================

function hpop(t,a,b,c)
    f(z) = h0(t,z,a,b,c)
    survivor_expectation(f,t,a,b,c)
end

h1(t,z,a,b,c,β) = h0(t/β,z,a,b,c) / β

function hpop1(t,a,b,c,β)
    hpop(t/β,a,b,c) / β
end

conditional_HR(t,z,a,b,c,β) =
    ustrip(NoUnits, h1(t,z,a,b,c,β) / h0(t,z,a,b,c))

marginal_HR(t,a,b,c,β) =
    ustrip(NoUnits, hpop1(t,a,b,c,β) / hpop(t,a,b,c))

function hpop_derivative(t,a,b,c)
    μ = hpop(t,a,b,c)

    f(z) = (h0(t,z,a,b,c) - μ)^2
    σ² = survivor_expectation(f,t,a,b,c)

    b * μ - σ²
end

g(t,a,b,c) = t * hpop(t,a,b,c)

g_derivative(t,a,b,c) =
    hpop(t,a,b,c) + t * hpop_derivative(t,a,b,c)
# ============================================================
# Experimental parameters
# ============================================================

a = -4.0
b = 0.05u"d^-1"
c_values = [0.0, 0.5, 1.0, 2.0]
z_values = [-1.645,0.0,1.645]
β = 2.0
times = range(0.0u"d", 180.0u"d", length=500)
survival_curves = zeros(length(c_values) * length(z_values),length(times))

# Row i of survival_curves is the curve for curve_params[i]; columns follow times
curve_params = [(c=c, z=z) for c in c_values for z in z_values]

for (i, (; c, z)) in enumerate(curve_params)
    for (j, t) in enumerate(times)
        survival_curves[i,j] = S0(t,z,a,b,c)
    end
end

# ============================================================
# Plot style shared by all figures
# ============================================================

# Page background of fromfirstprinciples.dev, so figures blend into posts
const PAPER = "#FDFBF7"

# Every figure is saved here; mkpath creates the folder if it is missing
const PLOTS = mkpath(joinpath(@__DIR__, "plots"))

set_theme!(
    fontsize = 12,
    backgroundcolor = PAPER,
    Axis = (backgroundcolor = PAPER,
            topspinevisible = false, rightspinevisible = false),
    Legend = (backgroundcolor = PAPER,),
)

# ============================================================
# Plot: conditional survival, one panel per frailty effect c
# ============================================================

# Population percentile of frailty z, from the standard normal CDF
frailty_percentile(z) = round(Int, 100 * simpson(ϕ, -6.0, z, 128))

# 700 px wide to fit a blog column; saved at 4x for sharp display
fig = Figure(size = (700, 250))

for (k, c) in enumerate(c_values)
    ax = Axis(fig[1, k],
              title = "c = $c",
              ylabel = "Survival probability",
              xticks = 0:50:100,
              limits = (0, 120, 0, 1.02))

    for (i, p) in enumerate(curve_params)
        p.c == c || continue
        lines!(ax, ustrip.(u"d", times), survival_curves[i,:],
               label = "$(frailty_percentile(p.z))", linewidth = 2)
    end

    k > 1 && hideydecorations!(ax, grid=false)
    # With c = 0 frailty has no effect, so the three curves coincide
    iszero(c) && text!(ax, 0.95, 0.92, text = "homogeneous",
                       space = :relative, align = (:right, :top))
    k == length(c_values) &&
        Legend(fig[3, 1:k], ax, "Frailty percentile", orientation = :horizontal,
               titleposition = :left, framevisible = false, padding = 0)
end

Label(fig[2, 1:length(c_values)], "Time (days)")
colgap!(fig.layout, 14)
rowgap!(fig.layout, 4)
save(joinpath(PLOTS, "survival_curves.png"), fig, px_per_unit = 4)
save(joinpath(PLOTS, "survival_curves.svg"), fig)
fig


# ============================================================
# Plot: law of total variance
# ============================================================

# Mean and variance of survival time (days) for a patient with frailty z
mean_T(z,c) = simpson(t -> S0(t*u"d",z,a,b,c), 0.0, 400.0, 800)
var_T(z,c) = simpson(t -> 2t * S0(t*u"d",z,a,b,c), 0.0, 400.0, 800) - mean_T(z,c)^2

fig = Figure(size = (360, 215))

for (k, c) in enumerate([0.0, 1.0])
    ax = Axis(fig[1, k],
              title = "c = $c",
              xticks = 0:40:80,
              xgridvisible = false, ygridvisible = false,
              yticks = (0:4, [L"\mathrm{Var}(E[T \mid Z])", L"E[\mathrm{Var}(T \mid Z)]",
                             L"z = 1", L"z = 0", L"z = -1"]),
              yticksvisible = false,
              leftspinevisible = false,
              limits = (0, 100, -0.6, 4.8))

    # density of T for each frailty, with its mean ± 1 SD
    for (row, z) in zip(2:4, [1.0, 0.0, -1.0])
        density = [ustrip(u"d^-1", h0(t,z,a,b,c) * S0(t,z,a,b,c)) for t in times]
        band!(ax, ustrip.(u"d", times), row, row .+ 15density, color = ("#5a8fc4", 0.35))
        errorbars!(ax, [mean_T(z,c)], [row], [sqrt(var_T(z,c))], direction = :x,
                   color = "#0c2f5e", linewidth = 2, whiskerwidth = 7)
        scatter!(ax, [mean_T(z,c)], [row], color = "#a3440b", markersize = 9)
    end

    # the two terms, over the whole population
    μ = simpson(z -> mean_T(z,c) * ϕ(z), -6.0, 6.0, 128)
    between = simpson(z -> (mean_T(z,c) - μ)^2 * ϕ(z), -6.0, 6.0, 128)
    within = simpson(z -> var_T(z,c) * ϕ(z), -6.0, 6.0, 128)
    errorbars!(ax, [μ, μ], [0, 1], [sqrt(between), sqrt(within)], direction = :x,
               color = ["#a3440b", "#0c2f5e"], linewidth = 2, whiskerwidth = 7)

    k > 1 && hideydecorations!(ax)
end

Label(fig[2, 1:2], "Time (days)")
colgap!(fig.layout, 14)
rowgap!(fig.layout, 4)
save(joinpath(PLOTS, "total_variance.png"), fig, px_per_unit = 4)
save(joinpath(PLOTS, "total_variance.svg"), fig)
fig


# ============================================================
# Population curves
# ============================================================

curve_params = [(c = c) for c in c_values]
population_surv_curve = zeros(length(c_values),length(times))
population_hazard_curve = zeros(length(c_values),length(times))

for (i,c) in enumerate(curve_params)
    for (j,t) in enumerate(times)
        population_surv_curve[i,j] = population_S0(t,a,b,c)
        population_hazard_curve[i,j] = ustrip(u"d^-1", hpop(t,a,b,c))
    end
end

fig = Figure(size = (700, 250))
ax = Axis(fig[1, 1],
          xlabel = "Time (days)",
          ylabel = "Population survival",
          xticks = 0:50:100,
          limits = (0, 100, 0, 1.02))
ax_hazard = Axis(fig[1, 2],
                 xlabel = "Time (days)",
                 ylabel = "Population hazard (per day)",
                 xticks = 0:50:100,
                 yscale = log10,
                 yminorticks = IntervalsBetween(9),
                 yminorticksvisible = true,
                 limits = (0, 100, 1e-2, 10))

c_colors = cgrad(["#86b6ef", "#0c2f5e"], length(c_values), categorical = true)

for (i, c) in enumerate(c_values)
    lines!(ax, ustrip.(u"d", times), population_surv_curve[i,:],
           label = "c = $c", color = c_colors[i], linewidth = 2)
    lines!(ax_hazard, ustrip.(u"d", times), population_hazard_curve[i,:],
           color = c_colors[i], linewidth = 2)
end


Legend(fig[1, 3], ax, "Frailty effect", framevisible = false)
save(joinpath(PLOTS, "population_survival.png"), fig, px_per_unit = 4)
save(joinpath(PLOTS, "population_survival.svg"), fig)
fig

# ============================================================
# Survival time stretching
# ============================================================
using Roots

function median_survival(S)
    f(t) = S(t * u"d") - 0.5
    find_zero(f, (0.0, 180.0), Bisection()) * u"d"
end
placebo_curves = zeros(length(c_values),length(times))
treatment_curves = zeros(length(c_values),length(times))
placebo_medians = zeros(length(c_values))u"d"
treatment_medians = zeros(length(c_values))u"d"

for (i,c) in enumerate(c_values)
    placebo_medians[i] = median_survival(t -> population_S0(t,a,b,c))
    treatment_medians[i] = median_survival(t -> population_S1(t,a,b,c,β))
    for (j,t) in enumerate(times)
        placebo_curves[i,j] = population_S0(t,a,b,c)
        treatment_curves[i,j] = population_S1(t,a,b,c,β)
    end
end

median_ratios = treatment_medians ./ placebo_medians

placebo_colors = cgrad(
    ["#86b5db", "#0c2f5e"],
    length(c_values), categorical=true
)

treatment_colors = cgrad(
    ["#f5bd86", "#a3440b"],
    length(c_values), categorical=true
)

fig = Figure(size = (700, 300))
days = ustrip.(u"d", times)

for (i, c) in enumerate(c_values)
    m0 = ustrip(u"d", placebo_medians[i])
    m1 = ustrip(u"d", treatment_medians[i])
    ratio = round(median_ratios[i], digits = 1)
    blue, orange = placebo_colors[i], treatment_colors[i]

    local ax = Axis(fig[1, i],
                    title = "c = $c",
                    ylabel = "Population survival",
                    xticks = ([m0, m1], [rich("$(round(m0, digits = 1))", color = blue),
                                         rich("$(round(m1, digits = 1))", color = orange)]),
                    xticksvisible = false,
                    xgridvisible = false,
                    yticks = 0:0.25:1,
                    yticksvisible = false,
                    limits = (0, 100, 0, 1.03))

    # dashed guides to each median
    lines!(ax, [0, m1], [0.5, 0.5], color = :gray50, linestyle = :dash, linewidth = 1)
    vlines!(ax, [m0, m1], ymax = 0.5/1.03, color = :gray50, linestyle = :dash, linewidth = 1)

    lines!(ax, days, placebo_curves[i,:], color = blue, linewidth = 3)
    lines!(ax, days, treatment_curves[i,:], color = orange, linewidth = 3)
    scatter!(ax, [m0, m1], [0.5, 0.5], color = [blue, orange], markersize = 11)

    # bracket between the medians
    mid = (m0 + m1) / 2
    errorbars!(ax, [mid], [0.75], [(m1 - m0) / 2], direction = :x,
               color = :black, linewidth = 1.5, whiskerwidth = 9)
    text!(ax, mid, 0.75, text = replace("$(ratio)×", ".0" => ""),
          font = :bold, align = (:center, :bottom), offset = (0, 6))

    i > 1 && hideydecorations!(ax, grid = false)
end

Label(fig[2, 1:length(c_values)], "Time (days)")
Legend(fig[3, 1:length(c_values)],
       [MarkerElement(marker = :circle, markersize = 9, color = cs[end])
        for cs in (placebo_colors, treatment_colors)],
       ["Placebo", "Treatment (β = 2.0)"],
       orientation = :horizontal, framevisible = false, padding = 0)
colgap!(fig.layout, 14)
rowgap!(fig.layout, 4)
save(joinpath(PLOTS, "treatment_survival.png"), fig, px_per_unit = 4)
save(joinpath(PLOTS, "treatment_survival.svg"), fig)
fig

# ============================================================
# Expected frailty over time
# ============================================================
placebo_curves = zeros(length(c_values),length(times))
treatment_curves = zeros(length(c_values),length(times))

for (i,c) in enumerate(c_values)
    for (j,t) in enumerate(times)
        p = expected_frailty_of_survivors(t,a,b,c)
        tr = expected_frailty_of_treated_survivors(t,a,b,c,β)
        placebo_curves[i,j] = p
        treatment_curves[i,j] = tr
    end
end

fig = Figure(size = (700, 475))

for (i, c) in enumerate(c_values)
    local ax = Axis(fig[1, i],
                    title = "c = $c",
                    ylabel = "Mean frailty of survivors\n(log-hazard scale)",
                    xticks = 0:40:80,
                    xgridvisible = false,
                    yticksvisible = false,
                    limits = (0, 100, -4.5, 0.5))

    lines!(ax, days, c * placebo_curves[i,:], color = placebo_colors[i], linewidth = 3)
    lines!(ax, days, c * treatment_curves[i,:], color = treatment_colors[i], linewidth = 3)

    i > 1 && hideydecorations!(ax, grid = false)
end

Label(fig[0, 1:length(c_values)], "Selective Mortality Differs by Treatment Arm",
      font = :bold, fontsize = 16, halign = :left)
Label(fig[2, 1:length(c_values)], "Time (days)")
Legend(fig[3, 1:length(c_values)],
       [MarkerElement(marker = :circle, markersize = 9, color = cs[end])
        for cs in (placebo_colors, treatment_colors)],
       ["Placebo", "Treatment (β = $β)"],
       orientation = :horizontal, framevisible = false, padding = 0)

ax = Axis(fig[4, 1:length(c_values)],
          xlabel = "Time (days)",
          ylabel = "Difference in mean frailty\n(treatment − placebo)",
          xticks = 0:20:100,
          limits = (0, 100, -0.1, 2))

difference_colors = cgrad(["#bdbdbd", "#1a1a1a"], length(c_values), categorical = true)

for (i, c) in enumerate(c_values)
    lines!(ax, days, c * (treatment_curves[i,:] - placebo_curves[i,:]),
           label = "c = $c", color = difference_colors[i], linewidth = 3)
end

axislegend(ax, "Frailty effect", position = :lt, nbanks = 2, framevisible = false)
colgap!(fig.layout, 14)
rowgap!(fig.layout, 4)
rowgap!(fig.layout, 3, 16)
save(joinpath(PLOTS, "survivor_frailty.png"), fig, px_per_unit = 4)
save(joinpath(PLOTS, "survivor_frailty.svg"), fig)
fig

# ============================================================
# Conditional vs. marginal hazard
# ============================================================
cond_hr = zeros(length(c_values),length(times))
marg_hr = zeros(length(c_values),length(times))


for (i,c) in enumerate(c_values)
    for (j,t) in enumerate(times)
        r1 = conditional_HR(t,0.0,a,b,c,β)
        r2 = marginal_HR(t,a,b,c,β)
        cond_hr[i,j] = r1
        marg_hr[i,j] = r2
    end
end

fig = Figure(size = (700, 250))

for (i, c) in enumerate(c_values)
    local ax = Axis(fig[1, i],
                    title = "c = $c",
                    ylabel = "Hazard ratio",
                    xticks = 0:40:80,
                    xgridvisible = false,
                    yticksvisible = false,
                    limits = (0, 100, 0, 0.7))

    lines!(ax, days, marg_hr[i,:], label = "Marginal",
           color = "#2a8c82", linewidth = 3)
    lines!(ax, days, cond_hr[i,:], label = "Conditional",
           color = :black, linestyle = :dash, linewidth = 1.5)

    i > 1 && hideydecorations!(ax, grid = false)
    i == length(c_values) &&
        Legend(fig[3, 1:i], ax, orientation = :horizontal,
               framevisible = false, padding = 0, patchsize = (30, 12))
end

Label(fig[2, 1:length(c_values)], "Time (days)")
colgap!(fig.layout, 14)
rowgap!(fig.layout, 4)
save(joinpath(PLOTS, "hazard_ratios.png"), fig, px_per_unit = 4)
save(joinpath(PLOTS, "hazard_ratios.svg"), fig)
fig

# Hazard ratios at day 80, as a markdown table
t_table = 80.0u"d"

println("| Frailty effect (c) | Conditional HR | Marginal HR |")
println("|---|---|---|")
for c in c_values
    cond = round(conditional_HR(t_table,0.0,a,b,c,β), sigdigits = 2)
    marg = round(marginal_HR(t_table,a,b,c,β), sigdigits = 2)
    println("| $c | $cond | $marg |")
end