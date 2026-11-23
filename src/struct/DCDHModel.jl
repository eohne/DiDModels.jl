"""
    DCDHModel <: RegressionModel

de Chaisemartin and D'Haultfœuille (2024) event-study estimator results
(port of the Stata command `did_multiplegt_dyn`).

Inference follows Stata: `pvalue` and `confint` use the standard normal
distribution, not a t distribution.
"""
struct DCDHModel <: RegressionModel
    β::AbstractVector                           # coefficients
    Σ::AbstractMatrix                           # vcov matrix
    names::AbstractVector                       # coefficient names
    nobs::Int                       # number of (g,t) cells with positive weight
    dof_resid::Int                  # residual degrees of freedom (#clusters - 1)

    # dCDH-specific diagnostics
    y_name::Symbol                  # outcome variable name
    estimator_type::Symbol          # always :dynamic
    treatment_periods::Vector{Int}  # event times estimated (τ = ℓ-1 for Effect_ℓ)
    n_effects::Int                  # number of event-study effects (Stata Effect_ℓ)
    n_placebos::Int                 # number of placebos (Stata Placebo_ℓ)
    n_switchers::Vector{Float64}    # switchers behind each coefficient (Stata "Switchers")
    n_cells::Vector{Float64}        # (g,t) cells behind each coefficient (Stata "N")
    n_groups::Int                   # number of groups G
    p_jointeffects::Float64         # p-value, joint nullity of the effects
    p_jointplacebo::Float64         # p-value, joint nullity of the placebos
    p_equality_effects::Float64     # p-value, equality of the effects (effects_equal)
    normalized::Bool                # normalized effects (Stata `normalized`)
    bootstrap_reps::Int             # bootstrap replications behind the SEs (0 = analytic)
    avg_periods::Float64            # average number of periods over which effects are accumulated
    cluster::Vector{Symbol}         # clustering variable (the group when not given)

    # Optional tables (`nothing` unless requested)
    predict_het::Union{Nothing,DataFrame}           # predict_het regressions
    normalized_weights::Union{Nothing,DataFrame}    # weights on treatment lags (normalized_weights)
    design::Union{Nothing,DataFrame}                # treatment paths of the switchers (design)
    switch_dates::Union{Nothing,DataFrame}          # dates of first switch (date_first_switch)
    sample::Union{Nothing,DataFrame}                # estimation sample (save_sample)
end


# Basic interface
for ModelType in [:DCDHModel]
    @eval begin
        StatsAPI.responsename(m::$ModelType) = string(m.y_name)
        StatsAPI.coef(m::$ModelType) = m.β
        StatsAPI.vcov(m::$ModelType) = m.Σ
        StatsAPI.coefnames(m::$ModelType) = String.(m.names)
        StatsAPI.nobs(m::$ModelType) = m.nobs
        StatsAPI.dof_residual(m::$ModelType) = m.dof_resid
        StatsAPI.dof(m::$ModelType) = length(m.β)

        # Standard errors
        StatsAPI.stderror(m::$ModelType) = sqrt.(diag(StatsAPI.vcov(m)))

        # z-statistics
        tstatistic(m::$ModelType) = StatsAPI.coef(m) ./ StatsAPI.stderror(m)

        # p-values (two-tailed, normal - as in Stata did_multiplegt_dyn)
        function StatsAPI.pvalue(m::$ModelType)
            ts = tstatistic(m)
            return 2 .* ccdf.(Ref(Normal()), abs.(ts))
        end

        # Confidence intervals (normal - as in Stata did_multiplegt_dyn)
        function StatsAPI.confint(m::$ModelType, level::Real=0.95)
            α = (1 - level) / 2
            critical = quantile(Normal(), 1 - α)
            se = StatsAPI.stderror(m)
            coefs = StatsAPI.coef(m)
            return hcat(coefs .- critical .* se, coefs .+ critical .* se)
        end
    end
end

# dCDH is not a regression: no meaningful R2 / adj R2 / F-statistic
StatsAPI.r2(m::DCDHModel) = NaN
StatsAPI.adjr2(m::DCDHModel) = NaN
StatsAPI.islinear(::DCDHModel) = true
fstatistic(m::DCDHModel) = (NaN, 0, StatsAPI.dof_residual(m))

# Critical value used by `cumulative_effects` (normal, matching Stata)
_critical_value(m::DCDHModel, level::Real) = quantile(Normal(), 1 - (1 - level) / 2)

function StatsAPI.coeftable(m::DCDHModel)
    β = StatsAPI.coef(m)
    se = StatsAPI.stderror(m)
    ts = tstatistic(m)
    pvals = StatsAPI.pvalue(m)
    names = StatsAPI.coefnames(m)

    return CoefTable(
        hcat(β, se, ts, pvals),
        ["Coef.", "Std. Error", "z", "Pr(>|z|)"],
        names,
        4,  # p-value column for formatting
        3   # test statistic column
    )
end

function top(m::DCDHModel)
    out = [
            "Number of obs" sprint(show, StatsAPI.nobs(m), context = :compact => true);
            "Outcome" sprint(show, m.y_name, context = :compact => true);
            "Groups" sprint(show, m.n_groups, context = :compact => true);
            "Effects" sprint(show, m.n_effects, context = :compact => true);
            "Switchers" sprint(show, Int(round(maximum(m.n_switchers; init=0.0))), context = :compact => true);
            "Placebos" sprint(show, m.n_placebos, context = :compact => true);
            "p joint eff." (isnan(m.p_jointeffects) ? "-" : @sprintf("%.4f", m.p_jointeffects));
            "p joint pl." (isnan(m.p_jointplacebo) ? "-" : @sprintf("%.4f", m.p_jointplacebo));
            "Normalized" (m.normalized ? "yes" : "no");
            "SE" (m.bootstrap_reps > 0 ? "bootstrap ($(m.bootstrap_reps))" : "analytic");
            ]
    if !isnan(m.p_equality_effects)
        out = vcat(out, ["p equal eff." @sprintf("%.4f", m.p_equality_effects)])
    end
    out= vcat(out,[
        "Cluster" _cluster_show(m.cluster)])

    return out
end

function Base.show(io::IO, m::DCDHModel)
    ct = coeftable(m)
    #copied from show(iio,cf::Coeftable)
    cols = ct.cols; rownms = ct.rownms; colnms = ct.colnms;
    nc = length(cols)
    nr = length(cols[1])
    if length(rownms) == 0
        rownms = [lpad("[$i]",floor(Integer, log10(nr))+3) for i in 1:nr]
    end
    mat = [j == 1 ? NoQuote(rownms[i]) :
           j-1 == ct.pvalcol ? NoQuote(sprint(show, PValue(cols[j-1][i]))) :
           j-1 in ct.teststatcol ? StatsBase.TestStat(cols[j-1][i]) :
           cols[j-1][i] isa AbstractString ? NoQuote(cols[j-1][i]) : cols[j-1][i]
           for i in 1:nr, j in 1:nc+1]
    io = IOContext(io, :compact=>true, :limit=>false)
    A = Base.alignment(io, mat, 1:size(mat, 1), 1:size(mat, 2),
                       typemax(Int), typemax(Int), 3)
    nmswidths = pushfirst!(length.(colnms), 0)
    A = [nmswidths[i] > sum(A[i]) ? (A[i][1]+nmswidths[i]-sum(A[i]), A[i][2]) : A[i]
         for i in 1:length(A)]
    totwidth = sum(sum.(A)) + 2 * (length(A) - 1)


    #intert my stuff which requires totwidth
    ctitle = string(typeof(m))
    halfwidth = div(totwidth - length(ctitle), 2)
    print(io, " " ^ halfwidth * ctitle * " " ^ halfwidth)
    ctop = top(m)
    for i in 1:size(ctop, 1)
        ctop[i, 1] = ctop[i, 1] * ":"
    end
    println(io, '\n', repeat('=', totwidth))
    halfwidth = div(totwidth, 2) - 1
    interwidth = 2 +  mod(totwidth, 2)
    for i in 1:(div(size(ctop, 1) - 1, 2)+1)
        print(io, ctop[2*i-1, 1])
        print(io, lpad(ctop[2*i-1, 2], halfwidth - length(ctop[2*i-1, 1])))
        print(io, " " ^interwidth)
        if size(ctop, 1) >= 2*i
            print(io, ctop[2*i, 1])
            print(io, lpad(ctop[2*i, 2], halfwidth - length(ctop[2*i, 1])))
        end
        println(io)
    end

    # rest of coeftable code
    println(io, repeat('=', totwidth))
    print(io, repeat(' ', sum(A[1])))
    for j in 1:length(colnms)
        print(io, "  ", lpad(colnms[j], sum(A[j+1])))
    end
    println(io, '\n', repeat('─', totwidth))
    for i in 1:size(mat, 1)
        Base.print_matrix_row(io, mat, A, i, 1:size(mat, 2), "  ")
        i != size(mat, 1) && println(io)
    end
    println(io, '\n', repeat('=', totwidth))
    nothing
end

"""
    DCDHModel(β, Σ, names, nobs, dof_resid; kwargs...)

Construct a DCDHModel with required statistics and optional diagnostics.
"""
function DCDHModel(β::AbstractVector, Σ::AbstractMatrix, names::AbstractVector,
                   nobs::Int, dof_resid::Int;
                   y_name::Symbol = :y,
                   treatment_periods::Vector{Int} = Int[],
                   n_effects::Int = 0,
                   n_placebos::Int = 0,
                   n_switchers::Vector{Float64} = Float64[],
                   n_cells::Vector{Float64} = Float64[],
                   n_groups::Int = 0,
                   p_jointeffects::Float64 = NaN,
                   p_jointplacebo::Float64 = NaN,
                   p_equality_effects::Float64 = NaN,
                   normalized::Bool = false,
                   bootstrap_reps::Int = 0,
                   avg_periods::Float64 = NaN,
                   cluster = Symbol[],
                   predict_het = nothing,
                   normalized_weights = nothing,
                   design = nothing,
                   switch_dates = nothing,
                   sample = nothing)

    return DCDHModel(β, Σ, names, nobs, dof_resid, y_name, :dynamic,
                     treatment_periods, n_effects, n_placebos, n_switchers, n_cells,
                     n_groups, p_jointeffects, p_jointplacebo, p_equality_effects,
                     normalized, bootstrap_reps, avg_periods, _clustervec(cluster),
                     predict_het, normalized_weights, design, switch_dates, sample)
end
