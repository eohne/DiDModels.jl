#=============================================================================
    de Chaisemartin & D'Haultfœuille (2024) event-study estimator:
    options, sample preparation (§2) and controls (§3).

    Port of the Stata command `did_multiplegt_dyn` (SSC, Distribution-Date
    20260629) and of the companion note "Estimators and Variance Estimators
    Computed by the did_multiplegt_dyn Command". Section numbers in the
    comments refer to the numbered sections of the ado file (main program
    "§" and core program "core §").

    Missing values: Stata's missing behaves as +Inf in comparisons, and any
    arithmetic with a missing (including division by zero) is missing, which
    `total()` / `sum` then skip. Here missing is `NaN`; NaN propagates through
    arithmetic like Stata's missing, and the helpers below reproduce Stata's
    comparison and division semantics where the code relies on them.
=============================================================================#

# Stata division: x/0 is missing.
_sdiv(a::Real, b::Real) = b == 0 ? NaN : a / b

# Stata comparisons, where missing (NaN) counts as +Inf.
_sge(x::Real, c::Real) = isnan(x) || x >= c
_sgt(x::Real, c::Real) = isnan(x) || x > c
_sneq0(x::Real) = isnan(x) || x != 0
_seq(x::Real, c::Real) = !isnan(x) && x == c

# Dense integer codes 1..k of a vector, in sorted order of its values (gegen group()).
function _dense_rank(v::AbstractVector)
    lv = sort(unique(v))
    map = Dict(lv[i] => i for i in eachindex(lv))
    return [map[x] for x in v]
end

# Numeric value of a cell for Stata-style means (non-numeric values are kept as is).
_num(x) = ismissing(x) ? NaN : (x isa Real ? Float64(x) : x)


"""
    _invsym(A) -> Matrix

Inverse of a symmetric matrix by the sweep operator, mirroring Stata's
`invsym()`: when `A` is singular, columns that are (numerically) linear
combinations of earlier columns are not swept, and their rows and columns of
the result are set to zero (a generalized inverse).
"""
function _invsym(A::AbstractMatrix)
    k = size(A, 1)
    S = Matrix{Float64}(A)
    d0 = [abs(S[j, j]) for j in 1:k]
    swept = falses(k)
    for j in 1:k
        piv = S[j, j]
        if d0[j] == 0 || piv <= 1e-13 * d0[j]
            continue
        end
        @inbounds for a in 1:k, b in 1:k
            if a != j && b != j
                S[a, b] -= S[a, j] * S[j, b] / piv
            end
        end
        @inbounds for a in 1:k
            if a != j
                S[a, j] /= piv
                S[j, a] /= piv
            end
        end
        S[j, j] = -1 / piv
        swept[j] = true
    end
    # Sweeping every pivot leaves -A⁻¹; zero out the columns that were dropped.
    out = -S
    for j in 1:k
        if !swept[j]
            out[j, :] .= 0.0
            out[:, j] .= 0.0
        end
    end
    return out
end


"""
Options of `did_multiplegt_dyn` that shape the estimation (not the reporting).
`effects` / `placebo` are the numbers requested by the user.
"""
struct DCDHOptions
    effects::Int
    placebo::Int
    switchers::Symbol                   # :both, :in, :out
    only_never_switchers::Bool
    same_switchers::Bool
    same_switchers_pl::Bool
    normalized::Bool
    trends_lin::Bool
    continuous::Int                     # polynomial order (0 = off)
    less_conservative_se::Bool          # also set by more_granular_demeaning
    dont_drop_larger_lower::Bool
    drop_if_d_miss_before_first_switch::Bool
    clustered::Bool                     # a cluster other than the group was given
    weighted::Bool                      # a weight variable was given
    K0::Int                             # number of user controls
end


"""
Balanced (G × T) panel used by the dCDH estimator, after all of Stata's
sample-preparation steps (§2). Cell arrays hold `NaN` for missing values;
group vectors are indexed by the group's row in the cell arrays.
"""
struct DCDHPanel
    G::Int                              # G_XX: number of groups (Stata never updates it after §2)
    T::Int                              # T_max_XX: last period (time index)
    Y::Matrix{Float64}                  # outcome (first-differenced with trends_lin)
    D::Matrix{Float64}                  # treatment (binarized with continuous)
    N::Matrix{Float64}                  # N_gt: cell weight, 0 when Y or D missing
    X::Vector{Matrix{Float64}}          # controls (user controls, then continuous terms)
    dY::Matrix{Float64}                 # first difference of Y
    alive::BitVector                    # group still in the estimation sample
    F::Vector{Int}                      # F_g: first period treatment changes (T+1 if never)
    dsq::Vector{Float64}                # D_{g,1}: baseline treatment (0 with continuous)
    dsq_int::Vector{Int}                # baseline treatment as integer code
    tkey::Vector{Int}                   # code of the trends_nonparam variables (1 if none)
    dkey::Vector{Int}                   # code of (baseline treatment, trends_nonparam)
    dfg::Vector{Float64}                # D_{g,F_g}
    Tg::Vector{Int}                     # T_g: last period with a control for g
    S::Vector{Float64}                  # S_g: 1 switcher in, 0 switcher out, NaN never switcher
    L::Vector{Int}                      # L_g = T_g - F_g + 1
    Lpl::Vector{Float64}                # placebo analogue of L_g (NaN if F_g < 3)
    cl::Vector{Int}                     # cluster code of each group
    clustered::Bool                     # whether a cluster (other than the group) was given
end


"""
Auxiliary panel information used by the post-estimation options.
"""
struct DCDHAux
    EC::Matrix{Float64}                 # ever-changed indicator (NaN on rows added by fillin)
    Yraw::Matrix{Float64}               # outcome in levels (outcome_non_diff_XX)
    Dorig::Matrix{Float64}              # treatment before binarization (continuous)
    dsq_orig::Vector{Float64}           # baseline treatment before it is set to 0 (continuous)
    W::Matrix{Float64}                  # raw cell weight (weight_XX; NaN on rows added by fillin)
    tval::Vector{Any}                   # original time value of each time index
    gid::Vector{Any}                    # original group identifier of each group
    rows::Vector{Tuple{Int,Int,Int}}    # surviving input rows: (row of `r`, group, time index)
    het::Matrix{Float64}                # predict_het variables per group (NaN if time-varying)
end


#=============================================================================
    Row table: selection and collapse (§2, before the group/time coding)
=============================================================================#

"""
    _collapse_rows(r, value_cols)

Stata's `collapse (mean) ... (count) weight_XX [pw=weight_XX], by(group time)`
(§2): weighted means of the value columns, the cell weight becomes the sum of
the weights, rows with a missing outcome carry a weight of 1e-38, and cells
whose outcome is always missing get a weight of zero.
"""
function _collapse_rows(r::DataFrame, value_cols::Vector{Symbol})
    w = [isnan(r.y[i]) ? 1e-38 : r.w[i] for i in 1:nrow(r)]
    tag = [isnan(r.y[i]) ? 1.0 : 0.0 for i in 1:nrow(r)]
    keys_ = collect(zip(r.gid, r.tval))
    order = Dict{Any,Int}()
    cells = Vector{Vector{Int}}()
    for i in 1:nrow(r)
        c = get!(order, keys_[i], length(cells) + 1)
        if c > length(cells)
            push!(cells, Int[])
        end
        push!(cells[c], i)
    end
    out = DataFrame(gid = [r.gid[c[1]] for c in cells], tval = [r.tval[c[1]] for c in cells])
    for col in value_cols
        v = r[!, col]
        vals = Vector{Any}(undef, length(cells))
        for (k, c) in enumerate(cells)
            if eltype(v) <: Real || all(i -> v[i] isa Real, c)
                # Σ w·x / Σ w, as Stata computes it: identical values may come back
                # rounded (and then, e.g., fail Stata's cluster-nesting check, as there)
                num = 0.0
                den = 0.0
                for i in c
                    x = Float64(v[i])
                    isnan(x) && continue
                    num += w[i] * x
                    den += w[i]
                end
                vals[k] = den > 0 ? num / den : NaN
            else
                vals[k] = v[c[1]]
            end
        end
        out[!, col] = eltype(v) <: Real ? Float64.(vals) : vals
    end
    out.w = [sum(w[i] for i in c) for c in cells]
    tagm = [sum(w[i] * tag[i] for i in c) / sum(w[i] for i in c) for c in cells]
    out.w[tagm .== 1] .= 0.0
    return out
end


"""
    dcdh_rows(df; y, id, t, d, g, controls, weights, cluster, trends_nonparam, extra)

Input rows after Stata's first selection steps (§2): drop rows with a missing
group, period or control, build the treatment, collapse the data when there are
several rows per (group, period), drop rows with a missing cluster, and drop
groups whose treatment or outcome is always missing. `extra` lists further
group-level variables carried along (`by`, `predict_het`). Columns: `gid`,
`tval`, `y`, `d`, `w`, `__x1..`, `clval`, `__tnp1..`, and `__ex_<name>` for `extra`.
"""
function dcdh_rows(df::DataFrame;
    y::Symbol,
    id::Symbol,
    t::Symbol,
    d::Union{Nothing,Symbol},
    g::Union{Nothing,Symbol},
    controls::Vector{Symbol},
    weights::Union{Nothing,Symbol},
    cluster::Union{Nothing,Symbol},
    trends_nonparam::Vector{Symbol},
    extra::Vector{Symbol} = Symbol[]
    )
    #=== 1. Drop rows with missing group, time, or controls ===#
    keep = .!ismissing.(df[!, id]) .& .!ismissing.(df[!, t])
    for c in controls
        keep .&= .!ismissing.(df[!, c])
    end
    d0 = df[keep, :]
    n = nrow(d0)
    n == 0 && error("fit_dcdh: no observations left after dropping missings.")

    #=== 2. Treatment: given directly (`d`) or built from the first treatment period (`g`) ===#
    tcol = d0[!, t]
    if !isnothing(d)
        dv = Float64.(coalesce.(d0[!, d], NaN))
    else
        gcol = d0[!, g]
        dv = zeros(Float64, n)
        for i in 1:n
            gi = gcol[i]
            if !ismissing(gi) && gi > 0 && tcol[i] >= gi
                dv[i] = 1.0
            end
        end
    end

    r = DataFrame(gid = d0[!, id], tval = tcol)
    r.y = Float64.(coalesce.(d0[!, y], NaN))
    r.d = dv
    r.w = isnothing(weights) ? ones(Float64, n) : Float64.(coalesce.(d0[!, weights], 0.0))
    for (k, c) in enumerate(controls)
        r[!, Symbol("__x$(k)")] = Float64.(d0[!, c])
    end
    r.clval = isnothing(cluster) ? Any[missing for _ in 1:n] : Any[_num(x) for x in d0[!, cluster]]
    for (k, c) in enumerate(trends_nonparam)
        r[!, Symbol("__tnp$(k)")] = Any[_num(x) for x in d0[!, c]]
    end
    for c in extra
        r[!, Symbol("__ex_", c)] = Any[_num(x) for x in d0[!, c]]
    end

    #=== 3. Collapse when the data is more disaggregated than group x time ===#
    if length(unique(zip(r.gid, r.tval))) != nrow(r)
        value_cols = vcat([:y, :d], [Symbol("__x$(k)") for k in 1:length(controls)],
                          [Symbol("__tnp$(k)") for k in 1:length(trends_nonparam)],
                          isnothing(cluster) ? Symbol[] : [:clval], [Symbol("__ex_", c) for c in extra])
        r = _collapse_rows(r, value_cols)
        if isnothing(cluster)
            r.clval = Any[missing for _ in 1:nrow(r)]
        end
    end

    #=== 4. Drop missing clusters, and groups with always-missing treatment or outcome ===#
    if !isnothing(cluster)
        r = r[[!(ismissing(x) || (x isa Real && isnan(x))) for x in r.clval], :]
    end
    has_y = Dict{Any,Bool}()
    has_d = Dict{Any,Bool}()
    for i in 1:nrow(r)
        has_y[r.gid[i]] = get(has_y, r.gid[i], false) || !isnan(r.y[i])
        has_d[r.gid[i]] = get(has_d, r.gid[i], false) || !isnan(r.d[i])
    end
    r = r[[has_y[x] && has_d[x] for x in r.gid], :]
    nrow(r) == 0 && error("fit_dcdh: no observations left after dropping missings.")
    return r
end


#=============================================================================
    Sample preparation (§2 of the main program)
=============================================================================#

"""
    build_dcdh_panel(r, o; n_tnp, het_cols)

Apply the sample-selection, imbalanced-panel and missing-treatment conventions
of Stata `did_multiplegt_dyn` (§2) to the row table `r`, then balance the
panel (`fillin`). Returns `(P::DCDHPanel, A::DCDHAux)`.
"""
function build_dcdh_panel(r::DataFrame, o::DCDHOptions; n_tnp::Int = 0,
                          het_cols::Vector{Symbol} = Symbol[])
    K0 = o.K0
    r = copy(r)
    r.__row = collect(1:nrow(r))

    # group_XX and time_XX: dense codes, then sort by group and time.
    r.g = _dense_rank(r.gid)
    r.t = _dense_rank(r.tval)
    sort!(r, [:g, :t])
    ng = maximum(r.g)
    tval_of = Dict(r.t[i] => r.tval[i] for i in 1:nrow(r))

    #=== 1. Imbalanced panels: first/last periods with non-missing treatment ===#
    min_t_dnm = fill(typemax(Int), ng)
    max_t_dnm = fill(typemin(Int), ng)
    min_t_ynm = fill(Inf, ng)
    for i in 1:nrow(r)
        if !isnan(r.d[i])
            min_t_dnm[r.g[i]] = min(min_t_dnm[r.g[i]], r.t[i])
            max_t_dnm[r.g[i]] = max(max_t_dnm[r.g[i]], r.t[i])
        end
        if !isnan(r.y[i])
            min_t_ynm[r.g[i]] = min(min_t_ynm[r.g[i]], r.t[i])
        end
    end
    # FMD_g: first period with missing treatment after the outcome was non-missing.
    min_t_dmiss = fill(Inf, ng)
    for i in 1:nrow(r)
        if isnan(r.d[i]) && r.t[i] >= min_t_ynm[r.g[i]]
            min_t_dmiss[r.g[i]] = min(min_t_dmiss[r.g[i]], r.t[i])
        end
    end

    # Baseline treatment D_{g,1}: treatment at the first period it is non-missing.
    dsq_g = fill(NaN, ng)
    for i in 1:nrow(r)
        if r.t[i] == min_t_dnm[r.g[i]]
            dsq_g[r.g[i]] = r.d[i]
        end
    end

    #=== 2. Design Restriction 2: drop cells after both a strict increase and decrease ===#
    if !o.dont_drop_larger_lower
        inc = falses(nrow(r))
        dec = falses(nrow(r))
        for i in 1:nrow(r)
            diff = r.d[i] - dsq_g[r.g[i]]
            inc[i] = !isnan(r.d[i]) && diff > 0
            dec[i] = !isnan(r.d[i]) && diff < 0
            if i > 1 && r.g[i] == r.g[i-1]
                inc[i] |= inc[i-1]
                dec[i] |= dec[i-1]
            end
        end
        r = r[.!(inc .& dec), :]
    end

    #=== 3. Ever changed treatment, and date of first change F_g ===#
    ec = falses(nrow(r))
    for i in 1:nrow(r)
        ec[i] = !isnan(r.d[i]) && abs(r.d[i] - dsq_g[r.g[i]]) > 0
        if i > 1 && r.g[i] == r.g[i-1]
            ec[i] |= ec[i-1]
        end
    end
    r.ec = ec
    F_g = zeros(Int, ng)
    for i in 1:nrow(r)
        if ec[i] && (i == 1 || !ec[i-1])
            F_g[r.g[i]] = max(F_g[r.g[i]], r.t[i])
        end
    end

    #=== 4. continuous: polynomials of D_{g,1} (row variables), then set D_{g,1} to 0 ===#
    dsq_orig_g = copy(dsq_g)
    r.dpol = [Tuple(dsq_g[r.g[i]]^p for p in 1:o.continuous) for i in 1:nrow(r)]
    if o.continuous > 0
        dsq_g .= ifelse.(isnan.(dsq_g), NaN, 0.0)
    end

    # Integer code of the baseline treatment, and of (baseline, trends_nonparam).
    present = sort(unique(r.g))
    dsq_int_g = zeros(Int, ng)
    codes = _dense_rank(dsq_g[present])
    for (j, gg) in enumerate(present)
        dsq_int_g[gg] = codes[j]
    end
    tkey_g = ones(Int, ng)
    if n_tnp > 0
        tvals = Dict{Int,Any}()
        for i in 1:nrow(r)
            v = Tuple(r[i, Symbol("__tnp$(k)")] for k in 1:n_tnp)
            if haskey(tvals, r.g[i]) && !isequal(tvals[r.g[i]], v)
                error("fit_dcdh: the trends_nonparam variables must be time-invariant within groups.")
            end
            tvals[r.g[i]] = v
        end
        tcodes = _dense_rank([tvals[gg] for gg in present])
        for (j, gg) in enumerate(present)
            tkey_g[gg] = tcodes[j]
        end
    end
    dkey_of = Dict{Tuple{Int,Int},Int}()
    dkey_g = zeros(Int, ng)
    for gg in present
        dkey_g[gg] = get!(dkey_of, (dsq_int_g[gg], tkey_g[gg]), length(dkey_of) + 1)
    end

    #=== 5. Drop baseline treatments with no variation in F_g ===#
    # sd(F_g) over rows within (d_sq, trends_nonparam): zero (not missing) means >= 2 rows, all equal.
    nrows_d = Dict{Int,Int}()
    fmin_d = Dict{Int,Int}()
    fmax_d = Dict{Int,Int}()
    for i in 1:nrow(r)
        l = dkey_g[r.g[i]]
        f = F_g[r.g[i]]
        nrows_d[l] = get(nrows_d, l, 0) + 1
        fmin_d[l] = min(get(fmin_d, l, f), f)
        fmax_d[l] = max(get(fmax_d, l, f), f)
    end
    r = r[[!(nrows_d[dkey_g[gg]] >= 2 && fmin_d[dkey_g[gg]] == fmax_d[dkey_g[gg]]) for gg in r.g], :]

    # G_XX: number of groups left. Stata never updates it after this point.
    G = length(unique(r.g))
    if nrow(r) == 0
        error("fit_dcdh: no treatment effect can be estimated (Design Restriction 1 not satisfied).")
    end

    #=== 6. Drop periods with no not-yet-switched control with the same baseline ===#
    has_ctrl = Dict{Tuple{Int,Int},Bool}()
    for i in 1:nrow(r)
        key = (r.t[i], dkey_g[r.g[i]])
        has_ctrl[key] = get(has_ctrl, key, false) || !r.ec[i]
    end
    r = r[[has_ctrl[(r.t[i], dkey_g[r.g[i]])] for i in 1:nrow(r)], :]

    T = maximum(r.t)
    for gg in unique(r.g)
        if F_g[gg] == 0
            F_g[gg] = T + 1
        end
    end

    #=== 7. Missing treatments ===#
    # Most conservative option: drop outcomes from FMD_g on if FMD_g < F_g.
    if o.drop_if_d_miss_before_first_switch
        for i in 1:nrow(r)
            gg = r.g[i]
            if min_t_dmiss[gg] < F_g[gg] && r.t[i] >= min_t_dmiss[gg]
                r.y[i] = NaN
            end
        end
    end

    # LDBF_g: last period before F_g with non-missing treatment (+Inf if none,
    # which reproduces Stata's comparisons with a missing value).
    ldbf = fill(Inf, ng)
    for i in 1:nrow(r)
        if r.t[i] < F_g[r.g[i]] && !isnan(r.d[i])
            ldbf[r.g[i]] = isinf(ldbf[r.g[i]]) ? r.t[i] : max(ldbf[r.g[i]], r.t[i])
        end
    end
    trunc = fill(NaN, nrow(r))

    # Before FD_g: g joins the panel at FD_g.
    for i in 1:nrow(r)
        if r.t[i] < min_t_dnm[r.g[i]]
            r.y[i] = NaN
        end
    end
    # Before LDBF_g: impute the status-quo treatment.
    for i in 1:nrow(r)
        gg = r.g[i]
        if F_g[gg] < T + 1 && isnan(r.d[i]) && r.t[i] < ldbf[gg] && r.t[i] > min_t_dnm[gg]
            # d_sq_XX, which is already 0 when continuous is specified (as in Stata)
            r.d[i] = dsq_g[gg]
        end
    end
    # Treatment missing between LDBF_g and F_g: switch date unknown, use as control until LDBF_g.
    for i in 1:nrow(r)
        gg = r.g[i]
        if F_g[gg] < T + 1 && r.t[i] > ldbf[gg] && ldbf[gg] < F_g[gg] - 1
            r.y[i] = NaN
        end
        if F_g[gg] < T + 1 && ldbf[gg] < F_g[gg] - 1
            trunc[i] = ldbf[gg] + 1
        end
    end
    for gg in unique(r.g)
        if F_g[gg] < T + 1 && ldbf[gg] < F_g[gg] - 1
            F_g[gg] = T + 1
        end
    end
    # After F_g: impute D_{g,F_g}.
    dfg_sum = zeros(Float64, ng)
    dfg_cnt = zeros(Int, ng)
    for i in 1:nrow(r)
        if r.t[i] == F_g[r.g[i]] && !isnan(r.d[i])
            dfg_sum[r.g[i]] += r.d[i]
            dfg_cnt[r.g[i]] += 1
        end
    end
    for i in 1:nrow(r)
        gg = r.g[i]
        if F_g[gg] < T + 1 && isnan(r.d[i]) && r.t[i] > F_g[gg] && ldbf[gg] == F_g[gg] - 1
            r.d[i] = dfg_cnt[gg] > 0 ? dfg_sum[gg] / dfg_cnt[gg] : NaN
        end
    end
    # Never switchers: impute D_{g,1} inside [FD_g, LD_g], drop outcomes after LD_g.
    for i in 1:nrow(r)
        gg = r.g[i]
        if F_g[gg] == T + 1 && isnan(r.d[i]) && r.t[i] > min_t_dnm[gg] && r.t[i] < max_t_dnm[gg]
            r.d[i] = dsq_g[gg]
        end
        if F_g[gg] == T + 1 && r.t[i] > max_t_dnm[gg]
            r.y[i] = NaN
        end
        if F_g[gg] == T + 1
            trunc[i] = max_t_dnm[gg] + 1
        end
    end
    r.trunc = trunc

    # Outcome in levels, before trends_lin differencing (outcome_non_diff_XX).
    r.yraw = copy(r.y)

    #=== 8. trends_lin: drop F_g = 2, first-difference the outcome and controls ===#
    if o.trends_lin
        r = r[[F_g[gg] != 2 for gg in r.g], :]
        prev = Dict{Tuple{Int,Int},Int}()
        for i in 1:nrow(r)
            prev[(r.g[i], r.t[i])] = i
        end
        fd(col) = [haskey(prev, (r.g[i], r.t[i] - 1)) ? col[i] - col[prev[(r.g[i], r.t[i] - 1)]] : NaN
                   for i in 1:nrow(r)]
        r.y = fd(r.y)
        for k in 1:K0
            c = Symbol("__x$(k)")
            r[!, c] = fd(Float64.(r[!, c]))
        end
        r = r[r.t .!= 1, :]
    end

    #=== 9. Balance the panel (fillin) ===#
    groups = sort(unique(r.g))
    gidx = Dict(groups[j] => j for j in eachindex(groups))
    G0 = length(groups)
    times = sort(unique(r.t))
    n_times = length(times)
    Y = fill(NaN, G0, T)
    Yraw = fill(NaN, G0, T)
    Dm = fill(NaN, G0, T)
    W = fill(NaN, G0, T)
    X = [fill(NaN, G0, T) for _ in 1:K0]
    Dpol = [fill(NaN, G0, T) for _ in 1:o.continuous]
    EC = fill(NaN, G0, T)
    nrows_g = zeros(Int, G0)
    trunc_g = fill(NaN, G0)
    rows = Tuple{Int,Int,Int}[]
    gid_of = Vector{Any}(undef, G0)
    for i in 1:nrow(r)
        j = gidx[r.g[i]]
        tt = r.t[i]
        Y[j, tt] = r.y[i]
        Yraw[j, tt] = r.yraw[i]
        Dm[j, tt] = r.d[i]
        W[j, tt] = r.w[i]
        for k in 1:K0
            X[k][j, tt] = r[i, Symbol("__x$(k)")]
        end
        for p in 1:o.continuous
            Dpol[p][j, tt] = r.dpol[i][p]
        end
        EC[j, tt] = r.ec[i] ? 1.0 : 0.0
        nrows_g[j] += 1
        trunc_g[j] = r.trunc[i]
        gid_of[j] = r.gid[i]
        push!(rows, (r.__row[i], j, tt))
    end
    F = [F_g[gg] for gg in groups]
    dsq = [dsq_g[gg] for gg in groups]
    dsq_orig = [dsq_orig_g[gg] for gg in groups]
    dsq_int = [dsq_int_g[gg] for gg in groups]
    tkey = [tkey_g[gg] for gg in groups]
    dkey = [dkey_g[gg] for gg in groups]

    # N_gt: cell weight, zero when the outcome or the treatment is missing.
    N = zeros(Float64, G0, T)
    for j in 1:G0, tt in 1:T
        if !isnan(Y[j, tt]) && !isnan(Dm[j, tt])
            N[j, tt] = W[j, tt]
        end
    end

    #=== 10. T_g: last period where g still has a control with the same baseline ===#
    # max over g's rows of min(F_g, trunc); rows added by fillin carry F_g.
    ftrunc = zeros(Int, G0)
    for j in 1:G0
        has_filled = nrows_g[j] < n_times
        ftrunc[j] = (has_filled || isnan(trunc_g[j])) ? F[j] : Int(min(F[j], trunc_g[j]))
    end
    Tmax_d = Dict{Int,Int}()
    for j in 1:G0
        Tmax_d[dkey[j]] = max(get(Tmax_d, dkey[j], typemin(Int)), ftrunc[j])
    end
    Tg = [Tmax_d[dkey[j]] - 1 for j in 1:G0]

    #=== 11. S_g: switcher in (1) / out (0) from average post-switch treatment ===#
    alive = trues(G0)
    S = fill(NaN, G0)
    base = o.continuous > 0 ? dsq_orig : dsq
    for j in 1:G0
        s = 0.0
        c = 0
        for tt in max(F[j], 1):min(Tg[j], T)
            if !isnan(Dm[j, tt])
                s += Dm[j, tt]
                c += 1
            end
        end
        avg = c > 0 ? s / c : NaN
        # No-first-stage switchers are dropped (G_XX is not updated).
        if avg == base[j] && F[j] != Tg[j] + 1
            alive[j] = false
            continue
        end
        if F[j] != T + 1 && !isnan(avg)
            S[j] = avg > base[j] ? 1.0 : 0.0
        end
    end

    #=== 12. continuous: binarize and staggerize the treatment, add controls ===#
    Dorig = copy(Dm)
    if o.continuous > 0
        for j in 1:G0, tt in 1:T
            Dm[j, tt] = isnan(S[j]) ? NaN : (F[j] <= tt ? 1.0 : 0.0) * (S[j] == 0 ? -1.0 : 1.0)
        end
        # time_fe_k * D_{g,1}^p for k = 2..(number of periods), p = 1..order
        for k in 2:n_times, p in 1:o.continuous
            push!(X, [(tt >= k ? 1.0 : 0.0) * Dpol[p][j, tt] for j in 1:G0, tt in 1:T])
        end
    end

    # D_{g,F_g}, L_g, and the placebo analogue of L_g.
    dfg = fill(NaN, G0)
    for j in 1:G0
        if F[j] <= T
            dfg[j] = Dm[j, F[j]]
        end
        if isnan(dfg[j]) && F[j] == T + 1
            dfg[j] = dsq[j]
        end
    end
    L = [Tg[j] - F[j] + 1 for j in 1:G0]
    Lpl = [F[j] >= 3 ? Float64(min(L[j], F[j] - 2)) : NaN for j in 1:G0]

    #=== 13. Clusters: must be weakly coarser than groups ===#
    cl_g = collect(1:G0)
    if o.clustered
        clv = Vector{Any}(undef, nrow(r))
        for i in 1:nrow(r)
            clv[i] = r.clval[i]
        end
        clcode = _dense_rank(clv)
        cmin = fill(typemax(Int), G0)
        cmax = fill(typemin(Int), G0)
        for i in 1:nrow(r)
            j = gidx[r.g[i]]
            cmin[j] = min(cmin[j], clcode[i])
            cmax[j] = max(cmax[j], clcode[i])
        end
        if any(cmin .!= cmax)
            error("fit_dcdh: the group variable should be nested within the clustering variable.")
        end
        cl_g = cmin
    end

    # First-differenced outcome.
    dY = fill(NaN, G0, T)
    for j in 1:G0, tt in 2:T
        dY[j, tt] = Y[j, tt] - Y[j, tt-1]
    end

    # predict_het variables: one value per group (NaN when time-varying or missing).
    het = fill(NaN, G0, length(het_cols))
    for (k, c) in enumerate(het_cols)
        seen = falses(G0)
        for i in 1:nrow(r)
            j = gidx[r.g[i]]
            v = r[i, c]
            v = (ismissing(v) || !(v isa Real)) ? NaN : Float64(v)
            if !seen[j]
                het[j, k] = v
                seen[j] = true
            elseif !isequal(het[j, k], v)
                het[j, k] = NaN
            end
        end
    end

    P = DCDHPanel(G, T, Y, Dm, N, X, dY, alive, F, dsq, dsq_int, tkey, dkey, dfg, Tg,
                  S, L, Lpl, cl_g, o.clustered)
    A = DCDHAux(EC, Yraw, Dorig, dsq_orig, W, Any[get(tval_of, tt, missing) for tt in 1:T],
                gid_of, rows, het)
    return P, A
end


#=============================================================================
    Controls (§3 of the main program)
=============================================================================#

"""
Output of the controls pre-estimation step (§3), per baseline treatment level.
"""
struct DCDHControls
    K::Int                                  # number of controls
    useful::Dict{Int,Int}                   # useful_res_XX (>1: residualize this level)
    θ::Dict{Int,Vector{Float64}}            # coefs_sq_XX: θ_d
    inv_den::Dict{Int,Matrix{Float64}}      # inv_Denom_XX: Den_d⁻¹ (rescaled)
    in_sum::Dict{Int,Matrix{Float64}}       # in_sum_k_l: G × K, per group sums
end


"""
    _wls_time_fe(rows, dY, dX, N, tkey)

Weighted regression of `dY` on the controls' first differences `dX` and a full
set of time dummies (interacted with the trends_nonparam cells), no constant
(Stata `reg diff_y_XX diff_X* ibn.time_XX [aw=N_gt_XX], noconst`), solved by
within-cell demeaning. Returns the slope vector and a Dict of fixed effects.
"""
function _wls_time_fe(rows::Vector{Tuple{Int,Int}}, dY::Matrix{Float64},
                      dX::Vector{Matrix{Float64}}, N::Matrix{Float64}, tkey::Vector{Int})
    K = length(dX)
    sw = Dict{Tuple{Int,Int},Float64}()
    sy = Dict{Tuple{Int,Int},Float64}()
    sx = Dict{Tuple{Int,Int},Vector{Float64}}()
    for (j, tt) in rows
        key = (tt, tkey[j])
        w = N[j, tt]
        sw[key] = get(sw, key, 0.0) + w
        sy[key] = get(sy, key, 0.0) + w * dY[j, tt]
        v = get!(sx, key, zeros(Float64, K))
        for k in 1:K
            v[k] += w * dX[k][j, tt]
        end
    end
    my = Dict(key => sy[key] / sw[key] for key in keys(sw))
    mx = Dict(key => sx[key] ./ sw[key] for key in keys(sw))

    XtX = zeros(Float64, K, K)
    Xty = zeros(Float64, K)
    for (j, tt) in rows
        key = (tt, tkey[j])
        w = N[j, tt]
        xd = [dX[k][j, tt] - mx[key][k] for k in 1:K]
        yd = dY[j, tt] - my[key]
        XtX .+= w .* (xd * xd')
        Xty .+= w .* xd .* yd
    end
    β = _invsym(XtX) * Xty
    fe = Dict(key => my[key] - sum(mx[key] .* β) for key in keys(sw))
    return β, fe
end


"""
    dcdh_controls!(P, EC; verbose)

Pre-estimation steps for `controls` (§3): residualization coefficients θ_d,
the rescaled matrices Den_d⁻¹, and the per-group sums that enter the variance
adjustment (core §2, `in_sum`). Drops baseline levels for which the
residualization cannot be run, as Stata does. Returns a `DCDHControls`.
"""
function dcdh_controls!(P::DCDHPanel, EC::Matrix{Float64}; verbose::Bool=false)
    K = length(P.X)
    G0, T = size(P.Y)
    N = P.N
    dY = P.dY

    #=== 1. First differences of the controls ===#
    dX = [fill(NaN, G0, T) for _ in 1:K]
    for k in 1:K, j in 1:G0, tt in 2:T
        dX[k][j, tt] = P.X[k][j, tt] - P.X[k][j, tt-1]
    end
    fd_all = falses(G0, T)
    for j in 1:G0, tt in 1:T
        fd_all[j, tt] = all(k -> !isnan(dX[k][j, tt]), 1:K)
    end

    # Cells used for θ_d: not yet switched, ΔY and all ΔX non-missing.
    use = falses(G0, T)
    for j in 1:G0, tt in 1:T
        use[j, tt] = P.alive[j] && _seq(EC[j, tt], 0.0) && !isnan(dY[j, tt]) && fd_all[j, tt]
    end

    #=== 2. Residuals of ΔX on time × baseline FE (weighted), times sqrt(N_gt) ===#
    resid = [zeros(Float64, G0, T) for _ in 1:K]
    prod = [zeros(Float64, G0, T) for _ in 1:K]
    for k in 1:K
        sw = Dict{Tuple{Int,Int},Float64}()
        sx = Dict{Tuple{Int,Int},Float64}()
        for j in 1:G0, tt in 1:T
            if use[j, tt]
                key = (tt, P.dkey[j])
                sw[key] = get(sw, key, 0.0) + N[j, tt]
                sx[key] = get(sx, key, 0.0) + N[j, tt] * dX[k][j, tt]
            end
        end
        for j in 1:G0, tt in 1:T
            if use[j, tt]
                key = (tt, P.dkey[j])
                v = sqrt(N[j, tt]) * (dX[k][j, tt] - _sdiv(sx[key], sw[key]))
                resid[k][j, tt] = isnan(v) ? 0.0 : v
                prod[k][j, tt] = resid[k][j, tt] * sqrt(N[j, tt])
            end
        end
    end

    #=== 3. Per baseline level: θ_d, Den_d⁻¹, and fitted values of the first stage ===#
    levels = sort(unique(P.dsq_int[P.alive]))
    useful = Dict{Int,Int}()
    θ = Dict{Int,Vector{Float64}}()
    inv_den = Dict{Int,Matrix{Float64}}()
    Ehat_int = Dict{Int,Matrix{Float64}}()
    singular = Float64[]
    no_resid = Int[]
    for l in levels
        in_l = [P.alive[j] && P.dsq_int[j] == l for j in 1:G0]

        # Regression of ΔY on ΔX and time dummies among not-yet-switchers.
        rows = Tuple{Int,Int}[]
        for j in 1:G0, tt in 1:T
            if in_l[j] && tt < P.F[j] && !isnan(dY[j, tt]) && fd_all[j, tt] && N[j, tt] > 0
                push!(rows, (j, tt))
            end
        end
        if isempty(rows)
            verbose && @warn "fit_dcdh: baseline treatment level $l dropped because of insufficient observations."
            P.alive[in_l] .= false
            continue
        end
        β, fe = _wls_time_fe(rows, dY, dX, N, P.tkey)
        E = fill(NaN, G0, T)
        for j in 1:G0, tt in 1:T
            if in_l[j] && tt < P.F[j] && fd_all[j, tt]
                E[j, tt] = sum(β[k] * dX[k][j, tt] for k in 1:K) + get(fe, (tt, P.tkey[j]), 0.0)
            end
        end
        Ehat_int[l] = E

        # A level is relevant iff its groups have at least two values of F_g.
        useful[l] = length(unique(P.F[in_l]))
        useful[l] > 1 || continue

        kept = [(j, tt) for j in 1:G0, tt in 1:T if in_l[j] && use[j, tt]]
        if isempty(kept)
            push!(singular, P.dsq[findfirst(in_l)])
            push!(no_resid, l)
            useful[l] = 1
            continue
        end
        XX = zeros(Float64, K, K)
        Xy = zeros(Float64, K)
        for (j, tt) in kept
            xr = [resid[k][j, tt] for k in 1:K]
            XX .+= xr * xr'
            Xy .+= xr .* (sqrt(N[j, tt]) * dY[j, tt])
        end
        θ[l] = _invsym(XX) * Xy
        if abs(det(XX)) <= 1e-16
            push!(singular, P.dsq[findfirst(in_l)])
        end

        # Den_d⁻¹ rescaled by the number of not-yet-switched cells and G.
        maxF = maximum(P.F[j] for (j, _) in kept)
        Nc = 0.0
        for (j, tt) in kept
            if tt >= 2 && tt <= maxF - 1 && tt < P.F[j] && !isnan(dY[j, tt])
                Nc += N[j, tt]
            end
        end
        inv_den[l] = _invsym(XX) * Nc * P.G
    end
    if !isempty(singular) && verbose
        @warn "fit_dcdh: some control variables are not taken into account for groups with baseline treatment equal to: $(unique(singular)) (too few observations or collinear controls)."
    end
    for l in no_resid
        P.alive[[P.dsq_int[j] == l for j in 1:G0]] .= false
    end

    #=== 4. in_sum: per group term of U^{var,X} (core §2) ===#
    levels = sort(unique(P.dsq_int[P.alive]))
    in_sum = Dict{Int,Matrix{Float64}}()
    for l in levels
        haskey(Ehat_int, l) || continue
        in_l = [P.alive[j] && P.dsq_int[j] == l for j in 1:G0]
        T_d = maximum(P.F[in_l]) - 1

        # Number of not-yet-switched groups (or clusters) at t, for the DOF adjustment.
        den = fill(NaN, G0, T)
        for tt in 1:T
            members = [j for j in 1:G0 if in_l[j] && P.F[j] > tt && !isnan(dY[j, tt])]
            if P.clustered
                nclu = length(unique(P.cl[members]))
                for j in members
                    den[j, tt] = nclu
                end
            else
                for j in 1:G0
                    if in_l[j]
                        den[j, tt] = length(members)
                    end
                end
            end
        end

        Nc = 0.0
        for j in 1:G0, tt in 1:T
            if in_l[j] && tt >= 2 && tt <= T_d && tt < P.F[j] && !isnan(dY[j, tt])
                Nc += N[j, tt]
            end
        end

        sums = zeros(Float64, G0, K)
        E = Ehat_int[l]
        for k in 1:K, j in 1:G0
            in_l[j] || continue
            s = 0.0
            for tt in 1:T
                isnan(E[j, tt]) && continue
                Ey = E[j, tt] * (_sge(den[j, tt], 2) ? 1.0 : 0.0)
                adj = _sgt(den[j, tt], 1) ? sqrt(_sdiv(den[j, tt], den[j, tt] - 1)) - 1 : 0.0
                factor = 1 + (_sge(den[j, tt], 2) ? 1.0 : 0.0) * adj
                win = (tt >= 2 && tt <= P.F[j] - 1) ? 1.0 : 0.0
                v = _sdiv(prod[k][j, tt] * factor * (dY[j, tt] - Ey) * win, Nc)
                isnan(v) || (s += v)
            end
            sums[j, k] = s
        end
        in_sum[l] = sums
    end

    return DCDHControls(K, useful, θ, inv_den, in_sum)
end
