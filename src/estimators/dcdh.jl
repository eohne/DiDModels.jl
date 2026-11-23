#=============================================================================
    de Chaisemartin & D'Haultfœuille (2024) event-study estimator:
    estimation (§4-§6 of the main program), post-estimation options (§8),
    and the `by`, `by_path` and `bootstrap` wrappers.
=============================================================================#

# Cluster-level sums of a per-group influence function (alive groups only).
function _cluster_scores(P::DCDHPanel, u::Vector{Float64})
    s = Dict{Int,Float64}()
    for j in eachindex(u)
        P.alive[j] || continue
        key = P.clustered ? P.cl[j] : j
        s[key] = get(s, key, 0.0) + u[j]
    end
    return s
end

# Rank check of the ado file (§6): ratio of largest to smallest eigenvalue, missing if singular.
function _eigen_ratio(V::Matrix{Float64})
    ev = sort(eigvals(Symmetric(V)), rev=true)
    return abs(_sdiv(ev[1], ev[end]))
end

# Joint χ² test of nullity (Stata §6): invsym, with the rank check of the ado file.
function _joint_test(b::Vector{Float64}, V::Matrix{Float64})
    chi2 = dot(b, _invsym(V) * b)
    return isnan(_eigen_ratio(V)) ? NaN : ccdf(Chisq(length(b)), chi2)
end

# Test that effects lb..ub are equal (Stata effects_equal), given the effects' rank check.
function _equality_test(b::Vector{Float64}, V::Matrix{Float64}, ratio::Float64)
    n = length(b)
    Dm = hcat(Matrix{Float64}(I, n - 1, n - 1), zeros(n - 1)) .- 1 / n
    tb = Dm * b
    tv = Dm * V * Dm'
    tv = (tv .+ tv') ./ 2
    chi2 = dot(tb, _invsym(tv) * tb)
    return isnan(ratio) ? NaN : ccdf(Chisq(n - 1), chi2)
end


#=============================================================================
    Estimation (§4-§6)
=============================================================================#

"""
    dcdh_estimate(r, o; n_tnp, het_cols, compute_var, verbose)

Run the whole estimation on a prepared row table `r` (see `dcdh_rows`):
sample preparation, controls, the core program for switchers in and out, and
the aggregation of §5. Returns a NamedTuple with the estimates in Stata order
(`Effect_1..`, `Placebo_1..`), their influence functions, and the panel and
core results used by the post-estimation options.
"""
function dcdh_estimate(r::DataFrame, o::DCDHOptions; n_tnp::Int=0,
                       het_cols::Vector{Symbol}=Symbol[], compute_var::Bool=true,
                       verbose::Bool=false)

    #=== 1. Sample preparation (§2) and controls (§3) ===#
    P, A = build_dcdh_panel(r, o; n_tnp=n_tnp, het_cols=het_cols)
    C = isempty(P.X) ? nothing : dcdh_controls!(P, A.EC; verbose=verbose)

    #=== 2. Number of effects and placebos that can be estimated (§4) ===#
    in_ok = [P.alive[j] && _seq(P.S[j], 1.0) for j in eachindex(P.S)]
    out_ok = [P.alive[j] && _seq(P.S[j], 0.0) for j in eachindex(P.S)]
    L_u = (o.switchers != :out && any(in_ok)) ? maximum(P.L[in_ok]) : 0
    L_a = (o.switchers != :in && any(out_ok)) ? maximum(P.L[out_ok]) : 0
    Lpl_u = (o.switchers != :out && any(in_ok)) ? maximum(filter(!isnan, P.Lpl[in_ok]); init=-Inf) : -Inf
    Lpl_a = (o.switchers != :in && any(out_ok)) ? maximum(filter(!isnan, P.Lpl[out_ok]); init=-Inf) : -Inf
    # trends_lin: the data starts at period 2.
    Lpl_u = isinf(Lpl_u) ? 0 : Int(Lpl_u) - (o.trends_lin ? 1 : 0)
    Lpl_a = isinf(Lpl_a) ? 0 : Int(Lpl_a) - (o.trends_lin ? 1 : 0)
    if max(L_u, L_a) <= 0
        error("fit_dcdh: no treatment effect can be estimated (Design Restriction 1 not satisfied).")
    end
    l_eff = min(max(L_u, L_a), o.effects)
    l_pl = o.placebo == 0 ? 0 : max(min(max(Lpl_u, Lpl_a), o.placebo, o.effects), 0)
    if verbose && l_eff < o.effects
        @warn "fit_dcdh: the number of effects requested is too large; estimating $l_eff effect(s)."
    end
    if verbose && o.placebo > 0 && l_pl < o.placebo
        @warn "fit_dcdh: estimating $l_pl placebo(s)."
    end

    #=== 3. Core program for switchers in and out (§4) ===#
    G0, T = size(P.Y)
    function run_side(inc, Lmax, Lplmax)
        Lmax > 0 || return nothing
        le = min(l_eff, Lmax)
        lp = l_pl == 0 ? 0 : min(l_pl, Lplmax)
        if !o.trends_lin
            return dcdh_core(P, C, A, o, inc, le, max(lp, 0), l_eff, l_pl;
                             same_sw=o.same_switchers, same_sw_pl=o.same_switchers_pl,
                             less_conservative=o.less_conservative_se)
        end
        # trends_lin: one core run per effect (and per placebo), with same_switchers.
        parts = [dcdh_core(P, C, A, o, inc, min(ℓ, Lmax), 0, ℓ, 0; same_sw=true,
                           less_conservative=o.less_conservative_se) for ℓ in 1:le]
        pick(f, ℓ) = length(getfield(parts[ℓ], f)) >= ℓ ? getfield(parts[ℓ], f)[ℓ] : nothing
        pl_parts = [dcdh_core(P, C, A, o, inc, min(ℓ, Lmax), min(ℓ, Lplmax), ℓ, ℓ;
                              same_sw=true, same_sw_pl=true,
                              less_conservative=o.less_conservative_se) for ℓ in 1:max(lp, 0)]
        pickpl(f, ℓ) = length(getfield(pl_parts[ℓ], f)) >= ℓ ? getfield(pl_parts[ℓ], f)[ℓ] : nothing
        z(x, d) = isnothing(x) ? d : x
        return (Nℓ = [z(pick(:Nℓ, ℓ), 0.0) for ℓ in 1:le],
                Nℓ_unw = [z(pick(:Nℓ_unw, ℓ), 0.0) for ℓ in 1:le],
                U = [z(pick(:U, ℓ), zeros(G0)) for ℓ in 1:le],
                U_var = [z(pick(:U_var, ℓ), zeros(G0)) for ℓ in 1:le],
                count = [z(pick(:count, ℓ), zeros(G0, T)) for ℓ in 1:le],
                δnorm = [z(pick(:δnorm, ℓ), 0.0) for ℓ in 1:le],
                sw = [z(pick(:sw, ℓ), fill(NaN, G0, T)) for ℓ in 1:le],
                Nw = [z(pick(:Nw, ℓ), fill(NaN, G0)) for ℓ in 1:le],
                Npl = [z(pickpl(:Npl, ℓ), 0.0) for ℓ in 1:max(lp, 0)],
                Npl_unw = [z(pickpl(:Npl_unw, ℓ), 0.0) for ℓ in 1:max(lp, 0)],
                U_pl = [z(pickpl(:U_pl, ℓ), zeros(G0)) for ℓ in 1:max(lp, 0)],
                U_pl_var = [z(pickpl(:U_pl_var, ℓ), zeros(G0)) for ℓ in 1:max(lp, 0)],
                count_pl = [z(pickpl(:count_pl, ℓ), zeros(G0, T)) for ℓ in 1:max(lp, 0)],
                δnorm_pl = [z(pickpl(:δnorm_pl, ℓ), 0.0) for ℓ in 1:max(lp, 0)],
                sum_N = 0.0, U_avg = zeros(G0), U_avg_var = zeros(G0), U_den = 0.0)
    end
    rin = run_side(1, L_u, Lpl_u)
    rout = run_side(0, L_a, Lpl_a)

    # Per-ℓ accessors returning a default when a side did not run or stopped earlier.
    getℓ(rr, f, ℓ, dflt) = (isnothing(rr) || length(getfield(rr, f)) < ℓ) ? dflt : getfield(rr, f)[ℓ]
    gets(rr, f, dflt) = isnothing(rr) ? dflt : getfield(rr, f)

    #=== 4. Aggregate switchers in and out: estimates and influence functions (§5) ===#
    G = P.G
    zG = zeros(G0)
    est = Float64[]
    ifs = Vector{Float64}[]
    n_sw = Float64[]
    n_cells = Float64[]
    is_eff = Bool[]
    ℓ_of = Int[]
    δ_glob = Float64[]
    for (kind, nℓ) in ((:eff, l_eff), (:pl, l_pl))
        fN, fNu, fU, fV, fC, fδ = kind == :eff ?
            (:Nℓ, :Nℓ_unw, :U, :U_var, :count, :δnorm) :
            (:Npl, :Npl_unw, :U_pl, :U_pl_var, :count_pl, :δnorm_pl)
        for ℓ in 1:nℓ
            N1 = getℓ(rin, fN, ℓ, 0.0)
            N0 = getℓ(rout, fN, ℓ, 0.0)
            tot = N1 + N0
            # Switchers out enter with a minus sign (U^- = -U).
            u = tot == 0 ? fill(NaN, G0) :
                (N1 / tot) .* getℓ(rin, fU, ℓ, zG) .- (N0 / tot) .* getℓ(rout, fU, ℓ, zG)
            uv = tot == 0 ? fill(NaN, G0) :
                (N1 / tot) .* getℓ(rin, fV, ℓ, zG) .- (N0 / tot) .* getℓ(rout, fV, ℓ, zG)
            b = tot == 0 ? NaN : sum(u[P.alive]) / G
            δ = tot == 0 ? NaN : (N1 / tot) * getℓ(rin, fδ, ℓ, 0.0) + (N0 / tot) * getℓ(rout, fδ, ℓ, 0.0)
            if o.normalized
                b = _sdiv(b, δ)
                uv = uv ./ δ
            end
            push!(est, b)
            push!(ifs, uv)
            push!(n_sw, o.weighted ? getℓ(rin, fNu, ℓ, 0.0) + getℓ(rout, fNu, ℓ, 0.0) : tot)
            cnt = max.(getℓ(rin, fC, ℓ, zeros(G0, T)), getℓ(rout, fC, ℓ, zeros(G0, T)))
            push!(n_cells, Float64(count(>(0), cnt[P.alive, :])))
            push!(is_eff, kind == :eff)
            push!(ℓ_of, ℓ)
            push!(δ_glob, δ)
        end
    end

    #=== 5. Average total effect (§5) ===#
    δ_avg = NaN
    uv_avg = zG
    n_sw_avg = sum(n_sw[is_eff])
    cnt_avg = zeros(Float64, G0, T)
    if !o.trends_lin
        su_in = gets(rin, :U_den, 0.0) * gets(rin, :sum_N, 0.0)
        su_out = gets(rout, :U_den, 0.0) * gets(rout, :sum_N, 0.0)
        w_plus = o.switchers == :in ? 1.0 : o.switchers == :out ? 0.0 : _sdiv(su_in, su_in + su_out)
        u_avg = w_plus .* gets(rin, :U_avg, zG) .- (1 - w_plus) .* gets(rout, :U_avg, zG)
        uv_avg = w_plus .* gets(rin, :U_avg_var, zG) .- (1 - w_plus) .* gets(rout, :U_avg_var, zG)
        δ_avg = sum(u_avg[P.alive]) / G
        for ℓ in 1:l_eff
            cnt_avg .= max.(cnt_avg, getℓ(rin, :count, ℓ, zeros(G0, T)), getℓ(rout, :count, ℓ, zeros(G0, T)))
        end
    end

    #=== 6. Covariance matrix of effects and placebos (§5-§6) ===#
    # Σ_{ij} = Σ_c U_{c,i} U_{c,j} / G², with U summed within clusters (Stata e(V)).
    ok = .!isnan.(est)
    V = fill(NaN, length(est), length(est))
    var_avg = NaN
    if compute_var
        idx = findall(ok)
        scores = [_cluster_scores(P, ifs[i]) for i in idx]
        ckeys = isempty(scores) ? Int[] : collect(keys(scores[1]))
        E = zeros(Float64, length(ckeys), length(idx))
        for (k, i) in enumerate(idx), (c, key) in enumerate(ckeys)
            E[c, k] = scores[k][key]
        end
        V[idx, idx] = transpose(E) * E ./ G^2
        if !o.trends_lin
            s_avg = _cluster_scores(P, uv_avg)
            var_avg = sum(v^2 for v in values(s_avg); init=0.0) / G^2
        end
    end

    return (P = P, A = A, C = C, rin = rin, rout = rout, l_eff = l_eff, l_pl = l_pl,
            est = est, ifs = ifs, V = V, ok = ok, is_eff = is_eff, ℓ_of = ℓ_of,
            n_sw = n_sw, n_cells = n_cells, δ_glob = δ_glob,
            δ_avg = δ_avg, var_avg = var_avg, n_sw_avg = n_sw_avg,
            n_cells_avg = Float64(count(>(0), cnt_avg[P.alive, :])))
end


#=============================================================================
    Post-estimation options (§7-§8)
=============================================================================#

# switcher_tag_XX: ℓ on the cell F_g-1+ℓ of switchers counted in effect ℓ.
function _switcher_tags(R)
    P = R.P
    G0, T = size(P.Y)
    tag = zeros(Int, G0, T)
    for rr in (R.rin, R.rout)
        isnothing(rr) && continue
        for (ℓ, sw) in enumerate(rr.sw), j in 1:G0, tt in 1:T
            if _seq(sw[j, tt], 1.0)
                tag[j, tt] = ℓ
            end
        end
    end
    return tag
end

# Average number of periods over which a treatment's effect is accumulated (§7).
function _avg_periods(R, o::DCDHOptions)
    o.trends_lin && return NaN
    P = R.P
    G0, T = size(P.Y)
    D = o.continuous > 0 ? R.A.Dorig : P.D
    dsq = o.continuous > 0 ? R.A.dsq_orig : P.dsq
    tag = _switcher_tags(R)
    num = 0.0
    den = 0.0
    for j in 1:G0, tt in 1:T
        ℓ = tag[j, tt]
        (ℓ > 0 && P.alive[j]) || continue
        c = (D[j, tt] - dsq[j]) * P.S[j] + (1 - P.S[j]) * (dsq[j] - D[j, tt])
        (isnan(c) || c == 0) && continue
        Mg = min(R.l_eff, P.Tg[j] - P.F[j] + 1)
        num += c * (Mg - (ℓ - 1))
        den += c
    end
    return _sdiv(num, den)
end

"""
    _dcdh_ols_hc2(y, X, w, cl; ncoef)

Weighted OLS (Stata `regress [aw=w]`) with HC2 standard errors, or, when `cl`
is given, CR2 cluster-robust standard errors (`vce(hc2 clustvar, dfadjust)`).
`X` may be rank deficient (cell dummies): as in Stata, columns collinear with
earlier ones are omitted. Observations with leverage 1 (alone in their cell)
contribute nothing to the HC2 meat. Returns `(β, V, omitted, df_m, df_r)` for
the columns `coefs` (the coefficients of interest), where, as in Stata,
`df_m` follows Stata's `e(df_m)` (see below)
and `df_r` the residual degrees of freedom (N - rank, or #clusters - 1).
"""
function _dcdh_ols_hc2(y::Vector{Float64}, X::Matrix{Float64}, w::Vector{Float64},
                       cl::Union{Nothing,Vector{Int}}; coefs::UnitRange{Int})
    n = length(y)
    sw = sqrt.(w)
    Xt = X .* sw
    yt = y .* sw
    Ginv = _invsym(Xt' * Xt)
    β = Ginv * (Xt' * yt)
    e = yt .- Xt * β
    rank = count(i -> Ginv[i, i] != 0, 1:size(X, 2))
    meat = zeros(size(X, 2), size(X, 2))
    if isnothing(cl)
        for i in 1:n
            xi = Xt[i, :]
            h = dot(xi, Ginv * xi)
            1 - h < 1e-10 && continue
            meat .+= (e[i]^2 / (1 - h)) .* (xi * xi')
        end
        df_r = n - rank
    else
        for c in unique(cl)
            idx = findall(==(c), cl)
            Xc = Xt[idx, :]
            Hcc = Xc * Ginv * Xc'
            ev = eigen(Symmetric(Matrix{Float64}(I, length(idx), length(idx)) .- Hcc))
            Ac = ev.vectors * Diagonal([λ > 1e-12 ? 1 / sqrt(λ) : 0.0 for λ in ev.values]) * ev.vectors'
            s = Xc' * (Ac * e[idx])
            meat .+= s * s'
        end
        df_r = length(unique(cl)) - 1
    end
    V = Ginv * meat * Ginv
    omitted = [Ginv[i, i] == 0 for i in coefs]
    # e(df_m), as reported by Stata (rule matched on its output): with HC2, the
    # rank of the robust VCE minus one (the constant); with CR2, the rank of the
    # robust VCE of the non-constant coefficients.
    first_col = isnothing(cl) ? 1 : 2
    est = [i for i in first_col:size(X, 2) if Ginv[i, i] != 0]
    ev = eigvals(Symmetric(V[est, est]))
    df_m = isempty(ev) ? 0 : count(>(1e-10 * maximum(abs.(ev))), ev) - (isnothing(cl) ? 1 : 0)
    return β[coefs], V[coefs, coefs], omitted, df_m, df_r
end

"""
    _predict_het(R, o, het_cols, which; hc2bm)

Stata `predict_het` (§8): for each requested effect ℓ, regress
S_g(Y_{g,F_g-1+ℓ} - Y_{g,F_g-1}) on the time-invariant variables `het_cols`
and F_g × D_{g,1} × S_g (× trends_nonparam) cell dummies among the switchers
of effect ℓ, weighting by N_gt, with HC2 (or CR2, `predict_het_hc2bm`)
standard errors; the same for placebos. Returns a DataFrame.
"""
function _predict_het(R, o::DCDHOptions, het_cols::Vector{Symbol}, which; hc2bm::Bool=false,
                      tnp::Bool=false, labels::Vector{Symbol}=het_cols)
    P = R.P
    A = R.A
    G0, T = size(P.Y)
    tag = _switcher_tags(R)
    out = DataFrame(estimate = String[], variable = String[], coef = Float64[], se = Float64[],
                    t = Float64[], lb = Float64[], ub = Float64[], n = Int[], p_joint = Float64[])
    for (kind, nmax) in ((:effect, R.l_eff), (:placebo, R.l_pl))
        nmax == 0 && continue
        ells = which === :all ? collect(1:nmax) : collect(which)
        if any(>(nmax), ells)
            kind == :effect && error("fit_dcdh: predict_het effects exceed the number of effects estimated ($nmax).")
            @warn "fit_dcdh: predict_het numbers exceed the number of placebos ($nmax); placebo tables skipped."
            continue
        end
        for ℓ in ells
            ys = Float64[]
            rows = Int[]
            ws = Float64[]
            for j in 1:G0
                P.alive[j] || continue
                tt = P.F[j] - 1 + ℓ
                (tt >= 1 && tt <= T && tag[j, tt] == ℓ && tt <= P.Tg[j]) || continue
                Shet = P.S[j] == 0 ? -1.0 : P.S[j]
                y1 = P.F[j] - 1 >= 1 ? A.Yraw[j, P.F[j]-1] : NaN
                yl = if kind == :effect
                    A.Yraw[j, tt]
                else
                    P.F[j] - 1 - ℓ >= 1 ? A.Yraw[j, P.F[j]-1-ℓ] : NaN
                end
                v = yl - y1
                if o.trends_lin
                    y2 = P.F[j] - 2 >= 1 ? A.Yraw[j, P.F[j]-2] : NaN
                    v -= ℓ * (y1 - y2)
                end
                v *= Shet
                (isnan(v) || any(isnan, A.het[j, :])) && continue
                push!(ys, v)
                push!(rows, j)
                push!(ws, P.N[j, tt])
            end
            nh = length(het_cols)
            cells = [tnp ? (P.F[j], P.dsq_int[j], P.S[j], P.tkey[j]) : (P.F[j], P.dsq_int[j], P.S[j]) for j in rows]
            levels = unique(cells)
            # Stata's parameterization of `F_g#d_sq#S_g`: constant, the predict_het
            # variables, then one dummy per cell except the base cell (lowest level
            # of each factor), in sorted order; further collinear columns are omitted.
            base = Tuple(minimum(c[i] for c in levels) for i in 1:length(first(levels)))
            levels = sort(filter(!=(base), levels))
            X = zeros(length(rows), 1 + nh + length(levels))
            for (i, j) in enumerate(rows)
                X[i, 1] = 1.0
                X[i, 2:nh+1] = A.het[j, :]
                c = findfirst(==(cells[i]), levels)
                isnothing(c) || (X[i, 1+nh+c] = 1.0)
            end
            cl = hc2bm ? [P.cl[j] for j in rows] : nothing
            β, Vb, omitted, df_m, df_r = _dcdh_ols_hc2(ys, X, ws, cl; coefs=2:nh+1)
            n = length(ys)
            df_t = n - df_m - 1    # e(N) - e(df_m) - 1
            se = sqrt.(max.(diag(Vb), 0.0))
            crit = quantile(TDist(df_t), 0.975)
            # Joint F-test of the non-omitted variables (Stata `test` drops omitted ones).
            kept = findall(.!omitted)
            q = length(kept)
            Fstat = q == 0 ? NaN : dot(β[kept], _invsym(Vb[kept, kept]) * β[kept]) / q
            df_F = df_r            # `test` uses e(df_r)
            pF = q == 0 ? NaN : ccdf(FDist(q, df_F), Fstat)
            for k in 1:nh
                tk = omitted[k] ? NaN : β[k] / se[k]
                push!(out, (kind == :effect ? "Effect_$ℓ" : "Placebo_$ℓ", String(labels[k]),
                            β[k], se[k], tk, β[k] - crit * se[k], β[k] + crit * se[k], n, pF))
            end
        end
    end
    return out
end

"""
    _normalized_weights(R, o)

Stata `normalized_weights` (§8): the weight that normalized effect ℓ puts on
the effect of the k-th treatment lag, k = 0..ℓ-1, with a `Total` row.
"""
function _normalized_weights(R, o::DCDHOptions)
    P = R.P
    G0, T = size(P.Y)
    D = o.continuous > 0 ? R.A.Dorig : P.D
    dsq = o.continuous > 0 ? R.A.dsq_orig : P.dsq
    l = R.l_eff
    Wm = fill(NaN, l, l)
    for ℓ in 1:l
        i = findfirst(k -> R.is_eff[k] && R.ℓ_of[k] == ℓ, eachindex(R.est))
        # N_gt_ℓ from the last core run that computed effect ℓ (switchers out run last).
        Nw = (!isnothing(R.rout) && length(R.rout.Nw) >= ℓ) ? R.rout.Nw[ℓ] : R.rin.Nw[ℓ]
        for k in 0:ℓ-1
            s = 0.0
            for j in 1:G0
                P.alive[j] || continue
                tt = P.F[j] - 1 + ℓ - k
                (tt >= 1 && tt <= T && P.F[j] - 1 + ℓ <= P.Tg[j]) || continue
                v = abs(D[j, tt] - dsq[j]) * Nw[j]
                isnan(v) || (s += v)
            end
            Wm[k+1, ℓ] = s / R.δ_glob[i] / R.n_sw[i]
        end
    end
    out = DataFrame(k = vcat(["k=$(k)" for k in 0:l-1], ["Total"]))
    for ℓ in 1:l
        col = Wm[:, ℓ]
        out[!, Symbol("ℓ=$(ℓ)")] = vcat(col, sum(filter(!isnan, col); init=0.0))
    end
    return out
end

"""
    _design(R, o, p)

Stata `design(p, ...)` (§8): the treatment paths of the switchers from F_g-1
to F_g-1+ℓ (ℓ = number of effects), with the number and (weighted) share of
switchers following each path, keeping the most common paths up to share `p`.
"""
function _design(R, o::DCDHOptions, p::Real)
    P = R.P
    G0, T = size(P.Y)
    l = R.l_eff
    paths = Dict{Vector{Float64},Tuple{Int,Float64}}()
    gw = Float64[]
    keep = Tuple{Vector{Float64},Float64}[]
    for j in 1:G0
        P.alive[j] || continue
        P.F[j] > T && continue
        path = Float64[]
        complete = true
        for k in 0:l
            tt = P.F[j] - 1 + k
            if tt < 1 || tt > T || isnan(P.D[j, tt])
                complete = false
                break
            end
            push!(path, P.D[j, tt])
        end
        complete || continue
        w = 1.0
        if o.weighted
            w = sum((R.A.W[j, tt] for tt in max(P.F[j] - 1, 1):min(P.F[j] - 1 + l, T) if !isnan(R.A.W[j, tt])); init=0.0)
        end
        push!(keep, (path, w))
    end
    totw = sum(last.(keep); init=0.0)
    for (path, w) in keep
        n0, s0 = get(paths, path, (0, 0.0))
        paths[path] = (n0 + 1, s0 + w / totw)
    end
    rows = sort(collect(paths), by = kv -> (-kv[2][1], kv[1]))
    out = DataFrame(n_groups = Int[], share = Float64[])
    for k in 0:l
        out[!, Symbol("ℓ=$(k)")] = Float64[]
    end
    cum = 0.0
    for (path, (n, s)) in rows
        cum += s
        push!(out, vcat(Any[n, 100 * s], path))
        cum > p && break
    end
    return out
end

"""
    _switch_dates(R, by_baseline)

Stata `date_first_switch([by_baseline_treat], ...)` (§8): number and share of
switchers by the date of their first treatment change.
"""
function _switch_dates(R, by_baseline::Bool)
    P = R.P
    T = size(P.Y, 2)
    js = [j for j in eachindex(P.F) if P.alive[j] && P.F[j] <= T]
    out = DataFrame(baseline = Float64[], date = Any[], n_groups = Int[], share = Float64[])
    for b in (by_baseline ? sort(unique(P.dsq[js])) : [NaN])
        sel = by_baseline ? [j for j in js if P.dsq[j] == b] : js
        dates = [R.A.tval[P.F[j]] for j in sel]
        for dte in sort(unique(dates))
            n = count(==(dte), dates)
            push!(out, (b, dte, n, 100 * n / length(sel)))
        end
    end
    by_baseline || select!(out, Not(:baseline))
    return out
end

"""
    _save_sample(R, r)

Stata `save_sample` (§8): the input rows used in the estimation, with
`did_sample` (1 switcher in, -1 switcher out, 0 never switcher) and `effect`
(the effect ℓ the row is the ℓ-th period of, `missing` otherwise).
"""
function _save_sample(R, r::DataFrame)
    P = R.P
    tag = _switcher_tags(R)
    out = DataFrame(id = Any[], t = Any[], did_sample = Int[], effect = Union{Missing,Int}[])
    for (row, j, tt) in R.A.rows
        P.alive[j] || continue
        s = isnan(P.S[j]) ? 0 : (P.S[j] == 0 ? -1 : 1)
        push!(out, (r.gid[row], r.tval[row], s, tag[j, tt] > 0 ? tag[j, tt] : missing))
    end
    return out
end


#=============================================================================
    Model assembly, and the bootstrap / by / by_path wrappers
=============================================================================#

"""
    _dcdh_model(R, o, y; ...)

Assemble a `DCDHModel` from the estimation results `R`: chronological layout,
joint tests, effects_equal, and (when given) bootstrap standard errors.
"""
function _dcdh_model(R, o::DCDHOptions, y::Symbol, cluster_name;
                     effects_equal=nothing, boot=nothing, extras=NamedTuple())
    est = R.est
    V = R.V
    ok = R.ok
    for k in findall(.!ok)
        nm = R.is_eff[k] ? "Effect_$(R.ℓ_of[k])" : "Placebo_$(R.ℓ_of[k])"
        @warn "fit_dcdh: $nm cannot be estimated (no switcher or no control); dropped."
    end

    # Joint tests (only when every requested effect / placebo was estimated), §6.
    eff_idx = findall(R.is_eff .& ok)
    pl_idx = findall(.!R.is_eff .& ok)
    all_eff = length(eff_idx) == R.l_eff
    all_pl = length(pl_idx) == R.l_pl
    ratio_eff = (R.l_eff > 1 && all_eff) ? _eigen_ratio(V[eff_idx, eff_idx]) : NaN
    p_eff = (R.l_eff > 1 && all_eff) ? _joint_test(est[eff_idx], V[eff_idx, eff_idx]) : NaN

    # Bootstrap: SEs and e(V) from the replications. As in the ado file, the
    # placebo test and effects_equal use the bootstrap covariance, while the
    # joint test of the effects keeps the analytic one.
    Vrep = V
    var_avg = R.var_avg
    if !isnothing(boot)
        Vrep = copy(V)
        sel = o.trends_lin ? findall(ok) : vcat(findall(ok), length(est) + 1)
        Vb = boot.V
        full = fill(NaN, length(est) + 1, length(est) + 1)
        full[sel, sel] = Vb
        Vrep = full[1:end-1, 1:end-1]
        var_avg = o.trends_lin ? NaN : full[end, end]
    end
    p_pl = (R.l_pl > 1 && all_pl) ? _joint_test(est[pl_idx], Vrep[pl_idx, pl_idx]) : NaN

    p_equal = NaN
    if !isnothing(effects_equal) && R.l_eff > 1
        lb, ub = effects_equal === :all ? (1, R.l_eff) : effects_equal
        (ub <= lb || lb < 1 || ub > R.l_eff) &&
            error("fit_dcdh: effects_equal bounds are out of the range of estimated effects.")
        sel = [findfirst(k -> R.is_eff[k] && R.ℓ_of[k] == ℓ, eachindex(est)) for ℓ in lb:ub]
        if all(k -> ok[k], sel)
            p_equal = _equality_test(est[sel], Vrep[sel, sel], ratio_eff)
        end
    end

    #=== Chronological layout: placebos, effects, then Av_tot_eff ===#
    idx = findall(ok)
    taus = [R.is_eff[k] ? R.ℓ_of[k] - 1 : -R.ℓ_of[k] - 1 for k in idx]
    perm = idx[sortperm(taus)]
    names = [R.is_eff[k] ? "τ::$(R.ℓ_of[k] - 1)" : "τ::$(-R.ℓ_of[k] - 1)" for k in perm]
    β = est[perm]
    k = length(perm)
    has_avg = !o.trends_lin
    Σ = zeros(Float64, k + has_avg, k + has_avg)
    Σ[1:k, 1:k] = Vrep[perm, perm]
    n_sw = R.n_sw[perm]
    n_cells = R.n_cells[perm]
    if has_avg
        β = vcat(β, R.δ_avg)
        push!(names, "Av_tot_eff")
        Σ[end, end] = isnan(var_avg) ? 0.0 : var_avg
        if !isnothing(boot)
            # bootstrap covariances between Av_tot_eff and the rest (Stata e(V))
            okperm = [findfirst(==(p), idx) for p in perm]
            Σ[end, 1:k] = boot.V[end, okperm]
            Σ[1:k, end] = boot.V[okperm, end]
        end
        n_sw = vcat(n_sw, R.n_sw_avg)
        n_cells = vcat(n_cells, R.n_cells_avg)
    end

    P = R.P
    nobs = count(>(0), P.N[P.alive, :])
    n_clusters = length(_cluster_scores(P, zeros(length(P.F))))
    return DCDHModel(
        β, Σ, names, nobs, max(n_clusters - 1, 1);
        y_name = y,
        treatment_periods = sort([R.is_eff[k] ? R.ℓ_of[k] - 1 : -R.ℓ_of[k] - 1 for k in idx]),
        n_effects = length(eff_idx),
        n_placebos = length(pl_idx),
        n_switchers = n_sw,
        n_cells = n_cells,
        n_groups = P.G,
        p_jointeffects = p_eff,
        p_jointplacebo = p_pl,
        p_equality_effects = p_equal,
        normalized = o.normalized,
        bootstrap_reps = isnothing(boot) ? 0 : boot.reps,
        avg_periods = _avg_periods(R, o),
        cluster = cluster_name,
        extras...
    )
end

"""
    _dcdh_bootstrap(r, o, R; reps, seed, n_tnp)

Stata `bootstrap(reps, seed)`: resample clusters (groups when no cluster is
given) with replacement and re-run the estimation with the numbers of effects
and placebos of the original sample. Clusters drawn several times enter with
their weights summed (Stata collapses the duplicated group x period cells).
Returns the covariance of the replications (effects, placebos, Av_tot_eff).
"""
function _dcdh_bootstrap(r::DataFrame, o::DCDHOptions, R; reps::Int, seed, n_tnp::Int)
    rng = isnothing(seed) ? Random.default_rng() : MersenneTwister(seed)
    clv = o.clustered ? r.clval : r.gid
    units = unique(clv)
    rows_of = Dict{Any,Vector{Int}}()
    for i in eachindex(clv)
        push!(get!(rows_of, clv[i], Int[]), i)
    end
    # Replications: no clustering, no less_conservative_se, same numbers of effects/placebos.
    ob = DCDHOptions(R.l_eff, R.l_pl, o.switchers, o.only_never_switchers, o.same_switchers,
                     o.same_switchers_pl, o.normalized, o.trends_lin, o.continuous, false,
                     o.dont_drop_larger_lower, o.drop_if_d_miss_before_first_switch,
                     false, o.weighted, o.K0)
    sel = findall(R.ok)
    k = length(sel) + (o.trends_lin ? 0 : 1)
    draws = Vector{Float64}[]
    for _ in 1:reps
        pick = rand(rng, 1:length(units), length(units))
        rows = reduce(vcat, [rows_of[units[u]] for u in pick])
        rb = r[rows, :]
        # duplicated groups: collapse the duplicated cells (weights add up)
        value_cols = filter(c -> !(c in (:gid, :tval, :w)), propertynames(rb))
        rb = _collapse_rows(rb, collect(Symbol, value_cols))
        Rb = try
            dcdh_estimate(rb, ob; n_tnp=n_tnp, compute_var=false)
        catch
            nothing
        end
        isnothing(Rb) && continue
        v = Rb.est[sel]
        o.trends_lin || (v = vcat(v, Rb.δ_avg))
        push!(draws, v)
    end
    M = reduce(hcat, draws)'
    # Covariance over replications, pairwise over the non-missing ones.
    Vb = zeros(k, k)
    for a in 1:k, b in 1:k
        m = .!isnan.(M[:, a]) .& .!isnan.(M[:, b])
        Vb[a, b] = sum(m) > 1 ? cov(M[m, a], M[m, b]) : NaN
    end
    return (V = Vb, reps = reps)
end


"""
    fit_dcdh(df::DataFrame;
        y::Symbol, id::Symbol, t::Symbol,
        d::Union{Nothing,Symbol} = nothing,
        g::Union{Nothing,Symbol} = nothing,
        effects::Int = 1,
        placebo::Int = 0,
        controls::Vector{Symbol} = Symbol[],
        weights::Union{Nothing,Symbol} = nothing,
        cluster::Union{Nothing,Symbol} = nothing,
        switchers::Symbol = :both,
        only_never_switchers::Bool = false,
        same_switchers::Bool = false,
        same_switchers_pl::Bool = false,
        normalized::Bool = false,
        normalized_weights::Bool = false,
        trends_nonparam::Vector{Symbol} = Symbol[],
        trends_lin::Bool = false,
        continuous::Int = 0,
        less_conservative_se::Bool = false,
        more_granular_demeaning::Bool = false,
        dont_drop_larger_lower::Bool = false,
        drop_if_d_miss_before_first_switch::Bool = false,
        effects_equal = nothing,
        predict_het::Vector{Symbol} = Symbol[],
        predict_het_effects = :all,
        predict_het_hc2bm::Bool = false,
        design::Union{Nothing,Real} = nothing,
        date_first_switch::Union{Bool,Symbol} = false,
        save_sample::Bool = false,
        by::Union{Nothing,Symbol} = nothing,
        by_path::Union{Nothing,Int,Symbol} = nothing,
        bootstrap::Int = 0,
        seed::Union{Nothing,Integer} = nothing,
        verbose::Bool = false)

Estimate event-study effects with the de Chaisemartin and D'Haultfœuille
(2024) estimator, a port of the Stata command `did_multiplegt_dyn` (SSC,
Distribution-Date 20260629), including its analytic influence-function
variance and the full covariance matrix of effects and placebos (Stata `e(V)`).

`Effect_ℓ` compares the outcome change from F_g-1 to F_g-1+ℓ of groups whose
treatment first changes at F_g with that of not-yet-switched groups with the
same baseline treatment. `Placebo_ℓ` is the same comparison from F_g-1 to
F_g-1-ℓ. The treatment can be binary or not, and need not be absorbing.

# Arguments
- `df::DataFrame`: Long panel dataset in (g,t) format. Several rows per group
  and period are averaged (weighted), as Stata collapses them.
- `y::Symbol`: Outcome variable.
- `id::Symbol`: Group (unit) identifier.
- `t::Symbol`: Time period identifier.
- Treatment, exactly one of:
    - `d::Symbol`: Treatment variable (Stata's fourth variable; may be non-binary).
    - `g::Symbol`: First treatment period, as for the other estimators of this
      package (0 or missing = never treated). Builds the binary, absorbing
      treatment `1{t ≥ g}`.

# Keyword Arguments
Estimation (each maps to the Stata option of the same name):
- `effects::Int = 1`, `placebo::Int = 0`: numbers of effects and placebos (placebos ≤ effects).
- `controls::Vector{Symbol}`: time-varying covariates.
- `weights::Union{Nothing,Symbol}`: cell weights (Stata `weight()`).
- `cluster::Union{Nothing,Symbol}`: clustering variable, weakly coarser than `id`.
    Default (`nothing`) clusters at the group level, as Stata does.
- `switchers::Symbol = :both`: `:in`, `:out`, or `:both`.
- `only_never_switchers::Bool`: use only never-switchers as controls.
- `same_switchers::Bool`, `same_switchers_pl::Bool`: restrict to switchers for which all
    effects (and placebos) can be estimated.
- `normalized::Bool`: normalized effects (divided by the switchers' cumulated treatment change).
- `trends_nonparam::Vector{Symbol}`: only compare groups with the same values of these
    time-invariant variables.
- `trends_lin::Bool`: allow for group-specific linear trends (no `Av_tot_eff` is reported).
- `continuous::Int = 0`: polynomial order in a continuous period-one treatment.
- `less_conservative_se::Bool` / `more_granular_demeaning::Bool`: less conservative SEs
    when treatments change several times (the two names are synonyms, as in Stata).
- `dont_drop_larger_lower::Bool`, `drop_if_d_miss_before_first_switch::Bool`: sample rules.
- `bootstrap::Int = 0`, `seed`: bootstrap SEs with this many replications (clusters are
    resampled). The random draws differ from Stata's.

Tests and tables:
- `effects_equal`: `:all` or a `(lower, upper)` tuple of effect numbers; the p-value is
    in `m.p_equality_effects`.
- `predict_het::Vector{Symbol}`, `predict_het_effects = :all` (or a vector of effect
    numbers), `predict_het_hc2bm::Bool`: heterogeneity regressions, in `m.predict_het`.
- `normalized_weights::Bool`: weights on treatment lags (needs `normalized`), in
    `m.normalized_weights`.
- `design::Real`: share (0-1] of switchers' treatment paths to report, in `m.design`.
- `date_first_switch`: `true` or `:by_baseline_treat`, in `m.switch_dates`.
- `save_sample::Bool`: estimation sample (Stata `_did_sample`, `_effect`), in `m.sample`.

Separate estimations:
- `by::Symbol`: estimate separately for each level of a time-invariant variable;
    returns a `Vector` of `level => DCDHModel` pairs.
- `by_path`: an `Int` or `:all`; estimate separately for the most common treatment paths
    from F_g-1 to F_g-1+ℓ; returns a `Vector` of `(path, n_groups, model)` NamedTuples.

- `verbose::Bool = false`: print warnings (e.g. fewer effects than requested).

# Returns
A `DCDHModel` (or a vector of them with `by` / `by_path`). Coefficients are in
chronological order:

1. **Placebos** `τ::-(ℓ+1)` for Stata `Placebo_ℓ` (event time -ℓ-1).
2. **Effects** `τ::(ℓ-1)` for Stata `Effect_ℓ` (event time ℓ-1).
3. **`Av_tot_eff`**, the average total effect per treatment unit (not with `trends_lin`).

The reference period F_g-1 is event time -1, so `cumulative_effects`,
`joint_pretrend_test` and the plotting functions work unchanged.
`m.p_jointeffects` / `m.p_jointplacebo` hold Stata's joint tests.

# Notes
- Inference is normal-based, as in Stata (`pvalue`, `confint`).
- As in Stata `e(V)`, the covariance between `Av_tot_eff` and the event-study
  coefficients is zero with analytic SEs (the ado file does not compute it).
- Effects or placebos that cannot be estimated (no switcher or no control)
  are dropped from the output with a warning.
- With `bootstrap`, as in the ado file, the joint test of the effects keeps the
  analytic covariance while the placebo test and `effects_equal` use the bootstrap one.
- `predict_het`: when a switcher is alone in its F_g × D_{g,1} × S_g cell (leverage
  one), Stata's `regress, vce(hc2)` sometimes reports a zero covariance, depending
  on floating-point rounding. Here those observations contribute zero to the HC2
  variance, which matches Stata whenever Stata's covariance is not zero.
- `reset()` and `avg_time_periods` exist only in the development version of the
  command on GitHub; they are not part of the SSC release ported here.
"""
function fit_dcdh(df::DataFrame;
    y::Symbol,
    id::Symbol,
    t::Symbol,
    d::Union{Nothing,Symbol} = nothing,
    g::Union{Nothing,Symbol} = nothing,
    effects::Int = 1,
    placebo::Int = 0,
    controls::Vector{Symbol} = Symbol[],
    weights::Union{Nothing,Symbol} = nothing,
    cluster::Union{Nothing,Symbol} = nothing,
    switchers::Symbol = :both,
    only_never_switchers::Bool = false,
    same_switchers::Bool = false,
    same_switchers_pl::Bool = false,
    normalized::Bool = false,
    normalized_weights::Bool = false,
    trends_nonparam::Vector{Symbol} = Symbol[],
    trends_lin::Bool = false,
    continuous::Int = 0,
    less_conservative_se::Bool = false,
    more_granular_demeaning::Bool = false,
    dont_drop_larger_lower::Bool = false,
    drop_if_d_miss_before_first_switch::Bool = false,
    effects_equal = nothing,
    predict_het::Vector{Symbol} = Symbol[],
    predict_het_effects = :all,
    predict_het_hc2bm::Bool = false,
    design::Union{Nothing,Real} = nothing,
    date_first_switch::Union{Bool,Symbol} = false,
    save_sample::Bool = false,
    by::Union{Nothing,Symbol} = nothing,
    by_path::Union{Nothing,Int,Symbol} = nothing,
    bootstrap::Int = 0,
    seed::Union{Nothing,Integer} = nothing,
    verbose::Bool = false
    )

    #=== 0. Checks ===#
    (isnothing(d) == isnothing(g)) &&
        error("fit_dcdh: specify exactly one of `d` (treatment) or `g` (first treatment period).")
    switchers in (:both, :in, :out) || error("fit_dcdh: switchers must be :both, :in or :out.")
    effects >= 1 || error("fit_dcdh: effects must be at least 1.")
    placebo >= 0 || error("fit_dcdh: placebo must be non-negative.")
    continuous >= 0 || error("fit_dcdh: the input of continuous must be a positive integer.")
    same_switchers_pl && !same_switchers &&
        error("fit_dcdh: same_switchers_pl only works if same_switchers is specified as well.")
    !isnothing(by) && !isnothing(by_path) &&
        error("fit_dcdh: by and by_path can not be specified at the same time.")
    normalized_weights && !normalized &&
        error("fit_dcdh: normalized option required to compute normalized_weights.")
    continuous > 0 && !isnothing(design) &&
        error("fit_dcdh: design can not be specified together with continuous.")
    (bootstrap == 1 || bootstrap < 0) &&
        error("fit_dcdh: bootstrap must be a positive integer greater than 1.")
    date_first_switch in (false, true, :by_baseline_treat) ||
        error("fit_dcdh: date_first_switch must be true or :by_baseline_treat.")
    if !isnothing(by_path) && (trends_lin || continuous > 0)
        error("fit_dcdh: by_path is not supported together with trends_lin or continuous.")
    end
    if !isempty(predict_het) && (normalized || !isempty(controls))
        @warn "fit_dcdh: predict_het can not be combined with normalized or controls; it is ignored."
        predict_het = Symbol[]
    end
    if bootstrap > 0 && continuous == 0
        verbose && @warn "fit_dcdh: bootstrap is recommended only with continuous; analytic SEs are much faster."
    end
    # Stata: clustering on the group variable is the default; more_granular_demeaning
    # implies less_conservative_se, which the bootstrap ignores.
    cluster_eff = cluster == id ? nothing : cluster
    less_cons = (less_conservative_se || more_granular_demeaning) && bootstrap == 0

    #=== 1. Input rows (§2): selection and collapse ===#
    # predict_het / by variables, carried under internal names (no clash with working columns)
    het_cols = [Symbol("__ex_", c) for c in predict_het]
    by_col = isnothing(by) ? nothing : Symbol("__ex_", by)
    extra = unique(vcat(predict_het, isnothing(by) ? Symbol[] : [by]))
    r = dcdh_rows(df; y=y, id=id, t=t, d=d, g=g, controls=controls, weights=weights,
                  cluster=cluster_eff, trends_nonparam=trends_nonparam, extra=extra)
    o = DCDHOptions(effects, placebo, switchers, only_never_switchers, same_switchers,
                    same_switchers_pl, normalized, trends_lin, continuous, less_cons,
                    dont_drop_larger_lower, drop_if_d_miss_before_first_switch,
                    !isnothing(cluster_eff), !isnothing(weights), length(controls))
    n_tnp = length(trends_nonparam)
    cluster_name = isnothing(cluster_eff) ? id : cluster_eff

    # One estimation on a row table, with all the requested reporting options.
    # (Local names differ from those of fit_dcdh: a closure assigning to a name
    # of the enclosing function would rebind that variable.)
    function fit_rows(rr, oo)
        Rf = dcdh_estimate(rr, oo; n_tnp=n_tnp, het_cols=het_cols, verbose=verbose)
        bf = bootstrap > 0 ? _dcdh_bootstrap(rr, oo, Rf; reps=bootstrap, seed=seed, n_tnp=n_tnp) : nothing
        xf = (
            predict_het = isempty(predict_het) ? nothing :
                _predict_het(Rf, oo, het_cols, predict_het_effects; hc2bm=predict_het_hc2bm,
                             tnp=n_tnp > 0, labels=predict_het),
            normalized_weights = normalized_weights ? _normalized_weights(Rf, oo) : nothing,
            design = isnothing(design) ? nothing : _design(Rf, oo, design),
            switch_dates = date_first_switch === false ? nothing :
                _switch_dates(Rf, date_first_switch === :by_baseline_treat),
            sample = save_sample ? _save_sample(Rf, rr) : nothing,
        )
        mf = _dcdh_model(Rf, oo, y, cluster_name; effects_equal=effects_equal, boot=bf, extras=xf)
        return mf, Rf
    end

    #=== 2. by: one estimation per level of a time-invariant variable ===#
    if !isnothing(by)
        for gid in unique(r.gid)
            vals = unique(r[r.gid .== gid, by_col])
            length(vals) > 1 &&
                error("fit_dcdh: the variable specified in by is time-varying; it should be time-invariant.")
        end
        levels = sort(unique(r[!, by_col]))
        return [lv => first(fit_rows(r[isequal.(r[!, by_col], lv), :], o)) for lv in levels]
    end

    m, R = fit_rows(r, o)
    isnothing(by_path) && return m

    #=== 3. by_path: estimation by treatment path from F_g-1 to F_g-1+ℓ (§4) ===#
    P = R.P
    G0, T = size(P.Y)
    l = R.l_eff
    path_of = Vector{Any}(nothing, G0)
    for j in 1:G0
        P.alive[j] || continue
        P.F[j] == P.Tg[j] + 1 && continue
        path_of[j] = Tuple(P.F[j] - 1 + k >= 1 && P.F[j] - 1 + k <= T ? P.D[j, P.F[j] - 1 + k] : NaN
                           for k in 0:l)
    end
    # group(dummy_treat_*): lexicographic order of the paths, missing values last.
    plist = sort(unique(filter(!isnothing, path_of)), lt = (a, b) -> isless(map(x -> isnan(x) ? Inf : x, a),
                                                                            map(x -> isnan(x) ? Inf : x, b)))
    num_paths = length(plist)
    n_by = by_path === :all ? num_paths : by_path
    if n_by > num_paths
        @warn "fit_dcdh: by_path exceeds the number of treatment paths; set to $num_paths."
        n_by = num_paths
    end
    n_in = [count(j -> isequal(path_of[j], p), 1:G0) for p in plist]
    order = n_by < num_paths ? sortperm(collect(zip(-n_in, 1:num_paths))) : collect(1:num_paths)
    op = DCDHOptions(l, R.l_pl, switchers, only_never_switchers, true, same_switchers_pl,
                     normalized, trends_lin, continuous, less_cons, dont_drop_larger_lower,
                     drop_if_d_miss_before_first_switch, !isnothing(cluster_eff),
                     !isnothing(weights), length(controls))
    out = NamedTuple[]
    for k in 1:n_by
        p = plist[order[k]]
        members = [j for j in 1:G0 if isequal(path_of[j], p)]
        dsq_p = mean(P.dsq[members])
        # rows of the path's groups, and of not-yet-switched cells with the same baseline
        keep_rows = [row for (row, j, tt) in R.A.rows
                     if isequal(path_of[j], p) || (tt < P.F[j] && P.dsq[j] == dsq_p)]
        mk = try
            first(fit_rows(r[sort(keep_rows), :], op))
        catch err
            @warn "fit_dcdh: estimation for treatment path $(p) failed: $(sprint(showerror, err))"
            nothing
        end
        push!(out, (path = collect(p), n_groups = length(members), model = mk))
    end
    return out
end
