#=============================================================================
    de Chaisemartin & D'Haultfœuille (2024) event-study estimator:
    core program (did_multiplegt_dyn_core_new).
=============================================================================#

# Long difference Y_{t-a} - Y_{t-b} of a (G × T) matrix (missing out of range).
function _lagdiff(M::Matrix{Float64}, a::Int, b::Int)
    G0, T = size(M)
    out = fill(NaN, G0, T)
    for j in 1:G0, tt in 1:T
        if tt - a >= 1 && tt - b >= 1 && tt - a <= T && tt - b <= T
            out[j, tt] = M[j, tt-a] - M[j, tt-b]
        end
    end
    return out
end

# Sum of a cell variable within (t, baseline × trends_nonparam) cells over alive groups; NaN skipped.
function _sum_t_d(V::Matrix{Float64}, P::DCDHPanel)
    G0, T = size(V)
    out = Dict{Tuple{Int,Int},Float64}()
    for j in 1:G0, tt in 1:T
        P.alive[j] || continue
        key = (tt, P.dkey[j])
        v = V[j, tt]
        out[key] = get(out, key, 0.0) + (isnan(v) ? 0.0 : v)
    end
    return out
end

# Control cells for a long difference `dy`: not yet switched at t (never switchers only, if requested).
function _control_cells(P::DCDHPanel, dy::Matrix{Float64}, only_never_switchers::Bool)
    G0, T = size(dy)
    ctrl = fill(NaN, G0, T)
    for j in 1:G0, tt in 1:T
        isnan(dy[j, tt]) && continue
        ctrl[j, tt] = P.F[j] > tt ? 1.0 : 0.0
        if only_never_switchers && P.F[j] > tt && P.F[j] < P.T + 1
            ctrl[j, tt] = 0.0
        end
    end
    return ctrl
end

"""
    _same_switchers_check(P, n, only_never_switchers; lead)

Number of ℓ = 1..`n` for which group g has a non-missing long difference and at
least one control at F_g-1+ℓ (`lead=false`, core §2 `N_g_control_check_XX`), or
at F_g-1-ℓ for the placebo version (`lead=true`, `N_g_control_check_pl_XX`).
"""
function _same_switchers_check(P::DCDHPanel, n::Int, only_never_switchers::Bool; lead::Bool=false)
    G0, T = size(P.Y)
    check = zeros(Int, G0)
    for j in 1:n
        # Y_t - Y_{t-j} (effects) or Y_t - Y_{t+j} (placebos)
        dy = lead ? _lagdiff(P.Y, 0, -j) : _lagdiff(P.Y, 0, j)
        ctrl = _control_cells(P, dy, only_never_switchers)
        Nctrl = _sum_t_d(ctrl .* P.N, P)
        for g in 1:G0
            tt = lead ? P.F[g] - 1 - j : P.F[g] - 1 + j
            in_range = tt >= 1 && tt <= T
            # Stata: the group mean of a missing variable is missing, and missing > 0 is true.
            nlast = in_range ? get(Nctrl, (tt, P.dkey[g]), 0.0) : NaN
            relev = in_range ? dy[g, tt] : NaN
            if _sgt(nlast, 0) && !isnan(relev)
                check[g] += 1
            end
        end
    end
    return check
end


"""
    _dcdh_demean(P, dy, ctrl, sw, Nt, ℓ; placebo, paths)

Cell-level demeaning terms of the variance (core §2 / §5): `E_hat` (cohort
mean of the long difference) and `DOF` (degrees-of-freedom adjustment), with
cohorts defined as in the companion note: (D_{g,1}, t) for not-yet-switchers,
(D_{g,1}, F_g, D_{g,F_g}) for switchers, and their union when a cohort has a
single member (all within the trends_nonparam cells). With `paths`
(less_conservative_se), switchers are demeaned within their treatment path up
to F_g-1+ℓ, else up to F_g, else within (D_{g,1}, F_g). `placebo=true`
reproduces the operator precedence of the placebo block of the ado file.
"""
function _dcdh_demean(P::DCDHPanel, dy::Matrix{Float64}, ctrl::Matrix{Float64},
                      sw::Matrix{Float64}, Nt::Vector{Float64}, ℓ::Int;
                      placebo::Bool=false, paths::Union{Nothing,Vector{Vector{Float64}}}=nothing)
    G0, T = size(dy)
    N = P.N
    dof_ns = falses(G0, T)
    dof_s = falses(G0, T)
    for j in 1:G0, tt in 1:T
        P.alive[j] || continue
        dof_ns[j, tt] = N[j, tt] != 0 && !isnan(dy[j, tt]) && _seq(ctrl[j, tt], 1.0) && Nt[tt] > 0
        dof_s[j, tt] = N[j, tt] != 0 && _seq(sw[j, tt], 1.0)
    end

    # Cohort sums: weight, weighted outcome, and number of members (cells or clusters).
    function cohort_stats(mask, keyf)
        cnt = Dict{Any,Float64}()
        tot = Dict{Any,Float64}()
        mem = Dict{Any,Set{Int}}()
        for j in 1:G0, tt in 1:T
            mask[j, tt] || continue
            key = keyf(j, tt)
            cnt[key] = get(cnt, key, 0.0) + N[j, tt]
            tot[key] = get(tot, key, 0.0) + N[j, tt] * dy[j, tt]
            push!(get!(mem, key, Set{Int}()), P.clustered ? P.cl[j] : (j - 1) * T + tt)
        end
        return cnt, tot, mem
    end
    key_ns(j, tt) = (P.dsq[j], P.tkey[j], tt)
    key_s(j, tt) = (P.dsq[j], P.F[j], P.dfg[j], P.tkey[j])
    cnt_ns, tot_ns, mem_ns = cohort_stats(dof_ns, key_ns)
    dof_nss = dof_ns .| dof_s
    cnt_nss, tot_nss, mem_nss = cohort_stats(dof_nss, key_ns)

    # Switcher cohorts: (D_{g,1}, F_g, D_{g,F_g}), or treatment paths with less_conservative_se.
    # (anonymous functions: a named local function defined in both branches would
    # be hoisted, and the last definition would win in both)
    switcher_cohort = if isnothing(paths)
        cnt_s, tot_s, mem_s = cohort_stats(dof_s, key_s)
        (j, tt) -> (tot_s[key_s(j, tt)] / cnt_s[key_s(j, tt)], Float64(length(mem_s[key_s(j, tt)])))
    else
        key_p0 = (j, tt) -> (P.dsq[j], P.F[j], P.tkey[j])
        key_p1 = (j, tt) -> (P.dsq[j], P.F[j], paths[1][j], P.tkey[j])
        key_pℓ = (j, tt) -> (P.dsq[j], P.F[j], Tuple(paths[k][j] for k in 1:ℓ)..., P.tkey[j])
        c0, t0, m0 = cohort_stats(dof_s, key_p0)
        c1, t1, m1 = cohort_stats(dof_s, key_p1)
        c2, t2, m2 = cohort_stats(dof_s, key_pℓ)
        function (j, tt)
            n2 = Float64(length(m2[key_pℓ(j, tt)]))
            n1 = Float64(length(m1[key_p1(j, tt)]))
            n2 >= 2 && return t2[key_pℓ(j, tt)] / c2[key_pℓ(j, tt)], n2
            n1 >= 2 && return t1[key_p1(j, tt)] / c1[key_p1(j, tt)], n1
            return t0[key_p0(j, tt)] / c0[key_p0(j, tt)], Float64(length(m0[key_p0(j, tt)]))
        end
    end

    E_hat = fill(NaN, G0, T)
    DOF = fill(NaN, G0, T)
    for j in 1:G0, tt in 1:T
        P.alive[j] || continue
        pre = tt < P.F[j]
        at = P.F[j] - 1 + ℓ == tt
        (pre || at) || continue

        # Cohort means and sizes; missing (NaN) outside the cohort's cells.
        m_ns = dof_ns[j, tt] ? tot_ns[key_ns(j, tt)] / cnt_ns[key_ns(j, tt)] : NaN
        n_ns = dof_ns[j, tt] ? Float64(length(mem_ns[key_ns(j, tt)])) : NaN
        m_s, n_s = dof_s[j, tt] ? switcher_cohort(j, tt) : (NaN, NaN)
        m_nss = dof_nss[j, tt] ? tot_nss[key_ns(j, tt)] / cnt_nss[key_ns(j, tt)] : NaN
        n_nss = dof_nss[j, tt] ? Float64(length(mem_nss[key_ns(j, tt)])) : NaN

        e = 0.0
        f = 1.0
        if pre && _sge(n_ns, 2)
            e = m_ns
        end
        if at && _sge(n_s, 2)
            e = m_s
        end
        if at && _sgt(n_s, 1)
            f = sqrt(_sdiv(n_s, n_s - 1))
        end
        if pre && _sgt(n_ns, 1)
            f = sqrt(_sdiv(n_ns, n_ns - 1))
        end
        union_case = if placebo
            # Stata: `a & (b & c) | (d & e)` parses as `(a & b & c) | (d & e)`.
            (_sge(n_nss, 2) && at && _seq(n_s, 1)) || (pre && _seq(n_ns, 1))
        else
            _sge(n_nss, 2) && ((at && _seq(n_s, 1)) || (pre && _seq(n_ns, 1)))
        end
        if union_case
            e = m_nss
            f = sqrt(_sdiv(n_nss, n_nss - 1))
        end
        E_hat[j, tt] = e
        DOF[j, tt] = f
    end
    return E_hat, DOF
end


"""
    _dcdh_u(P, C, dy, sw, ctrl, Nctrl, Ntg, Nℓ, ℓ, dX_N, E_hat, DOF)

Per-group influence functions of one effect or placebo (core §3 / §6):
`U` (point estimate, U_{G,g,ℓ}), `U_var` (variance version, with demeaning,
DOF adjustment and, with controls, the θ_d estimation term), and the cell
counts behind the Stata "N" column.
"""
function _dcdh_u(P::DCDHPanel, C::Union{Nothing,DCDHControls}, dy::Matrix{Float64},
                 sw::Matrix{Float64}, ctrl::Matrix{Float64},
                 Nctrl::Dict{Tuple{Int,Int},Float64}, Ntg::Dict{Tuple{Int,Int},Float64},
                 Nℓ::Float64, ℓ::Int, dX_N::Vector{Matrix{Float64}},
                 E_hat::Matrix{Float64}, DOF::Matrix{Float64})
    G0, T = size(dy)
    N = P.N
    U = zeros(Float64, G0)
    U_var = zeros(Float64, G0)
    cell_count = zeros(Float64, G0, T)
    scale = P.G / Nℓ
    for j in 1:G0
        P.alive[j] || continue
        dummy = ℓ <= P.Tg[j] - 1 ? 1.0 : 0.0
        for tt in 1:T
            key = (tt, P.dkey[j])
            win = (tt >= ℓ + 1 && tt <= P.Tg[j]) ? 1.0 : 0.0
            bracket = sw[j, tt] - _sdiv(get(Ntg, key, 0.0), get(Nctrl, key, 0.0)) * ctrl[j, tt]
            u = dummy * scale * win * N[j, tt] * bracket * dy[j, tt]
            isnan(u) || (U[j] += u)
            if (!isnan(u) && u != 0) ||
               (_seq(u, 0.0) && _seq(dy[j, tt], 0.0) &&
                (_sneq0(sw[j, tt]) || (get(Ntg, key, 0.0) != 0 && _sneq0(ctrl[j, tt]))))
                cell_count[j, tt] = N[j, tt]
            end
            v = dummy * scale * bracket * win * N[j, tt] * DOF[j, tt] * (dy[j, tt] - E_hat[j, tt])
            isnan(v) || (U_var[j] += v)
        end
    end

    # Controls: subtract Σ_d M_{d,ℓ}' (Den_d⁻¹ in_sum_{g,d} 1{D_g1=d, F_g≥3} - θ_d).
    if !isnothing(C) && C.K > 0
        for (l, θl) in C.θ
            C.useful[l] > 1 || continue
            haskey(C.in_sum, l) || continue
            M = zeros(Float64, C.K)
            for k in 1:C.K
                s = 0.0
                for j in 1:G0
                    (P.alive[j] && P.dsq_int[j] == l && ℓ <= P.Tg[j] - 2) || continue
                    for tt in 1:T
                        key = (tt, P.dkey[j])
                        win = (tt >= ℓ + 1 && tt <= P.Tg[j]) ? 1.0 : 0.0
                        bracket = sw[j, tt] - _sdiv(get(Ntg, key, 0.0), get(Nctrl, key, 0.0)) * ctrl[j, tt]
                        m = _sdiv(P.G, Nℓ) * (bracket * win * dX_N[k][j, tt])
                        isnan(m) || (s += m)
                    end
                end
                M[k] = s / P.G
            end
            Dinv = C.inv_den[l]
            for j in 1:G0
                P.alive[j] || continue
                ind = (P.dsq_int[j] == l && P.F[j] >= 3) ? 1.0 : 0.0
                part2 = 0.0
                for jj in 1:C.K
                    br = 0.0
                    for k in 1:C.K
                        br += Dinv[jj, k] * C.in_sum[l][j, k] * ind
                    end
                    part2 += M[jj] * (br - θl[jj])
                end
                U_var[j] -= part2
            end
        end
    end
    return U, U_var, cell_count
end

# Residualize a long difference on the controls' long differences, by baseline level (θ_d).
function _residualize!(dy::Matrix{Float64}, P::DCDHPanel, C::DCDHControls, a::Int, b::Int)
    G0, T = size(dy)
    dX_N = Matrix{Float64}[]
    for k in 1:C.K
        dX = _lagdiff(P.X[k], a, b)
        push!(dX_N, P.N .* dX)
        for j in 1:G0
            l = P.dsq_int[j]
            if get(C.useful, l, 0) > 1
                for tt in 1:T
                    dy[j, tt] -= C.θ[l][k] * dX[j, tt]
                end
            end
        end
    end
    return dX_N
end

# Σ over switcher cells of N_gt/N_ℓ × signed treatment change (δ^D in core §4 and §8).
function _delta(P::DCDHPanel, sw::Matrix{Float64}, Nℓ::Float64, chg::Function)
    G0, T = size(sw)
    δ = 0.0
    for j in 1:G0, tt in 1:T
        if P.alive[j] && _seq(sw[j, tt], 1.0)
            c = chg(j, tt)
            v = P.N[j, tt] / Nℓ * (c * P.S[j] + (1 - P.S[j]) * (-c))
            isnan(v) || (δ += v)
        end
    end
    return δ
end


"""
    dcdh_core(P, C, A, o, inc, l_eff, l_pl, eff_req, pl_req; same_sw, same_sw_pl, less_conservative)

Run the core program for switchers in (`inc=1`) or out (`inc=0`): event-study
effects ℓ = 1..`l_eff`, placebos ℓ = 1..`l_pl`, and the average total effect.
`eff_req` / `pl_req` are the core's `effects()` / `placebo()` arguments, which
define the `same_switchers` restrictions. Returns a NamedTuple of per-ℓ
scalars and per-group influence functions.
"""
function dcdh_core(P::DCDHPanel, C::Union{Nothing,DCDHControls}, A::DCDHAux, o::DCDHOptions,
                   inc::Int, l_eff::Int, l_pl::Int, eff_req::Int, pl_req::Int;
                   same_sw::Bool=false, same_sw_pl::Bool=false, less_conservative::Bool=false)
    G0, T = size(P.Y)
    N = P.N
    K = isnothing(C) ? 0 : C.K
    D = o.continuous > 0 ? A.Dorig : P.D
    dsq = o.continuous > 0 ? A.dsq_orig : P.dsq

    # same_switchers: switchers for which all requested effects (and placebos) can be estimated.
    still = trues(G0)
    keep_pl = trues(G0)
    if same_sw
        check = _same_switchers_check(P, eff_req, o.only_never_switchers)
        still = [P.F[j] - 1 + eff_req <= P.Tg[j] && check[j] == eff_req for j in 1:G0]
        if same_sw_pl
            check_pl = _same_switchers_check(P, pl_req, o.only_never_switchers; lead=true)
            keep_pl = [check_pl[j] == pl_req for j in 1:G0]
        end
    end

    # less_conservative_se: treatment paths D_{g,F_g-1+k}, carried forward when missing.
    paths = Vector{Vector{Float64}}()
    prev = copy(P.dsq)

    Nℓ = zeros(Float64, l_eff)
    Nℓ_unw = zeros(Float64, l_eff)
    U = [zeros(Float64, G0) for _ in 1:l_eff]
    U_var = [zeros(Float64, G0) for _ in 1:l_eff]
    count = [zeros(Float64, G0, T) for _ in 1:l_eff]
    δD = zeros(Float64, l_eff)
    δnorm = zeros(Float64, l_eff)
    sw_all = Vector{Matrix{Float64}}(undef, l_eff)
    ctrl_all = Vector{Matrix{Float64}}(undef, l_eff)
    Nw = [fill(NaN, G0) for _ in 1:l_eff]

    #=== 1. Event-study effects (core §2-§3) ===#
    for ℓ in 1:l_eff
        dy = _lagdiff(P.Y, 0, ℓ)
        ctrl = _control_cells(P, dy, o.only_never_switchers)
        Nctrl = _sum_t_d(ctrl .* N, P)

        # Switcher cells: ℓ periods after the switch, with a control available.
        sw = fill(NaN, G0, T)
        for j in 1:G0, tt in 1:T
            isnan(dy[j, tt]) && continue
            sw[j, tt] = (still[j] && tt == P.F[j] - 1 + ℓ && ℓ <= P.L[j] && _seq(P.S[j], Float64(inc)) &&
                         get(Nctrl, (tt, P.dkey[j]), 0.0) > 0) ? 1.0 : 0.0
        end
        Ntg = _sum_t_d(sw .* N, P)
        Nt = zeros(Float64, T)
        for j in 1:G0, tt in 1:T
            if P.alive[j] && !isnan(sw[j, tt])
                Nt[tt] += sw[j, tt] * N[j, tt]
                Nℓ_unw[ℓ] += sw[j, tt]
            end
        end
        Nℓ[ℓ] = sum(Nt)

        if less_conservative
            # treatment_XX: the binarized treatment when continuous is specified
            cur = [P.F[j] - 1 + ℓ <= T ? P.D[j, P.F[j] - 1 + ℓ] : NaN for j in 1:G0]
            cur = [isnan(cur[j]) ? prev[j] : cur[j] for j in 1:G0]
            push!(paths, cur)
            prev = cur
        end

        # Controls: residualize the outcome's long difference.
        dX_N = K > 0 ? _residualize!(dy, P, C, 0, ℓ) : Matrix{Float64}[]

        # Cell weights entering normalized_weights (N_gt_ℓ in §8).
        for j in 1:G0
            tt = P.F[j] - 1 + ℓ
            if tt >= 1 && tt <= T && ℓ <= P.L[j] && get(Nctrl, (tt, P.dkey[j]), 0.0) > 0 && !isnan(dy[j, tt])
                Nw[ℓ][j] = N[j, tt]
            end
        end

        E_hat, DOF = _dcdh_demean(P, dy, ctrl, sw, Nt, ℓ; paths = less_conservative ? paths : nothing)
        if Nℓ[ℓ] != 0
            U[ℓ], U_var[ℓ], count[ℓ] = _dcdh_u(P, C, dy, sw, ctrl, Nctrl, Ntg, Nℓ[ℓ], ℓ, dX_N, E_hat, DOF)

            # δ^D_ℓ: average treatment change of the switchers (average total effect).
            δD[ℓ] = _delta(P, sw, Nℓ[ℓ], (j, tt) -> D[j, tt] - dsq[j])
        end
        # normalized: cumulated treatment change from F_g to F_g-1+ℓ.
        if o.normalized
            cum = [sum((D[j, tt] - dsq[j] for tt in max(P.F[j], 1):min(P.F[j] - 1 + ℓ, T) if !isnan(D[j, tt])); init=0.0)
                   for j in 1:G0]
            δnorm[ℓ] = _delta(P, sw, Nℓ[ℓ], (j, tt) -> cum[j])
        end
        sw_all[ℓ] = sw
        ctrl_all[ℓ] = ctrl
    end

    #=== 2. trends_lin: effect ℓ on the outcome is the sum of effects 1..ℓ on its first difference ===#
    if o.trends_lin && l_eff > 0 && min(1.0, minimum(Nℓ)) != 0
        U[l_eff] = sum(U[1:l_eff])
        U_var[l_eff] = sum(U_var[1:l_eff])
    end

    #=== 3. Placebos (core §5-§6) ===#
    Npl = zeros(Float64, l_pl)
    Npl_unw = zeros(Float64, l_pl)
    U_pl = [zeros(Float64, G0) for _ in 1:l_pl]
    U_pl_var = [zeros(Float64, G0) for _ in 1:l_pl]
    count_pl = [zeros(Float64, G0, T) for _ in 1:l_pl]
    δnorm_pl = zeros(Float64, l_pl)
    for ℓ in 1:l_pl
        # Y_{F_g-1-ℓ} - Y_{F_g-1}, placed on the row of the symmetric effect.
        dy = _lagdiff(P.Y, 2ℓ, ℓ)
        ctrl = ctrl_all[ℓ] .* [isnan(dy[j, tt]) ? 0.0 : 1.0 for j in 1:G0, tt in 1:T]
        Nctrl = _sum_t_d(ctrl .* N, P)
        sw = similar(dy)
        for j in 1:G0, tt in 1:T
            ok = !isnan(dy[j, tt]) && get(Nctrl, (tt, P.dkey[j]), 0.0) > 0
            sw[j, tt] = sw_all[ℓ][j, tt] * (ok ? 1.0 : 0.0) * (keep_pl[j] ? 1.0 : 0.0)
        end
        Ntg = _sum_t_d(sw .* N, P)
        Nt = zeros(Float64, T)
        for j in 1:G0, tt in 1:T
            if P.alive[j] && !isnan(sw[j, tt])
                Nt[tt] += sw[j, tt] * N[j, tt]
                Npl_unw[ℓ] += sw[j, tt]
            end
        end
        Npl[ℓ] = sum(Nt)

        dX_N = K > 0 ? _residualize!(dy, P, C, 2ℓ, ℓ) : Matrix{Float64}[]
        E_hat, DOF = _dcdh_demean(P, dy, ctrl, sw, Nt, ℓ; placebo=true)
        if Npl[ℓ] != 0
            U_pl[ℓ], U_pl_var[ℓ], count_pl[ℓ] = _dcdh_u(P, C, dy, sw, ctrl, Nctrl, Ntg, Npl[ℓ], ℓ, dX_N, E_hat, DOF)
        end
        if o.normalized
            cum = [sum((D[j, tt] - dsq[j] for tt in max(P.F[j], 1):min(P.F[j] - 1 + ℓ, T) if !isnan(D[j, tt])); init=0.0)
                   for j in 1:G0]
            δnorm_pl[ℓ] = _delta(P, sw, Npl[ℓ], (j, tt) -> cum[j])
        end
    end
    if o.trends_lin && l_pl > 0 && min(1.0, minimum(Npl)) != 0
        U_pl[l_pl] = sum(U_pl[1:l_pl])
        U_pl_var[l_pl] = sum(U_pl_var[1:l_pl])
    end

    #=== 4. Average total effect (core §8) ===#
    sum_N = sum(Nℓ)
    U_num = zeros(Float64, G0)
    U_num_var = zeros(Float64, G0)
    U_den = 0.0
    for ℓ in 1:l_eff
        Nℓ[ℓ] != 0 || continue
        w = Nℓ[ℓ] / sum_N
        U_num .+= w .* U[ℓ]
        U_num_var .+= w .* U_var[ℓ]
        U_den += w * δD[ℓ]
    end
    U_avg = _sdiv.(U_num, U_den)
    U_avg_var = _sdiv.(U_num_var, U_den)

    return (Nℓ = Nℓ, Nℓ_unw = Nℓ_unw, U = U, U_var = U_var, count = count,
            δnorm = δnorm, sw = sw_all, Nw = Nw,
            Npl = Npl, Npl_unw = Npl_unw, U_pl = U_pl, U_pl_var = U_pl_var, count_pl = count_pl,
            δnorm_pl = δnorm_pl,
            sum_N = sum_N, U_avg = U_avg, U_avg_var = U_avg_var, U_den = U_den)
end
