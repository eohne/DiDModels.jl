# ---------------------------------------------------------------------------
# fit_dcdh vs Stata did_multiplegt_dyn (SSC, Distribution-Date 20260629), run
# in double precision (`set type double`, `import delimited ..., asdouble`).
#
# Local only: the fixtures live in test/dcdh_ref/ (git-ignored). They are the
# Favara & Imbs (2015) and Wolfers (2006) example datasets shipped with the R
# package DIDmultiplegtDYN, synthetic panels, and the Stata reference output:
#   ref_<spec>.csv / r2_<spec>.csv  e(b), e(V), p_jointeffects, p_jointplacebo
#                                   (and p_equality_effects for r2_)
#   m2_<name>.csv                   option tables (normalized_weights, design,
#                                   date_first_switch, predict_het, by, save_sample)
# The do-files that produced them are in the same folder.
# ---------------------------------------------------------------------------

const REF = joinpath(@__DIR__, "dcdh_ref")
ref(f) = joinpath(REF, f)

# Stata names -> package names (Effect_ℓ -> τ::ℓ-1, Placebo_ℓ -> τ::-ℓ-1)
function stata_name(nm)
    m = match(r"Effect_(\d+)", nm)
    m !== nothing && return "τ::$(parse(Int, m[1]) - 1)"
    m = match(r"Placebo_(\d+)", nm)
    m !== nothing && return "τ::$(-parse(Int, m[1]) - 1)"
    return nm
end
stata_num(s) = (x = strip(String(s)); (x == "." || x == "") ? NaN : parse(Float64, x))

function stata_ref(file)
    rows = [split(l, ",") for l in readlines(ref(file))[2:end]]
    crow = filter(r -> !startswith(r[1], "p_"), rows)
    names = [stata_name(String(r[1])) for r in crow]
    b = [stata_num(r[2]) for r in crow]
    V = [stata_num(r[2+j]) for r in crow, j in 1:length(crow)]
    p(nm) = (h = filter(r -> r[1] == nm, rows); isempty(h) ? NaN : stata_num(h[1][2]))
    ok = .!isnan.(b)
    return names[ok], b[ok], V[ok, ok], p("p_jointeffects"), p("p_jointplacebo"), p("p_equality_effects")
end
stata_mat(name) = [(String(r[1]), stata_num.(r[2:end])) for r in (split(l, ",") for l in readlines(ref("m2_$(name).csv")))]

# p-values: equal, or both missing
function test_p(a, b)
    if isnan(b)
        @test isnan(a)
    else
        @test a ≈ b rtol=1e-7 atol=1e-12
    end
end

function check_vs_stata(m, file)
    names, b, V, pe, pp, peq = stata_ref(file)
    perm = [findfirst(==(s), coefnames(m)) for s in names]
    @test !any(isnothing, perm)
    any(isnothing, perm) && return
    @test length(perm) == length(coef(m))
    @test coef(m)[perm] ≈ b rtol=1e-8
    @test stderror(m)[perm] ≈ sqrt.(diag(V)) rtol=1e-8
    @test maximum(abs.(vcov(m)[perm, perm] .- V)) <= 1e-9 * maximum(abs.(V))
    test_p(m.p_jointeffects, pe)
    test_p(m.p_jointplacebo, pp)
    test_p(m.p_equality_effects, peq)
end

# predict_het tables: Estimate, SE, t, LB, UB, N per variable, and the joint p-value
function check_het(m, name, ne, np)
    H = m.predict_het
    for (kind, n, lab) in (("eff", ne, "Effect_"), ("pl", np, "Placebo_"))
        for i in 1:n
            S = stata_mat("$(name)_$(kind)$(i)")
            sub = H[H.estimate .== "$(lab)$(i)", :]
            for (k, (_, vals)) in enumerate(S)
                J = [sub.coef[k], sub.se[k], sub.t[k], sub.lb[k], sub.ub[k], sub.n[k]]
                @test isequal(isnan.(J), isnan.(vals))
                @test J[.!isnan.(J)] ≈ vals[.!isnan.(vals)] rtol=1e-8 atol=1e-12
            end
            p = stata_num(readlines(ref("m2_$(name)_p$(kind)$(i).csv"))[1])
            test_p(sub.p_joint[1], p)
        end
    end
end

@testset "dCDH vs Stata (local fixtures)" begin

    @testset "synthetic panel: core specifications" begin
        ddf = CSV.read(ref("dcdh_synth.csv"), DataFrame)
        for (spec, kw) in [
                ("A", (effects=5, placebo=3)),
                ("B", (effects=5, placebo=3, controls=[:x1, :x2])),
                ("C", (effects=5, placebo=3, cluster=:cl)),
                ("D", (effects=5, placebo=3, controls=[:x1, :x2], cluster=:cl, weights=:w)),
                ("E", (effects=4, placebo=2, controls=[:x1, :x2], switchers=:in)),
                ("F", (effects=4, placebo=2, switchers=:out, cluster=:cl)),
                ("G", (effects=4, placebo=2, only_never_switchers=true))]
            check_vs_stata(fit_dcdh(ddf; y=:y, id=:gid, t=:time, d=:d, kw...), "ref_$(spec).csv")
        end
        check_vs_stata(fit_dcdh(ddf; y=:ybin, id=:gid, t=:time, d=:dbin, effects=6, placebo=4,
                                controls=[:x1, :x2], cluster=:cl), "ref_H.csv")
        check_vs_stata(fit_dcdh(ddf; y=:ybin, id=:gid, t=:time, g=:gfirst, effects=6, placebo=4,
                                controls=[:x1, :x2], cluster=:cl), "ref_H.csv")
        check_vs_stata(fit_dcdh(ddf; y=:ybin, id=:gid, t=:time, d=:dbin, effects=6, placebo=4,
                                weights=:w), "ref_I.csv")
    end

    @testset "Favara & Imbs (2015)" begin
        fav = CSV.read(ref("favara_imbs2.csv"), DataFrame)
        F(; kw...) = fit_dcdh(fav; y=:Dl_vloans_b, id=:county, t=:year, d=:inter_bra, kw...)
        check_vs_stata(F(effects=8, placebo=3, cluster=:state_n), "r2_fav1.csv")

        # normalized + same_switchers + effects_equal(all) + normalized_weights
        m2 = F(effects=8, cluster=:state_n, normalized=true, same_switchers=true,
               effects_equal=:all, normalized_weights=true)
        check_vs_stata(m2, "r2_fav2.csv")
        Sw = reduce(hcat, last.(stata_mat("fav2_weights")))'
        @test replace(Matrix{Float64}(m2.normalized_weights[:, 2:end]), NaN => 0.0) ≈
              replace(Sw, NaN => 0.0) atol=1e-12

        # by_path: the most common, and the second most common, treatment path
        H(; kw...) = fit_dcdh(fav; y=:Dl_hpi, id=:county, t=:year, d=:inter_bra, effects=8, placebo=3,
                              cluster=:state_n, kw...)
        check_vs_stata(H(by_path=1)[1].model, "r2_fav3a.csv")
        check_vs_stata(H(by_path=2)[2].model, "r2_fav3b.csv")

        check_vs_stata(F(effects=5, placebo=2, cluster=:state_n, less_conservative_se=true), "r2_fav4.csv")
        check_vs_stata(F(effects=5, placebo=2, more_granular_demeaning=true, weights=:w1), "r2_fav5.csv")
        check_vs_stata(F(effects=5, placebo=3, cluster=:state_n, same_switchers=true,
                         same_switchers_pl=true), "r2_fav6.csv")
        check_vs_stata(F(effects=5, placebo=2, trends_nonparam=[:region], cluster=:state_n), "r2_fav7.csv")

        # design and date_first_switch tables
        m8 = F(effects=4, placebo=2, design=0.9, date_first_switch=true)
        check_vs_stata(m8, "r2_fav8.csv")
        @test Matrix{Float64}(m8.design) ≈ reduce(hcat, last.(stata_mat("fav8_design")))'
        Sd = stata_mat("fav8_dates")
        @test Float64.(m8.switch_dates.date) == [parse(Float64, s[1]) for s in Sd]
        @test hcat(m8.switch_dates.n_groups, m8.switch_dates.share) ≈ reduce(hcat, last.(Sd))'
        m9 = F(effects=4, placebo=2, date_first_switch=:by_baseline_treat)
        @test hcat(m9.switch_dates.n_groups, m9.switch_dates.share) ≈
              reduce(hcat, last.(stata_mat("fav9_dates1")))'

        # predict_het: HC2, and CR2 with Bell-McCaffrey (predict_het_hc2bm)
        check_het(F(effects=4, placebo=2, cluster=:state_n, predict_het=[:hz1, :hz2]), "fav10", 4, 2)
        check_het(F(effects=4, placebo=2, cluster=:state_n, predict_het=[:hz1, :hz2],
                    predict_het_hc2bm=true), "fav11", 4, 2)

        # switchers(out): no switchers out, Stata stops with Design Restriction 1
        @test_throws ErrorException F(effects=4, placebo=2, switchers=:out, cluster=:state_n, normalized=true)
        check_vs_stata(F(effects=4, cluster=:state_n, effects_equal=(2, 4)), "r2_fav13.csv")

        # save_sample: Stata's _did_sample / _effect on the input rows
        ms = F(effects=4, placebo=2, save_sample=true)
        S = CSV.read(ref("m2_fav14_sample.csv"), DataFrame)
        lab = Dict("Switcher-in" => 1, "Never-switcher" => 0, "Switcher-out" => -1)
        key = Dict((r.id, r.t) => (r.did_sample, r.effect) for r in eachrow(ms.sample))
        @test all(eachrow(S)) do r
            v = get(key, (r.county, r.year), nothing)
            isnothing(v) ? ismissing(r._did_sample) :
                (v[1] == lab[r._did_sample] && isequal(v[2], r._effect))
        end

        # by: one estimation per level (only hz2 = 0 occurs in this extract)
        res = F(effects=3, placebo=2, by=:hz2)
        @test length(res) == 1
        check_vs_stata(res[1].second, "r2_fav15_if0.csv")
    end

    @testset "Wolfers (2006)" begin
        wol = CSV.read(ref("wolfers2006b.csv"), DataFrame)
        W(; kw...) = fit_dcdh(wol; y=:div_rate, id=:state, t=:year, d=:udl, kw...)
        check_vs_stata(W(effects=10, placebo=5, weights=:stpop), "r2_wol1.csv")
        check_vs_stata(W(effects=8, placebo=3, trends_lin=true, weights=:stpop), "r2_wol2.csv")
        check_vs_stata(W(effects=8, placebo=3, trends_nonparam=[:region]), "r2_wol3.csv")
        check_vs_stata(W(effects=8, placebo=3, trends_lin=true, normalized=true), "r2_wol4.csv")
        check_vs_stata(W(effects=6, placebo=3, only_never_switchers=true), "r2_wol5.csv")
        # predict_het on population in millions (with the raw variable, Stata's
        # regress returns a zero HC2 VCE, a scale-dependent rounding artifact)
        wol.stpop_m = wol.stpop1968 ./ 1e6
        check_het(W(effects=4, placebo=2, predict_het=[:stpop_m]), "wol6m", 4, 2)
        check_het(W(effects=4, placebo=2, trends_lin=true, predict_het=[:stpop_m]), "wol7m", 4, 2)
        check_het(W(effects=4, placebo=2, predict_het=[:stpop_m], predict_het_hc2bm=true), "wol8m", 4, 2)
    end

    @testset "synthetic panel 2: sample rules, trends, controls" begin
        syn = CSV.read(ref("dcdh_synth2.csv"), DataFrame)
        Sf(; kw...) = fit_dcdh(syn; y=:y, id=:gid, t=:time, d=:d, kw...)
        check_vs_stata(Sf(effects=5, placebo=3, dont_drop_larger_lower=true), "r2_syn1.csv")
        check_vs_stata(Sf(effects=5, placebo=3, drop_if_d_miss_before_first_switch=true), "r2_syn2.csv")
        check_vs_stata(Sf(effects=5, placebo=3, dont_drop_larger_lower=true, normalized=true,
                          controls=[:x1, :x2], cluster=:cl), "r2_syn3.csv")
        check_vs_stata(Sf(effects=5, placebo=3, same_switchers=true, controls=[:x1, :x2], cluster=:cl), "r2_syn4.csv")
        check_vs_stata(Sf(effects=4, placebo=2, trends_nonparam=[:region], controls=[:x1, :x2]), "r2_syn5.csv")
        check_vs_stata(fit_dcdh(syn; y=:ybin, id=:gid, t=:time, d=:dbin, effects=4, placebo=2,
                                trends_lin=true, controls=[:x1, :x2]), "r2_syn6.csv")
        check_vs_stata(Sf(effects=5, placebo=2, less_conservative_se=true, cluster=:cl, controls=[:x1]), "r2_syn7.csv")
        check_vs_stata(fit_dcdh(syn; y=:ybin, id=:gid, t=:time, d=:dbin, effects=4, placebo=2,
                                trends_nonparam=[:region], trends_lin=true, weights=:w, cluster=:cl), "r2_syn8.csv")
        check_het(Sf(effects=3, placebo=2, predict_het=[:z1, :z2], cluster=:cl, predict_het_hc2bm=true), "syn9", 3, 2)
    end

    @testset "collapse of duplicated cells" begin
        dup = CSV.read(ref("dcdh_dup.csv"), DataFrame)
        check_vs_stata(fit_dcdh(dup; y=:y, id=:gid, t=:time, d=:d, effects=4, placebo=2,
                                weights=:w, controls=[:x1]), "r2_dup1.csv")
        # Stata stops here too: after the collapse, the rounded cluster means vary within groups
        @test_throws ErrorException fit_dcdh(dup; y=:y, id=:gid, t=:time, d=:d, effects=4, placebo=2, cluster=:cl)
    end

    @testset "continuous period-one treatment" begin
        cont = CSV.read(ref("dcdh_cont.csv"), DataFrame)
        C(; kw...) = fit_dcdh(cont; y=:y, id=:gid, t=:time, d=:d, effects=4, placebo=2, kw...)
        check_vs_stata(C(continuous=1), "r2_cont1.csv")
        check_vs_stata(C(continuous=2, controls=[:x1]), "r2_cont2.csv")
        check_vs_stata(C(continuous=1, normalized=true), "r2_cont3.csv")
    end

    @testset "bootstrap: point estimates exact, SEs close (different RNG)" begin
        wol = CSV.read(ref("wolfers2006b.csv"), DataFrame)
        mb = fit_dcdh(wol; y=:div_rate, id=:state, t=:year, d=:udl, effects=5, placebo=2, bootstrap=200, seed=1)
        names, b, V, = stata_ref("r2_boot1.csv")
        perm = [findfirst(==(s), coefnames(mb)) for s in names]
        @test coef(mb)[perm] ≈ b rtol=1e-8
        @test all(0.8 .< stderror(mb)[perm] ./ sqrt.(diag(V)) .< 1.2)
    end
end
