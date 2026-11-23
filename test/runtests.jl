using Test
using StagDiDModels
using DataFrames, CSV
using Random
using LinearAlgebra

# ---------------------------------------------------------------------------
# Test data
#
# The bundled homicide panel is large (1000 units x 31 years). Estimation on
# the full panel is slow, so for CI we build a smaller subset *once* that
# preserves the panel structure (all treatment cohorts kept, fewer units per
# cohort). Every estimator is then fit on this subset, and the bulk of the
# coverage comes from exercising the full StatsAPI / display surface on the
# already-fit models -- which is essentially free (no re-estimation).
# ---------------------------------------------------------------------------
const RAW = CSV.read(joinpath(@__DIR__, "..", "data", "homicide.csv"), DataFrame)

"""
    subsample(df; n_per_cohort, seed)

Stratified, deterministic subsample: keep every treatment cohort (so the
estimators still have never-treated/not-yet-treated donors and treated units),
but only `n_per_cohort` units from each. Also attaches a synthetic numeric
control column `:x1` for exercising the `controls=` code path.
"""
function subsample(df::DataFrame; n_per_cohort::Int = 60, seed::Int = 20240611)
    rng = MersenneTwister(seed)
    keep = Int[]
    for gval in sort(unique(df.g))
        units = unique(df[df.g .== gval, :unit])
        k = min(n_per_cohort, length(units))
        append!(keep, units[randperm(rng, length(units))[1:k]])
    end
    keepset = Set(keep)
    sub = df[in.(df.unit, Ref(keepset)), :]
    sub.x1 = randn(MersenneTwister(seed + 1), nrow(sub))
    return sub
end

const df = subsample(RAW)

# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------

"Exercise the full StatsAPI + display interface on an already-fit model."
function exercise_api(m)
    β  = coef(m)
    k  = length(β)
    @test k > 0
    @test !any(isnan, β)
    @test length(coefnames(m)) == k
    @test size(vcov(m)) == (k, k)

    se = stderror(m)
    @test length(se) == k
    @test all(x -> x >= 0 || isnan(x), se)

    @test nobs(m) > 0
    @test dof(m) == k
    @test dof_residual(m) > 0
    @test responsename(m) isa AbstractString
    @test islinear(m)

    @test length(pvalue(m)) == k

    ci = confint(m)
    @test size(ci) == (k, 2)
    @test all(ci[:, 1] .<= ci[:, 2])
    @test size(confint(m, 0.90)) == (k, 2)

    @test r2(m) isa Real
    @test adjr2(m) isa Real

    # coeftable + show drive the bulk of the struct/ display code
    @test length(sprint(show, coeftable(m))) > 0
    @test length(sprint(show, m)) > 0
    @test length(repr(m)) > 0
    return nothing
end

"Exercise post-estimation helpers that require event-time (dynamic) coefficients."
function exercise_dynamic_post(m)
    cum = cumulative_effects(m)
    @test cum isa NamedTuple
    @test !any(isnan, cum.cumulative)
    @test length(cum.τ) == length(cum.cumulative) == length(cum.std_errors)
    @test all(cum.conf_low .<= cum.conf_high)

    # explicit reference-period branch
    cum_ref = cumulative_effects(m; ref_period = -1)
    @test cum_ref isa NamedTuple

    pre = pre_trends_summary(m)
    @test pre isa NamedTuple
    @test haskey(pre, :joint_test)
    @test haskey(pre, :overall_pass)
    return nothing
end

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

@testset "StagDiDModels" begin

    @testset "TWFE" begin
        @testset "dynamic" begin
            m = fit_twfe_dynamic(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit)
            exercise_api(m)
            exercise_dynamic_post(m)
        end
        @testset "static (never-treated donors)" begin
            m = fit_twfe_static(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit,
                                control_type=:never)
            exercise_api(m)
        end
        @testset "controls + weights" begin
            m = fit_twfe_dynamic(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit,
                                 controls=[:x1], weights=:w)
            exercise_api(m)
        end
    end

    @testset "Gardner" begin
        @testset "dynamic" begin
            m = fit_gardner_dynamic(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit)
            exercise_api(m)
            exercise_dynamic_post(m)
        end
        @testset "static" begin
            m = fit_gardner_static(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit)
            exercise_api(m)
        end
    end

    @testset "Sun-Abraham" begin
        m = fit_sunab(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit)
        exercise_api(m)
        exercise_dynamic_post(m)
    end

    @testset "BJS" begin
        @testset "dynamic (multithreaded)" begin
            m = fit_bjs_dynamic(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit)
            exercise_api(m)
            exercise_dynamic_post(m)
        end
        @testset "dynamic (single-threaded)" begin
            m = fit_bjs_dynamic(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit,
                                multithreaded=false)
            exercise_api(m)
        end
        @testset "static" begin
            m = fit_bjs_static(df; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit)
            exercise_api(m)
        end

        @testset "with controls (covariate SE path)" begin
            # Exercises the control-coefficient influence/SE path and the
            # pretrend-with-controls branches, on both threading backends.
            for mt in (true, false)
                ms = fit_bjs_static(df; y=:dep_var, id=:unit, t=:year, g=:g,
                                    controls=[:x1], cluster=:unit, multithreaded=mt)
                exercise_api(ms)
                @test "x1" in coefnames(ms)

                md = fit_bjs_dynamic(df; y=:dep_var, id=:unit, t=:year, g=:g,
                                     controls=[:x1], cluster=:unit, multithreaded=mt)
                exercise_api(md)
                @test "x1" in coefnames(md)
                mt && exercise_dynamic_post(md)
            end
        end

        @testset "multiple controls + integer pretrends" begin
            # Two controls exercise the multi-covariate residualization branch;
            # integer pretrends exercises that pre-horizon construction branch.
            df2 = copy(df)
            df2.x2 = randn(MersenneTwister(7), nrow(df2))
            for mt in (true, false)
                m = fit_bjs(df2; y=:dep_var, id=:unit, t=:year, g=:g,
                            controls=[:x1, :x2], horizons=[0,1,2], pretrends=3,
                            cluster=:unit, multithreaded=mt)
                exercise_api(m)
                @test "x1" in coefnames(m)
                @test "x2" in coefnames(m)
            end
        end

        @testset "project() heterogeneity vs Stata" begin
            # Reference values from Stata did_imputation (StataNow 19) on the
            # bundled stata/bjs_testdata.csv:
            #   did_imputation y id time ei, project(x_regtrend [x_idio]) cluster(id)
            pdf = CSV.read(joinpath(@__DIR__, "bjs_testdata.csv"),
                           DataFrame; missingstring = ["", "."])

            # P1: static project(X_regtrend)
            for mt in (true, false)
                m = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                            project=[:X_regtrend], cluster=:id, multithreaded=mt)
                exercise_api(m)
                nm = coefnames(m); b = coef(m); se = stderror(m)
                @test nm == ["τ_cons", "τ_X_regtrend"]
                @test b[1]  ≈ -15.55686 rtol=1e-4
                @test se[1] ≈ 1.398945  rtol=1e-4
                @test b[2]  ≈ 0.579143  rtol=1e-4
                @test se[2] ≈ 0.0444729 rtol=1e-4
            end

            # P2: static project(X_regtrend X_idio)
            m2 = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                         project=[:X_regtrend, :X_idio], cluster=:id, multithreaded=false)
            nm2 = coefnames(m2); b2 = coef(m2); se2 = stderror(m2)
            @test nm2 == ["τ_cons", "τ_X_regtrend", "τ_X_idio"]
            @test b2[1] ≈ -15.545127 rtol=1e-4
            @test b2[2] ≈ 0.57912293 rtol=1e-4
            @test b2[3] ≈ 0.27319449 rtol=1e-4
            @test se2[3] ≈ 0.442574  rtol=1e-4

            # P3: per-horizon gradient (τ0..τ4 match Stata; τ5 differs because the
            # package, unlike Stata's minn rule, does not suppress small-sample horizons)
            m3 = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                         project=[:X_regtrend], horizons=true, cluster=:id, multithreaded=false)
            nm3 = coefnames(m3); b3 = coef(m3)
            i0 = findfirst(==("τ0_cons"), nm3)
            @test b3[i0] ≈ -12.200934 rtol=1e-4
            @test b3[findfirst(==("τ0_X_regtrend"), nm3)] ≈ 0.51150923 rtol=1e-4
        end

        @testset "hetby() heterogeneity vs Stata" begin
            # Stata: did_imputation y id time ei, hetby(region5) cluster(id)
            pdf = CSV.read(joinpath(@__DIR__, "bjs_testdata.csv"),
                           DataFrame; missingstring = ["", "."])
            target = Dict("τ_1" => (-13.446820, 0.854609),
                          "τ_2" => (-5.4731711, 0.899868),
                          "τ_3" => ( 1.3214599, 0.851860),
                          "τ_4" => ( 9.3381006, 0.849024),
                          "τ_5" => (16.600868,  0.877086))
            for mt in (true, false)
                m = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                            hetby=:region5, cluster=:id, multithreaded=mt)
                exercise_api(m)
                nm = coefnames(m); b = coef(m); se = stderror(m)
                @test Set(nm) == Set(keys(target))
                for (k, (tb, tse)) in target
                    i = findfirst(==(k), nm)
                    @test b[i]  ≈ tb  rtol=1e-4
                    @test se[i] ≈ tse rtol=1e-4
                end
            end

            # project + hetby may not be combined
            @test_throws ErrorException fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                project=[:X_regtrend], hetby=:region5, cluster=:id)
        end

        @testset "minn effective-sample suppression" begin
            pdf = CSV.read(joinpath(@__DIR__, "bjs_testdata.csv"),
                           DataFrame; missingstring = ["", "."])
            # Default minn=0 keeps every horizon (incl. the thin τ5).
            m0 = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                         project=[:X_regtrend], horizons=true, cluster=:id)
            @test "τ5_cons" in coefnames(m0)
            # minn=30 reproduces Stata's suppression of the τ5 group.
            m30 = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei,
                          project=[:X_regtrend], horizons=true, cluster=:id, minn=30)
            @test !("τ5_cons" in coefnames(m30))
            @test length(coef(m30)) == length(coef(m0)) - 2
            # surviving coefficients are unchanged by the suppression
            i0a = findfirst(==("τ0_cons"), coefnames(m0))
            i0b = findfirst(==("τ0_cons"), coefnames(m30))
            @test coef(m0)[i0a] ≈ coef(m30)[i0b] rtol=1e-8
        end

        @testset "compute_ses=false returns coefficients only" begin
            pdf = CSV.read(joinpath(@__DIR__, "bjs_testdata.csv"),
                           DataFrame; missingstring = ["", "."])
            # Across the static, dynamic, project, and controls paths, skipping the
            # variance estimation must leave the point estimates (incl. pre-trends
            # and control coefficients) bit-identical and suppress SEs to NaN.
            for kw in ((;),
                       (; horizons = true),
                       (; horizons = true, project = [:X_regtrend]),
                       (; horizons = true, controls = [:X_idio]))
                full = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei, cluster=:id, kw...)
                fast = fit_bjs(pdf; y=:Y, id=:id, t=:time, g=:Ei, cluster=:id,
                               compute_ses=false, kw...)
                @test coefnames(fast) == coefnames(full)
                @test coef(fast) == coef(full)
                @test !any(isnan, coef(fast))
                @test all(isnan, stderror(fast))
                @test all(isnan, vcov(fast))
                @test nobs(fast) == nobs(full)
                @test dof_residual(fast) == dof_residual(full)
                # show/coeftable must still render with NaN standard errors
                @test length(sprint(show, fast)) > 0
            end
        end
    end

    @testset "dCDH" begin
        # API and properties on the bundled homicide panel (binary, absorbing
        # treatment). The comparisons with Stata did_multiplegt_dyn run in
        # dcdh_stata_tests.jl when the local fixtures (test/dcdh_ref/) exist.
        hdf = copy(df)
        hdf.d = [(!ismissing(gg) && gg > 0 && yy >= gg) ? 1 : 0 for (gg, yy) in zip(hdf.g, hdf.year)]
        hdf.grp = hdf.unit .% 2
        D(; kw...) = fit_dcdh(hdf; y=:dep_var, id=:unit, t=:year, g=:g, kw...)

        @testset "API, layout and post-estimation" begin
            m = D(effects=5, placebo=3)
            exercise_api(m)
            exercise_dynamic_post(m)
            @test m isa DCDHModel
            # chronological layout: placebos, effects, then Av_tot_eff
            @test coefnames(m) == vcat(["τ::$k" for k in -4:-2], ["τ::$k" for k in 0:4], ["Av_tot_eff"])
            # default clustering is at the group level, as in Stata
            @test clustervars(m) == [:unit]
            @test se_type(m) == :cluster
            @test vcov(D(effects=5, placebo=3, cluster=:unit)) ≈ vcov(m)

            # valid covariance matrix, zero covariance between Av_tot_eff and the rest
            V = vcov(m)
            @test issymmetric(V)
            @test minimum(eigvals(Symmetric(V))) > 0
            @test all(V[end, 1:end-1] .== 0)

            # cumulative effects use the full covariance (sum of τ::0..τ::h)
            cum = cumulative_effects(m)
            idx = [findfirst(==("τ::$k"), coefnames(m)) for k in 0:4]
            @test cum.cumulative[end] ≈ sum(coef(m)[idx])
            @test cum.std_errors[end] ≈ sqrt(sum(V[idx, idx]))

            # the package's joint pretrend test reproduces Stata's placebo test
            pt = StagDiDModels.joint_pretrend_test(m; leads=[-2, -3, -4])
            @test pt.p ≈ m.p_jointplacebo rtol=1e-8

            # the treatment given directly (d=) or through the first treatment period (g=)
            md = fit_dcdh(hdf; y=:dep_var, id=:unit, t=:year, d=:d, effects=5, placebo=3)
            @test coef(md) ≈ coef(m) rtol=1e-12
            @test vcov(md) ≈ vcov(m) rtol=1e-12
        end

        @testset "options" begin
            # controls, weights, cluster
            mc = D(effects=3, placebo=2, controls=[:x1], weights=:w, cluster=:grp)
            exercise_api(mc)
            @test clustervars(mc) == [:grp]

            # binary absorbing treatment: normalized effect ℓ = effect ℓ / ℓ,
            # and its weights on the ℓ treatment lags are 1/ℓ each
            m0 = D(effects=4)
            mn = D(effects=4, normalized=true, normalized_weights=true)
            @test coef(mn)[1:4] ≈ coef(m0)[1:4] ./ (1:4)
            @test mn.normalized
            @test collect(mn.normalized_weights[end, 2:end]) ≈ ones(4)

            # same_switchers: the same switchers behind every effect
            ms = D(effects=4, same_switchers=true)
            @test length(unique(ms.n_switchers[1:4])) == 1
            # less_conservative_se: with a single treatment path, same SEs
            @test stderror(D(effects=4, less_conservative_se=true)) ≈ stderror(m0)

            # trends_lin: no average total effect
            mt = D(effects=3, placebo=1, trends_lin=true)
            @test !("Av_tot_eff" in coefnames(mt))
            exercise_api(mt)

            # trends_nonparam, only_never_switchers, switchers = :in
            exercise_api(D(effects=3, trends_nonparam=[:grp]))
            exercise_api(D(effects=3, only_never_switchers=true))
            @test coef(D(effects=3, switchers=:in)) ≈ coef(D(effects=3))

            # effects_equal
            me = D(effects=4, effects_equal=:all)
            @test 0 <= me.p_equality_effects <= 1
            @test 0 <= D(effects=4, effects_equal=(2, 4)).p_equality_effects <= 1

            # tables: design, date_first_switch, save_sample, predict_het
            mtab = D(effects=3, placebo=1, design=1.0, date_first_switch=true, save_sample=true,
                     predict_het=[:grp])
            @test sum(mtab.design.share) ≈ 100
            @test sum(mtab.switch_dates.n_groups) == sum(mtab.design.n_groups)
            @test all(in((-1, 0, 1)), mtab.sample.did_sample)
            @test nrow(mtab.predict_het) == 3 + 1
            @test names(mtab.predict_het) == ["estimate", "variable", "coef", "se", "t", "lb", "ub", "n", "p_joint"]

            # duplicating every row: Stata collapses the duplicates, nothing changes
            mdup = fit_dcdh(vcat(hdf, hdf); y=:dep_var, id=:unit, t=:year, g=:g, effects=5, placebo=3)
            @test coef(mdup) ≈ coef(D(effects=5, placebo=3)) rtol=1e-10
            @test stderror(mdup) ≈ stderror(D(effects=5, placebo=3)) rtol=1e-10
        end

        @testset "by, by_path, bootstrap" begin
            res = D(effects=3, by=:grp)
            @test length(res) == 2
            @test all(p -> p.second isa DCDHModel, res)
            # by equals estimating on each subsample
            sub = fit_dcdh(hdf[hdf.grp .== 1, :]; y=:dep_var, id=:unit, t=:year, g=:g, effects=3)
            @test coef(res[2].second) ≈ coef(sub)

            # binary absorbing: a single treatment path (0, 1, 1, ...), estimated with same_switchers
            bp = D(effects=3, placebo=1, by_path=:all)
            @test length(bp) == 1
            @test bp[1].path == [0.0, 1.0, 1.0, 1.0]
            @test coef(bp[1].model) ≈ coef(D(effects=3, placebo=1, same_switchers=true))

            mb1 = D(effects=3, bootstrap=20, seed=7)
            mb2 = D(effects=3, bootstrap=20, seed=7)
            @test mb1.bootstrap_reps == 20
            @test coef(mb1) ≈ coef(D(effects=3))
            @test stderror(mb1) == stderror(mb2)
            @test all(stderror(mb1) .> 0)
        end

        @testset "argument checks" begin
            @test_throws ErrorException fit_dcdh(hdf; y=:dep_var, id=:unit, t=:year)
            @test_throws ErrorException fit_dcdh(hdf; y=:dep_var, id=:unit, t=:year, d=:d, g=:g)
            @test_throws ErrorException D(switchers=:sideways)
            @test_throws ErrorException D(same_switchers_pl=true)
            @test_throws ErrorException D(normalized_weights=true)
            @test_throws ErrorException D(by=:grp, by_path=1)
            @test_throws ErrorException D(bootstrap=1)
            # cluster must be coarser than the group
            bad = copy(hdf)
            bad.badcl = collect(1:nrow(bad))
            @test_throws ErrorException fit_dcdh(bad; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:badcl)
        end

        if isdir(joinpath(@__DIR__, "dcdh_ref"))
            include("dcdh_stata_tests.jl")
        else
            @info "dCDH: local Stata fixtures (test/dcdh_ref/) not found; Stata comparisons skipped."
        end
    end

    @testset "Gardner dynamic respects verbose=false" begin
        gdf = copy(df)
        u = first(gdf.unit)
        gdf[gdf.unit .== u, :g] .= minimum(gdf.year)   # always treated -> autosample drop
        lg = Test.TestLogger(min_level=Base.CoreLogging.Warn)
        Base.CoreLogging.with_logger(lg) do
            fit_gardner_dynamic(gdf; y=:dep_var, id=:unit, t=:year, g=:g, cluster=:unit, verbose=false)
        end
        @test isempty(lg.logs)
    end

end
