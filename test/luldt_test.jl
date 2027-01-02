################################################################################
# Validation of :luldt.
################################################################################

# --- independent implementation of the rules ----------------------------------
_lintrap(t₁, t₂, c₁, c₂) = (t₂ - t₁) * (c₁ + c₂) / 2
_logtrap(t₁, t₂, c₁, c₂) = (t₂ - t₁) * (c₂ - c₁) / log(c₂ / c₁)

"""
    trapauc(time, obs, rule) -> Float64

Direct implementation of the trapezoidal rules from the formulas, without the
internals of MetidaNCA. Used as an independent reference.
"""
function trapauc(time, obs, rule)
    tmaxn = argmax(obs)                       # first maximum, as in ctmax
    s = zero(eltype(obs)) * zero(eltype(time))
    for i in 1:length(time) - 1
        t₁, t₂, c₁, c₂ = time[i], time[i+1], obs[i], obs[i+1]
        after = i >= tmaxn
        uselog =
            rule === :lint  ? false :
            rule === :logt  ? (after && c₁ > 0 && c₂ > 0) :
            rule === :luld  ? (c₁ > c₂ > 0) :
            rule === :luldt ? (after && c₁ > c₂ > 0) :
            error("Unknown rule: $rule")
        s += uselog ? _logtrap(t₁, t₂, c₁, c₂) : _lintrap(t₁, t₂, c₁, c₂)
    end
    return s
end

@testset verbose = true "  Trapezoidal rules; analytic validation              " begin

    # ---------------------------------------------------------------- T1 ----
    # The log trapezoid is exact on an exponential:
    #   (t₂-t₁)(C₂-C₁)/ln(C₂/C₁) = (C₁-C₂)/k = ∫C dt
    @testset "  T1 Log rules are exact on a mono-exponential profile" begin
        k, C0 = 0.35, 100.0
        t = [0.0, 0.5, 1.0, 2.0, 3.5, 5.0, 8.0, 12.0]
        c = C0 .* exp.(-k .* t)
        analytic = (first(c) - last(c)) / k

        for rule in (:logt, :luld, :luldt)
            @test MetidaNCA.auc(t, c; calcm = rule) ≈ analytic rtol = 1e-12
        end
        # the linear trapezoid overestimates the area of a convex decreasing function
        @test MetidaNCA.auc(t, c; calcm = :lint) > analytic
    end

    # ---------------------------------------------------------------- T2 ----
    # The same exponential through the full nca! calculation
    # AUClast, AUMClast, AUCinf, AUMCinf, Kel, HL, MRTinf.
    @testset "  T2 Full NCA chain against closed-form values        " begin
        k, C0 = 0.35, 100.0
        t = [0.0, 0.5, 1.0, 2.0, 3.5, 5.0, 8.0, 12.0]
        c = C0 .* exp.(-k .* t)
        tl, cl = last(t), last(c)

        exp_auclast  = (C0 - cl) / k
        exp_aumclast = -tl * cl / k + (C0 - cl) / k^2      # ∫t·C dt from 0 to tl
        exp_aucinf   = C0 / k                              # ∫ from 0 to ∞
        exp_aumcinf  = C0 / k^2

        for rule in (:logt, :luld, :luldt)
            subj = MetidaNCA.pkimport(t, c;
                       dosetime = MetidaNCA.DoseTime(dose = 1.0, time = 0.0))
            r = MetidaNCA.nca!(subj; adm = :iv, calcm = rule)

            @test r[:Rsq]       ≈ 1.0            rtol = 1e-12   # exact line in logarithms
            @test r[:Kel]       ≈ k              rtol = 1e-12
            @test r[:HL]        ≈ log(2) / k     rtol = 1e-12
            @test r[:AUClast]   ≈ exp_auclast    rtol = 1e-12
            @test r[:AUMClast]  ≈ exp_aumclast   rtol = 1e-12
            @test r[:AUCinf]    ≈ exp_aucinf     rtol = 1e-12
            @test r[:AUMCinf]   ≈ exp_aumcinf    rtol = 1e-12
            @test r[:MRTinf]    ≈ 1 / k          rtol = 1e-12
        end
    end

    # ---------------------------------------------------------------- T3 ----
    # Strictly ascending profile: no rule uses the log, all four must give the
    # same value - the area of linear trapezoids.
    @testset "  T3 Linear branch on a strictly ascending profile    " begin
        t = [0.0, 1.0, 2.5, 4.0, 7.0]
        c = [0.0, 20.0, 55.0, 80.0, 140.0]
        lin = sum(_lintrap(t[i], t[i+1], c[i], c[i+1]) for i in 1:length(t)-1)

        for rule in (:lint, :logt, :luld, :luldt)
            @test MetidaNCA.auc(t, c; calcm = rule) ≈ lin rtol = 1e-12
        end
    end

    # ---------------------------------------------------------------- T4 ----
    # The switching rule through identities with externally validated methods.
    @testset "  T4 Switching-rule identities                        " begin
        auc(t, c, m) = MetidaNCA.auc(t, c; calcm = m)

        # A. one peak: rise to Tmax, then decline.
        #    Before Tmax no log, after Tmax a decline - all three use the log.
        tA = [0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]
        cA = [0.0, 50.0, 100.0, 70.0, 40.0, 15.0, 5.0]
        @test auc(tA, cA, :luldt) ≈ auc(tA, cA, :logt) rtol = 1e-12
        @test auc(tA, cA, :luldt) ≈ auc(tA, cA, :luld) rtol = 1e-12

        # B. two peaks: there is a RISING segment after Tmax.
        #    The only case where :luldt differs from :logt.
        tB = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0]
        cB = [0.0, 50.0, 100.0, 70.0, 40.0, 60.0, 45.0, 20.0, 6.0]
        @test !isapprox(auc(tB, cB, :luldt), auc(tB, cB, :logt); rtol = 1e-12)
        @test auc(tB, cB, :luldt) ≈ auc(tB, cB, :luld) rtol = 1e-12

        # C. monotonic decline from the first point: Tmax is the first point, everything is after it.
        tC = [0.0, 1.0, 2.0, 4.0, 6.0, 10.0]
        cC = [100.0, 70.0, 50.0, 25.0, 12.0, 4.0]
        @test auc(tC, cC, :luldt) ≈ auc(tC, cC, :logt) rtol = 1e-12
        @test auc(tC, cC, :luldt) ≈ auc(tC, cC, :luld) rtol = 1e-12

        # D. a dip BEFORE Tmax.
        #    The only case where :luldt differs from :luld.
        tD = [0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 9.0, 14.0]
        cD = [0.0, 80.0, 45.0, 120.0, 70.0, 40.0, 18.0, 6.0]
        @test !isapprox(auc(tD, cD, :luldt), auc(tD, cD, :luld); rtol = 1e-12)
        @test auc(tD, cD, :luldt) ≈ auc(tD, cD, :logt) rtol = 1e-12

        # control: the profiles do contain the required segments
        @test any(i -> i >= argmax(cB) && cB[i] < cB[i+1], 1:length(cB)-1)   # rise after Tmax
        @test any(i -> i <  argmax(cD) && cD[i] > cD[i+1], 1:length(cD)-1)   # decline before Tmax
    end

    # ---------------------------------------------------------------- T5 ----
    # Independent recalculation on real data
    @testset "  T5 Independent reimplementation on pkdata2          " begin
        for subj in sort(unique(pkdata2.Subject))
            g = pkdata2[pkdata2.Subject .== subj, :]
            t = float.(g.Time)
            c = float.(g.Concentration)
            for rule in (:lint, :logt, :luld, :luldt)
                @test MetidaNCA.auc(t, c; calcm = rule) ≈ trapauc(t, c, rule) rtol = 1e-12
            end
        end
    end

    # ---------------------------------------------------------------- T6 ----
    # AUMC numeric stability and unit-scale invariance.
    @testset "  T6 AUMC numeric stability and unit-scale invariance   " begin
        for d in (1e-6, 1e-8, 1e-10, 1e-12)
            c = 1 - d
            ref = Float64(setprecision(256) do
                z = log(BigFloat(c))
                ((2z - 1) * c - (z - 1)) / z^2
            end)
            r = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, 1.0, c]; calcm = :luld, warn = false).result
            @test r[:AUMClast] - 0.5 ≈ ref rtol = 1e-10
        end
        for a in (0.1, 0.3, 10.0)
            c = a * (1 - 1e-10)
            r = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, a, c]; calcm = :luld, warn = false).result
            @test r[:AUMClast] / a ≈ 2 - 5e-10 / 6 rtol = 1e-10
        end
        for u in (-2e-4, -1.01e-4, -1e-4, -5e-4, -1e-3)
            c = exp(u)
            ref = Float64(setprecision(256) do
                z = BigFloat(u)
                cc = exp(z)
                (cc * (2z - 1) - (z - 1)) / z^2
            end)
            r = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, 1.0, c]; calcm = :luld, warn = false).result
            @test r[:AUMClast] - 0.5 ≈ ref rtol = 1e-10
        end

        y = [0.0, 10, 8, 4, 2]
        for mode in (:logt, :luld, :luldt)
            scaled = MetidaNCA.nca(collect(0.0:4.0), y * 1e-10; calcm = mode, warn = false).result[:AUClast] / 1e-10
            base = MetidaNCA.nca(collect(0.0:4.0), y; calcm = mode, warn = false).result[:AUClast]
            @test scaled ≈ base rtol = 1e-10
        end
    end

    # ---------------------------------------------------------------- T7 ----
    # Core parameters on the analytic profile.
    @testset "  T7 Core parameters on the analytic profile            " begin
        y = [0.0, 10, 8, 4, 2]
        t = collect(0.0:4.0)
        r = MetidaNCA.nca(t, y; warn = false).result
        @test r[:Cmax] == 10
        @test r[:Tmax] == 1
        @test r[:Tlast] == 4
        @test r[:Clast] == 2
        @test r[:AUClast] ≈ 23.0
        @test r[:AUCall] ≈ 23.0
        @test r[:AUMClast] ≈ 42.0
        @test r[:Kel] ≈ log(2)
        @test r[:HL] ≈ 1.0
        @test r[:AUCinf] ≈ 23 + 2 / log(2)
        @test r[:MRTlast] ≈ 42 / 23

        @test MetidaNCA.auc_sparse([0.0, 1.0, 2.0, 3.0, 4.0], y) ≈ 23.0

        shifted = MetidaNCA.nca(collect(10.0:14.0), y;
            dosetime = MetidaNCA.DoseTime(dose = 10.0, time = 10.0), warn = false).result
        @test shifted[:AUMClast] ≈ 42.0

        iv = MetidaNCA.nca(t, y; adm = :iv,
            dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0), warn = false).result
        @test iv[:Cl] ≈ 100 / (23 + 2 / log(2))

        ev = MetidaNCA.nca(t, y;
            dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0), warn = false).result
        @test ev[:Vz_F] ≈ 100 / (23 * log(2) + 2)
        @test ev[:Cl_F] ≈ 100 / (23 + 2 / log(2))
    end

    # ---------------------------------------------------------------- T8 ----
    # Log-trapezoid near-equal concentrations.
    @testset "  T8 Log-trapezoid near-equal concentrations             " begin
        for x in (3.0, 10.0, 0.1), mode in (:logt, :luld, :luldt)
            r = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, x, prevfloat(x)];
                calcm = mode, warn = false).result
            @test r[:AUClast] ≈ 1.5 * x rtol = 1e-12
        end
        r = MetidaNCA.nca([0.0, 1.0, 2.0]u"hr", [0.0, 10.0, prevfloat(10.0)]u"mg/L";
            calcm = :logt,
            dosetime = MetidaNCA.DoseTime(time = 0.0u"hr", dose = 100.0u"mg"), warn = false).result
        @test ustrip(uconvert(u"mg*hr/L", r[:AUClast])) ≈ 15.0 rtol = 1e-12
    end

    # ---------------------------------------------------------------- T9 ----
    # Log-trapezoid at large concentration drops.
    @testset "  T9 Log-trapezoid at large concentration drops               " begin
        r = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, 1.0, 2.0^-60]; calcm = :logt, warn = false).result
        @test r[:AUClast] ≈ 0.52404492 rtol = 1e-8
        @test r[:AUMClast] ≈ 0.52462308 rtol = 1e-8

        y = [0.0, 10, 8, 4, 2]
        z = MetidaNCA.nca(collect(0.0:4.0), y; calcm = :luld, prtext = :extr,
            partials = [(4, 64)], warn = false).result
        @test z[:AUC_4_64] ≈ 2.88539008 rtol = 1e-8

        s = MetidaNCA.nca(collect(0.0:4.0), y; calcm = :luld,
            dosetime = MetidaNCA.DoseTime(time = 0.0, dose = 100.0, tau = 64.0), warn = false).result
        @test s[:AUCtau] ≈ 25.50440056 rtol = 1e-8
        @test s[:AUMCtau] ≈ 58.01180434 rtol = 1e-8

        r32 = MetidaNCA.nca(Float32[0, 1, 2], Float32[0, 1, 2.0f0^-25]; calcm = :logt, warn = false).result
        @test isfinite(r32[:AUClast])
        @test r32[:AUClast] > 0.5

        # V02: finite positive extremes must not collapse to a zero area.
        @test isfinite(MetidaNCA.logauc(0.0, 1.0, floatmax(Float64), 1e-16))
        @test MetidaNCA.logauc(0.0, 1.0, floatmax(Float64), 1e-16) > 0
        @test isfinite(MetidaNCA.logaumc(0.0, 1.0, floatmax(Float64), 1e-16))
    end

    # ---------------------------------------------------------------- T10 ----
    # Partial AUC additivity on non-positive segments.
    @testset "  T10 Partial AUC additivity on non-positive segments         " begin
        t = collect(0.0:6.0)
        c = [0.0, 10, 0, 9, 8, 4, 2]
        r = MetidaNCA.nca(t, c; calcm = :luld, intpm = :calcm, prtext = :pred,
            partials = [(1, 2), (1, 1.5), (1.5, 2), (1.25, 1.75)], warn = false).result
        @test r[:AUC_1_2] ≈ 5.0 rtol = 1e-12
        @test r[:AUC_1_2] ≈ r[Symbol("AUC_1_1.5")] + r[Symbol("AUC_1.5_2")] rtol = 1e-12
        @test r[Symbol("AUC_1.25_1.75")] ≈ 2.5 rtol = 1e-12
    end

    # ---------------------------------------------------------------- T11 ----
    # AUCtau/AUMCtau agree with partial AUC.
    @testset "  T11 AUCtau/AUMCtau agree with partial AUC                " begin
        r = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, 10.0, NaN];
            dosetime = MetidaNCA.DoseTime(time = 0.0, dose = 100.0, tau = 1.5),
            calcm = :luld, intpm = :calcm, prtext = :err,
            partials = [(0.0, 1.5)], warn = false).result
        @test r[:Ctau] == 5.0
        @test r[:AUCtau] ≈ 8.75 rtol = 1e-12
        @test r[:AUMCtau] ≈ 9.375 rtol = 1e-12
        @test r[:AUCtau] ≈ r[Symbol("AUC_0.0_1.5")] rtol = 1e-12

        # Continuity/monotonicity and the independent formula 10 - 5(2 - tau)^2.
        prev = -Inf
        for tau in (1.5, 1.75, 1.9, 1.99, 1.9999, 2.0)
            rr = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, 10.0, NaN];
                dosetime = MetidaNCA.DoseTime(time = 0.0, dose = 100.0, tau = tau),
                calcm = :luld, intpm = :calcm, prtext = :err,
                partials = [(0.0, tau)], warn = false).result
            @test rr[:AUCtau] ≈ rr[Symbol("AUC_0.0_$(tau)")] rtol = 1e-10
            @test rr[:AUCtau] ≈ 10 - 5 * (2 - tau)^2 rtol = 1e-10
            @test rr[:AUCtau] >= prev
            prev = rr[:AUCtau]
        end

        # Unitful profile; equality with pAUC, unchanged by a time shift.
        for shift in (0.0, 24.0)
            t = (collect([0.0, 1, 2, 4, 8, 10, 13]) .+ shift)u"hr"
            c = [0.0, 12, 10, 8, 4, 2, NaN]u"mg/L"
            r = MetidaNCA.nca(t, c;
                dosetime = MetidaNCA.DoseTime(time = shift * u"hr", dose = 100.0u"mg", tau = 12.0u"hr"),
                calcm = :luld, intpm = :calcm, prtext = :err,
                partials = [(shift * u"hr", (shift + 12.0) * u"hr")], warn = false).result
            @test r[:AUCtau] ≈ r[Symbol("AUC_$(shift) hr_$(shift + 12.0) hr")] rtol = 1e-10
        end

        # X01: a sample exactly at d + tau stays an observation.
        d = 4.4
        t = [0.0, 6.0, 12.0] .+ d
        r = MetidaNCA.nca(t, [0.0, 10.0, 0.0];
            dosetime = MetidaNCA.DoseTime(time = d, dose = 100.0, tau = 12.0),
            calcm = :luld, partials = [(d, t[end])], warn = false).result
        @test haskey(r, :Ctau)
        @test haskey(r, :AUCtau)
        @test r[:Ctau] == 0.0
        @test r[:AUCtau] ≈ 60.0 rtol = 1e-10
        @test r[Symbol("AUC_4.4_16.4")] ≈ 60.0 rtol = 1e-10

        # X01: with terminal regression, the observed sample at tau wins over prediction.
        for z in (0.0, NaN, 1.5)
            tt = [0.0, 2.4, 4.8, 7.2, 9.6, 12.0] .+ d
            cc = [0.0, 12.0, 8.0, 4.0, 2.0, z]
            rr = MetidaNCA.nca(tt, cc;
                dosetime = MetidaNCA.DoseTime(time = d, dose = 100.0, tau = 12.0),
                calcm = :luld, intpm = :calcm, warn = false).result
            @test haskey(rr, :Ctau)
            @test rr[:Ctau] ≈ (isnan(z) ? 0.0 : z) rtol = 1e-10
        end

        # X02: zero denominators must not produce Inf for Unitful.
        ru = MetidaNCA.nca([0.0, 1.0, 2.0]u"hr", [0.0, 10.0, 0.0]u"mg/L";
            dosetime = MetidaNCA.DoseTime(time = 0.0u"hr", dose = 100.0u"mg", tau = 2.0u"hr"),
            calcm = :lint, warn = false).result
        @test !haskey(ru, :Swing) || !isinf(ru[:Swing])
        @test !haskey(ru, :Swingtau) || !isinf(ru[:Swingtau])

        rp = MetidaNCA.nca([0.0, 1.0, 2.0]u"hr", [5.0, 10.0, 8.0]u"mg/L";
            dosetime = MetidaNCA.DoseTime(time = 0.0u"hr", dose = 100.0u"mg", tau = 2.0u"hr"),
            calcm = :lint, warn = false).result
        @test rp[:Swing] ≈ (10.0 - 5.0) / 5.0
        @test rp[:Swingtau] ≈ (10.0 - 8.0) / 8.0
    end
end
