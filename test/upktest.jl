
@testset "  #5 Urine data; Linear-trapezoidal rule                   " begin
    upkds = MetidaNCA.upkimport(upkdata, :st, :et, :conc, :vol, :subj; dosetime =  MetidaNCA.DoseTime(dose = 100.0, time = 0))
    unca  = MetidaNCA.nca!(upkds)
    for k in keys(urefdict)
        @test  unca[1, k]  ≈ urefdict[k] atol=1E-4
    end

    @test_nowarn show(io, upkds)

    @test_nowarn show(io, unca)


    upkdatac = deepcopy(upkdata)
    upkdatac.st = float.(upkdatac.st)
    upkdatac[1, :st] = NaN
    @test_throws ErrorException MetidaNCA.upkimport(upkdatac, :st, :et, :conc, :vol, :subj; dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))

    upkdatac = deepcopy(upkdata)
    upkdatac.et = float.(upkdatac.et)
    upkdatac[1, :et] = NaN
    @test_throws ErrorException MetidaNCA.upkimport(upkdatac, :st, :et, :conc, :vol, :subj; dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))

    upkdatac = deepcopy(upkdata)
    upkdatac.et = float.(upkdatac.et)
    upkdatac[1, :et] = 1.5
    @test_throws ErrorException MetidaNCA.upkimport(upkdatac, :st, :et, :conc, :vol, :subj; dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))

end


@testset "UPK filtering and interval boundaries                      " begin
    subject = MetidaNCA.upkimport([0.0, 1, 2], [1.0, 2, 4],
        Union{Missing, Float64}[10.0, missing, 1.0], [100.0, 100, 50];
        dosetime = MetidaNCA.DoseTime(dose = 2000, time = 0))
    result = MetidaNCA.nca!(subject; warn = false)
    @test result[:Vol] == 150.0
    @test MetidaNCA.lastobs([0.0, 1, 2, 4], [10.0, 8, 4, 1], 2.0) == 3
end


@testset "UPK amount recovered after missing-value filtering         " begin
    stime = [0.0, 1, 2]
    etime = [1.0, 2, 4]
    vol = [100.0, 100, 50]
    dosetime = MetidaNCA.DoseTime(dose = 2000, time = 0)

    missing_result = MetidaNCA.nca!(MetidaNCA.upkimport(stime, etime,
        Union{Missing, Float64}[10.0, missing, 1.0], vol; dosetime = dosetime); warn = false)
    @test missing_result[:AR] == 1050.0
    @test missing_result[:Vol] == 150.0
    @test missing_result[:Prec] == 52.5

    blq_result = MetidaNCA.nca!(MetidaNCA.upkimport(stime, etime,
        [10.0, NaN, 1.0], vol; dosetime = dosetime); warn = false)
    @test blq_result[:AR] == 1050.0
    @test blq_result[:Vol] == 250.0
    @test blq_result[:Prec] == 52.5

    result = MetidaNCA.nca!(MetidaNCA.upkimport(stime, etime, [10.0, 5.0, 1.0],
        Union{Missing, Float64}[100.0, missing, 50.0]; dosetime = dosetime); warn = false)
    @test result[:AR] == 1050.0
    @test result[:Vol] == 150.0
    @test result[:Prec] == 52.5

    result = MetidaNCA.nca!(MetidaNCA.upkimport(stime, etime,
        Union{Missing, Float64}[missing, 5.0, missing], vol; dosetime = dosetime); warn = false)
    @test result[:AR] == 500.0
    @test result[:Vol] == 100.0
    @test result[:Prec] == 25.0

    result = MetidaNCA.nca!(MetidaNCA.upkimport(stime, etime, [10.0, 5.0, 1.0], vol; dosetime = dosetime); warn = false)
    @test result[:AR] == 1550.0
    @test result[:Vol] == 250.0
    @test result[:Prec] == 77.5
end


@testset "UPK BLQ import                                             " begin
    stime = [0.0, 1, 2]
    etime = [1.0, 2, 4]
    vol = [100.0, 100, 50]
    dosetime = MetidaNCA.DoseTime(dose = 2000, time = 0)
    labelled = MetidaNCA.upkimport(stime, etime, Any[10.0, "BLQ", 1.0], vol; blq = "BLQ", dosetime = dosetime, warn = false)
    numeric = MetidaNCA.upkimport(stime, etime, [10.0, NaN, 1.0], vol; dosetime = dosetime, warn = false)
    @test isequal(MetidaNCA.getobs(labelled), [10.0, NaN, 1.0])
    @test isequal(MetidaNCA.getobs(labelled), MetidaNCA.getobs(numeric))

    labelled_result = MetidaNCA.nca!(labelled; warn = false)
    numeric_result = MetidaNCA.nca!(numeric; warn = false)
    @test labelled_result[:AR] == numeric_result[:AR] == 1050.0
    @test labelled_result[:Vol] == numeric_result[:Vol] == 250.0
    @test labelled_result[:Prec] == numeric_result[:Prec] == 52.5
    @test isnan(MetidaNCA.getobs(numeric)[2])

    parsed = MetidaNCA.upkimport(stime, etime, ["10", "abc", "1"], vol; warn = false)
    @test isequal(MetidaNCA.getobs(parsed), Union{Missing, Float64}[10.0, missing, 1.0])
    @test MetidaNCA.nca!(parsed; warn = false)[:AR] == 1050.0

    source_conc = Any["5", "BLQ", "1"]
    source_vol = copy(vol)
    sorted = MetidaNCA.upkimport([1.0, 0, 2], [2.0, 1, 4], source_conc, source_vol;
        blq = "BLQ", dosetime = dosetime, warn = false)
    @test isequal(MetidaNCA.getobs(sorted), [NaN, 5.0, 1.0])
    @test source_conc == Any["5", "BLQ", "1"]
    @test source_vol == vol
    @test_logs MetidaNCA.upkimport(stime, etime, Any[10.0, "BLQ", 1.0], vol; blq = "BLQ", warn = false)
    @test_throws ErrorException MetidaNCA.upkimport(stime, etime, [10.0, 5.0, 1.0], vol; blq = 0.5)

    unitful_subject = MetidaNCA.upkimport(stime, etime, [10.0, NaN, 1.0] .* u"mg/L", vol; warn = false)
    @test unit(MetidaNCA.getobs(unitful_subject)[1]) == u"mg/L"
    @test isnan(MetidaNCA.getobs(unitful_subject)[2])
end

@testset "UPK BLQ replacement and excretion-rate recalculation       " begin
    dosetime = MetidaNCA.DoseTime(dose = 2000, time = 0)
    allblq = MetidaNCA.nca!(MetidaNCA.upkimport([0.0, 1, 2], [1.0, 2, 4],
        [NaN, NaN, NaN], [100.0, 100, 50]; dosetime = dosetime); warn = false)
    @test allblq[:AR] == 0.0
    @test allblq[:Vol] == 250.0
    @test allblq[:AUCall] == 0.0
    @test !haskey(allblq.result, :Rlast)
    @test !haskey(allblq.result, :AUClast)
    @test !haskey(allblq.result, :Kel)

    rule = MetidaNCA.LimitRule(lloq = 0.0, btmax = 0.0, atmax = 100.0, replace_blq = true)
    custom = MetidaNCA.nca!(MetidaNCA.upkimport([0.0, 1, 2, 3, 4], [1.0, 2, 3, 4, 5],
        [10.0, NaN, 4.0, 2.0, 1.0], fill(100.0, 5); dosetime = dosetime); limitrule = rule, warn = false)
    @test custom[:Maxrate] == 10000.0
    @test custom[:Kel] ≈ log(2)
end


@testset "UPK negative concentration policy                          " begin
    stime = [0.0, 1.0, 2.0]
    etime = [1.0, 2.0, 4.0]
    conc = [10.0, -5.0, 1.0]
    vol = [100.0, 100.0, 50.0]
    subject = MetidaNCA.upkimport(stime, etime, conc, vol)

    @test MetidaNCA.getobs(subject) == conc
    @test_throws ArgumentError MetidaNCA.nca!(subject; warn = false)
    @test_throws ArgumentError MetidaNCA.nca!(subject; negative = :error, warn = false)
    @test_throws ArgumentError MetidaNCA.nca!(subject; negative = :invalid, warn = false)

    keep = MetidaNCA.nca!(subject; negative = :keep, warn = false)
    @test keep[:AR] == 550.0
    @test keep[:Vol] == 250.0
    @test keep[:AUCall] == 143.75
    @test keep.options[:negative] == :keep

    zeroed = MetidaNCA.nca!(subject; negative = :zero, warn = false)
    @test zeroed[:AR] == 1050.0
    @test zeroed[:Vol] == 250.0
    @test zeroed[:AUCall] == 768.75
    @test zeroed.options[:negative] == :zero
    @test 1.5 ∉ zeroed.kelrange.kelexcl

    dropped = MetidaNCA.nca!(subject; negative = :drop, warn = false)
    @test dropped[:AR] == 1050.0
    @test dropped[:Vol] == 150.0
    @test dropped[:AUCall] == 1531.25
    @test dropped.options[:negative] == :drop
    @test MetidaNCA.getobs(subject) == conc
    @test subject.vol == vol

    warned = @test_logs (:warn, "Negative concentrations preserved in NCA working data") MetidaNCA.nca!(subject; negative = :warn)
    @test warned[:AR] == keep[:AR]
    @test warned[:AUCall] == keep[:AUCall]
    @test warned.options[:negative] == :warn
    @test_logs MetidaNCA.nca!(subject; negative = :warn, warn = false)

    dataset_result = MetidaNCA.nca!(MetidaNCA.DataSet([subject]); negative = :drop, warn = false)
    @test dataset_result[1][:AR] == 1050.0
    @test dataset_result[1][:Vol] == 150.0
    direct_result = MetidaNCA.nca(stime, etime, conc, vol; type = :ur, negative = :zero, warn = false)
    @test direct_result[:AUCall] == 768.75
    @test direct_result.options[:negative] == :zero
    @test_logs MetidaNCA.nca(stime, etime, conc, vol; type = :ur, negative = :warn, warn = false)

    rule = MetidaNCA.LimitRule(lloq = 2.0, btmax = 0.0, atmax = 0.0)
    custom = MetidaNCA.nca!(subject; negative = :keep, limitrule = rule, warn = false)
    @test custom[:AR] == 500.0
    @test custom[:Vol] == 250.0
    @test 1.5 ∉ custom.kelrange.kelexcl

    @test_throws ArgumentError MetidaNCA.nca!(MetidaNCA.upkimport([0.0], [1.0], [-1.0], [100.0]); negative = :drop, warn = false)

    terminal = MetidaNCA.nca!(MetidaNCA.upkimport(collect(0.0:6.0), collect(1.0:7.0),
        Union{Missing, Float64}[NaN, 8.0, -5.0, missing, 4.0, 2.0, 1.0], fill(100.0, 7));
        negative = :keep, warn = false)
    @test terminal[:Kel] ≈ log(2)
    @test terminal[:Rlast] == 100.0

    unitful_subject = MetidaNCA.upkimport(stime .* u"hr", etime .* u"hr",
        conc .* u"mg/L", vol .* u"L")
    unitful_keep = MetidaNCA.nca!(unitful_subject; negative = :keep, warn = false)
    @test unitful_keep[:AR] ≈ 550.0u"mg"
    @test unitful_keep[:Vol] == 250.0u"L"
    @test unitful_keep[:AUCall] ≈ 143.75u"mg"
    unitful_drop = MetidaNCA.nca!(unitful_subject; negative = :drop, warn = false)
    @test unitful_drop[:AR] ≈ 1050.0u"mg"
    @test unitful_drop[:Vol] == 150.0u"L"

    # R02: a zeroed negative must not be reclassified as BLQ under a positive LLOQ.
    r02rule = MetidaNCA.LimitRule(lloq = 1.0, btmax = 0.0, atmax = 0.5,
        replace_blq = true, drop_missing = true)
    r02 = MetidaNCA.nca!(MetidaNCA.upkimport([0.0, 1.0, 2.0, 3.0],
        [1.0, 2.0, 3.0, 4.0], [8.0, 4.0, 2.0, -2.0], fill(100.0, 4));
        negative = :zero, limitrule = r02rule, warn = false)
    @test r02[:AR] == 1400.0
    @test r02[:Vol] == 400.0
end


@testset "UPK interval and value validation                          " begin
    @test_throws ArgumentError MetidaNCA.upkimport([1.0], [1.0], [10.0], [100.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([1.0], [0.0], [10.0], [100.0]; warn = false)
    negative_subject = MetidaNCA.upkimport([0.0], [1.0], [-10.0], [100.0]; warn = false)
    @test MetidaNCA.getobs(negative_subject) == [-10.0]
    @test_throws ArgumentError MetidaNCA.nca!(negative_subject; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([0.0], [1.0], [Inf], [100.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([0.0], [1.0], [10.0], [Inf]; warn = false)
    @test_throws ErrorException MetidaNCA.upkimport([0.0], [Inf], [10.0], [100.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([0.0], [1.0], [10.0], [-100.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([0.0], [1.0], [10.0], [0.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([0.0], [1.0, 2.0], [10.0], [100.0]; warn = false)

    source_conc = [0.0]
    source_vol = [100.0]
    subject = MetidaNCA.upkimport([0.0], [1.0], source_conc, source_vol; warn = false)
    result = MetidaNCA.nca!(subject; warn = false)
    @test result[:AR] == 0.0
    @test result[:Vol] == 100.0
    @test source_conc == [0.0]
    @test source_vol == [100.0]
end

@testset "UPK abstract tuple vector and last observation             " begin
    intervals = view([(0.0, 1.0), (1.0, 2.0)], 1:2)
    subject = MetidaNCA.UPKSubject(intervals, [10.0, 5.0], [100.0, 100.0],
        MetidaNCA.ElimRange(), MetidaNCA.DoseTime(), Dict{Symbol, Any}())
    @test MetidaNCA.gettime(subject) == [(0.0, 1.0), (1.0, 2.0)]
    @test MetidaNCA.lastobs([(0.0, 1.0), (1.0, 2.0), (2.0, 4.0)],
        [10.0, 8.0, 4.0], [100.0, 100.0, 100.0], 2.0) == 2
end

@testset "UPK coverage: doses, NaN filtering and rate helpers        " begin
    subject = MetidaNCA.upkimport([0.0, 1], [1.0, 2], [10.0, 5], [100.0, 100])
    dose = MetidaNCA.DoseTime(dose = 100, time = 0.0)
    @test MetidaNCA.setdosetime!(subject, dose) === subject
    @test MetidaNCA.getdosetime(subject) == dose
    doses = [dose, MetidaNCA.DoseTime(dose = 200, time = 2.0)]
    @test MetidaNCA.setdosetime!(subject, view(doses, :)) === subject
    @test MetidaNCA.getdosetime(subject) == doses
    @test MetidaNCA.getdosetime(subject) isa Vector{MetidaNCA.DoseTime}

    nan_subject = MetidaNCA.upkimport([0.0, 1, 2], [1.0, 2, 3],
        [10.0, NaN, 5], [100.0, 100, 50])
    filtered = MetidaNCA.nca!(nan_subject;
        limitrule = MetidaNCA.LimitRule(replace_blq = false), warn = false)
    @test filtered[:AR] == 1250.0
    @test filtered[:Vol] == 150.0
    @test filtered[:AUCall] == 1500.0
    @test length(nan_subject) == 3
    @test nan_subject.vol == [100.0, 100, 50]

    multidose = MetidaNCA.upkimport([0.0, 1, 2], [1.0, 2, 3],
        [10.0, 5, 2], [100.0, 100, 50])
    MetidaNCA.setdosetime!(multidose, doses)
    first_dose = MetidaNCA.nca!(multidose; usedose = 1, warn = false)
    @test first_dose[:AR] == 1600.0
    @test first_dose[:Vol] == 250.0
    @test first_dose[:Prec] == 1600.0
    @test_throws ErrorException MetidaNCA.nca!(multidose; usedose = -1, warn = false)
    @test_throws ErrorException MetidaNCA.nca!(multidose; usedose = 3, warn = false)
    @test MetidaNCA.midtime(multidose) == [0.5, 1.5, 2.5]
    @test MetidaNCA.excretionrate(multidose) == [1000.0, 500.0, 100.0]

    unitful_subject = @test_logs (:warn, "Type of dose time can be wrong... try to fix it") MetidaNCA.upkimport(
        [0.0, 1] .* u"hr", [1.0, 2] .* u"hr", [10.0, 5], [100.0, 100];
        dosetime = MetidaNCA.DoseTime(time = 0.0))
    @test MetidaNCA.getdosetime(unitful_subject).time == 0.0u"hr"
end

@testset "UPK excretion-rate time-shift invariance" begin
    for d in (0.0, 4.4, 12.0, 24.0)
        t = collect(1.0:5.0) .+ d
        s = MetidaNCA.upkimport(t, t .+ 1.0, [8.0, 4.0, 2.0, 1.0, 0.5], ones(5);
            dosetime = MetidaNCA.DoseTime(time = d, dose = 100.0), warn = false)
        r = MetidaNCA.nca!(s; calcm = :lint, warn = false).result
        @test r[:AR] == 15.5
        @test r[:AUCall] ≈ 17.25 rtol = 1e-10
        @test r[:AUClast] ≈ 17.25 rtol = 1e-10
    end
end

@testset "UPK result options record resolved usedose" begin
    s = MetidaNCA.upkimport([0.0, 1, 2], [1.0, 2, 3], [10.0, 5, 2], [100.0, 100, 50])
    MetidaNCA.setdosetime!(s, [MetidaNCA.DoseTime(time = 0.0, dose = 100.0),
                               MetidaNCA.DoseTime(time = 1.0, dose = 200.0)])
    r1 = MetidaNCA.nca!(s; usedose = 1, warn = false)
    @test r1.options[:usedose] == 1
    r0 = MetidaNCA.nca!(s; warn = false)
    @test r0.options[:usedose] == length(MetidaNCA.getdosetime(s))
end
