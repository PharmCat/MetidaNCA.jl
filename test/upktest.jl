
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


@testset "UPK interval and value validation                          " begin
    @test_throws ArgumentError MetidaNCA.upkimport([1.0], [1.0], [10.0], [100.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([1.0], [0.0], [10.0], [100.0]; warn = false)
    @test_throws ArgumentError MetidaNCA.upkimport([0.0], [1.0], [-10.0], [100.0]; warn = false)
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
