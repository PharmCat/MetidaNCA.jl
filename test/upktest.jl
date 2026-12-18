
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


@testset "UPK filtering and interval boundaries" begin
    subject = MetidaNCA.upkimport([0.0, 1, 2], [1.0, 2, 4],
        Union{Missing, Float64}[10.0, missing, 1.0], [100.0, 100, 50];
        dosetime = MetidaNCA.DoseTime(dose = 2000, time = 0))
    result = MetidaNCA.nca!(subject; warn = false)
    @test result[:Vol] == 150.0
    @test MetidaNCA.lastobs([0.0, 1, 2, 4], [10.0, 8, 4, 1], 2.0) == 3
end
