#using MetidaNCA
using Test
using Plots
using DataFrames, CSV, Unitful
import InlineStrings: String7
import TypedTables: Table

path     = dirname(@__FILE__)
io       = IOBuffer();
pkdata2  = CSV.File(joinpath(path, "csv", "pkdata2.csv")) |> DataFrame
multtimepk  = CSV.File(joinpath(path, "csv", "multtime.csv")) |> DataFrame
missingpk  = CSV.File(joinpath(path, "csv", "missingpk.csv")) |> DataFrame
aucallpk  = CSV.File(joinpath(path, "csv", "aucalltest.csv")) |> DataFrame
upkdata  = CSV.File(joinpath(path, "csv", "upkdata.csv")) |> DataFrame
pddata  = CSV.File(joinpath(path, "csv", "pddata.csv")) |> DataFrame
lloqpk  = CSV.File(joinpath(path, "csv", "lloqpk.csv")) |> DataFrame
include("refdicts.jl")
# Cmax
# Tmax
# Cdose
# Tlag
# Clast
# AUClast
# AUMClast / AUMCtau
# AUCall
# Rsq
# Adjusted Rsq
# Kel
# HL
# LZint
# Clast_pred
# AUCinf
# AUCinf_pred
# AUMCinf
# AUMCinf_pred
# AUCpct
# MRTlast
# MRTinf / MRTtauinf
# MRTinf_pred / MRTtauinf_pred
# Cllast
# Clinf / Cltau
# Vzlast
# Vzinf / Vztau
# Vssinf

# AUCtau
# Ctau
# Cavg
# Ctaumin
# Accind
# Fluc
# Fluctau
# Swing
# Swingtau
@testset "   Basic API test                                          " begin
    # Basic dataset scenario
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.0))
    sort!(ds, :Subject)
    show(io, ds)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :lint)
    @test  MetidaNCA.getid(dsnca, :, :Subject) == collect(1:10)
    show(io, dsnca)

    @test MetidaNCA.obsnames(ds[1]) == (:Concentration,)

    # pkimport method with keywords
    @test_nowarn MetidaNCA.pkimport(pkdata2; time = :Time, conc = :Concentration, sort = [:Subject, :Formulation])

    # Export to tables
    mtds  = MetidaNCA.metida_table(ds)
    mtdst = Table(ds)
    @test size(mtds, 1) == size(pkdata2, 1)

    @test_nowarn MetidaNCA.pkimport(mtds;  time = :time, conc = :obs, sort = [:Subject, :Formulation])
    @test_nowarn MetidaNCA.pkimport(mtdst;  time = :time, conc = :obs, sort = [:Subject, :Formulation])

    dsncafromds = MetidaNCA.nca(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
    sort!(dsncafromds, :Subject)
    @test dsnca[:, :AUClast] == dsncafromds[:, :AUClast]

    # Plotting
    # If  typesort defined and NoPageSort() return one plot
    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = :Subject, pagesort = MetidaNCA.NoPageSort(), sort = Dict(:Formulation => "R"))
    @test isa(pl, Plots.Plot) == true
   #@test_throws "There is no pkplot! methods for DataSet, use pkplot or pkplot! for each subject separately." MetidaNCA.pkplot!(ds; typesort = :Subject, pagesort = MetidaNCA.NoPageSort(), sort = Dict(:Formulation => "R"))
   

    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = :Formulation, pagesort = MetidaNCA.NoPageSort(), legend = true)
    @test isa(pl, Plots.Plot) == true

    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = :Subject, sort = Dict(:Formulation => "R"), legend = true)
    @test length(pl) == 10
    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = :Formulation, legend = true)
    @test length(pl) == 10


    # If no typesort and no pagesort returns array of pairs id => plot
    pl = @test_nowarn  MetidaNCA.pkplot(ds; ls = true)
    @test length(pl) == 10

    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = :Subject, pagesort = :Formulation, ls = true, title = "Plots")
    @test length(pl) == 2

    pl = @test_nowarn  MetidaNCA.pkplot(ds; typesort = :Formulation, pagesort = :Subject, xticksn = 8, yticksn = 10)
    @test length(pl) == 10
    # If MetidaNCA.NoPageSort() return one plot
    pl = @test_nowarn  MetidaNCA.pkplot(ds; pagesort = MetidaNCA.NoPageSort(), xticksn = 8, yticksn = 10)
    @test isa(pl, Plots.Plot) == true

    pl = @test_nowarn MetidaNCA.pkplot(ds; pagesort = [:Subject, :Formulation], legend = false)
    @test length(pl) == 10

    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = [:Subject, :Formulation], legend = true)
    @test length(pl) == 10

    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = [:Subject, :Formulation], pagesort = MetidaNCA.NoPageSort(), legend = true)
    @test isa(pl, Plots.Plot) == true

    pl = @test_nowarn MetidaNCA.pkplot(ds; typesort = [:Subject, :Formulation], legend = true, onlyplots = true)
    @test length(pl) == 10
    # NCA Plots
    # Single
    pl = @test_nowarn MetidaNCA.pkplot(dsnca[1];  legend = true)
    @test isa(pl, Plots.Plot) == true
    pl = @test_nowarn MetidaNCA.pkplot(dsnca[1];  legend = false, elim = true)
    @test isa(pl, Plots.Plot) == true
    pl = @test_nowarn MetidaNCA.pkplot(dsnca[1];  legend = false, kelpoints = false, elim = true)
    @test isa(pl, Plots.Plot) == true
    pl = @test_nowarn MetidaNCA.pkplot(dsnca[1];  ls = true, elim = true)
    @test isa(pl, Plots.Plot) == true

    # DataSet
    pl = @test_nowarn MetidaNCA.pkplot(dsnca;  legend = true)
    pl = @test_nowarn MetidaNCA.pkplot(dsnca; elim = true, legend = true)

    pl = @test_nowarn MetidaNCA.pkplot(dsnca; elim = true, onlyplots = true)


    # pagesort
    pl = @test_nowarn MetidaNCA.pkplot(dsnca; typesort = :Subject, pagesort = :Formulation, legend = true)
    # no pagesort
    pl = @test_nowarn MetidaNCA.pkplot(dsnca; typesort = :Subject, legend = true)
    # no pagesort + elim
    pl = @test_nowarn MetidaNCA.pkplot(dsnca; typesort = :Subject, elim = true, legend = true)

    #png
    #@test_nowarn png(pl[1], io)

    #  mergeplots!
    mpl1 = @test_nowarn MetidaNCA.mergeplots!(pl[1].plot, pl[2].plot)
    mpl1 = @test_nowarn MetidaNCA.mergeplots!(pl)

    pl = @test_nowarn MetidaNCA.vpcplot(ds)

    # Return plot for PKSubject

    @test_nowarn MetidaNCA.subjectplot(ds[1].time, MetidaNCA.getobs(ds[1]))
    @test_nowarn MetidaNCA.subjectplot!(ds[1].time, MetidaNCA.getobs(ds[1]))
    p = plot()
    @test_nowarn MetidaNCA.subjectplot!(p, ds[1].time, MetidaNCA.getobs(ds[1]))
    p = plot()
    @test_nowarn MetidaNCA.pkplot!(ds[1])
    #p = plot()
    #@test_nowarn MetidaNCA.pkplot!(ds[1])

    @test_nowarn pl = MetidaNCA.pkplot(ds[1]; ylims = (0, 250), yscale = :log10, legend = false)
    @test_nowarn pl = MetidaNCA.pkplot(ds[1]; elim = true, ls = false)
    @test_nowarn MetidaNCA.plotstyle(40)
    pl = MetidaNCA.pkplot(ds[3])
    pl = MetidaNCA.pkplot!(ds[2]; yscale = :log10)

    p = plot()
    MetidaNCA.pkplot!(ds[1]; ylims = (0, 250), yscale = :log10, legend = false)

    # ElimRange NCA PLOTS with ElimRange
    kr =  MetidaNCA.ElimRange(kelstart = 1.5, kelend = 10.0, kelexcl = [2.0, 2.5])
    MetidaNCA.setkelrange!(ds, kr, [1,2,3])
    dsnca = MetidaNCA.nca!(ds)
    pl = @test_nowarn MetidaNCA.pkplot(dsnca[1]; elim = true)
    pl = @test_nowarn MetidaNCA.pkplot(dsnca[1]; kelpoints = false, elim = true)
    MetidaNCA.setkelauto!(ds, true)

    kr =  MetidaNCA.ElimRange(1.5,  10.0, true, [2.0, 2.5])
    MetidaNCA.setkelrange!(ds, kr, [1,2,3])
    dsncat = MetidaNCA.nca!(ds)
    pl = @test_nowarn MetidaNCA.pkplot(dsncat[1]; elim = true)
    pl = @test_nowarn MetidaNCA.pkplot(dsncat[1]; elim = true, kelexcl = false)
    pl = @test_nowarn MetidaNCA.pkplot(dsncat[1]; elim = true, kelpoints = false)
    @test dsnca[:, :HL][1:3] ≈ dsncat[:, :HL][1:3]
    MetidaNCA.setkelauto!(ds, true)

    #Plot from NCA result DataSet
    @test_nowarn MetidaNCA.pkplot(dsncafromds[1]; yscale = :log10, legend = false)
    @test_logs :info, "'elim' keyword ignored..." MetidaNCA.pkplot(dsncafromds; typesort = :Subject, pagesort = :Formulation, elim = true, ls = true, title = "Plots")
    # Unknown typesort
    @test_nowarn pl = MetidaNCA.pkplot(ds; typesort = :unknown)

    #pyplot()
    #@test_nowarn pl = MetidaNCA.pkplot(ds[1]; ylims = (0, 10), yscale = :log2, legend = false)
    #@test_nowarn pl = MetidaNCA.pkplot(ds[1]; ylims = (0, 10), yscale = :ln, legend = false)

    # setdosetime!
    MetidaNCA.setdosetime!(ds, MetidaNCA.DoseTime(dose = 100, time = 0.25))
    @test first(MetidaNCA.nca!(ds)[:, :Cdose]) == 0

    # Single subject scenario
    tdat = pkdata2[1:16, :Time]
    cdat = pkdata2[1:16, :Concentration]
    ds = MetidaNCA.pkimport(tdat, cdat)
    show(io, ds)
    show(io, MetidaNCA.getdosetime(ds))
    show(io, MetidaNCA.getkelrange(ds))
    sbj = MetidaNCA.nca!(ds)
    show(io, sbj)
    @test_nowarn show(io, MetidaNCA.getkeldata(sbj))
    ct = MetidaNCA.ctmax(ds)
    @test  sbj[:Cmax] == ct[1]
    @test  sbj[:Tmax] == ct[2]

    dsncafromds =  MetidaNCA.nca(pkdata2[1:16, :], :Time, :Concentration)
    @test  sbj[:AUClast]  ≈ dsncafromds[:AUClast]

    dsncafromds = MetidaNCA.nca(tdat, cdat)
    @test  sbj[:AUClast]  ≈ dsncafromds[:AUClast]

    # NaN Missing 
    dsncafromds =  MetidaNCA.nca(missingpk, :Time, :Concentration, io = io, verbose = 2, dosetime = MetidaNCA.DoseTime(dose = 100, time = 0, tau = 48))
    @test dsncafromds[:Obsnum] == 17
    auc048 = dsncafromds[:AUCtau]

    missingpkl = deepcopy(missingpk)
    missingpkl[18, :Concentration] = missing
    dsncafromds =  MetidaNCA.nca(missingpkl, :Time, :Concentration, io = io, verbose = 2)
    @test auc048  ≈ dsncafromds[:AUClast]

    @test_nowarn MetidaNCA.pkplot(dsncafromds.data)


    # Missing string LLOQ
    lloqpki = MetidaNCA.pkimport(lloqpk, :Time, :Concentration, warn = false, blq = NaN)
    @test  ismissing(MetidaNCA.getobs(lloqpki)[1]) 
    @test  ismissing(MetidaNCA.getobs(lloqpki)[13])
    @test  ismissing(MetidaNCA.getobs(lloqpki)[15])

    lloqpki = MetidaNCA.pkimport(lloqpk, :Time, :Concentration, warn = false, blq = "LLOQ")
    @test  isnan(MetidaNCA.getobs(lloqpki)[1]) 
    @test  isnan(MetidaNCA.getobs(lloqpki)[13])
    @test  isnan(MetidaNCA.getobs(lloqpki)[15])

    dsncafromds =  MetidaNCA.nca(lloqpk, :Time, :Concentration, io = io, verbose = 2, warn = false)
    @test  sbj[:AUClast]  ≈ dsncafromds[:AUClast]


    dsncafromds =  MetidaNCA.nca(missingpk, :Time, :Concentration, intpm = :luld, io = io, verbose = 2)
    @test dsncafromds[:AUClast] ≈ 8721.53975

    # Test wirh elimination range - start time is NaN
    dsncafromds2 =  MetidaNCA.nca(missingpk, :Time, :Concentration, intpm = :luld, io = io, verbose = 2, elimrange = MetidaNCA.ElimRange(kelstart = 13.0, kelend = 18.0))
    @test dsncafromds2[:AUClast] ≈ 8721.53975

    dsncafromds =  MetidaNCA.nca(missingpk, :Time, :Concentration;
    limitrule = MetidaNCA.LimitRule(;lloq = 0, btmax = 0, atmax = NaN, replace_blq = true, drop_missing = true))
    @test  sbj[:AUClast]  ≈ dsncafromds[:AUClast]

    # limitrule keeyword deprecated
    #dsncafromds =  MetidaNCA.pkimport(missingpk, :Time, :Concentration, :Subject;
    #limitrule = MetidaNCA.LimitRule(;lloq = 0, btmax = 0, atmax = NaN, nan = NaN, rm = true))


    # PD import
    pd = MetidaNCA.pdimport(pddata, :time, :obs; bl = 3.0, th = 1.5, id = Dict(:subj => 1), warn = false)
    # draw PD
    pl = @test_nowarn MetidaNCA.pkplot(pd; legend = true, drawbl = true, drawth = true, drawdt = true)
    pl = @test_nowarn MetidaNCA.pkplot!(pd; legend = true, drawbl = true, drawth = true, drawdt = true)
    # Multiple time

    # repeated time values are not supported
    @test_throws "Subject: (1,), Not all time values is unique ([96.0, 2.5, 4.0])!" MetidaNCA.pkimport(multtimepk, :Time, :Concentration, :Subject; warn = false)

    @test Set(MetidaNCA.nonunique(multtimepk.Time)) == Set([96.0, 4.0, 2.5])

    @test MetidaNCA.nonunique([3.0, 1.0, 3.0, 2.0, 1.0]) == [3.0, 1.0]

    @test_throws "Subject: (1,), Not all time values is unique ([96.0, 2.5, 4.0])!" MetidaNCA.pdimport(multtimepk, :Time, :Concentration, :Subject; warn = false)
 
    # Apply modify! function
    function newparam(data)
        data.result[:AUChalf] = data.result[:AUClast] / 2
    end

    dsncafromds =  MetidaNCA.nca(missingpk, :Time, :Concentration;
    limitrule = MetidaNCA.LimitRule(;lloq = 0, btmax = 0, atmax = NaN, replace_blq = false, drop_missing = true), modify! = newparam)
    @test dsncafromds[:AUChalf] ≈ dsncafromds[:AUClast] / 2

    # a string column gives the same values as the numeric one: "NaN" is BLQ,
    # "missing" is not a number
    missingpk.ConcentrationStr = string.(missingpk.Concentration)
    pkiw = @test_logs (:warn, "Some concentration values maybe not a number, try to fix.") (:warn, "Value missing parsed as missing") MetidaNCA.pkimport(missingpk, :Time, :ConcentrationStr)
    @test isequal(MetidaNCA.getobs(pkiw), MetidaNCA.getobs(MetidaNCA.pkimport(missingpk, :Time, :Concentration)))

    # import covariates
    @test MetidaNCA.makecovariate([2])[1] == 2
    @test MetidaNCA.makecovariate([3,3])[1] == 3
    @test MetidaNCA.makecovariate([3,4])[2] == 4

    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; covars = [:Concentration, :Subject, :Formulation], dosetime = MetidaNCA.DoseTime(dose = 100, time = 0))
    sort!(ds, :Subject)
    @test MetidaNCA.value(ds[2].covars.Subject) == 2
    @test MetidaNCA.value(ds[2].covars.Concentration) == [ 0.0
    62.222
   261.177
   234.063
   234.091
   222.881
   213.896
   196.026
   199.634
   196.037
   213.352
   200.088
   196.035
   160.338
   110.28
    85.241]
    @test ds[2].covars.Formulation[1] == "R"
    @test ds[2].covars.Concentration[2] == 62.222
    @test length(ds[2].covars.Formulation) == 1
    @test length(ds[2].covars.Concentration) == 16

    # Drop functions 
    @test_nowarn MetidaNCA.dropnanormissing!(ds[2])   
    @test_nowarn MetidaNCA.dropnanormissing(ds[2])    

    @test_nowarn MetidaNCA.dropnan!(ds[2])   
    @test_nowarn MetidaNCA.dropnan(ds[2])   
    
    @test_nowarn MetidaNCA.dropmissing!(ds[1]) 
    @test_nowarn MetidaNCA.dropmissing(ds[1])  

    # Convert dosing
    newtype = typeof(MetidaNCA.DoseTime(dose = 100.0, time = 0.0, tau = 9))
    newdt   = convert(newtype, MetidaNCA.DoseTime(dose = 100, time = 1, tau = 9))
    @test isa(newdt, newtype)
end

@testset "  #1 Linear trapezoidal, Dose 100, Dosetime 0, no tau      " begin

ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0))
sort!(ds, :Subject)
dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :lint)

    @test MetidaNCA.cmax(MetidaNCA.gettime(ds[1]), MetidaNCA.getobs(ds[1])) == refdict[:Cmax][1]
    @test MetidaNCA.tmax(MetidaNCA.gettime(ds[1]), MetidaNCA.getobs(ds[1])) == refdict[:Tmax][1]
    @test round(MetidaNCA.auc(MetidaNCA.gettime(ds[1]), MetidaNCA.getobs(ds[1])), sigdigits = 8) == refdict[:AUCall][1]

    # Cmax
    @test dsnca[:, :Cmax] == refdict[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict[:Tmax]

    # Cdose
    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict[:Cdose], sigdigits = 6)

    # Tlag
    @test round.(dsnca[:, :Tlag], sigdigits = 6) == round.(refdict[:Tlag], sigdigits = 6)

    # Clast
    @test dsnca[:, :Clast] == refdict[:Clast]

    # AUClast
    @test round.(dsnca[:, :AUClast], sigdigits = 6) == round.(refdict[:AUClast], sigdigits = 6)

    # AUMClast
    @test round.(dsnca[:, :AUMClast], sigdigits = 6) == round.(refdict[:AUMClast], sigdigits = 6)

    # AUCall
    @test round.(dsnca[:, :AUCall], sigdigits = 6) == round.(refdict[:AUCall], sigdigits = 6)

    # Rsq
    @test round.(dsnca[:, :Rsq], digits = 6) == round.(refdict[:Rsq], digits = 6)

    # Adjusted Rsq
    @test round.(dsnca[:, :ARsq], digits = 6) == round.(refdict[:ARsq], digits = 6)

    # NpLZ - Number points for Kel
    @test round.(dsnca[:, :NpLZ], digits = 6) == round.(refdict[:NpLZ], digits = 6)

    # Kel
    @test round.(dsnca[:, :Kel], sigdigits = 6) == round.(refdict[:Kel], sigdigits = 6)

    # HL
    @test round.(dsnca[:, :HL], sigdigits = 5) == round.(refdict[:HL], sigdigits = 5)

    # Clast_pred
    @test round.(dsnca[:, :Clast_pred], sigdigits = 6) == round.(refdict[:Clast_pred], sigdigits = 6)

    # AUCinf
    @test round.(dsnca[:, :AUCinf], sigdigits = 6) == round.(refdict[:AUCinf], sigdigits = 6)

    # AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], sigdigits = 6) == round.(refdict[:AUCinf_pred], sigdigits = 6)

    # AUMCinf 
    @test round.(dsnca[:, :AUMCinf], sigdigits = 5) == round.(refdict[:AUMCinf], sigdigits = 5)

    # AUMCinf_pred
    @test round.(dsnca[:, :AUMCinf_pred], sigdigits = 6) == round.(refdict[:AUMCinf_pred], sigdigits = 6)

    # AUCpct
    @test round.(dsnca[:, :AUCpct], sigdigits = 5) == round.(refdict[:AUCpct], sigdigits = 5)

    # MRTlast
    @test round.(dsnca[:, :MRTlast], digits = 6) == round.(refdict[:MRTlast], digits = 6)

    # MRTinf
    @test round.(dsnca[:, :MRTinf], digits = 5) == round.(refdict[:MRTinf], digits = 5)

    # MRTinf_pred
    @test round.(dsnca[:, :MRTinf_pred], digits = 5) == round.(refdict[:MRTinf_pred], digits = 5)

    # Cllast
    

    # Cl_F
    @test round.(dsnca[:, :Cl_F], sigdigits = 6) == round.(refdict[:Cl_F], sigdigits = 6)

    # Vzlast

    # Vz_F
    @test round.(dsnca[:, :Vz_F], sigdigits = 6) == round.(refdict[:Vz_F], sigdigits = 6)

end

@testset "  #2 Linear up Log down, Dose 100, Dosetime 0.25, tau 9    " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.25, tau = 9))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld)

    # Cmax
    @test dsnca[:, :Cmax] == refdict2[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict2[:Tmax]

    # Cdose
    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict2[:Cdose], sigdigits = 6)

    # Tlag
    #=
    @test round.(dsnca[:, :Tlag], sigdigits = 6) == round.([0
    0
    0
    0
    0.25
    0
    0
    0
    0
    0], sigdigits = 6)
    =#

    # Clast
    @test dsnca[:, :Clast] == refdict2[:Clast]

    # AUClast
    @test round.(dsnca[:, :AUClast], digits = 6) == round.(refdict2[:AUClast], digits = 6)
    # AUMClast / AUMCtau

    @test round.(dsnca[:, :AUMCtau], digits = 6) ==  round.(refdict2[:AUMCtau], digits = 6)

# AUCall
    @test round.(dsnca[:, :AUCall], digits = 6) == round.(refdict2[:AUCall], digits = 6)
# Rsq
    @test round.(dsnca[:, :Rsq], digits = 6) == round.(refdict2[:Rsq], digits = 6)
# Adjusted Rsq
    # LZint
    @test round.(dsnca[:, :LZint], digits = 6) == round.(refdict2[:LZint], digits = 6)
# Kel
    @test round.(dsnca[:, :Kel], digits = 6) == round.(refdict2[:Kel], digits = 6)
# HL
    @test round.(dsnca[:, :HL], digits = 6) == round.(refdict2[:HL], digits = 6)
# Clast_pred
    @test round.(dsnca[:, :Clast_pred], digits = 6) == round.(refdict2[:Clast_pred], digits = 6)
# AUCinf
    @test round.(dsnca[:, :AUCinf], digits = 6) == round.(refdict2[:AUCinf], digits = 6)
# AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], digits = 6) == round.(refdict2[:AUCinf_pred], digits = 6)
# AUMCinf

# AUMCinf_pred
# AUCpct
    @test round.(dsnca[:, :AUCpct], digits = 6) == round.(refdict2[:AUCpct], digits = 6)
# MRTlast

# MRTinf / MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], digits = 6) == round.(refdict2[:MRTtauinf], digits = 6)
# MRTinf_pred
# Cllast
# Cltau_F
    @test round.(dsnca[:, :Cltau_F], digits = 6) == round.(refdict2[:Cltau_F], digits = 6)
# Vzlast
# Vzinf / Vztau
    @test round.(dsnca[:, :Vztau_F], digits = 6) == round.(refdict2[:Vztau_F], digits = 6)
# Vssinf

    # AUCtau
    @test round.(dsnca[:, :AUCtau], digits = 6) == round.(refdict2[:AUCtau], digits = 6)

end


@testset "  #3 Linear trapezoidal, IV, Dose 120, Dosetime 0.0, tau 12" begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 120, time = 0, tau = 12))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :iv, calcm = :lint)


    # Cmax
    @test dsnca[:, :Cmax] == refdict3[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict3[:Tmax]

    # Cdose
    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict3[:Cdose], sigdigits = 6)

    # Tlag
    #@test round.(dsnca[:, :Tlag], sigdigits = 6) == round.(refdict3[:Tlag], sigdigits = 6)

    # Clast
    @test dsnca[:, :Clast] == refdict3[:Clast]

    # AUClast
    @test round.(dsnca[:, :AUClast], sigdigits = 6) == round.(refdict3[:AUClast], sigdigits = 6)
    # AUMClast / AUMCtau

    @test round.(dsnca[:, :AUMCtau], sigdigits = 6) ==  round.(refdict3[:AUMCtau], sigdigits = 6)

# AUCall
    @test round.(dsnca[:, :AUCall], sigdigits = 6) == round.(refdict3[:AUCall], sigdigits = 6)
# Rsq
# Adjusted Rsq
    # LZint
    @test round.(dsnca[:, :LZint], sigdigits = 6) == round.(refdict3[:LZint], sigdigits = 6)
# Kel
    @test round.(dsnca[:, :Kel], sigdigits = 6) == round.(refdict3[:Kel], sigdigits = 6)
# HL
    @test round.(dsnca[:, :HL], sigdigits = 6) == round.(refdict3[:HL], sigdigits = 6)
# Clast_pred
    @test round.(dsnca[:, :Clast_pred], sigdigits = 6) == round.(refdict3[:Clast_pred], sigdigits = 6)
# AUCinf
    @test round.(dsnca[:, :AUCinf], sigdigits = 6) == round.(refdict3[:AUCinf], sigdigits = 6)
# AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], sigdigits = 6) == round.(refdict3[:AUCinf_pred], sigdigits = 6)
# AUMCinf
# AUMCinf_pred
# AUCpct
    @test round.(dsnca[:, :AUCpct], sigdigits = 6) == round.(refdict3[:AUCpct], sigdigits = 6)
# MRTlast

# MRTinf / MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], sigdigits = 6) == round.(refdict3[:MRTtauinf], sigdigits = 6)
# MRTinf_pred
# Cllast
# Clinf / Cltau
    @test round.(dsnca[:, :Cltau], sigdigits = 6) == round.(refdict3[:Cltau], sigdigits = 6)
# Vzlast
# Vz_F 
    @test round.(dsnca[:, :Vztau], sigdigits = 6) == round.(refdict3[:Vztau], sigdigits = 6)


    # AUCtau
    @test round.(dsnca[:, :AUCtau], sigdigits = 6) == round.(refdict3[:AUCtau], sigdigits = 6)

    # AUClast
    # AUMClast / AUMCtau
    @test round.(dsnca[:, :AUMCtau], sigdigits = 6) == round.(refdict3[:AUMCtau], sigdigits = 6)

    # AUCall
    # Rsq
    # Adjusted Rsq
    # Kel
    # HL
    # LZint
    # Clast_pred
    # AUCinf
    # AUCinf_pred
    # AUMCinf
    # AUMCinf_pred
    # AUCpct
    # MRTlast
    # MRTinf / MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], sigdigits = 6) == round.(refdict3[:MRTtauinf], sigdigits = 6)
    # MRTinf_pred
    # Cllast
    # Clinf / Cltau
    # Vzlast
    # Vzinf / Vztau
   
    # Vssinf

    # AUCtau
    # Ctau
    # Cavg
    # Ctaumin
    # Accind
    # Fluc
    # Fluctau
    # Swing
    # Swingtau

end

@testset "  #4 Log trapezoidal ATM, Dose 120, Dosetime 0, tau 12     " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 120, time = 0, tau = 12))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :logt)

    # Cmax
    @test dsnca[:, :Cmax] == refdict4[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict4[:Tmax]

    # Cdose
    @test round.(dsnca[:, :Cdose], sigdigits = 4) == round.(refdict4[:Cdose], sigdigits = 4)

    # Tlag

    # Clast
    @test dsnca[:, :Clast] == refdict4[:Clast]

    # AUClast
    @test round.(dsnca[:, :AUClast], digits = 4) == round.(refdict4[:AUClast], digits = 4)
    # AUMClast / AUMCtau

    @test round.(dsnca[:, :AUMCtau], digits = 3) ==  round.(refdict4[:AUMCtau], digits = 3)

# AUCall
    @test round.(dsnca[:, :AUCall], digits = 4) == round.(refdict4[:AUCall], digits = 4)
# Rsq
    @test round.(dsnca[:, :Rsq], digits = 5) == round.(refdict4[:Rsq], digits = 5)
# Adjusted Rsq
    @test round.(dsnca[:, :ARsq], digits = 5) == round.(refdict4[:ARsq], digits = 5)
    # LZint
    @test round.(dsnca[:, :LZint], digits = 6) == round.(refdict4[:LZint], digits = 6)
# Kel
    @test round.(dsnca[:, :Kel], digits = 6) == round.(refdict4[:Kel], digits = 6)
# HL
    @test round.(dsnca[:, :HL], digits = 3) == round.(refdict4[:HL], digits = 3)
# Clast_pred
    @test round.(dsnca[:, :Clast_pred], digits = 4) == round.(refdict4[:Clast_pred], digits = 4)
# AUCinf
    @test round.(dsnca[:, :AUCinf], digits = 3) == round.(refdict4[:AUCinf], digits = 3)
# AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], digits = 3) == round.(refdict4[:AUCinf_pred], digits = 3)
# AUMCinf
# AUMCinf_pred
# AUCpct
    @test round.(dsnca[:, :AUCpct], digits = 4) == round.(refdict4[:AUCpct], digits = 4)
# MRTlast

# MRTinf / MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], digits = 4) == round.(refdict4[:MRTtauinf], digits = 4)
# MRTinf_pred
# Cllast
# Clinf / Cltau
    @test round.(dsnca[:, :Cltau_F], digits = 6) == round.(refdict4[:Cltau_F], digits = 6)
# Vzlast
# Vzinf / Vztau
    @test round.(dsnca[:, :Vztau_F], digits = 6) == round.(refdict4[:Vztau_F], digits = 6)
# Vssinf

    # AUCtau
    @test round.(dsnca[:, :AUCtau], digits = 4) == round.(refdict4[:AUCtau], digits = 4)
    

end

# This method not supported in PhoenixWinNonlin
@testset "  #5 Linear up Log down ATM, Dose 120, Dosetime 0, tau 12  " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 120, time = 0, tau = 12))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luldt)

    @test MetidaNCA.cmax(MetidaNCA.gettime(ds[1]), MetidaNCA.getobs(ds[1])) == 190.869
    @test MetidaNCA.tmax(MetidaNCA.gettime(ds[1]), MetidaNCA.getobs(ds[1])) == 1
    @test round(MetidaNCA.auc(MetidaNCA.gettime(ds[1]), MetidaNCA.getobs(ds[1]), calcm = :luldt), sigdigits = 8) == round(9573.810558691312, sigdigits = 8)

    # Cmax
    @test dsnca[:, :Cmax] == refdict5[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict5[:Tmax]

    # Cdose
    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict5[:Cdose], sigdigits = 6)

    # Tlag
    @test round.(dsnca[:, :Tlag], sigdigits = 6) == round.([0
    0
    0
    0
    0.5
    0
    0
    0
    0
    0], sigdigits = 6)

    # Clast
    @test dsnca[:, :Clast] == [112.846
    85.241
    67.901
    97.625
    110.778
    69.501
    58.051
    74.437
    93.44
    42.191]

    # AUClast
    @test round.(dsnca[:, :AUClast], sigdigits = 6) == round.(refdict5[:AUClast], sigdigits = 6)

# AUMClast / AUMCtau
# AUCall
# Rsq
# Adjusted Rsq
    # Kel
    @test round.(dsnca[:, :Kel], sigdigits = 6) == round.(refdict5[:Kel], sigdigits = 6)


    # HL
    # LZint
    # Clast_pred
    @test round.(dsnca[:, :Clast_pred], sigdigits = 6) == round.(refdict5[:Clast_pred], sigdigits = 6)
    # AUCinf
    @test round.(dsnca[:, :AUCinf], sigdigits = 6) == round.(refdict5[:AUCinf], sigdigits = 6)

    # AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], sigdigits = 6) == round.(refdict5[:AUCinf_pred], sigdigits = 6)


# AUMCinf
# AUMCinf_pred
# AUCpct
# MRTlast
# MRTinf / MRTtauinf
# MRTinf_pred
# Cllast
# Clinf / Cltau
# Vzlast
# Vzinf / Vztau
# Vssinf

# AUCtau
# Ctau
# Cavg
# Ctaumin
# Accind
# Fluc
# Fluctau
# Swing
# Swingtau

end


@testset "  #6 Linear up Log down, Dose 120, Dosetime 0, tau 12      " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 120, time = 0, tau = 12))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld)
    # Cmax
    @test dsnca[:, :Cmax] == refdict6[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict6[:Tmax]

    # Cdose
    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict6[:Cdose], sigdigits = 6)

    # Tlag
    @test round.(dsnca[:, :Tlag], sigdigits = 6) == round.([0
    0
    0
    0
    0.5
    0
    0
    0
    0
    0], sigdigits = 6)

    # Clast
    @test dsnca[:, :Clast] == [112.846
    85.241
    67.901
    97.625
    110.778
    69.501
    58.051
    74.437
    93.44
    42.191]

    # AUClast
    @test round.(dsnca[:, :AUClast], sigdigits = 6) == round.(refdict6[:AUClast], sigdigits = 6)

    # AUMCtau
    @test round.(dsnca[:, :AUMCtau], sigdigits = 6) == round.([9995.4521
14645.001
6030.6644
10314.429
11475.22
8486.2318
9023.7903
6403.6719
10120.542
8376.0054], sigdigits = 6)

    # AUCall
    @test round.(dsnca[:, :AUCall], sigdigits = 6) == round.([9573.8106
10054.286
5392.4572
9297.0963
9519.1809
6948.9856
6988.7726
7073.0922
8303.3586
5486.8389
], sigdigits = 6)

    # Rsq
    @test round.(dsnca[:, :Rsq], digits = 6) == round.([0.78607696
0.99276359
0.81358898
0.91885869
0.85335995
0.95011904
0.97031231
0.94796904
0.94753789
0.88092269], digits = 6)

    # Adjusted Rsq
    @test round.(dsnca[:, :ARsq], digits = 6) == round.([0.71476928
    0.99035145
    0.77630678
    0.83771737
    0.82891994
    0.92517856
    0.96041642
    0.92195356
    0.92130684
    0.86391165], digits = 6)

    # Kel
    @test round.(dsnca[:, :Kel], sigdigits = 6) == round.(refdict6[:Kel], sigdigits = 6)

    # HL
    @test round.(dsnca[:, :HL], sigdigits = 5) == round.([204.78571
    49.137367
    210.59148
    90.073577
    101.73401
    90.10945
    55.634451
    77.619371
    122.77077
    40.323315], sigdigits = 5)

    # Clast_pred
    @test round.(dsnca[:, :Clast_pred], sigdigits = 6) == round.(refdict6[:Clast_pred], sigdigits = 6)

    # AUCinf
    @test round.(dsnca[:, :AUCinf], sigdigits = 6) == round.(refdict6[:AUCinf], sigdigits = 6)

    # AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], sigdigits = 6) == round.(refdict6[:AUCinf_pred], sigdigits = 6)

    # AUMCinf

    # AUMCinf_pred

    # AUCpct
    @test round.(dsnca[:, :AUCpct], sigdigits = 5) == round.([77.690398
37.539537
79.277386
57.708442
63.072742
56.525766
40.001017
54.096548
66.59082
30.907274], sigdigits = 5)

    # MRTlast
    #=
    @test round.(dsnca[:, :MRTlast], digits = 6) == round.([34.801023
    29.538786
    34.472406
    33.69408
    32.964438
    32.58076
    31.267574
    33.826053
    33.386807
    27.556657], digits = 6)
=#
    # MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], digits = 4) == round.([302.522490
75.321653
312.895820
148.293830
172.561490
130.198390
91.786365
163.779880
176.558310
68.172066], digits = 4 )

    # MRTinf_pred

    # Cllast

    # Cltau
    @test round.(dsnca[:, :Cltau_F], sigdigits = 6) == round.([0.071896833
0.050424060
0.122488280
0.070172356
0.069035042
0.085192949
0.083697775
0.110260280
0.073377834
0.092799594], sigdigits = 6)

    # Vzlast

    # Vztau
    @test round.(dsnca[:, :Vztau_F], sigdigits = 6) == round.([21.241439
3.574574
37.214301
9.118807
10.132353
11.075122
6.717880
12.347065
12.996739
5.398547], sigdigits = 6)

    # Vssinf
end



@testset "  #7 Linear trapezoidal, Dose 100, Dosetime 2.0, tau 10    " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 2.0, tau = 10))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :lint)

    # Cmax
    @test dsnca[:, :Cmax] == refdict7[:Cmax]

    # Tmax
    @test dsnca[:, :Tmax] == refdict7[:Tmax]

    # Cdose 
    # From Metida
    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict7[:Cdose], sigdigits = 6)
    # Tlag
    # Clast
    # AUClast

    @test round.(dsnca[:, :AUClast], sigdigits = 5) == round.(refdict7[:AUClast], sigdigits = 5)

    # AUMClast / AUMCtau
    @test round.(dsnca[:, :AUMCtau], digits = 3) == round.([6915.4913
    10105.3000
    4166.2103
    7068.4668
    8032.4660
    5775.6840
    6243.2670
    4442.4953
    6999.9440
    5849.5573], digits = 3)
    # AUCall
    # Rsq
    # Adjusted Rsq
    # Kel
    @test round.(dsnca[:, :Kel], sigdigits = 6) == round.(refdict7[:Kel], sigdigits = 6)
    # HL
    # LZint
    @test round.(dsnca[:, :LZint], sigdigits = 6) == round.([5.0084856
    5.4288976
    4.4406461
    5.166885
    5.1473571
    4.8296758
    5.0107459
    4.9684786
    4.9472594
    4.8963611], sigdigits = 6)
    # Clast_pred
    @test round.(dsnca[:, :Clast_pred], sigdigits = 6) == round.(refdict7[:Clast_pred], sigdigits = 6)
    # AUCinf
    @test round.(dsnca[:, :AUCinf], sigdigits = 6) == round.(refdict7[:AUCinf], sigdigits = 6)
    # AUCinf_pred
    @test round.(dsnca[:, :AUCinf_pred], sigdigits = 6) == round.(refdict7[:AUCinf_pred], sigdigits = 6)
    # AUMCinf
    # AUMCinf_pred
    # AUCpct
    # MRTlast
    # MRTinf / MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], digits = 3) == round.([306.68478
    72.36944
    303.54748
    145.34822
    153.74241
    123.86557
    85.934338
    167.95643
    168.74491
    63.074784], digits = 3)

    # MRTinf_pred
    # Cllast
    # Clinf / Cltau
    # Vzlast
    # Vzinf / Vztau
    # Vssinf

    # AUCtau
    @test round.(dsnca[:, :AUCtau], digits = 3) == round.([1367.7388
    2043.0158
    838.8295
    1444.7985
    1618.6205
    1224.6608
    1265.7013
    880.311
    1417.942
    1167.911], digits = 3)
    # Ctau
    @test round.(dsnca[:, :Ctau], sigdigits = 6) == round.([144.964
    196.035
    76.027
    132.257
    154.066
    113.751
    123.37
    134.133
    135.58
    106.476], sigdigits = 6)
    # Cavg
    @test round.(dsnca[:, :Cavg], digits = 3) == round.([136.77388
    204.30158
    83.88295
    144.47985
    161.86205
    122.46608
    126.57013
    88.0311
    141.7942
    116.7911], digits = 3)
    # Ctaumin
    @test round.(dsnca[:, :Ctaumin], sigdigits = 6) == round.([121.239
    196.026
    69.985
    128.398
    151.452
    102.16
    105.513
    22.724
    105.438
    106.476], sigdigits = 6)
    # Accind
    @test round.(dsnca[:, :Accind], digits = 3) == round.([30.047153
    7.600775
    30.884671
    13.501282
    15.182793
    13.506455
    8.5367345
    11.705549
    18.216783
    6.3317425], digits = 3)
    # Fluc
    @test round.(dsnca[:, :Fluc], sigdigits = 6) == round.([21.652527
    18.631770
    36.906189
    25.456145
    11.047679
    42.859216
    37.719011
    131.320640
    43.661165
    16.273500], sigdigits = 6)

    # Swing
    @test round.(dsnca[:, :Swing], sigdigits = 6) == round.([0.24426958
    0.19418342
    0.44235193
    0.28644527
    0.11807041
    0.51378230
    0.45246557
    5.08726460
    0.58716023
    0.17850032], sigdigits = 6)

end

@testset "  #8 Linear trapezoidal, Dose 100, Dosetime 0.0, tau 100   " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.0, tau = 100))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld)

    # Cmax
    @test dsnca[:, :Cmax] == [190.869
    261.177
    105.345
    208.542
    169.334
    154.648
    153.254
    138.327
    167.347
    125.482]

    # Tmax
    @test dsnca[:, :Tmax] == [1
    1
    1.5
    1
    4
    2.5
    2.5
    4
    3
    2]

    # Cdose
    # Tlag
    # Clast
    # AUClast

    @test round.(dsnca[:, :AUClast], digits = 3) == round.([9573.810559
    10054.28648
    5392.457219
    9297.096334
    9519.180874
    6948.985621
    6988.772632
    7073.092214
    8303.358586
    5486.838889], digits = 3)

    # AUMClast / AUMCtau
    @test round.(dsnca[:, :AUMCtau], digits = 3) == round.([599491.4507
    469656.5157
    341841.895
    530699.316
    554228.2569
    381802.405
    343144.4367
    402118.7541
    487552.4608
    233710.5713], digits = 3)
    # AUCall
    # Rsq
    # Adjusted Rsq
    # Kel
    # HL
    # LZint
    @test round.(dsnca[:, :LZint], sigdigits = 6) == round.([5.0084856
    5.4288976
    4.4406461
    5.166885
    5.1473571
    4.8296758
    5.0107459
    4.9684786
    4.9472594
    4.8963611], sigdigits = 6)

    # Clast_pred
    @test round.(dsnca[:, :Clast_pred], digits = 3) == round.([117.30578
    82.53669
    66.931057
    100.76793
    105.29832
    71.939942
    61.172702
    75.604277
    93.761762
    38.810857], digits = 3)
    # AUCinf
    @test round.(dsnca[:, :AUCinf], digits = 3) == round.([42913.4078813004
    16097.0411126277
    26022.0900281352
    21983.3384532182
    25778.1957695968
    15984.1473646863
    11648.1518057779
    15408.6280190766
    24853.5242997128
    7941.2685538530], digits = 3)
    # AUCinf_pred
    # AUMCinf
    # AUMCinf_pred
    # AUCpct
    # MRTlast
    # MRTinf / MRTtauinf
    @test round.(dsnca[:, :MRTtauinf], digits = 3) == round.([286.7298872
    73.32812486
    309.1287691
    131.3893596
    155.1600979
    126.8510359
    79.61736185
    117.5547609
    177.1315649
    60.86551733], digits = 3)

    # MRTinf_pred
    # Cllast
    # Clinf / Cltau
    # Vzlast
    # Vzinf / Vztau
    # Vssinf

    # AUCtau
    @test round.(dsnca[:, :AUCtau], digits = 3) == round.([12646.63632
    11996.6718
    7195.902904
    11794.11692
    12274.83395
    8729.151856
    8395.400098
    8930.999936
    10727.4135
    6389.420453], digits = 3)
    # Ctau
    @test round.(dsnca[:, :Ctau], sigdigits = 6) == round.([106.6989373
    55.60460942
    61.0383917
    81.23535402
    87.01010737
    58.00027625
    43.15724396
    58.8781831
    80.05171762
    23.98401112], sigdigits = 6)
    # Cavg
    @test round.(dsnca[:, :Cavg], digits = 3) == round.([126.4663632
    119.966718
    71.95902904
    117.9411692
    122.7483395
    87.29151856
    83.95400098
    89.30999936
    107.274135
    63.89420453], digits = 3)
    # Ctaumin
    @test round.(dsnca[:, :Ctaumin], sigdigits = 6) == round.([0
    0
    0
    0
    0
    0
    0
    0
    0
    0], sigdigits = 6)
    # Accind
    @test round.(dsnca[:, :Accind], digits = 3) == round.([3.482585727
1.322732351
3.565571971
1.862990767
2.024054788
1.863483514
1.403869629
1.693257481
2.318008606
1.218397838], digits = 3)
    # Fluc
    @test round.(dsnca[:, :Fluc], sigdigits = 6) == round.([150.9247164
217.7078813
146.3958052
176.8186643
137.9521716
177.1626872
182.5452012
154.8841126
155.9993935
196.3902687], sigdigits = 6)

    # Swing

    # Swing tau
    @test round.(dsnca[:, :Swingtau], sigdigits = 6) == round.([0.788855679643705
3.697038657747540
0.725880991766796
1.567133516128610
0.946141719805552
1.666332127921700
2.551060863661350
1.349376164748240
1.090486062900490
4.231902178181850], sigdigits = 6)

end

@testset "  #9 Linear up Log down, Dose 100, Dosetime 0.25, tau 9 IV " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.25, tau = 9))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :iv, calcm = :luld)

    @test round.(dsnca[:, :Cmax], sigdigits = 6) == round.(refdict9[:Cmax], sigdigits = 6)

    @test round.(dsnca[:, :Cdose], sigdigits = 6) == round.(refdict9[:Cdose], sigdigits = 6)

    @test round.(dsnca[:, :Ctau], sigdigits = 6) == round.(refdict9[:Ctau], sigdigits = 6)

    @test round.(dsnca[:, :Ctaumin], sigdigits = 6) == round.(refdict9[:Ctaumin], sigdigits = 6)

end

@testset "  #10 Linear trapezoidal, Dose 120, Dosetime 0, tau 12 IV  " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 120, time = 0.0, tau = 12))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :iv, calcm = :lint)

    @test dsnca[:, :Cmax] == [190.869
    261.177
    105.345
    208.542
    169.334
    154.648
    153.254
    138.327
    167.347
    125.482]

    @test round.(dsnca[:, :Clast], sigdigits = 6) == round.([112.846
    85.241
    67.901
    97.625
    110.778
    69.501
    58.051
    74.437
    93.44
    42.191], sigdigits = 6)

    @test round.(dsnca[:, :Clast_pred], sigdigits = 6) == round.([117.30578
    82.53669
    66.931057
    100.76793
    105.19623
    71.939942
    61.172702
    75.604277
    93.761762
    39.408841], sigdigits = 6)

    @test round.(dsnca[:, :AUClast], sigdigits = 6) == round.([9585.4218
    10112.176
    5396.5498
    9317.8358
    9561.26
    6966.598
    7029.5735
    7110.6745
    8315.0803
    5620.8945], sigdigits = 6)

    @test round.(dsnca[:, :AUCinf], sigdigits = 6) == round.([42925.019
    16154.93
    26026.183
    22004.078
    25714.393
    16001.76
    11688.953
    15446.21
    24865.246
    8171.1624], sigdigits = 6)

    @test round.(dsnca[:, :Ctau], sigdigits = 6) == round.([144.964
    196.035
    76.027
    132.257
    154.066
    113.751
    123.37
    134.133
    135.58
    106.476], sigdigits = 6)

    @test round.(dsnca[:, :HL], sigdigits = 5) == round.([204.78571
    49.137367
    210.59148
    90.073577
    101.0715
    90.10945
    55.634451
    77.619371
    122.77077
    41.897822], sigdigits = 5)



end

@testset "  Linear trapezoidal, Dose 100, Dosetime 0, no tau AUCall  " begin

    dsnca = MetidaNCA.nca(aucallpk, :Time, :Concentration; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0), adm = :ev, calcm = :lint)
    @test dsnca[:AUClast] ≈ 9585.4218
    aucl =  MetidaNCA.linauc(72, 96, 112.846, 0)
    dsnca[:AUClast] + aucl ≈ dsnca[:AUCall]

end


@testset "  Partials                                                 " begin
    io = IOBuffer()
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.25, tau = 9))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, partials = [(0.25, 9.25)])
    v1 = dsnca[:, Symbol("AUC_0.25_9.25")]

    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.25, tau = 9))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld)
    v2 = dsnca[:, :AUCtau]

    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100))
    sort!(ds, :Subject)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, partials = [(0.25, 9.25), [0.25, 9], Pair(1, 3)], verbose = 3, io = io)
    v3 = dsnca[:, Symbol("AUC_0.25_9.25")]

    @test v1 ≈ v2 atol=1E-6
    @test v3 ≈ [1264.305068205526
    1827.9316525749111
    751.5337978798051
    1333.204619921286
    1310.904516109241
    1110.6227262325967
    1078.119979444785
    772.3366199961695
    1213.5372385701808
    969.4541441511578] atol=1E-6

    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.0, tau = 100))
    sort!(ds, :Subject)

    @test_throws ErrorException dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, partials = [(0.25, 100)], prtext = :err)

    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, partials = [(0, 100)], prtext = :last)
    @test dsnca[:, :AUClast] ≈ dsnca[:, :AUC_0_100] atol=1E-6

    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, partials = [(0, 100)], prtext = :extr)
    @test dsnca[:, :AUCtau] ≈ dsnca[:, :AUC_0_100] atol=1E-6

    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, partials = [(0, 72)], prtext = :last)
    @test dsnca[:, :AUCall] ≈ dsnca[:, :AUC_0_72] atol=1E-6

    @testset "Extrapolation uses the regression time origin              " begin
        function audit_centered_log_slope(time, obs)
            x = Float64.(time)
            y = log.(Float64.(obs))
            xm = sum(x) / length(x)
            ym = sum(y) / length(y)
            slope = sum((x .- xm) .* (y .- ym)) / sum((x .- xm) .^ 2)
            return slope, ym - slope * xm
        end

        time = [2.0, 3, 4, 8, 12]
        obs = 100 .* exp.(-0.2 .* time)
        subject = MetidaNCA.pkimport(time, obs; dosetime = MetidaNCA.DoseTime(dose = 100, time = 2),
            elimrange = MetidaNCA.ElimRange(3.0, 12.0, Float64[]), warn = false)
        result = MetidaNCA.nca!(subject; calcm = :lint, partials = [(8.0, 23.0)], prtext = :extr, warn = false)
        slope, intercept = audit_centered_log_slope(time[2:end], obs[2:end])
        predicted = exp(intercept + slope * 23.0)
        expected = (time[5] - time[4]) * (obs[4] + obs[5]) / 2
        expected += (23.0 - 12.0) * (obs[end] + predicted) / 2
        @test slope ≈ -0.2 rtol = 1e-12
        @test expected ≈ 113.94627822553889 rtol = 1e-12
        @test result[Symbol("AUC_8.0_23.0")] ≈ expected rtol = 1e-12

        zero_subject = MetidaNCA.pkimport(time .- 2, obs; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0),
            elimrange = MetidaNCA.ElimRange(1.0, 10.0, Float64[]), warn = false)
        zero_result = MetidaNCA.nca!(zero_subject; calcm = :lint, partials = [(6.0, 21.0)], prtext = :extr, warn = false)
        @test zero_result[Symbol("AUC_6.0_21.0")] ≈ expected rtol = 1e-12
    end

    @testset "Start after the last observation                           " begin
        subject = MetidaNCA.pkimport([0.0, 1, 2, 4, 8, 12], [0.0, 10, 8, 4, 2, 1]; warn = false)
        @test_throws "Start time can't be greater than last time point (12.0)!" MetidaNCA.nca!(subject;
            partials = [(22.0, 23.0)], prtext = :extr, warn = false)
    end

    @testset "Same-segment partial window                                " begin
        t = [0.0, 1, 2, 3, 4]
        c = [0.0, 10, 8, 4, 2]
        inner = MetidaNCA.nca(t, c; partials = [(1.2, 1.8)], warn = false).result
        @test inner[Symbol("AUC_1.2_1.8")] ≈ 5.4 rtol = 1e-12

        constant = MetidaNCA.nca(t, [0.0, 10, 10, 10, 10]; partials = [(1.2, 1.8)], warn = false).result
        @test constant[Symbol("AUC_1.2_1.8")] ≈ 6.0 rtol = 1e-12

        inner_log = MetidaNCA.nca(t, c; partials = [(2.2, 2.8)], calcm = :luld, warn = false).result
        @test inner_log[Symbol("AUC_2.2_2.8")] ≈ 8 * (2^(-0.2) - 2^(-0.8)) / log(2) rtol = 1e-12
    end

    @testset "Partial AUC grid against independent reference            " begin
        y = [0.0, 10, 8, 4, 2]
        pk(x = y; t = collect(0.0:length(x) - 1), kw...) =
            MetidaNCA.nca(copy(t), copy(x); warn = false, kw...).result
        p(a, d, x = y; kw...) = pk(x; partials = [(a, d)], kw...)[Symbol("AUC_$(a)_$(d)")]

        function area(t, c, a, d, method)
            peak = argmax(c)
            total = 0.0
            for i in 1:length(t) - 1
                left = max(a, t[i]); right = min(d, t[i + 1])
                left < right || continue
                x, z = c[i], c[i + 1]; width = t[i + 1] - t[i]
                exponential = min(x, z) > 0 && x != z &&
                    ((method == :logt && i >= peak) || (method == :luld && z < x) ||
                     (method == :luldt && z < x && i >= peak))
                if exponential
                    k = log(z / x) / width
                    total += x * exp(k * (left - t[i])) * expm1(k * (right - left)) / k
                else
                    total += (right - left) * (x + (z - x) * ((left + right) / 2 - t[i]) / width)
                end
            end
            total
        end

        for (label, t, c) in (("regular", collect(0.0:4.0), y),
                ("irregular", [0.0, 0.5, 2.0, 3.0, 5.5], [0.0, 12.0, 6.0, 9.0, 3.0]))
            cuts = [t[i] + j * (t[i + 1] - t[i]) / 4 for i in 1:4 for j in 0:3]
            push!(cuts, last(t))
            windows = [(a, d) for a in cuts for d in cuts if a < d]
            for method in (:lint, :logt, :luld, :luldt), (a, d) in windows
                @test p(a, d, c; t = t, calcm = method) ≈ area(t, c, a, d, method) rtol = 1e-10 atol = 1e-12
            end
        end

        # Named regressions subsumed by the grid above.
        @test p(1.5, 2.5) ≈ 7.75 rtol = 1e-12
        @test p(1, 2; calcm = :logt) ≈ 2 / log(1.25) rtol = 1e-12
        @test p(1, 1.5; calcm = :logt) ≈ (10 - sqrt(80)) / log(1.25) rtol = 1e-12
        @test p(1, 1.5; calcm = :logt) + p(1.5, 2; calcm = :logt) ≈ 2 / log(1.25) rtol = 1e-12
    end
end

@testset "  Measured zero vs zeroed negative                         " begin
    lr = MetidaNCA.LimitRule(; lloq = 1.0, btmax = 0.0, atmax = 0.5,
        replace_blq = true, drop_missing = true)
    t = [0.0, 1, 2, 3, 4, 5]

    # A measured zero is a numeric BLQ below LLOQ and is replaced by atmax.
    measured = MetidaNCA.nca(t, [0.0, 10, 8, 4, 2, 0.0]; limitrule = lr, warn = false).result
    @test measured[:AUCall] ≈ 24.25

    # A negative zeroed by the negative policy is not reclassified as BLQ.
    zeroed = MetidaNCA.nca(t, [0.0, 10, 8, 4, 2, -2.0]; negative = :zero, limitrule = lr, warn = false).result
    @test zeroed[:AUCall] ≈ 24.0
end

@testset "  BLQ, missing and negative reference values               " begin
    y = [0.0, 10, 8, 4, 2]
    b = [y; NaN; NaN]
    pk(x; t = collect(0.0:length(x) - 1), kw...) =
        MetidaNCA.nca(copy(t), copy(x); warn = false, kw...).result
    p(a, d, x = y; kw...) = pk(x; partials = [(a, d)], kw...)[Symbol("AUC_$(a)_$(d)")]
    lr = MetidaNCA.LimitRule(; lloq = 1.0, btmax = 0.0, atmax = 0.5,
        replace_blq = true, drop_missing = true)

    # BLQ markers (NaN) become zero under the default rule.
    @test pk(b)[:AUCall] ≈ 24.0
    @test pk(b)[:NpLZ] == 3

    # Missing values are removed; BLQ markers are not missing.
    @test pk([0.0, 10, missing, 4, 2])[:AUCall] ≈ 22.0
    @test pk([0.0, 10, NaN, 4, 2])[:AUCall] ≈ 15.0
    @test pk([y; missing])[:Obsnum] == 5
    @test pk([0.0, 10, missing, 4, 2]; t = [0.0, 1.0, 2.0, 3.0, 4.0])[:Obsnum] == 4

    # String BLQ labels map to NaN; unmapped labels become missing.
    @test pk(["0", "10", "BLQ", "4", "2"]; blq = "BLQ")[:AUCall] ≈ 15.0
    @test pk(["0", "10", "BLQ", "4", "2"])[:AUCall] ≈ 22.0

    # Negative concentration policies.
    @test pk([y; -2.0; -4.0]; negative = :keep)[:AUCall] ≈ 20.0
    @test pk([y; -2.0]; negative = :keep)[:Kel] ≈ log(2)
    @test_throws ArgumentError pk([y; -2.0])
    @test pk([y; -2.0]; negative = :drop)[:Obsnum] == 5
    @test pk([y; -2.0]; negative = :warn)[:AUCall] ≈ 23.0
    @test p(4, 5, [y; -2.0]; negative = :keep) ≈ 0.0 atol = 1e-12
    @test p(5, 6, [y; -2.0; -4.0]; negative = :keep) ≈ -3.0 atol = 1e-12

    # Numeric BLQ classification at a custom positive LLOQ.
    @test pk([y; 0.5]; limitrule = lr)[:Tlast] == 4
    @test pk([y; 1.0]; limitrule = lr)[:Tlast] == 5
    @test p(0, 8, b; prtext = :extr, blqextr = :zero, limitrule = lr) ≈ 24.25

    # Trailing zero and custom Kel with a trailing BLQ.
    @test pk([0.0, 10, 8, 4, 2, 0.0])[:Tlast] == 4
    @test pk([y; NaN]; limitrule = lr)[:NpLZ] == 3

    # A fully removed BLQ profile returns an empty result instead of erroring.
    no_blq = MetidaNCA.LimitRule(; lloq = 0.0, btmax = 0.0, atmax = 0.0,
        replace_blq = false, drop_missing = true)
    @test pk([NaN, NaN]; limitrule = no_blq)[:Obsnum] == 0
end

@testset "  Input and boundary validation regressions                " begin
    y = [0.0, 10, 8, 4, 2]
    b = [y; NaN; NaN]
    pk(x; t = collect(0.0:length(x) - 1), kw...) =
        MetidaNCA.nca(copy(t), copy(x); warn = false, kw...).result
    p(a, d, x = y; kw...) = pk(x; partials = [(a, d)], kw...)[Symbol("AUC_$(a)_$(d)")]

    @test_throws ArgumentError pk([y; Inf])
    @test_throws ArgumentError pk(y; t = [0.0, 1, 2, 3, Inf])
    @test_throws ErrorException pk(y; t = [0.0, 1, 2, 3, 3])

    @test isnan(p(0, 8, b; prtext = :nan))
    @test p(0, 8, b; prtext = :last) ≈ 24.0
    @test_throws ErrorException p(0, 8, b)
    @test_throws ErrorException p(7, 8, b; prtext = :nan)
    @test p(6, 8, b; prtext = :last) ≈ 0.0 atol = 1e-12

    for (a, d) in ((-1, 2), (2, 2), (2, 1))
        @test_throws ErrorException p(a, d)
    end

    @test_throws ArgumentError p(0, Inf; prtext = :pred)
    @test_throws ArgumentError p(0, NaN; prtext = :last)
end

@testset "  Result options record resolved settings                     " begin
    y = [0.0, 10, 8, 4, 2]
    t = collect(0.0:4.0)
    subj = MetidaNCA.pkimport(t, y)
    MetidaNCA.setdosetime!(subj, [MetidaNCA.DoseTime(time = 0.0, dose = 10.0),
                                  MetidaNCA.DoseTime(time = 0.0, dose = 20.0)])
    r1 = MetidaNCA.nca!(subj; usedose = 1, warn = false)
    @test r1.options[:usedose] == 1
    r0 = MetidaNCA.nca!(subj; warn = false)
    @test r0.options[:usedose] == length(MetidaNCA.getdosetime(subj))

    partials = [(0.0, 2.0)]
    rp = MetidaNCA.nca(t, y; partials = partials, warn = false)
    @test rp.options[:partials] == [(0.0, 2.0)]
    partials[1] = (0.0, 3.0)
    @test rp.options[:partials] == [(0.0, 2.0)]
end

@testset "  Partial AUC extrapolation policies                       " begin
    time = collect(0.0:7.0)
    conc = [NaN, 10.0, NaN, 8.0, 4.0, 2.0, NaN, NaN]
    rule = MetidaNCA.LimitRule(lloq = 1.0, btmax = 0.0, atmax = 0.0,
        replace_blq = true, drop_missing = true)
    subject = MetidaNCA.pkimport(time, conc; warn = false)

    @testset "Analytical terminal BLQ windows" begin
        windows = [(0, 8)]
        nan_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :nan, warn = false)
        @test isnan(nan_result[:AUC_0_8])
        @test nan_result.options[:partials] == windows
        @test nan_result.options[:prtext] == :nan
        @test nan_result.options[:blqextr] == :ignore

        last_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :last, blqextr = :zero, warn = false)
        @test last_result[:AUC_0_8] == 24.0

        ignore_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :extr, blqextr = :ignore, warn = false)
        @test ignore_result[:Clast_pred] ≈ 2.0
        @test exp(ignore_result[:LZint] + ignore_result[:LZ] * 8) ≈ 0.25
        @test ignore_result[:AUC_0_8] ≈ 26.375

        zero_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :extr, blqextr = :zero, warn = false)
        @test zero_result[:AUC_0_8] == 24.0

        keep_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :extr, blqextr = :keep, warn = false)
        @test keep_result[:AUC_0_8] ≈ 24.125

        pred_expected = 23 + 1.75 / log(2)
        for blqextr in (:ignore, :zero, :keep)
            pred_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
                prtext = :pred, blqextr = blqextr, warn = false)
            @test pred_result[:AUC_0_8] ≈ pred_expected
        end
    end

    @testset "Window start inside the terminal tail" begin
        windows = [(5.5, 8)]
        zero_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :extr, blqextr = :zero, warn = false)
        @test zero_result[Symbol("AUC_5.5_8")] == 0.25

        keep_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :extr, blqextr = :keep, warn = false)
        @test keep_result[Symbol("AUC_5.5_8")] ≈ 0.375

        cstart = 2 * exp(-log(2) * 0.5)
        cend = 0.25
        ignore_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :extr, blqextr = :ignore, warn = false)
        @test ignore_result[Symbol("AUC_5.5_8")] ≈ 2.5 * (cstart + cend) / 2

        pred_result = MetidaNCA.nca!(subject; limitrule = rule, partials = windows,
            prtext = :pred, warn = false)
        @test pred_result[Symbol("AUC_5.5_8")] ≈ (cstart - cend) / log(2)
    end

    @testset "Independent windows and observed intervals" begin
        result = MetidaNCA.nca!(subject; limitrule = rule,
            partials = [(0, 5), (0, 8), (4, 5)], prtext = :nan, blqextr = :zero, warn = false)
        @test result[:AUC_0_5] == 23.0
        @test isnan(result[:AUC_0_8])
        @test result[:AUC_4_5] == 3.0
        for prtext in (:last, :extr, :pred), blqextr in (:ignore, :zero, :keep)
            observed = MetidaNCA.nca!(subject; limitrule = rule,
                partials = [(0, 5), (4, 5)], prtext = prtext, blqextr = blqextr, warn = false)
            @test observed[:AUC_0_5] == 23.0
            @test observed[:AUC_4_5] == 3.0
        end
    end

    @testset "No terminal BLQ run" begin
        no_blq_subject = MetidaNCA.pkimport(time[1:6], conc[1:6]; warn = false)
        for blqextr in (:ignore, :zero, :keep)
            result = MetidaNCA.nca!(no_blq_subject; limitrule = rule,
                partials = [(0, 6)], prtext = :extr, blqextr = blqextr, warn = false)
            @test result[:AUC_0_6] ≈ 24.5
        end
        pred_result = MetidaNCA.nca!(no_blq_subject; limitrule = rule,
            partials = [(0, 6)], prtext = :pred, warn = false)
        @test pred_result[:AUC_0_6] ≈ 23 + 1 / log(2)
    end

    @testset "Partial AUC additivity at the terminal-BLQ boundary" begin
        btime = [0.0, 1, 2, 3, 4, 5, 6]
        bconc = [0.0, 10, 8, 4, 2, NaN, NaN]
        pauc(a, d; kw...) = MetidaNCA.nca(copy(btime), copy(bconc); warn = false,
            partials = [(a, d)], kw...).result[Symbol("AUC_$(a)_$(d)")]

        pred_split = pauc(0, 8; prtext = :pred) - pauc(0, 6; prtext = :pred) -
            pauc(6, 8; prtext = :pred)
        @test pred_split ≈ 0.0 atol = 1e-12

        q(a, d) = pauc(a, d; prtext = :extr, blqextr = :ignore)
        @test q(0, 8) - q(0, 6) - q(6, 8) ≈ 21 / 8
    end

    @testset "Partial AUC :extr linear-tail documented behavior" begin
        btime = [0.0, 1, 2, 3, 4, 5, 6]
        bconc = [0.0, 10, 8, 4, 2, NaN, NaN]
        pauc(a, d; kw...) = MetidaNCA.nca(copy(btime), copy(bconc); warn = false,
            partials = [(a, d)], kw...).result[Symbol("AUC_$(a)_$(d)")]

        # :extr/:keep starts its linear chord from a zero BLQ value.
        keep8 = pauc(0, 8; prtext = :extr, blqextr = :keep)
        keep12 = pauc(0, 12; prtext = :extr, blqextr = :keep)
        @test keep12 < keep8

        # :extr/:ignore linear chord diverges from the exponential tail on long windows.
        @test pauc(0, 100; prtext = :extr) ≈ 23 + 96 * (1 + 2.0^-96)
        @test pauc(0, 100; prtext = :pred) ≈ 23 + 2 * (1 - 2.0^-96) / log(2)
    end

    @testset "Missing terminal regression" begin
        short_subject = MetidaNCA.pkimport([0.0, 1.0, 2.0], [1.0, NaN, NaN]; warn = false)
        for (prtext, blqextr) in ((:extr, :ignore), (:extr, :keep), (:pred, :ignore))
            result = MetidaNCA.nca!(short_subject; limitrule = rule,
                partials = [(0, 3)], prtext = prtext, blqextr = blqextr, warn = false)
            @test isnan(result[:AUC_0_3])
        end
        zero_result = MetidaNCA.nca!(short_subject; limitrule = rule,
            partials = [(0, 3)], prtext = :extr, blqextr = :zero, warn = false)
        @test zero_result[:AUC_0_3] == 0.5

        all_blq = MetidaNCA.pkimport([0.0, 1.0, 2.0], [NaN, NaN, NaN]; warn = false)
        zero_result = MetidaNCA.nca!(all_blq; limitrule = rule,
            partials = [(0, 3)], prtext = :extr, blqextr = :zero, warn = false)
        @test zero_result[:AUC_0_3] == 0.0
        for (prtext, blqextr) in ((:extr, :ignore), (:extr, :keep), (:pred, :ignore))
            result = MetidaNCA.nca!(all_blq; limitrule = rule,
                partials = [(0, 3)], prtext = prtext, blqextr = blqextr, warn = false)
            @test isnan(result[:AUC_0_3])
        end
    end

    @testset "BLQ identity and terminal suffix" begin
        positive_rule = MetidaNCA.LimitRule(lloq = 1.0, btmax = 0.0, atmax = 3.0,
            replace_blq = true, drop_missing = true)
        positive_result = MetidaNCA.nca!(subject; limitrule = positive_rule,
            partials = [(0, 8)], prtext = :extr, blqextr = :zero, warn = false)
        @test positive_result[:AUC_0_8] == 28.5

        zero_time = collect(0.0:6.0)
        zero_conc = [0.0, 8.0, 4.0, 2.0, 0.0, NaN, NaN]
        zero_subject = MetidaNCA.pkimport(zero_time, zero_conc; warn = false)
        nan_positive_rule = MetidaNCA.LimitRule(lloq = 0.0, btmax = 0.0, atmax = 3.0,
            replace_blq = true, drop_missing = true)
        suffix_result = MetidaNCA.nca!(zero_subject; limitrule = nan_positive_rule,
            partials = [(4.5, 8)], prtext = :extr, blqextr = :zero, warn = false)
        @test suffix_result[Symbol("AUC_4.5_8")] == 1.125

        zero_rule = MetidaNCA.LimitRule(lloq = 0.0, btmax = 0.0, atmax = 0.0,
            replace_blq = true, drop_missing = true)
        for (blqextr, expected) in ((:ignore, 18.15625), (:zero, 14.0), (:keep, 14.0625))
            result = MetidaNCA.nca!(zero_subject; limitrule = zero_rule, adm = :iv, calcm = :lint,
                partials = [(0, 8)], prtext = :extr, blqextr = blqextr, warn = false)
            @test result[:AUC_0_8] ≈ expected
        end
        for blqextr in (:ignore, :zero, :keep)
            result = MetidaNCA.nca!(zero_subject; limitrule = zero_rule, adm = :iv, calcm = :lint,
                partials = [(0, 8)], prtext = :pred, blqextr = blqextr, warn = false)
            @test result[:AUC_0_8] ≈ 13 + 1.9375 / log(2)
        end
    end

    @testset "Time origin, missing, Unitful and forwarding" begin
        shifted = MetidaNCA.nca(time .+ 100, conc; limitrule = rule,
            dosetime = MetidaNCA.DoseTime(time = 100.0), partials = [(100, 108)],
            prtext = :pred, warn = false)
        @test shifted[:AUC_100_108] ≈ 23 + 1.75 / log(2)

        missing_conc = Union{Missing, Float64}[conc; missing]
        missing_result = MetidaNCA.nca([time; 8.0], missing_conc; limitrule = rule,
            partials = [(0, 8)], prtext = :extr, blqextr = :ignore, warn = false)
        @test missing_result[:AUC_0_8] ≈ 26.375

        unit_rule = MetidaNCA.LimitRule(lloq = 1.0u"mg/L", btmax = 0.0u"mg/L",
            atmax = 0.0u"mg/L", replace_blq = true, drop_missing = true)
        unit_windows = [(0.0u"hr", 8.0u"hr")]
        unit_key = Symbol("AUC_0.0 hr_8.0 hr")
        unit_pred = MetidaNCA.nca(time .* u"hr", conc .* u"mg/L"; limitrule = unit_rule,
            dosetime = MetidaNCA.DoseTime(time = 0.0u"hr"), partials = unit_windows,
            prtext = :pred, warn = false)
        @test unit_pred[unit_key] ≈ (23 + 1.75 / log(2)) * u"mg*hr/L"
        unit_nan = MetidaNCA.nca(time .* u"hr", conc .* u"mg/L"; limitrule = unit_rule,
            dosetime = MetidaNCA.DoseTime(time = 0.0u"hr"), partials = unit_windows,
            prtext = :nan, warn = false)
        @test isnan(unit_nan[unit_key])
        @test unit(unit_nan[unit_key]) == u"mg*hr/L"

        dataset_result = MetidaNCA.nca!(MetidaNCA.DataSet([subject]); limitrule = rule,
            partials = [(0, 8)], prtext = :pred, blqextr = :keep, warn = false)
        @test dataset_result[1][:AUC_0_8] ≈ 23 + 1.75 / log(2)
        @test dataset_result[1].options[:prtext] == :pred
        @test dataset_result[1].options[:blqextr] == :keep
    end

    @testset "Validation" begin
        @test_throws ArgumentError MetidaNCA.nca!(subject; prtext = :invalid, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(subject; blqextr = :invalid, warn = false)
        @test_throws ErrorException MetidaNCA.nca!(subject; limitrule = rule,
            partials = [(9, 10)], prtext = :nan, warn = false)
    end

    @testset "Terminal BLQ mode reference values                       " begin
        y = [0.0, 10, 8, 4, 2]
        b = [y; NaN; NaN]
        pk(x; t = collect(0.0:length(x) - 1), kw...) =
            MetidaNCA.nca(copy(t), copy(x); warn = false, kw...).result
        p(a, d, x = y; kw...) = pk(x; partials = [(a, d)], kw...)[Symbol("AUC_$(a)_$(d)")]

        for (mode, v) in ((:ignore, 27.25), (:keep, 24.125), (:zero, 24.0))
            @test p(0, 8, b; prtext = :extr, blqextr = mode) ≈ v rtol = 1e-12
        end
        @test p(0, 8, b; prtext = :pred) ≈ 23 + 1.875 / log(2) rtol = 1e-12
        @test p(0, 12, b; prtext = :extr, blqextr = :keep) ≈ 24.0234375 rtol = 1e-12

        qk(a, d) = p(a, d, b; prtext = :extr, blqextr = :keep)
        @test qk(0, 8) - qk(0, 6) - qk(6, 8) ≈ 0.0 atol = 1e-12
        qz(a, d) = p(a, d, b; prtext = :extr, blqextr = :zero)
        @test qz(0, 8) - qz(0, 6) - qz(6, 8) ≈ 0.0 atol = 1e-12

        @test p(0, 8, b; prtext = :extr, blqextr = :ignore, calcm = :luld) ≈
            5 + 2 / log(1.25) + 6 / log(2) + 1.875 / log(2) rtol = 1e-12

        @test p(0, 5, [0.0, 4.0, NaN]; prtext = :extr, blqextr = :zero) ≈ 4.0
        @test isnan(p(0, 5, [0.0, 4.0, NaN]; prtext = :pred))
        @test isnan(p(0, 5, [0.0, 4.0, NaN]; prtext = :extr))

        for mode in (:ignore, :zero)
            qm(a, d) = p(a, d, b; prtext = :extr, blqextr = mode)
            @test qm(0, 12) >= qm(0, 8)
        end
    end
end

@testset "  set-get*! tests                                          " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
    sort!(ds, :Subject)
    #=
    @testset "  #1 setkelauto!                                            " begin
        ka = MetidaNCA.setkelauto!(ds[1], false)
        @test MetidaNCA.getkelauto(ka) == true

        dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luldt)
    end
    =#
    @testset "  setdosetime!                                             " begin
        dt = MetidaNCA.DoseTime(dose = 110, time = 2.1, tau = 10)
        MetidaNCA.setdosetime!(ds[1], dt)
        dts = MetidaNCA.getdosetime(ds[1])
        @test dts[1].dose == 110
        @test dts[1].time == 2.1
        @test dts[1].tau == 10
        dt2 = MetidaNCA.DoseTime(dose = 100, time = 2.2, tau = 9)
        MetidaNCA.setdosetime!(ds, dt2, 4)
        MetidaNCA.setdosetime!(ds, dt2, [1,2,3])
        MetidaNCA.setdosetime!(ds, dt2, Dict(:Formulation => "R"))
        MetidaNCA.setdosetime!(ds, dt2)

        dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luldt)
    end
    @testset "  #2 setkelauto!                                            " begin
        kr =  MetidaNCA.ElimRange(kelstart = 4, kelend = 12)
        MetidaNCA.setkelrange!(ds, kr; kelauto = true)
        MetidaNCA.setkelauto!(ds, false, 4)
        MetidaNCA.setkelauto!(ds, false, [1,2,3])
        MetidaNCA.setkelauto!(ds, false, Dict(:Formulation => "R"))
        MetidaNCA.setkelauto!(ds, false)
        dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luldt)
        @test MetidaNCA.getkelauto(ds[1]) == false
    end
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
    sort!(ds, :Subject)
    @testset "  setkelrange!                                             " begin
        dsnca1 = deepcopy(MetidaNCA.nca!(ds[1], adm = :ev, calcm = :luldt))
        kr =  MetidaNCA.ElimRange(kelstart = 10, kelend = 72)
        MetidaNCA.setkelrange!(ds[1], kr)
        dsnca2 = deepcopy(MetidaNCA.nca!(ds[1], adm = :ev, calcm = :luldt))
        @test dsnca1.keldata.ar[3] ≈ 0.7147692761075757
        @test dsnca1.keldata.ar[3] ≈ dsnca2.keldata.ar[1]
        @test dsnca1.keldata.a[3] ≈ dsnca2.keldata.a[1]
        @test dsnca1.keldata.b[3] ≈ dsnca2.keldata.b[1]

        kr =  MetidaNCA.ElimRange(kelstart = 10, kelend = 72, kelexcl = [2, 2.5])
        MetidaNCA.setkelrange!(ds[1], kr)
        dsnca3 = deepcopy(MetidaNCA.nca!(ds[1], adm = :ev, calcm = :luldt))
        @test dsnca1.keldata.ar[3] ≈ dsnca3.keldata.ar[1]
        @test dsnca1.keldata.a[3] ≈ dsnca3.keldata.a[1]
        @test dsnca1.keldata.b[3] ≈ dsnca3.keldata.b[1]

        kr =  MetidaNCA.ElimRange(kelexcl = [2, 2.5])
        MetidaNCA.setkelrange!(ds[1], kr; kelauto = true)
        dsnca4 = deepcopy(MetidaNCA.nca!(ds[1], adm = :ev, calcm = :luldt))
        @test dsnca1.keldata.ar[3] ≈ dsnca4.keldata.ar[3]
        @test dsnca1.keldata.a[3] ≈ dsnca4.keldata.a[3]
        @test dsnca1.keldata.b[3] ≈ dsnca4.keldata.b[3]

        kr =  MetidaNCA.ElimRange(kelstart = 1.5, kelend = 10.0, kelexcl = [2, 2.5])
        MetidaNCA.setkelrange!(ds[1], kr)
        krs = MetidaNCA.getkelrange(ds[1])
        @test krs.kelstart == 1.5
        @test krs.kelend == 10
        @test krs.kelexcl == [2, 2.5]
        kr2 =  MetidaNCA.ElimRange(kelstart = 1.0, kelend = 10.0, kelexcl = [3.0])
        MetidaNCA.setkelrange!(ds, kr2, 1)
        MetidaNCA.setkelrange!(ds, kr2, [1,2,3])
        MetidaNCA.setkelrange!(ds, kr2, Dict(:Formulation => "R"))
        MetidaNCA.setkelrange!(ds, kr2)

        dsnca = MetidaNCA.nca!(ds[5], adm = :ev, calcm = :luldt)
    end
end
@testset "  applylimitrule!                                          " begin

    lr = MetidaNCA.LimitRule(;lloq = 0.5, btmax = 0.5, atmax = NaN, replace_blq = true, drop_missing = true)
    t = [1, 3, 5]
    c = [NaN, 1.0 , 0.5]
    MetidaNCA.applylimitrule!(t, c, lr)

    c = [1.0, 1.0 , missing]
    MetidaNCA.applylimitrule!(t, c, lr)


    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
    sort!(ds, :Subject)
    MetidaNCA.applylimitrule!(ds[1], lr)
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luldt)

   
    function af(sbj)
        sbj.id[:Subject] == 1
    end
    MetidaNCA.applylimitrule!(af, ds, lr)
    @test MetidaNCA.getobs(ds[1])[1] ≈ 0.5
    MetidaNCA.applylimitrule!(ds, lr, 2)
    @test MetidaNCA.getobs(ds[2])[1] ≈ 0.5
    MetidaNCA.applylimitrule!(ds, lr, 3:4)
    @test MetidaNCA.getobs(ds[3])[1] ≈ 0.5
    @test MetidaNCA.getobs(ds[4])[1] ≈ 0.5
    MetidaNCA.applylimitrule!(ds, lr, Dict(:Formulation => "R"))
    @test MetidaNCA.getobs(ds[7])[1] ≈ 0.5
    MetidaNCA.applylimitrule!(ds, lr)
    @test MetidaNCA.getobs(ds[6])[1] ≈ 0.5

    ds = MetidaNCA.pkimport(missingpk, :Time, :Concentration)

    @test ismissing(MetidaNCA.getobs(ds)[13])
    @test isnan(MetidaNCA.getobs(ds)[15])
    @test length(ds) == 18
    MetidaNCA.applylimitrule!(ds, lr)
    @test length(ds) == 17
    @test isnan(MetidaNCA.getobs(ds)[14])

    ds = MetidaNCA.pkimport(missingpk, :Time, :Concentration)
    lr = MetidaNCA.LimitRule(;lloq = 180, btmax = 0.0, atmax = 0.5, replace_blq = true, drop_missing = true)
    MetidaNCA.applylimitrule!(ds, lr)
    @test MetidaNCA.getobs(ds) ==  [0.0
    0.0
  190.869
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5
    0.5]

    pk = MetidaNCA.pkimport([0.0, 1, 2], Union{Missing, Float64}[1.0, missing, 3.0])
    MetidaNCA.applylimitrule!(pk, MetidaNCA.LimitRule(replace_blq = false, drop_missing = true))
    @test MetidaNCA.gettime(pk) == [0.0, 2.0]

    empty_time, empty_obs = MetidaNCA.applylimitrule!(Float32[0, 1], Float32[NaN, NaN], MetidaNCA.LimitRule())
    @test eltype(empty_time) == Float32
    @test eltype(empty_obs) == Float32
end

@testset "  kel                                                      " begin
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
    sort!(ds, :Subject)
    kr1 = MetidaNCA.ElimRange(kelstart = 4, kelend = 12, kelexcl = [5,6])
    kr2 = MetidaNCA.ElimRange(kelstart = 3, kelend = 12, kelexcl = [7])

    MetidaNCA.setkelrange!(ds, kr1, Dict(:Formulation => "T"))
    MetidaNCA.setkelrange!(ds, kr2, Dict(:Formulation => "R"))

    sub1 = MetidaNCA.subset(ds, Dict(:Formulation => "T"))
    @test MetidaNCA.getkelrange(sub1[1]) == kr1
    sub2 = MetidaNCA.subset(ds, Dict(:Formulation => "R"))
    @test MetidaNCA.getkelrange(sub2[1]) == kr2
    dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luldt)
end

@testset "  Output                                                   " begin
    io = IOBuffer();
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.0))
    sort!(ds, :Subject)
    @test_nowarn dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :lint, verbose = 1, io = io)
    show(io, ds[1])

    dt = MetidaNCA.DoseTime(dose = 100, time = 0.25, tau = 9)
    MetidaNCA.setdosetime!(ds, dt)
    @test_nowarn dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :luld, verbose = 1, io = io)
    show(io, ds[1])

    kr =  MetidaNCA.ElimRange(kelstart = 10, kelend = 16, kelexcl = Int[13,14])
    MetidaNCA.setkelrange!(ds, kr; kelauto = false)
    show(io, ds[1])
    @test_nowarn dsnca = MetidaNCA.nca!(ds, adm = :ev, calcm = :lint, verbose = 2, io = io)

    # UPK
    io = IOBuffer();
    upkds = MetidaNCA.upkimport(upkdata, :st, :et, :conc, :vol, :subj; dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))
    @test_nowarn show(io, upkds[1])
    @test_nowarn dsnca = MetidaNCA.nca!(upkds, verbose = 2, io = io)
    upkds = MetidaNCA.upkimport(upkdata, :st, :et, :conc, :vol; dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))
    upkds = MetidaNCA.upkimport(upkdata[!, :st], upkdata[!, :et], upkdata[!, :conc], upkdata[!, :vol]; dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))
    unca  = MetidaNCA.nca!(upkds)
    @test_nowarn show(io, upkds)
    @test_nowarn show(io, unca)
    @test_nowarn MetidaNCA.nca(upkdata, :st, :et, :conc, :vol; type = :ur, dosetime =  MetidaNCA.DoseTime(dose = 100, time = 0))

    # PD

    io = IOBuffer();

    pd =  MetidaNCA.pdimport(pddata, :time, :obs, :subj; bl = 1.5, th = 5.0, warn = false)
    pd_res = MetidaNCA.nca!(pd[1], verbose = 2, io = io)
    pd_rds = MetidaNCA.nca!(pd, verbose = 2, io = io)
    pd_rds = MetidaNCA.nca!(pd; calcm = :luld, verbose = 2, io = io)
    pd_rds = MetidaNCA.nca!(pd; calcm = :logt, verbose = 2, io = io)
    pd_rds = MetidaNCA.nca!(pd; calcm = :luldt, verbose = 2, io = io)

    @test_nowarn show(io, pd[1])
    @test_nowarn show(io, pd)
    @test_nowarn show(io, pd_res)
    @test_nowarn show(io, pd_rds)

    io = IOBuffer();
    pd_rds = MetidaNCA.nca!(pd; calcm = :luldt, verbose = 2, io = io, wm = true)
    @test pd_rds.metadata[:ncalog] == String(take!(io))

end


@testset "  timefilter                                               " begin
    io = IOBuffer();
    ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
    ds2 = MetidaNCA.timefilter(ds, (0.75, 24))
    @test minimum(ds2[1].time) >= 0.75
    @test maximum(ds2[1].time) <= 24

    ds2 = MetidaNCA.timefilter(ds, LinRange(0.75, 24, 2))
    @test minimum(ds2[1].time) >= 0.75
    @test maximum(ds2[1].time) <= 24
end

@testset "  Sparse PK                                                " begin
    obs = [0.2
    0.3
    0.4
    0.3
    0.2
    0.1]

    time = [1
    2
    3
    4
    5
    6]

    auc = MetidaNCA.auc_sparse(time, obs)
    @test auc ≈ 1.35 atol=1E-5

    @test_throws ErrorException MetidaNCA.auc_sparse([1], [1])
    @test_throws ErrorException MetidaNCA.auc_sparse([1,2], [1,2,3])
    @test_throws ErrorException MetidaNCA.auc_sparse([2,1], [1,2])
end

@testset "Coverage: display and plotting branches                    " begin
    pk = MetidaNCA.pkimport(collect(0.0:4.0), [0.0, 8, 4, 2, 1]; id = Dict(:group => 1))
    result = MetidaNCA.nca!(pk; warn = false)
    legacy = MetidaNCA.PKSubject([0.0, 1, 2], [1.0, 2, 3], MetidaNCA.ElimRange(),
        [MetidaNCA.DoseTime()], Dict{Symbol, Any}())
    legacy_output = sprint(show, legacy)
    @test occursin("Pharmacokinetic subject", legacy_output)
    @test occursin("Observations", legacy_output)
    @test Base.invokelatest(MetidaNCA.subject_type_str, typeof(legacy)) == "Pharmacokinetics subject"

    upk = MetidaNCA.upkimport([0.0, 1], [1.0, 2], [10.0, 5], [100.0, 100])
    pd = MetidaNCA.pdimport([0.0, 1], [1.0, 2])
    @test Base.invokelatest(MetidaNCA.subject_type_str, typeof(upk)) == "Pharmacokinetics subject (urine)"
    @test Base.invokelatest(MetidaNCA.subject_type_str, typeof(pd)) == "Pharmacodynamics subject"
    @test occursin("subjects omitted", sprint(show, MetidaNCA.DataSet(fill(legacy, 21))))
    anonymous_result = MetidaNCA.nca!(MetidaNCA.pkimport(collect(0.0:4.0), [0.0, 8, 4, 2, 1]); warn = false)
    @test occursin("subjects omitted", sprint(show, MetidaNCA.DataSet(fill(anonymous_result, 21))))

    multi = MetidaNCA.PKSubject(collect(0.0:4.0),
        (a = [0.0, 8, 4, 2, 1], b = [0.0, 16, 8, 4, 2]), MetidaNCA.ElimRange(),
        [MetidaNCA.DoseTime()], Dict{Symbol, Any}())
    named_result = MetidaNCA.nca!(multi, :a; warn = false)
    @test occursin("NCA obs: a", sprint(show, named_result))

    @test MetidaNCA.plotstyle(nothing) == MetidaNCA.PKPLOTSTYLE[1]
    @test MetidaNCA.plotstyle(1901) == (:auto, :auto, :auto, :auto)
    @test MetidaNCA.plotlabel(Dict(:a => 1), Dict(:a => "A")) == "A = 1; "
    stepped = MetidaNCA.pkplot(pk; yticksn = 0:2:8, xticksn = 0:1:4)
    @test stepped isa Plots.Plot
    all_ticks = MetidaNCA.pkplot(pk; yticksn = :all, xticksn = :all)
    @test all_ticks isa Plots.Plot

    @test MetidaNCA.maxconc(upk) == 1000.0
    @test MetidaNCA.minconc(upk) == 500.0
    @test MetidaNCA.minconc(upk, true) == 500.0
    @test MetidaNCA.plottime(upk) == [0.5, 1.5]
    @test MetidaNCA.plotobs(upk) == [1000.0, 500.0]
    @test MetidaNCA.plotylabel(upk) == "Excretion rate"
    @test MetidaNCA.pkplot(upk) isa Plots.Plot

    excluded = MetidaNCA.pkimport(collect(0.0:4.0), [0.0, 8, 4, 2, 1];
        elimrange = MetidaNCA.ElimRange(1.0, 4.0, false, [2.0]))
    excluded_result = MetidaNCA.nca!(excluded; warn = false)
    @test MetidaNCA.pkplot(excluded_result; elim = true, ls = true) isa Plots.Plot

    grouped = MetidaNCA.DataSet([pk, MetidaNCA.pkimport(collect(0.0:4.0), [0.0, 16, 8, 4, 2]; id = Dict(:group => 1))])
    common_scale = MetidaNCA.pkplot(grouped; typesort = :group,
        pagesort = MetidaNCA.NoPageSort(), yscale = :log10)
    @test common_scale isa Plots.Plot
    without_legend = MetidaNCA.pkplot(grouped; legend = false, onlyplots = true)
    @test length(without_legend) == 2
    filtered = MetidaNCA.pkplot(grouped; pagesort = MetidaNCA.NoPageSort(), filter = Dict(:group => 1))
    @test filtered isa Plots.Plot
    @test_logs (:info, "'elim' keyword ignored...") MetidaNCA.pkplot(MetidaNCA.DataSet([result]); pagesort = :group, elim = true)
    @test MetidaNCA.pkplot(MetidaNCA.DataSet([result]); elim = true, ls = true) isa MetidaNCA.DataSet

    recipe_attributes = Dict{Symbol, Any}(:lcd => 0:2:8, :tcd => 0:1:4)
    recipe = Base.invokelatest(MetidaNCA.RecipesBase.apply_recipe, recipe_attributes,
        MetidaNCA.Subjectplot(([0.0, 1], [1.0, 2])))
    @test !isempty(recipe)
    for recipe_type in (MetidaNCA.PKElimpPlot, MetidaNCA.PKElimpDropPoints, MetidaNCA.PKElimpPoints)
        recipe = Base.invokelatest(MetidaNCA.RecipesBase.apply_recipe, Dict{Symbol, Any}(),
            recipe_type(([0.0, 1], [1.0, 2])))
        @test !isempty(recipe)
    end

    plotset = MetidaNCA.pkplot(MetidaNCA.DataSet([pk]))
    wrapped = plotset[1]
    @test sprint(show, wrapped) isa String
    @test occursin("DataSet: PKPlot", sprint(show, MetidaNCA.DataSet(fill(wrapped, 21))))
    anonymous_plot = MetidaNCA.pkplot(MetidaNCA.DataSet([MetidaNCA.pkimport(collect(0.0:4.0), [0.0, 8, 4, 2, 1])]))
    @test occursin("Subject 1 plot: -", sprint(show, anonymous_plot))
    @test isnothing(MetidaNCA.mergeplots!(MetidaNCA.DataSet(MetidaNCA.PKPlot[])))
    @test MetidaNCA.mergeplots!(plotset) === wrapped
    display_output = IOBuffer()
    text_display = Base.TextDisplay(display_output)
    pushdisplay(text_display)
    try
        display(wrapped)
        display(MIME("text/plain"), wrapped)
        display(text_display, "text/plain", wrapped)
    finally
        popdisplay(text_display)
    end
    @test !isempty(String(take!(display_output)))

    mktempdir() do dir
        existing = joinpath(dir, "existing")
        write(existing, "occupied")
        @test_throws ErrorException MetidaNCA.pkplot(MetidaNCA.DataSet([pk]); savepath = existing)
        pair_dir = joinpath(dir, "pair")
        MetidaNCA.pkplot(MetidaNCA.DataSet([pk]); savepath = pair_dir)
        @test isfile(joinpath(pair_dir, "plot_1.png"))
        single_dir = joinpath(dir, "single")
        MetidaNCA.pkplot(MetidaNCA.DataSet([pk]); pagesort = MetidaNCA.NoPageSort(),
            savepath = single_dir, namepref = "profile")
        @test isfile(joinpath(single_dir, "profile_1.png"))
    end
end

@testset "Coverage: PK constructors and computational branches       " begin
    table = (
        time = [0.0, 1, 2, 0, 1, 2],
        conc = [0.0, 4, 2, 0, 8, 4],
        subject = [1, 1, 1, 2, 2, 2],
    )
    range = MetidaNCA.ElimRange(0.0, 2.0, false, Float64[])
    imported = MetidaNCA.pkimport(table, :time, "conc", "subject"; elimrange = range)
    @test imported[1].kelrange.kelstart == imported[2].kelrange.kelstart == 0.0
    @test imported[1].kelrange !== imported[2].kelrange
    imported[1].kelrange.kelstart = 0.5
    @test imported[2].kelrange.kelstart == range.kelstart == 0.0

    doses = [MetidaNCA.DoseTime(time = 2.0), MetidaNCA.DoseTime(time = 1.0)]
    vector_pk = @test_logs (:warn, "DoseTime sorted...") MetidaNCA.pkimport([0.0, 1, 2], [0.0, 4, 2]; dosetime = doses)
    @test getproperty.(MetidaNCA.getdosetime(vector_pk), :time) == [1.0, 2.0]
    single_table = (time = [0.0, 1, 2], conc = [0.0, 4, 2])
    table_doses = [MetidaNCA.DoseTime(time = 2.0), MetidaNCA.DoseTime(time = 1.0)]
    table_pk = @test_logs (:warn, "DoseTime sorted...") MetidaNCA.pkimport(single_table, :time, :conc; dosetime = table_doses)
    @test getproperty.(MetidaNCA.getdosetime(table_pk), :time) == [1.0, 2.0]

    exclusions = view([2, 3], :)
    general4 = MetidaNCA.ElimRange(1, 5, false, exclusions)
    @test general4.kelstart === 1.0
    @test general4.kelend === 5.0
    @test general4.kelexcl == [2.0, 3.0]
    @test !general4.kelauto
    general3 = MetidaNCA.ElimRange(1, 5, exclusions)
    @test general3.kelexcl == [2.0, 3.0]
    @test !general3.kelauto
    automatic = MetidaNCA.ElimRange(5, 5, Int[])
    @test automatic.kelauto
    @test automatic.kelstart === 5.0
    @test_throws ErrorException MetidaNCA.checkdosetime(MetidaNCA.DoseTime[])

    multi = MetidaNCA.PKSubject([0.0, 1], (a = [1.0, 2], b = [3.0, 4]),
        MetidaNCA.ElimRange(), [MetidaNCA.DoseTime()], Dict{Symbol, Any}())
    @test_throws ErrorException MetidaNCA.getobs(multi)
    @test MetidaNCA.getobs(multi, :a) == [1.0, 2.0]
    @test MetidaNCA.getobstype(multi, :b) == Float64

    @test_throws ErrorException MetidaNCA.validobsn([0.0], [1.0, 2.0])
    @test_throws ArgumentError MetidaNCA.nca!(vector_pk; unsupported = true)
    @test_throws ArgumentError MetidaNCA.slope([0.0], [1.0, 2.0])
    @test_throws ArgumentError MetidaNCA.slope([0.0], [1.0])
    @test_throws ErrorException MetidaNCA.firstobs([0.0], [1.0], 2.0)
    @test_throws ErrorException MetidaNCA.firstobs([(0.0, 1.0)], [1.0], [100.0], 2.0)
    @test_throws ErrorException MetidaNCA.lastobs([0.0], [1.0], -1.0)
    @test_throws ErrorException MetidaNCA.lastobs([(0.0, 1.0)], [1.0], [100.0], 0.0)
    @test_throws ErrorException MetidaNCA.step_1_filterpksubj([0.0, 1.0], [1.0, 2.0], 1.0, 0.0)
    @test MetidaNCA.interpolate(1.0, 3.0, 2.0, 8.0, 2.0, :logt, true) ≈ 4.0
    @test_throws ErrorException MetidaNCA.auctspl(NaN, 1.0, 0.0, 1.0, 0.5, :lint)

    positive = MetidaNCA.nca([2.0], [4.0]; warn = false)
    @test positive[:Cmax] == positive[:Clast] == 4.0
    @test positive[:Tlast] == 2.0
    @test !haskey(positive.result, :AUCall)
    blq = MetidaNCA.nca([2.0], [NaN]; warn = false)
    @test blq[:Cmax] == blq[:AUCall] == 0.0
    @test !haskey(blq.result, :Clast)
    @test !haskey(blq.result, :Tlast)

    missing_start = @test_logs (:warn, "Start-time not found - automatic kel calclation used.") MetidaNCA.nca(
        collect(0.0:4.0), [0.0, 8, 4, 2, 1];
        elimrange = MetidaNCA.ElimRange(5.0, 6.0, false, Float64[]), warn = false)
    @test missing_start.kelrange.kelauto
    @test missing_start[:Kel] ≈ log(2)

    elimination_io = IOBuffer()
    excluded_bound = MetidaNCA.nca(collect(0.0:5.0), [0.0, 8, NaN, 4, 2, 1];
        elimrange = MetidaNCA.ElimRange(2.0, 5.0, false, Float64[]), io = elimination_io, warn = false)
    @test occursin("Elimination range bounds in exclusions", String(take!(elimination_io)))
    @test excluded_bound.kelrange.kelauto
    @test excluded_bound[:Kel] ≈ log(2)

    multidose = MetidaNCA.pkimport(collect(0.0:3.0), [0.0, 8, 4, 2];
        dosetime = [MetidaNCA.DoseTime(time = 0.0), MetidaNCA.DoseTime(time = 2.0)])
    first_dose = MetidaNCA.nca!(multidose; usedose = 1, warn = false)
    @test first_dose[:Obsnum] == 3
    @test first_dose[:Tlast] == 2.0
    @test_throws ErrorException MetidaNCA.nca!(multidose; usedose = -1, warn = false)
    @test_throws ErrorException MetidaNCA.nca!(multidose; usedose = 3, warn = false)

    logged_pipe = Pipe()
    logged = redirect_stdout(logged_pipe) do
        MetidaNCA.nca!(MetidaNCA.DataSet([vector_pk]); verbose = 1, wm = true, warn = false)
    end
    close(logged_pipe.in)
    logged_output = read(logged_pipe, String)
    @test occursin("Non-compartmental Pharmacokinetic Analysis", logged.metadata[:ncalog])
    @test logged.metadata[:ncalog] == logged_output

    @test_throws ErrorException MetidaNCA.getkeldata(vector_pk)
    legacy = MetidaNCA.PKSubject([0.0, 1, 2], [1.0, 2, 3], MetidaNCA.ElimRange(),
        [MetidaNCA.DoseTime()], Dict{Symbol, Any}())
    filtered = MetidaNCA.timefilter(legacy, (1.0, 2.0))
    @test MetidaNCA.gettime(filtered) == [1.0, 2.0]
    @test MetidaNCA.getobs(filtered) == [2.0, 3.0]
    @test MetidaNCA.gettime(legacy) == [0.0, 1, 2]
    @test MetidaNCA.getobs(legacy) == [1.0, 2, 3]
end

include("upktest.jl")
include("pdtest.jl")


#Unitful
@testset "  Unitful                                                  " begin
    io = IOBuffer();
    upk = deepcopy(pkdata2)
    upk.Time = upk.Time .* u"hr"
    upk.Concentration = upk.Concentration .* u"ng/ml"
    uds = MetidaNCA.pkimport(upk, :Time, :Concentration, [:Subject, :Formulation])
    ds  = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])

    upknca = MetidaNCA.nca!(uds, calcm = :lint)
    pknca  = MetidaNCA.nca!(ds, calcm = :lint)

    @test upknca[:, :AUClast] ≈ pknca[:, :AUClast] .* u"ng*hr/ml"
    @test upknca[:, :Kel] ≈ pknca[:, :Kel] .* u"1/hr"

    upknca = MetidaNCA.nca!(uds, calcm = :luldt)
    pknca = MetidaNCA.nca!(ds, calcm = :luldt)

    udt = MetidaNCA.DoseTime(dose = 100u"mg", time = 0.25u"hr", tau = 9u"hr")
    dt = MetidaNCA.DoseTime(dose = 100, time = 0.25, tau = 9)
    
    MetidaNCA.setdosetime!(ds, dt)
    MetidaNCA.setdosetime!(uds, udt)

    upknca = MetidaNCA.nca!(uds, calcm = :lint)
    pknca  = MetidaNCA.nca!(ds, calcm = :lint)

    upknca = MetidaNCA.nca!(uds, calcm = :luldt)
    pknca = MetidaNCA.nca!(ds, calcm = :luldt)

    @test upknca[:, :AUCtau] ≈ pknca[:, :AUCtau] .* u"ng*hr/ml"
    @test upknca[:, :MRTtauinf] ≈ pknca[:, :MRTtauinf] .* u"hr"


    upk = deepcopy(upkdata)
    upk.st = upk.st .* u"hr"
    upk.et = upk.et .* u"hr"
    upk.conc = upk.conc .* u"ng/ml"
    upk.vol = upk.vol .* u"l"

    uds = MetidaNCA.upkimport(upk, :st, :et, :conc, :vol, :subj; dosetime =  MetidaNCA.DoseTime(dose = 100u"mg", time = 0u"hr"))
    @test_nowarn pknca  = MetidaNCA.nca!(uds)


    upd = deepcopy(pddata)
    upd.time = upd.time .* u"hr"
    upd.obs = upd.obs .* u"m"
    pd =  MetidaNCA.pdimport(upd, :time, :obs; bl = 3.0, th = 1.5, id = Dict(:subj => 1))
    @test_nowarn pd_rds = MetidaNCA.nca!(pd);
    #pd_rds = MetidaNCA.nca!(pd, io = io, verbose = 2)

    # Analytic Ctau/AUCtau values on the toy profile with shifted Unitful times.
    for (tau, ct, ar) in ((3.0, 4.0, 20.0), (3.5, 3.0, 21.75), (6.0, 0.5, 25.5)),
            shift in (0.0, 10.0)
        dt = MetidaNCA.DoseTime(time = shift * u"hr", dose = 100.0u"mg", tau = tau * u"hr")
        yy = [0.0, 10, 8, 4, 2]u"mg/L"
        tt = (collect(0.0:4.0) .+ shift)u"hr"
        r = MetidaNCA.nca(tt, yy; dosetime = dt, warn = false).result
        @test ustrip(uconvert(u"mg/L", r[:Ctau])) ≈ ct
        @test ustrip(uconvert(u"mg*hr/L", r[:AUCtau])) ≈ ar
    end

    # Non-unit Ctau with a trailing BLQ is zero.
    rctau = MetidaNCA.nca(collect(0.0:5.0), [0.0, 10, 8, 4, 2, NaN];
        dosetime = MetidaNCA.DoseTime(dose = 10.0, time = 0.0, tau = 5.0), warn = false).result
    @test rctau[:Ctau] == 0.0

    # Non-unit AUCtau on the toy profile.
    rtau = MetidaNCA.nca(collect(0.0:4.0), [0.0, 10, 8, 4, 2];
        dosetime = MetidaNCA.DoseTime(dose = 10.0, time = 0.0, tau = 3.0), warn = false).result
    @test rtau[:AUCtau] ≈ 20.0
end

@testset "  DataFrames                                               " begin
    ds    = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject])
    dsnca = MetidaNCA.nca!(ds)
    dsdf =   @test_nowarn DataFrame(ds)
    @test size(dsdf) == (160, 3)
    @test dsdf[8, :time] == 4.0
    @test dsdf[8, :obs] == 150.854
    @test dsdf[8, :Subject] == 1
    dsdf =   @test_nowarn DataFrame(ds; obstime = true)
    @test size(dsdf) == (160, 2)
    @test dsdf[8, :time] == 4.0
    dsdf =   @test_nowarn DataFrame(dsnca)
    @test dsdf[:, :Subject] == collect(1:10)
    @test dsdf[1, :Cmax] == 190.869

end


@testset "  Multiple dosing                                          " begin
    io = IOBuffer();

    pki  = @test_nowarn MetidaNCA.pkimport(pkdata2, :Time, :Concentration, :Subject; 
    dosetime = MetidaNCA.DoseTime(dose = 100, time = 0, tau = 5.5, rate = 1.0),
    units = MetidaNCA.NCAUnits(u"hr", u"ng/ml", u"m", nothing))

    dtvec = [MetidaNCA.DoseTime(dose = 100, time = 0),
    MetidaNCA.DoseTime(dose = 100, time = 1)
    ]
    pki  = @test_nowarn MetidaNCA.pkimport(pkdata2, :Time, :Concentration, :Subject; 
    dosetime = dtvec)

    @test_nowarn show(io, pki[1])

    dtvec = [MetidaNCA.DoseTime(dose = 100, time = 1),
    MetidaNCA.DoseTime(dose = 100, time = 0)
    ]
    pki  = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, :Subject; dosetime = dtvec, warn = false)

    @test_nowarn MetidaNCA.nca!(pki)

end
@testset "  Multiple observation                                     " begin
    io = IOBuffer();

    pkdata22 = filter(:Concentration => x -> x > 0, pkdata2)
    pkdata22.Concentration2 = copy(pkdata22.Concentration)
    pkdata22.LogConcentration = log.(pkdata22.Concentration)

    pki  = @test_nowarn MetidaNCA.pkimport(pkdata22, :Time, [:Concentration, :Concentration2], :Subject)

    @test MetidaNCA.obsnames(pki[1]) == (:Concentration, :Concentration2)

    params = [:Cmax, :Tmax, :AUClast, :Kel, :Rsq, :MRTinf]
    ncares1 = MetidaNCA.nca!(pki, :Concentration)
    ncares2 = MetidaNCA.nca!(pki, :Concentration2)

    pki  = @test_nowarn MetidaNCA.pkimport(pkdata22, :Time, [:LogConcentration, :Concentration], :Subject)
    ncares3 = MetidaNCA.nca!(pki, :Concentration)
    @test MetidaNCA.obsnames(pki[1]) == (:LogConcentration, :Concentration)

    pki  = @test_nowarn MetidaNCA.pkimport(pkdata22, :Time, [:Concentration, :LogConcentration], :Subject)
    ncares4 = MetidaNCA.nca!(pki, :Concentration)
    @test MetidaNCA.obsnames(pki[1]) == (:Concentration, :LogConcentration)

    for p in params
        @test ncares1[:, p] == ncares2[:, p]
        @test ncares1[:, p] == ncares3[:, p]
        @test ncares1[:, p] == ncares4[:, p]
    end

    @test_nowarn show(io, pki[1])

    @test_nowarn  pkplt = MetidaNCA.pkplot(ncares4[1], obsname = :Concentration)
    @test_nowarn  pkplt = MetidaNCA.pkplot(ncares4[1], obsname = :LogConcentration)
    @test_nowarn  pkplt = MetidaNCA.pkplot(ncares4[1], obsname = :Concentration, elim = true)

    @testset "  Multi-observation LimitRule                         " begin
        time = [0.0, 1, 2, 3]
        c1 = Union{Missing, Float64}[1.0, missing, 3.0, 4.0]
        c2 = Union{Missing, Float64}[2.0, missing, 6.0, 8.0]
        subject = MetidaNCA.pkimport(DataFrame(Subject = ones(Int, 4), Time = time, C1 = c1, C2 = c2),
            :Time, [:C1, :C2], :Subject; warn = false)
        MetidaNCA.applylimitrule!(subject, MetidaNCA.LimitRule(replace_blq = false, drop_missing = true))
        @test MetidaNCA.gettime(subject[1]) == [0.0, 2.0, 3.0]
        @test isequal(MetidaNCA.getobs(subject[1], :C1), [1.0, 3.0, 4.0])
        @test isequal(MetidaNCA.getobs(subject[1], :C2), [2.0, 6.0, 8.0])

        different = MetidaNCA.pkimport(DataFrame(Subject = ones(Int, 3), Time = time[1:3],
            C1 = c1[1:3], C2 = [2.0, 4.0, 6.0]), :Time, [:C1, :C2], :Subject; warn = false)
        MetidaNCA.applylimitrule!(different, MetidaNCA.LimitRule(replace_blq = false, drop_missing = true))
        @test MetidaNCA.gettime(different[1]) == time[1:3]
        @test isequal(MetidaNCA.getobs(different[1], :C1), c1[1:3])
        @test isequal(MetidaNCA.getobs(different[1], :C2), [2.0, 4.0, 6.0])

        replacement = MetidaNCA.pkimport(DataFrame(Subject = ones(Int, 3), Time = time[1:3],
            C1 = [NaN, 1.0, 2.0], C2 = [NaN, 2.0, 4.0]), :Time, [:C1, :C2], :Subject; warn = false)
        original = deepcopy(replacement)
        @test_throws ArgumentError MetidaNCA.applylimitrule!(replacement, MetidaNCA.LimitRule(replace_blq = true, btmax = 0.0, drop_missing = false))
        @test isequal(replacement[1].obs, original[1].obs)
        MetidaNCA.applylimitrule!(replacement, MetidaNCA.LimitRule(replace_blq = true, btmax = 0.0, drop_missing = false), :C1)
        @test MetidaNCA.getobs(replacement[1], :C1)[1] == 0.0
        @test isnan(MetidaNCA.getobs(replacement[1], :C2)[1])

        mixed = MetidaNCA.pkimport(DataFrame(Subject = ones(Int, 4), Time = time,
            C1 = [NaN, 1.0, missing, NaN], C2 = [NaN, 2.0, 3.0, missing]),
            :Time, [:C1, :C2], :Subject; warn = false)
        MetidaNCA.applylimitrule!(mixed, MetidaNCA.LimitRule(replace_blq = false, drop_missing = true))
        @test MetidaNCA.gettime(mixed[1]) == time
        @test isnan(MetidaNCA.getobs(mixed[1], :C1)[1])
        @test isnan(MetidaNCA.getobs(mixed[1], :C2)[1])
        @test isnan(MetidaNCA.getobs(mixed[1], :C1)[end])
        @test ismissing(MetidaNCA.getobs(mixed[1], :C2)[end])
    end

end

@testset "  Development                                              " begin
      @test_nowarn options = MetidaNCA.NCAOptions() 
end

@testset "  Analysis does not change its input                       " begin
    @testset "  nca! leaves kelexcl and kelauto of the subject       " begin
        subj = MetidaNCA.pkimport(missingpk, :Time, :Concentration)
        @test isempty(MetidaNCA.getkelrange(subj).kelexcl)
 
        MetidaNCA.nca!(subj)
        @test isempty(MetidaNCA.getkelrange(subj).kelexcl)
        @test MetidaNCA.getkelauto(subj) == true
 
        subj2 = MetidaNCA.pkimport(missingpk, :Time, :Concentration;
                    dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.5))
        MetidaNCA.nca!(subj2)
        @test isempty(MetidaNCA.getkelrange(subj2).kelexcl)
    end
    @testset "  A second nca! on the same subject repeats the first  " begin
        subj = MetidaNCA.pkimport(missingpk, :Time, :Concentration;
                   dosetime = MetidaNCA.DoseTime(dose = 100, time = 0.5))
        r1 = MetidaNCA.nca!(subj)
        r2 = MetidaNCA.nca!(subj)
        for p in (:AUClast, :AUMClast, :Kel, :HL, :NpLZ, :ARsq, :AUCinf, :MRTlast)
            v1, v2 = r1[p], r2[p]
            @test (isnan(v1) && isnan(v2)) || v1 == v2
        end
    end
    @testset "  A user-set kelauto is kept                           " begin
        subj = MetidaNCA.pkimport(missingpk, :Time, :Concentration;
                   elimrange = MetidaNCA.ElimRange(kelstart = 11, kelend = 72, kelauto = false,))
        @test MetidaNCA.getkelauto(subj) == false          
        MetidaNCA.nca!(subj)
        @test MetidaNCA.getkelauto(subj) == false
        @test MetidaNCA.getkelrange(subj).kelstart == 11
        @test MetidaNCA.getkelrange(subj).kelend   == 72
    end
    @testset "  In time mode kelexcl keeps times only                " begin
        subj = MetidaNCA.pkimport(missingpk, :Time, :Concentration;
                   elimrange = MetidaNCA.ElimRange(10.0, 72.0, true, Float64[]))
        MetidaNCA.nca!(subj)
        @test isempty(MetidaNCA.getkelrange(subj).kelexcl)
    end
    @testset "  pkimport(time, obs) copies the observation vector    " begin
        t  = [0.0, 1.0, 2.0, 3.0]
        c  = [0.0, 10.0, 8.0, 5.0]
        cr = copy(c)
 
        subj = MetidaNCA.pkimport(t, c)
        MetidaNCA.applylimitrule!(subj, MetidaNCA.LimitRule(lloq = 6.0, btmax = 0.0, atmax = 0.0))
        @test c == cr
 
        trev = [3.0, 2.0, 1.0, 0.0]
        crev = [5.0, 8.0, 10.0, 0.0]
        trevr, crevr = copy(trev), copy(crev)
        MetidaNCA.pkimport(trev, crev)
        @test trev == trevr
        @test crev == crevr
    end
end

@testset "  Regress fix                                              " begin

    @testset "Elimination exclusions use times                           " begin
        time = [0.0, 1, 2, 4, 8, 12, 16]
        obs = Union{Missing, Float64}[10, 8, missing, 4, 2, 1, 0.5]
        subject = MetidaNCA.pkimport(time, obs; warn = false)
        result = MetidaNCA.nca!(subject; warn = false)
        @test 2.0 in time
        @test isempty(result.kelrange.kelexcl)
        @test all(x -> x in time, result.kelrange.kelexcl)

        manual = MetidaNCA.pkimport(time, obs; elimrange = MetidaNCA.ElimRange(1.0, 16.0, [2.0]), warn = false)
        manual_result = MetidaNCA.nca!(manual; warn = false)
        keldata = MetidaNCA.getkeldata(manual_result)
        @test keldata.s[1] == 1.0
        @test keldata.e[1] == 16.0
    end

    @testset "Terminal regression time-shift stability" begin
        relative = [0.0, 1, 2, 4, 8]
        obs = 100 .* exp.(-0.2 .* relative)
        for kelauto in (false, true), origin in (0.0, 1e8, 1e10)
            time = origin .+ relative
            range = kelauto ? MetidaNCA.ElimRange(kelauto = true) : MetidaNCA.ElimRange(origin + 1, origin + 8, Float64[])
            subject = MetidaNCA.pkimport(time, obs; dosetime = MetidaNCA.DoseTime(dose = 100, time = origin),
                elimrange = range, warn = false)
            result = MetidaNCA.nca!(subject; adm = :iv, warn = false)
            @test result[:Kel] ≈ 0.2 rtol = 1e-10
        end
    end

    @testset "Positive manual terminal slope" begin
        subject = MetidaNCA.pkimport([0.0, 1, 2, 3, 4], [1.0, 1, 2, 4, 8];
            elimrange = MetidaNCA.ElimRange(1.0, 4.0, Float64[]), warn = false)
        result = MetidaNCA.nca!(subject; warn = false)
        @test isnan(result[:Kel])
        @test !haskey(result.result, :HL)
        @test !haskey(result.result, :AUCinf)
    end

    @testset "Elimination range diagnostics" begin
        early_range = MetidaNCA.pkimport([0.0, 1, 2, 4, 8, 12], [0.0, 10, 8, 4, 2, 1];
            elimrange = MetidaNCA.ElimRange(-1.0, -0.5, Float64[]), warn = false)
        @test try
            result = MetidaNCA.nca!(early_range; warn = false)
            isfinite(result[:Kel]) && result[:Kel] > 0
        catch
            false
        end

        short_range = MetidaNCA.pkimport([0.0, 1, 2, 4, 8, 12], [0.0, 10, 8, 4, 2, 1];
            elimrange = MetidaNCA.ElimRange(1.1, 1.2, Float64[]), warn = false)
        result = MetidaNCA.nca!(short_range; warn = false)
        @test isnan(result[:Kel])
    end
 

    @testset "  Subject constructors and the vector import          " begin
        dt = [MetidaNCA.DoseTime(dose = 1.0, time = 0.0)]
        @test MetidaNCA.PKSubject([0.0, 1.0], [1.0, 2.0],
                  MetidaNCA.ElimRange(), dt, Dict{Symbol, Any}()) isa MetidaNCA.PKSubject
 
        t = [0.0, 1.0, 2.0, 3.0]
        c = [0.0, 10.0, 8.0, 5.0]
        subj = MetidaNCA.pkimport(t, c; obsname = :Conc)
        @test keys(subj.obs) == (:Conc,)
        @test MetidaNCA.getobs(subj, :Conc) == c
        @test MetidaNCA.nca!(subj, :Conc)[:AUClast] > 0
        @test isnothing(subj.covars)
 
        @test_throws MethodError MetidaNCA.pkimport(pkdata2, :Time, :Concentration,
                                     [:Subject]; kelauto = false)
        @test_throws MethodError MetidaNCA.pkimport(t, c; kelauto = false)
    end
 

    @testset "  ElimRange forms and the manual mode                 " begin
        @test MetidaNCA.ElimRange(2, 5, Int[]) isa MetidaNCA.ElimRange
        @test MetidaNCA.ElimRange(10.0, 72.0, Float64[]) isa MetidaNCA.ElimRange
        @test MetidaNCA.ElimRange(kelstart = 10.0, kelend = 72.0,
                                  kelexcl = Float64[]) isa MetidaNCA.ElimRange
        mixed = MetidaNCA.ElimRange(kelstart = 1, kelend = 10.0, kelexcl = [2, 3.5])
        @test mixed.kelstart === 1.0
        @test mixed.kelexcl == [2.0, 3.5]
        @test MetidaNCA.ElimRange(1, 10.0, [2, 3.5]).kelend === 10.0
        unitrange = MetidaNCA.ElimRange(kelstart = 1u"hr", kelend = 120u"minute",
            kelexcl = [90u"minute"])
        @test unitrange.kelend == 2u"hr"
        @test unitrange.kelexcl == [1.5u"hr"]

        grouped = MetidaNCA.pkimport(DataFrame(Subject = [1, 1, 2, 2],
            Time = [0.0, 1, 0, 1], Conc = [1.0, 2, 1, 2]), :Time, :Conc, :Subject)
        push!(grouped[1].kelrange.kelexcl, 1.0)
        @test isempty(grouped[2].kelrange.kelexcl)
        unitpk = MetidaNCA.pkimport([0.0, 1.0] .* u"hr", [1.0, 2.0])
        @test unitpk.kelrange.kelstart == 0u"hr"
        unitupk = MetidaNCA.upkimport([0.0] .* u"hr", [1.0] .* u"hr", [1.0], [100.0])
        @test unitupk.kelrange.kelstart == 0u"hr"
 
        @test_throws Exception MetidaNCA.ElimRange(kelauto = false)
 
        subj = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject])[1]
        @test (MetidaNCA.setkelauto!(subj, true); MetidaNCA.getkelauto(subj))
        @test_throws Exception MetidaNCA.setkelauto!(subj, false)
        MetidaNCA.setkelrange!(subj, MetidaNCA.ElimRange(kelstart = 2, kelend = 4))
        MetidaNCA.setkelauto!(subj, false)
        @test MetidaNCA.getkelauto(subj) == false
    end
 
    @testset "  Terminal phase interval selection                   " begin
        k, C0 = 0.35, 100.0
        t = [0.0, 0.5, 1.0, 2.0, 3.5, 5.0, 8.0, 12.0]
        c = C0 .* exp.(-k .* t)
 
        r = MetidaNCA.nca!(MetidaNCA.pkimport(t, c;
                dosetime = MetidaNCA.DoseTime(dose = 1.0, time = 0.0)); adm = :iv)
        @test r[:NpLZ] == length(t)
        @test r[:ARsq] ≈ 1.0        rtol = 1e-12
        @test r[:Kel]  ≈ k          rtol = 1e-12
        @test r[:HL]   ≈ log(2) / k rtol = 1e-12
 
        t2 = [0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 9.0]
        c2 = [0.0, 100.0, 60.0, 55.0, 30.0, 15.0, 7.5]
        r2 = MetidaNCA.nca!(MetidaNCA.pkimport(t2, c2;
                 dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0)); adm = :ev)
        @test r2[:NpLZ] == 3
        @test r2[:Kel]  ≈ log(2) / 2 rtol = 1e-12
 
        subj = MetidaNCA.pkimport(t, c;
                   dosetime = MetidaNCA.DoseTime(dose = 1.0, time = 0.0))
        MetidaNCA.setkelrange!(subj, MetidaNCA.ElimRange(kelstart = 3.5, kelend = 12.0,
                                                         kelauto = false))
        r3 = MetidaNCA.nca!(subj; adm = :iv)
        @test r3[:NpLZ] == 4
        @test r3[:Kel]  ≈ k rtol = 1e-12
    end
 
    @testset "  Analysis does not change its input                  " begin
        subj = MetidaNCA.pkimport(missingpk, :Time, :Concentration)
        @test isempty(MetidaNCA.getkelrange(subj).kelexcl)
        r = MetidaNCA.nca!(subj)
        @test isempty(MetidaNCA.getkelrange(subj).kelexcl)
        @test MetidaNCA.getkelauto(subj) == true
        @test r.kelrange.kelexcl == [13.0]
 
        r2 = MetidaNCA.nca!(subj)
        for p in (:AUClast, :AUMClast, :Kel, :HL, :NpLZ, :ARsq, :AUCinf, :MRTlast)
            v1, v2 = r[p], r2[p]
            @test (isnan(v1) && isnan(v2)) || v1 == v2
        end
 
        c  = [0.0, 10.0, 8.0, 5.0]
        cr = copy(c)
        sj = MetidaNCA.pkimport([0.0, 1.0, 2.0, 3.0], c)
        MetidaNCA.applylimitrule!(sj, MetidaNCA.LimitRule(lloq = 6.0, btmax = 0.0,
                                                           atmax = 0.0))
        @test c == cr
 
        crev  = [5.0, 8.0, 10.0, 0.0]
        crevr = copy(crev)
        MetidaNCA.pkimport([3.0, 2.0, 1.0, 0.0], crev)
        @test crev == crevr
    end
 

    @testset "  Equal neighbouring concentrations                   " begin
        t = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
        c = [0.0, 10.0, 8.0, 8.0, 4.0, 2.0]
        res = map((:lint, :logt, :luld, :luldt)) do m
            MetidaNCA.nca!(MetidaNCA.pkimport(t, c;
                dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0));
                adm = :ev, calcm = m)
        end
        for r in res
            @test isfinite(r[:AUClast])
            @test isfinite(r[:AUMClast])
            @test isfinite(r[:MRTlast])
        end
        for p in (:AUClast, :AUMClast, :MRTlast)
            @test res[2][p] ≈ res[3][p] rtol = 1e-12
            @test res[2][p] ≈ res[4][p] rtol = 1e-12
        end
    end
 
    @testset "  Plots                                               " begin
        ds   = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
        subj = ds[1]
        @test !isnothing(MetidaNCA.pkplot(subj; drawdt = true))
        @test !isnothing(MetidaNCA.pkplot(ds; uylims = true))
        @test !isnothing(MetidaNCA.pkplot(subj; yscale = :identity))
        @test !isnothing(MetidaNCA.pkplot(MetidaNCA.nca!(ds); onlyplots = true, elim = true))
    end
 

    @testset "  Unitful                                             " begin
        upk = deepcopy(pkdata2[pkdata2.Subject .== 1, :])
        upk.Time          = upk.Time .* u"hr"
        upk.Concentration = upk.Concentration .* u"ng/ml"
 
        @test !isnothing(MetidaNCA.nca!(MetidaNCA.pkimport(upk, :Time, :Concentration);
                                        verbose = 1, io = IOBuffer()))
        @test !isnothing(MetidaNCA.applylimitrule!(
                             MetidaNCA.pkimport(upk, :Time, :Concentration),
                             MetidaNCA.LimitRule(lloq = 1.0u"ng/ml", btmax = 0.0u"ng/ml",
                                                 atmax = 0.0u"ng/ml")))
 
        @test MetidaNCA.auc_sparse([0.0, 1.0, 2.0]u"hr", [1.0, 2.0, 1.0]u"ng/ml") ≈
              3.0u"hr*ng/ml"
        @test MetidaNCA.auc_sparse([0, 1, 2], [1.0, 2.0, 1.0]) ≈ 3.0
        @test MetidaNCA.auc_sparse([0.0, 1.0, 2.0], [1.0, 2.0, 1.0]) ≈ 3.0
    end
 

    @testset "  nca(...) forwards keyword arguments                 " begin
        @test !isnothing(MetidaNCA.nca(upkdata, :st, :et, :conc, :vol, :subj;
                                       type = :ur, calcm = :luld))
        @test !isnothing(MetidaNCA.nca(pddata, :time, :obs; type = :pd,
                                       bl = 3.0, th = 1.5, verbose = 1, io = IOBuffer()))
    end
 
    @testset "  vpcdata bounds, tmax, limit rule                    " begin
        ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
        vpc = MetidaNCA.vpcdata(ds)
        @test all(vpc[3] .<= vpc[2])   # lb <= means
        @test all(vpc[2] .<= vpc[4])   # means <= ub
 
        # tmax with leading NaN returns the time of the maximum
        @test MetidaNCA.tmax([0.0, 1.0, 2.0], [NaN, NaN, 7.0]) == 2.0
 
        # import LimitRule: a value equal to the limit is quantifiable
        sj = MetidaNCA.pkimport([0.0, 1.0, 2.0, 3.0], [0.0, 10.0, 5.0, 1.0])
        MetidaNCA.applylimitrule!(sj, MetidaNCA.LimitRule(lloq = 5.0, btmax = 0.0,
                                                           atmax = 0.0))
        o = MetidaNCA.getobs(sj)
        @test o[2] == 10.0
        @test o[3] == 5.0
        @test o[4] == 0.0
    end

    @testset "  ctmax, KelData bounds, DoseTime types                " begin
        # ctmax(subj) uses the tau window and returns four values, as the
        # vector method does
        t  = [0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]
        c  = [0.0, 100.0, 70.0, 50.0, 25.0, 10.0, 4.0]
        sj = MetidaNCA.pkimport(t, c;
                 dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0, tau = 0.75))
        r  = MetidaNCA.nca!(sj)
        ct = MetidaNCA.ctmax(sj)
        @test length(ct) == 4
        @test ct[1] == r[:Cmax]
        @test ct[2] == r[:Tmax]
        @test ct[4] == r[:Ctaumin]
        # with no tau the window is the whole profile
        sj2 = MetidaNCA.pkimport(t, c; dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0))
        @test MetidaNCA.ctmax(sj2)[1] == 100.0

        @test MetidaNCA.ctmax([0.0, 1, 2], [0.0, 100, 70]) == (100.0, 1.0, 2, 0.0)
        @test MetidaNCA.ctmax([0.0, 1, 2, 3], [NaN, 1.0, 2.0, 3.0]) == (3.0, 3.0, 4, 1.0)
        allblq = MetidaNCA.ctmax([0.0, 1.0], [NaN, NaN])
        @test all(x -> isnan(x) || x == 0, allblq)
        @test_throws ArgumentError MetidaNCA.nca([1.0, 2.0], [1.0, 2.0];
            dosetime = MetidaNCA.DoseTime(dose = 1.0, time = 0.0, tau = 0.5))

        # lambda-z interval bounds are the points actually used
        t2 = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        c2 = [0.0, 100.0, 70.0, 0.0, 25.0, 10.0, 4.0]
        s2 = MetidaNCA.pkimport(t2, c2;
                 dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0),
                 elimrange = MetidaNCA.ElimRange(kelstart = 4, kelend = 7, kelauto = false))
        kd = MetidaNCA.getkeldata(MetidaNCA.nca!(s2))
        @test first(kd.s) == 4.0          # point t = 3 requested, it is zero
        @test first(kd.e) == 6.0

        # integer dose, time and tau are promoted to Float64
        d = MetidaNCA.DoseTime(dose = 100, time = 0, tau = 12)
        @test typeof(d.dose) == Float64
        @test typeof(d.time) == Float64
        @test typeof(d.tau)  == Float64
        d2 = MetidaNCA.DoseTime(100, 0, 12)
        @test typeof(d2.time) == Float64
        u  = MetidaNCA.upkimport([0, 1, 2], [1.0, 2.0, 6.0], [1.0, 2.0, 2.0], [1.0, 2.0, 3.0])
        @test typeof(MetidaNCA.getdosetime(u).time) == Float64
    end

    @testset "  Analytical BLQ and missing policy                     " begin
        time = collect(0.0:7.0)
        conc = [NaN, 10.0, NaN, 8.0, 4.0, 2.0, NaN, NaN]
        rule = MetidaNCA.LimitRule(lloq = 1.0, btmax = 0.0, atmax = 0.0,
            replace_blq = true, drop_missing = true)
        subject = MetidaNCA.pkimport(time, conc;
            dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0, tau = 7.0))
        result = MetidaNCA.nca!(subject; limitrule = rule,
            partials = [(0, 5), (0, 6), (0, 7), (4, 6), (5, 7)])
        @test result[:Cmax] == 10.0
        @test result[:Tmax] == 1.0
        @test result[:Clast] == 2.0
        @test result[:Tlast] == 5.0
        @test result[:AUClast] == 23.0
        @test result[:AUCall] == 24.0
        @test result[:AUCtau] == 24.0
        @test result[:Ctau] == 0.0
        @test result[:Ctaumin] == 0.0
        @test result[:Kel] ≈ log(2)
        @test result[:AUC_0_5] == 23.0
        @test result[:AUC_0_6] == 24.0
        @test result[:AUC_0_7] == 24.0
        @test result[:AUC_4_6] == 4.0
        @test result[:AUC_5_7] == 1.0
        @test result.options[:limitrule] === rule
        @test result.options[:obsname] == MetidaNCA.NCARESOBS
        @test isequal(MetidaNCA.getobs(subject), conc)

        missing_conc = Union{Missing, Float64}[NaN, 10.0, missing, 8.0, 4.0, 2.0, NaN, NaN]
        missing_result = MetidaNCA.nca(time, missing_conc; limitrule = rule)
        @test missing_result[:AUClast] == 32.0
        @test missing_result[:AUCall] == 33.0

        increasing = MetidaNCA.nca([0.0, 1.0, 2.0], [0.0, 2.0, 4.0];
            dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0, tau = 3.0))
        @test !haskey(increasing.result, :AUCtau)
        @test !haskey(increasing.result, :Ctau)

        # The concentration 4 must not be confused with the trailing-BLQ index 4.
        collision = MetidaNCA.nca([0.0, 1.0, 2.0, 3.0], [0.0, 10.0, 4.0, NaN])
        @test collision[:Tlast] == 2.0
        @test collision[:Clast] == 4.0
        @test collision[:AUClast] == 12.0
        @test collision[:AUCall] == 14.0
    end

    @testset "  Negative concentration policy                       " begin
        time = [0.0, 1.0, 3.0, 4.0]
        conc = [1.0, -2.0, 4.0, 2.0]
        dosetime = MetidaNCA.DoseTime(time = 0.0, tau = 4.0)
        subject = MetidaNCA.pkimport(time, conc; dosetime = dosetime)

        @test_throws ArgumentError MetidaNCA.nca!(subject; warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(subject; negative = :error, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(subject; negative = :invalid, warn = false)

        keep = MetidaNCA.nca!(subject; negative = :keep, warn = false)
        @test keep[:AUCall] == 4.5
        @test keep[:Obsnum] == 4
        @test keep[:Ctaumin] == -2.0
        @test keep.options[:negative] == :keep

        zeroed = MetidaNCA.nca!(subject; negative = :zero, warn = false)
        @test zeroed[:AUCall] == 7.5
        @test zeroed[:Obsnum] == 4
        @test zeroed[:Ctaumin] == 0.0
        @test zeroed.options[:negative] == :zero
        @test 1.0 ∉ zeroed.kelrange.kelexcl

        dropped = MetidaNCA.nca!(subject; negative = :drop, warn = false)
        @test dropped[:AUCall] == 10.5
        @test dropped[:Obsnum] == 3
        @test dropped[:Ctaumin] == 1.0
        @test dropped.options[:negative] == :drop
        @test MetidaNCA.getobs(subject) == conc
        @test MetidaNCA.gettime(subject) == time

        warned = @test_logs (:warn, "Negative concentrations preserved in NCA working data") MetidaNCA.nca!(subject; negative = :warn)
        @test warned[:AUCall] == keep[:AUCall]
        @test warned[:Ctaumin] == keep[:Ctaumin]
        @test warned.options[:negative] == :warn
        @test_logs MetidaNCA.nca!(subject; negative = :warn, warn = false)

        rule = MetidaNCA.LimitRule(lloq = 3.0, btmax = 0.0, atmax = 0.0)
        custom = MetidaNCA.nca!(subject; negative = :keep, limitrule = rule, warn = false)
        @test custom[:AUCall] == 3.0
        @test custom[:Ctaumin] == -2.0
        @test 1.0 ∉ custom.kelrange.kelexcl

        dataset_result = MetidaNCA.nca!(MetidaNCA.DataSet([subject]); negative = :drop, warn = false)
        @test dataset_result[1][:AUCall] == 10.5
        @test dataset_result[1].options[:negative] == :drop
        direct_result = MetidaNCA.nca(time, conc; negative = :zero, dosetime = dosetime, warn = false)
        @test direct_result[:AUCall] == 7.5
        @test direct_result.options[:negative] == :zero
        direct_warned = @test_logs (:warn, "Negative concentrations preserved in NCA working data") MetidaNCA.nca(time, conc; negative = :warn, dosetime = dosetime)
        @test direct_warned[:AUCall] == 4.5
        @test_logs MetidaNCA.nca(time, conc; negative = :warn, dosetime = dosetime, warn = false)

        terminal = MetidaNCA.nca([0.0, 1.0, 2.0, 3.0, 4.0], [-1.0, 8.0, 4.0, 2.0, 1.0]; negative = :keep, warn = false)
        @test terminal[:Kel] ≈ log(2)
        terminal_warned = @test_logs (:warn, "Negative concentrations preserved in NCA working data") MetidaNCA.nca([0.0, 1.0, 2.0, 3.0, 4.0], [-1.0, 8.0, 4.0, 2.0, 1.0]; negative = :warn)
        @test terminal_warned[:Kel] ≈ log(2)

        all_negative = MetidaNCA.nca([0.0, 1.0, 2.0], [-1.0, -2.0, -3.0]; negative = :keep, warn = false)
        @test all_negative[:AUCall] == -4.0
        @test all_negative[:Obsnum] == 3
        @test !haskey(all_negative.result, :Kel)
        @test !haskey(all_negative.result, :Clast)
        all_dropped = MetidaNCA.nca([0.0, 1.0, 2.0], [-1.0, -2.0, -3.0]; negative = :drop, warn = false)
        @test all_dropped[:Obsnum] == 0

        mixed = MetidaNCA.nca([0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
            Union{Missing, Float64}[1.0, -2.0, missing, NaN, 4.0, 2.0]; negative = :keep, warn = false)
        @test mixed[:AUCall] == 2.5
        @test mixed[:Obsnum] == 5

        unitful_subject = MetidaNCA.pkimport(time .* u"hr", conc .* u"mg/L";
            dosetime = MetidaNCA.DoseTime(time = 0.0u"hr", tau = 4.0u"hr"))
        unitful_keep = MetidaNCA.nca!(unitful_subject; negative = :keep, warn = false)
        @test unitful_keep[:AUCall] ≈ 4.5u"hr*mg/L"
        @test unitful_keep[:Ctaumin] == -2.0u"mg/L"
        unitful_zero = MetidaNCA.nca!(unitful_subject; negative = :zero, warn = false)
        @test unitful_zero[:AUCall] ≈ 7.5u"hr*mg/L"
        @test unitful_zero[:Ctaumin] == 0.0u"mg/L"
    end

    @testset "  Rlast and the profile with no measurable value      " begin
        st = [0.0, 1.0, 2.0,  6.0, 12.0, 18.0]
        et = [1.0, 2.0, 6.0, 12.0, 18.0, 24.0]
        cc = [1.0, 2.0, 2.0,  1.0,  1.0,  0.0]
        vl = [1.0, 2.0, 3.0,  3.0,  2.0,  2.0]
        s  = MetidaNCA.upkimport(st, et, cc, vl;
                 dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0))
        r  = MetidaNCA.nca!(s)
        # last measurable rate, not the trailing zero
        @test r[:Rlast] ≈ 1/3
        # AUClast stops at the mid-point of the last measurable interval
        @test r[:AUClast] == 17.125
        @test r[:AUCall]  == 18.125
        @test r[:AUCinf]   > r[:AUClast]

        # no measurable rate - terminal parameters are not calculated
        s0 = MetidaNCA.upkimport(st, et, zeros(6), vl;
                 dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0))
        r0 = MetidaNCA.nca!(s0)
        @test !haskey(r0.result, :Rlast)
        @test !haskey(r0.result, :AUClast)
        @test r0[:AUCall] == 0.0

        # no measurable concentration - no last quantifiable point or area
        sp = MetidaNCA.pkimport([0.0, 1.0, 2.0], zeros(3);
                 dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0))
        rp = MetidaNCA.nca!(sp)
        @test !haskey(rp.result, :Clast)
        @test !haskey(rp.result, :Tlast)
        @test !haskey(rp.result, :AUClast)
        @test rp[:AUCall] == 0.0
    end

    @testset "  subject without a valid observation                 " begin
        # BLQ observations are retained as zeros; last-quantifiable parameters
        # and elimination are undefined.
        s1 = MetidaNCA.pkimport([0.0, 1.0, 2.0], [NaN, NaN, NaN];
            dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0, tau = 2.0))
        r1 = MetidaNCA.nca!(s1)
        @test r1 isa MetidaNCA.NCAPKResult
        @test r1[:Cmax] == 0.0
        @test r1[:Tmax] == 0.0
        @test r1[:Obsnum] == 3
        @test r1[:AUCall] == 0.0
        @test r1[:AUCtau] == 0.0
        @test r1[:Cavg] == 0.0
        for p in (:Clast, :Tlast, :AUClast, :AUMClast, :Kel, :Cltau, :Fluc, :Fluctau)
            @test !haskey(r1.result, p)
        end
        # one observation left after filtering
        s2 = MetidaNCA.pkimport([0.0, 1.0, 2.0], [NaN, 5.0, NaN])
        @test MetidaNCA.nca!(s2) isa MetidaNCA.NCAPKResult
        # the same for pharmacodynamics
        p1 = MetidaNCA.pdimport([0.0, 1.0, 2.0], [NaN, NaN, NaN]; bl = 1.0, th = 2.0)
        @test MetidaNCA.nca!(p1) isa MetidaNCA.NCAPDResult
        # a data set with such a subject still gives a result for every subject
        pkd = deepcopy(pkdata2)
        pkd[pkd.Subject .== 1, :Concentration] .= NaN
        ds  = MetidaNCA.pkimport(pkd, :Time, :Concentration, [:Subject, :Formulation])
        @test length(MetidaNCA.nca!(ds)) == length(ds)
    end

    #=
    # DEPRECATED 
    @testset "  limitrule as an import keyword                       " begin
        lr = MetidaNCA.LimitRule(lloq = 5.0, btmax = 0.0, atmax = 0.0)
        s1 = MetidaNCA.pkimport([0.0, 1.0, 2.0, 3.0], [0.0, 10.0, 5.0, 1.0]; limitrule = lr)
        @test MetidaNCA.getobs(s1) == [0.0, 10.0, 0.0, 0.0]
        # the keyword gives the same as applying the rule after import
        s2  = MetidaNCA.pkimport(lloqpk, :Time, :Concentration; limitrule = lr)
        s2r = MetidaNCA.pkimport(lloqpk, :Time, :Concentration)
        MetidaNCA.applylimitrule!(s2r, lr)
        @test isequal(MetidaNCA.getobs(s2), MetidaNCA.getobs(s2r))

        ds  = MetidaNCA.pkimport(lloqpk, :Time, :Concentration, [:Subject, :Formulation];
                                 limitrule = lr)
        dsr = MetidaNCA.pkimport(lloqpk, :Time, :Concentration, [:Subject, :Formulation])
        MetidaNCA.applylimitrule!(dsr, lr)
        @test all(i -> isequal(MetidaNCA.getobs(ds[i]), MetidaNCA.getobs(dsr[i])), 1:length(ds))
    end
    =#

    @testset "  show methods                                        " begin
        io = IOBuffer()
        # route and infusion rate
        show(io, MetidaNCA.DoseTime(dose = 100.0, time = 0.0, rate = 10.0, route = :iv))
        @test occursin("Rate", String(take!(io)))
        # subject type lines and the skipped-subject message
        ds = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
        show(io, ds)
        @test occursin("Pharmacokinetics subject", String(take!(io)))
        up = MetidaNCA.upkimport(upkdata, :st, :et, :conc, :vol, :subj)
        show(io, up)
        @test occursin("urine", String(take!(io)))
        pd = MetidaNCA.pdimport(pddata, :time, :obs, :subj; bl = 3.0, th = 1.5)
        show(io, pd)
        @test occursin("Pharmacodynamics", String(take!(io)))
        show(io, MetidaNCA.nca!(ds)[1])
        @test occursin("NCA result", String(take!(io)))
    end

    @testset "  plot scales and minconc                             " begin
        ds   = MetidaNCA.pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation])
        subj = ds[1]
        @test !isnothing(MetidaNCA.pkplot(subj; yscale = :log2))
        @test !isnothing(MetidaNCA.pkplot(subj; yscale = :ln))
        @test !isnothing(MetidaNCA.pkplot(subj; yscale = :log10))
        @test MetidaNCA.minconc(subj, true) > 0
        @test MetidaNCA.minconc(subj) >= 0
        @test MetidaNCA.maxconc(subj) > 0
    end

    @testset "  dose time other than zero                           " begin
        t  = [0.0, 1.0, 2.0, 4.0, 8.0, 12.0, 24.0]
        c  = [0.0, 5.0, 8.0, 6.0, 4.0, 2.5, 0.8]
        r0 = MetidaNCA.nca(t, c; dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0), adm = :ev, calcm = :lint, partials = [(20.0, 30.0)], prtext = :extr)
        r1 = MetidaNCA.nca(t .+ 100.0, c; dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 100.0), adm = :ev, calcm = :lint, partials = [(120.0, 130.0)], prtext = :extr)
        @test r0[:AUMCinf] ≈ r0[:AUMClast] + 24.0 * r0[:Clast] / r0[:Kel] + r0[:Clast] / r0[:Kel]^2
        for p in (:AUMCinf, :AUMCinf_pred, :MRTinf, :MRTinf_pred)
            @test r1[p] ≈ r0[p]
        end
        @test r1[Symbol("AUC_120.0_130.0")] ≈ r0[Symbol("AUC_20.0_30.0")]
        l0 = MetidaNCA.nca(t, c; dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 0.0), adm = :ev, calcm = :luldt, partials = [(4.0, 8.0)])
        l1 = MetidaNCA.nca(t .+ 100.0, c; dosetime = MetidaNCA.DoseTime(dose = 100.0, time = 100.0), adm = :ev, calcm = :luldt, partials = [(104.0, 108.0)])
        @test l0[Symbol("AUC_4.0_8.0")] ≈ 4 * (6 - 4) / log(6 / 4)
        @test l1[Symbol("AUC_104.0_108.0")] ≈ l0[Symbol("AUC_4.0_8.0")]
    end
end

# Import policy: NaN is BLQ, anything that is not a number is missing, the
# blq keyword sets the BLQ label, time values are unique within a subject.
@testset "  Import: BLQ, missing and time values                     " begin
    t4    = [0.0, 1.0, 2.0, 3.0]
    obsof = MetidaNCA.getobs

    @testset "  numeric column                                      " begin
        c = [0.0, NaN, 2.0, missing]
        @test isequal(obsof(MetidaNCA.pkimport(t4, c)), [0.0, NaN, 2.0, missing])
        @test isequal(obsof(MetidaNCA.pkimport(t4, c; blq = NaN)), [0.0, NaN, 2.0, missing])
        @test isequal(obsof(MetidaNCA.pkimport(t4, c; blq = NaN32)), [0.0, NaN, 2.0, missing])
        @test isequal(obsof(MetidaNCA.pkimport(t4, c; blq = "NaN")), [0.0, NaN, 2.0, missing])
        # a string label: NaN is not BLQ and becomes missing
        @test isequal(obsof(MetidaNCA.pkimport(t4, c; blq = "BLQ")), [0.0, missing, 2.0, missing])
        # integer values are converted to float
        @test eltype(obsof(MetidaNCA.pkimport(t4, [0, 10, 5, 1]; warn = false))) == Float64
        @test eltype(obsof(MetidaNCA.pkimport(t4, Int32[0, 10, 5, 1]; warn = false))) == Float64
        @test eltype(obsof(MetidaNCA.pkimport(t4, [0, 10, 5, 1]; blq = "NaN", warn = false))) == Float64
    end

    @testset "  string column                                       " begin
        s  = ["0", "BLQ", "1.5", "NaN", "abc", "", " 2 "]
        ts = collect(0.0:6.0)
        @test isequal(obsof(MetidaNCA.pkimport(ts, s; warn = false)),
                      [0.0, missing, 1.5, NaN, missing, missing, 2.0])
        @test isequal(obsof(MetidaNCA.pkimport(ts, s; blq = "BLQ", warn = false)),
                      [0.0, NaN, 1.5, missing, missing, missing, 2.0])
        @test isequal(obsof(MetidaNCA.pkimport(ts, s; blq = "NaN", warn = false)),
                      [0.0, missing, 1.5, NaN, missing, missing, 2.0])
        # the label is compared exactly: case and spaces matter
        @test ismissing(obsof(MetidaNCA.pkimport([0.0, 1.0], ["1", "BLQ "]; blq = "BLQ", warn = false))[2])
        @test ismissing(obsof(MetidaNCA.pkimport([0.0, 1.0], ["1", "blq"]; blq = "BLQ", warn = false))[2])
        # an empty label marks empty strings
        @test isnan(obsof(MetidaNCA.pkimport([0.0, 1.0], ["1", ""]; blq = "", warn = false))[2])
        # missing in a string column stays missing
        @test isequal(obsof(MetidaNCA.pkimport(t4, Union{Missing, String}["0", missing, "BLQ", "2"];
                                               blq = "BLQ", warn = false)),
                      [0.0, missing, NaN, 2.0])
    end

    @testset "  columns read by CSV                                 " begin
        txt = "Subject,Time,C\n1,0,BLQ\n1,1,10\n1,2,5\n1,3,BLQ\n"
        for pool in (false, true)
            df = CSV.read(IOBuffer(txt), DataFrame; pool = pool)
            s  = MetidaNCA.pkimport(df, :Time, :C, :Subject; blq = "BLQ", warn = false)[1]
            @test isequal(obsof(s), [NaN, 10.0, 5.0, NaN])
        end
    end

    @testset "  table forms and several observation columns         " begin
        df = DataFrame(Subject = [1, 1, 1, 1, 2, 2, 2, 2],
                       Time    = [3.0, 0.0, 1.0, 2.0, 0.0, 1.0, 2.0, 3.0],
                       C1      = ["BLQ", "BLQ", "10", "5", "0", "8", "NaN", "abc"],
                       C2      = [1.0, NaN, 2.0, 1.0, 0.0, 1.0, NaN, 0.5])
        df0 = deepcopy(df)
        ds  = MetidaNCA.pkimport(df, :Time, [:C1, :C2], :Subject; blq = "BLQ", warn = false)
        # observations follow the sorted time values
        @test MetidaNCA.gettime(ds[1]) == [0.0, 1.0, 2.0, 3.0]
        @test isequal(MetidaNCA.getobs(ds[1], :C1), [NaN, 10.0, 5.0, NaN])
        @test isequal(MetidaNCA.getobs(ds[1], :C2), [missing, 2.0, 1.0, 1.0])
        @test isequal(MetidaNCA.getobs(ds[2], :C1), [0.0, 8.0, missing, missing])
        # the default label keeps NaN in the numeric column
        ds2 = MetidaNCA.pkimport(df, :Time, [:C1, :C2], :Subject; warn = false)
        @test isequal(MetidaNCA.getobs(ds2[1], :C2), [NaN, 2.0, 1.0, 1.0])
        @test isequal(MetidaNCA.getobs(ds2[2], :C1), [0.0, 8.0, NaN, missing])
        # one subject from a table, and the keyword form
        s1 = MetidaNCA.pkimport(df[1:4, :], :Time, :C1; blq = "BLQ", warn = false)
        @test isequal(obsof(s1), [NaN, 10.0, 5.0, NaN])
        s2 = MetidaNCA.pkimport(df[1:4, :]; time = :Time, conc = :C1, blq = "BLQ", warn = false)
        @test isequal(obsof(s2), [NaN, 10.0, 5.0, NaN])
        # the source table is not changed
        @test isequal(df, df0)
    end

    @testset "  blq keyword values                                  " begin
        @test_throws ErrorException MetidaNCA.pkimport(t4, [0.0, 1.0, 2.0, 3.0]; blq = 0.0)
        @test_throws ErrorException MetidaNCA.pkimport(t4, [0.0, 1.0, 2.0, 3.0]; blq = 1)
        @test_throws ErrorException MetidaNCA.pkimport(t4, [0.0, 1.0, 2.0, 3.0]; blq = missing)
        @test_throws ErrorException MetidaNCA.pkimport(DataFrame(S = [1, 1], T = [0.0, 1.0], C = [0.0, 1.0]),
                                                       :T, :C, :S; blq = 0.5)
  
        @test MetidaNCA.checkblq(nothing) === nothing
        @test isequal(obsof(MetidaNCA.pkimport(t4, [0.0, NaN, 2.0, 1.0]; blq = nothing)),
                             [0.0, missing, 2.0, 1.0])

        @test isnan(obsof(MetidaNCA.pkimport(t4, ["0", "BLQ", "2", "1"];
                                                    blq = strip(" BLQ "), warn = false))[2])
        @test isnan(obsof(MetidaNCA.pkimport(t4, ["0", "BLQ", "2", "1"];
                                                    blq = String7("BLQ"), warn = false))[2])
    end

    @testset "  element types without a checkobsvec method          " begin
        # Review: these columns were imported by 0.8.0 and now raise a
        # MethodError (Vector{Any} is what XLSX gives for a mixed column)
        @test isequal(obsof(MetidaNCA.pkimport(t4, Any[0.0, "BLQ", 1.5, missing]; blq = "BLQ", warn = false)),
                             [0.0, NaN, 1.5, missing])
        @test obsof(MetidaNCA.pkimport(t4, Any[0.0, 1.0, 1.5, 0.5]; warn = false)) == [0.0, 1.0, 1.5, 0.5]
        @test isequal(obsof(MetidaNCA.pkimport(t4, Union{Float64, String}[0.0, "BLQ", 1.5, 0.5]; blq = "BLQ", warn = false)),
                             [0.0, NaN, 1.5, 0.5])
        @test all(ismissing, obsof(MetidaNCA.pkimport(t4, [missing, missing, missing, missing]; warn = false)))
        @test isequal(obsof(MetidaNCA.pkimport(t4, Union{Nothing, Float64}[0.0, nothing, 1.5, 0.5]; warn = false)),
                             [0.0, missing, 1.5, 0.5])
    end

    @testset "  integer and unitful columns with a string label     " begin
        # Review: with a string label integer values are not converted to
        # float, and nca! fails on an interior missing value
        @test eltype(obsof(MetidaNCA.pkimport(t4, [0, 10, 5, 1]; blq = "BLQ", warn = false))) <: Union{Missing, Float64}
        @test !isnothing(MetidaNCA.nca!(MetidaNCA.pkimport([0.0, 1.0, 2.0, 3.0, 4.0],
                                    Union{Missing, Int}[0, 10, missing, 4, 1]; blq = "BLQ", warn = false)))
        uc = [0.0, NaN, 2.0, 1.0] .* u"ng/mL"
        @test isnan(obsof(MetidaNCA.pkimport(t4 .* u"hr", uc; warn = false))[2])
        # Review: replace(vec, NaN => missing) does not match a unitful NaN
        @test ismissing(obsof(MetidaNCA.pkimport(t4 .* u"hr", uc; blq = "BLQ", warn = false))[2])
    end

    @testset "  duplicate time values                               " begin
        dd = DataFrame(Subject = [1, 1, 1, 1], Time = [0.0, 1.0, 1.0, 2.0], C = [0.0, 10.0, 11.0, 5.0])
        @test_throws ErrorException MetidaNCA.pkimport(dd, :Time, :C, :Subject)
        @test_throws "Not all time values is unique" MetidaNCA.pkimport(dd, :Time, :C, :Subject)
        @test_throws ErrorException MetidaNCA.pkimport(multtimepk, :Time, :Concentration, :Subject; warn = false)
        # Review: the other import forms accept repeated time values
        @test_throws ErrorException MetidaNCA.pkimport(dd, :Time, :C)
        @test_throws ErrorException MetidaNCA.pkimport(dd.Time, dd.C)
        @test try MetidaNCA.pdimport(dd, :Time, :C, :Subject; warn = false); false catch e; e isa ErrorException end
        @test_throws ErrorException MetidaNCA.pdimport(dd.Time, dd.C)
    end

    @testset "  NCA settings validation                             " begin
        pk = MetidaNCA.pkimport([0.0, 1, 2, 4, 8], [0.0, 10, 8, 4, 1]; warn = false)
        upk = MetidaNCA.upkimport([0.0, 1], [1.0, 2], [10.0, 5.0], [100.0, 100.0]; warn = false)
        pd = MetidaNCA.pdimport([0.0, 1, 2], [1.0, 2.0, 3.0]; warn = false)

        @test_throws ArgumentError MetidaNCA.nca!(pk; this_is_unknown_kwarg = 42, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(upk; this_is_unknown_kwarg = 42, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(pd; this_is_unknown_kwarg = 42, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(pk; calcm = :not_a_method, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(pk; intpm = :not_a_method, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(pk; adm = :not_a_route, warn = false)
        @test_throws ArgumentError MetidaNCA.nca!(pk; prtext = :not_a_method, partials = [(1.0, 2.0)], warn = false)
        @test_throws ArgumentError MetidaNCA.auc([0.0, 1.0], [1.0, 2.0]; calcm = :not_a_method)

        @test MetidaNCA.validobsn([0.0], [-1.0], false) == 1
        @test MetidaNCA.validobsn([0.0], [-1.0], true) == 0
        for value in (-1.0, Inf, -Inf)
            invalid = MetidaNCA.pkimport([0.0, 1.0], [1.0, value]; warn = false)
            @test_throws ArgumentError MetidaNCA.nca!(invalid; warn = false)
        end
        @test_throws ArgumentError MetidaNCA.pkimport([0.0, Inf], [1.0, 2.0]; warn = false)
        @test_nowarn MetidaNCA.nca!(MetidaNCA.pdimport([0.0, 1.0, 2.0], [-1.0, 2.0, 3.0]; warn = false))

        ds = MetidaNCA.DataSet([pk])
        @test_throws ArgumentError MetidaNCA.nca!(ds; this_is_unknown_kwarg = 42, warn = false)
        @test_throws ArgumentError MetidaNCA.nca([0.0, 1, 2, 4, 8], [0.0, 10, 8, 4, 1];
            this_is_unknown_kwarg = 42, warn = false)
    end

    @testset "  warnings                                            " begin
        @test_logs (:warn, "Some concentration values maybe not a number, try to fix.") (:warn, "Value x parsed as missing") MetidaNCA.pkimport(t4, ["0", "BLQ", "2", "x"]; blq = "BLQ")
        @test_logs (:warn, "Some concentration values maybe not a number, try to fix.") (:warn, "Value BLQ parsed as missing") MetidaNCA.pkimport(t4, ["0", "BLQ", "2", "1"])
        @test_logs (:warn, "Concentration values transformed to float.") MetidaNCA.pkimport(t4, [0, 1, 2, 3])
        @test_logs MetidaNCA.pkimport(t4, ["0", "BLQ", "2", "x"]; blq = "BLQ", warn = false)
    end

    @testset "  pharmacodynamic import                              " begin
        # no label by default: NaN becomes missing
        @test isequal(obsof(MetidaNCA.pdimport(t4, [0.0, NaN, 2.0, 1.0])), [0.0, missing, 2.0, 1.0])
        @test isequal(obsof(MetidaNCA.pdimport(t4, [0.0, NaN, 2.0, 1.0]; blq = NaN)), [0.0, NaN, 2.0, 1.0])
        @test isequal(obsof(MetidaNCA.pdimport(t4, ["0", "BLQ", "2", "1"]; blq = "BLQ", warn = false)),
                      [0.0, NaN, 2.0, 1.0])
        # Review: pdimport does not check blq, a number is taken as NaN
        @test try MetidaNCA.pdimport(t4, [0.0, NaN, 2.0, 1.0]; blq = 5.0); false catch e; e isa ErrorException end
        # Review: the vector and one-subject forms do not sort time values
        @test MetidaNCA.gettime(MetidaNCA.pdimport([2.0, 0.0, 1.0, 3.0], [3.0, 0.0, 5.0, 1.0])) == [0.0, 1.0, 2.0, 3.0]
    end

    @testset "  BLQ label through nca(...)                          " begin
        df = DataFrame(Time = [0.0, 1.0, 2.0, 3.0, 4.0], C = ["BLQ", "10", "5", "2", "BLQ"])
        # Review: nca(...) does not pass blq to pkimport, the keyword goes to
        # nca! and is ignored, so the labels become missing
        @test isequal(MetidaNCA.getobs(MetidaNCA.nca(df, :Time, :C; blq = "BLQ", warn = false).data)[1], NaN)
    end

    @testset "  BLQ and missing in the analysis                     " begin
        tn = [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0]
        cn = [0.0, 5.0, 12.0, 10.0, 6.0, 3.5, 2.0, 1.0]
        # The default zero-replacement rule distinguishes BLQ from missing.
        # Leading BLQ at dose time is equivalent to the inserted zero dose point;
        # internal and trailing BLQ have different area semantics.
        #=
        for pos in (1, 5, 8)
            cb = Vector{Union{Missing, Float64}}(cn); cb[pos] = NaN
            cm = Vector{Union{Missing, Float64}}(cn); cm[pos] = missing
            rb = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cb))
            rm_ = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cm))
            for p in (:AUClast, :AUCall, :Cmax, :Tlast, :Kel)
                @test isequal(rb[p], rm_[p])
            end
        end
        =#
        cb = Vector{Union{Missing, Float64}}(cn); cb[1] = NaN
        cm = Vector{Union{Missing, Float64}}(cn); cm[1] = missing
        rb = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cb))
        rm_ = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cm))
        @test isequal(rb[:AUClast], rm_[:AUClast])
        @test isequal(rb[:AUCall], rm_[:AUCall])
        @test isequal(rb[:Cmax], rm_[:Cmax])
        @test isequal(rb[:Tlast], rm_[:Tlast])
        @test isequal(rb[:Kel], rm_[:Kel])


        cb = Vector{Union{Missing, Float64}}(cn); cb[5] = NaN
        cm = Vector{Union{Missing, Float64}}(cn); cm[5] = missing
        rb = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cb))
        rm_ = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cm))
        @test rb[:AUClast] < rm_[:AUClast]
        @test rb[:AUCall] < rm_[:AUCall]
        @test isequal(rb[:Cmax], rm_[:Cmax])
        @test isequal(rb[:Tlast], rm_[:Tlast])
        @test isequal(rb[:Kel], rm_[:Kel])


        cb = Vector{Union{Missing, Float64}}(cn); cb[8] = NaN
        cm = Vector{Union{Missing, Float64}}(cn); cm[8] = missing
        rb = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cb))
        rm_ = MetidaNCA.nca!(MetidaNCA.pkimport(tn, cm))
        @test isequal(rb[:AUClast], rm_[:AUClast])
        @test rb[:AUCall] > rm_[:AUCall]
        @test isequal(rb[:Cmax], rm_[:Cmax])
        @test isequal(rb[:Tlast], rm_[:Tlast])
        @test isequal(rb[:Kel], rm_[:Kel])

        #=
        # pkimport not accept limitrule
        c  = Union{Missing, String}["BLQ", "10", missing, "5", "2", "BLQ"]
        tl = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
        s1 = MetidaNCA.pkimport(tl, c; blq = "BLQ", warn = false, limitrule = MetidaNCA.LimitRule(replace_blq = true, btmax = 0.0, atmax = NaN))
        @test obsof(s1) == [0.0, 10.0, 0.0, 5.0, 2.0, 0.0]
        s2 = MetidaNCA.pkimport(tl, c; blq = "BLQ", warn = false,
                                limitrule = MetidaNCA.LimitRule(lloq = 2.0, btmax = 0.0, atmax = NaN))
        @test isequal(obsof(s2), [NaN, 10.0, missing, 5.0, NaN, NaN])
        s3 = MetidaNCA.pkimport(tl, c; blq = "BLQ", warn = false,
                                limitrule = MetidaNCA.LimitRule(nan = 0.0, lloq = 1.0, btmax = 0.0, atmax = NaN))
        @test isequal(obsof(s3), [0.0, 10.0, NaN, 5.0, 2.0, NaN])
        s4 = MetidaNCA.pkimport(tl, c; blq = "BLQ", warn = false, limitrule = MetidaNCA.LimitRule(rm = true))
        @test obsof(s4) == [10.0, 5.0, 2.0]
        @test MetidaNCA.gettime(s4) == [1.0, 3.0, 4.0]
        =#
    end
end


include("tableprint_test.jl")

include("luldt_test.jl")

include("reference_testset.jl")

