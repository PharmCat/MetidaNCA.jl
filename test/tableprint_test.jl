function tableprint_string(args...; kwargs...)
    io = IOBuffer()
    MetidaNCA._pretty_table(io, args...; kwargs...)
    return String(take!(io))
end

@testset "Internal compact table rendering                           " begin
    @test MetidaNCA._siground(3, 4) === 3
    @test MetidaNCA._siground("value", 4) == "value"
    table = MetidaNCA.metida_table([1, 2, 3], [0.0, 1, 2], [0.0, 10, 5]; names = (:N, :Time, :Observations))
    expected = " ------- --------- -------------- \n" *
        "      N      Time   Observations\n" *
        "  Int64   Float64        Float64\n" *
        " ------- --------- -------------- \n" *
        "      1       0.0            0.0\n" *
        "      2       1.0           10.0\n" *
        "      3       2.0            5.0\n" *
        " ------- --------- -------------- \n"
    @test tableprint_string(table) == expected

    empty_table = MetidaNCA.metida_table(Float64[], Float64[]; names = (:Start, :End))
    @test tableprint_string(empty_table; header = ["Strat time", "End time"]) == " ------------ ---------- \n  Strat time   End time\n ------------ ---------- \n"

    dict = Dict{Symbol, Any}(:A => 1.25, :LongParameter => missing)
    @test tableprint_string(dict) == " --------------- --------- \n      Parameter     Value\n --------------- --------- \n              A      1.25\n  LongParameter   missing\n --------------- --------- \n"

    values = MetidaNCA.metida_table([1.23456789, 2.0], ["x", "long"]; names = (:Value, :Text))
    formatted = tableprint_string(values; formatter = MetidaNCA.ft_siground(4))
    @test occursin("1.235", formatted)
    @test !occursin("1.234567", formatted)
    @test occursin("Float64", formatted)
    @test occursin("String", formatted)

    missing_table = MetidaNCA.metida_table(Union{Missing, Float64}[1.0, missing], [NaN, 2.0]; names = (:A, :B))
    @test occursin("missing", tableprint_string(missing_table))
    @test occursin("NaN", tableprint_string(missing_table))

    unitful_table = MetidaNCA.metida_table([1.23456789, 2.0] .* u"ng/mL", [0.0, 1.0] .* u"hr"; names = (:Concentration, :Time))
    unitful_output = tableprint_string(unitful_table; formatter = MetidaNCA.ft_siground(4))
    @test occursin("1.235", unitful_output)
    @test occursin("ng", unitful_output)

    unicode_table = MetidaNCA.metida_table([-0.1], [0.9]; names = (:a, Symbol("r²")))
    unicode_output = tableprint_string(unicode_table; header = ["a", "r²"])
    @test occursin("r²", unicode_output)
    @test !occursin("Adjusted", unicode_output)
end

@testset "Subject and NCA table output                               " begin
    pk = MetidaNCA.pkimport([0.0, 1, 2], [0.0, 10.0, 5.0]; warn = false)
    upk = MetidaNCA.upkimport([0.0, 1], [1.0, 2], [10.0, 5.0], [100.0, 100.0])
    pd = MetidaNCA.pdimport([0.0, 1, 2], [1.0, 2.0, 3.0])
    result = MetidaNCA.nca!(pk)
    for object in (pk, upk, pd, result, MetidaNCA.getkeldata(result))
        output = sprint(show, object)
        @test !isempty(output)
        @test occursin("---", output)
    end

    verbose_pk = IOBuffer()
    MetidaNCA.nca!(pk; verbose = 3, io = verbose_pk, warn = false)
    @test occursin("AUC", String(take!(verbose_pk)))

    verbose_pd = IOBuffer()
    MetidaNCA.nca!(pd; verbose = 3, io = verbose_pd)
    @test occursin("Rmax", String(take!(verbose_pd)))
end
