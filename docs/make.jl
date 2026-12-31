using MetidaNCA
using Documenter, Weave, PrettyTables, CSV, DataFrames, LaTeXStrings 
#using DocumenterLaTeX

include("manual.jl")

include("validation.jl")

#v_out_path = joinpath(dirname(@__FILE__), "src", "validation_report.md")

makedocs(
        modules = [MetidaNCA],
        sitename = "MetidaNCA.jl",
        authors = "Vladimir Arnautov",
        pages = [
            "Home" => "index.md",
            "Examples" => "examples.md",
            "Details" => "details.md",
            "Policies" => [
                "Missing and BLQ" => "blq.md",
                "Negative concentrations" => "negative.md",
                "Extrapolation" => "extrapolation.md",
                "Terminal BLQ" => "terminal_blq.md",
                ],
            "Parameter list" => "parameters.md",
            "API" => "api.md"
            ],
        )


deploydocs(repo = "github.com/PharmCat/MetidaNCA.jl.git", devbranch = "main", forcepush = true
)
