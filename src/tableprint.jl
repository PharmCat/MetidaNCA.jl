function _pretty_table(io::IO, data; header = nothing, formatter = nothing)
    headerrows = if isnothing(header)
        nothing
    elseif header isa Tuple && all(x -> x isa AbstractArray, header)
        [string.(vec(row)) for row in header]
    else
        [string.(header)]
    end
    if data isa AbstractDict
        names  = isnothing(headerrows) ? ["Parameter", "Value"] : first(headerrows)
        cols   = Any[collect(keys(data)), collect(values(data))]
        stypes = false
    else
        table = Tables.columns(data)
        cols  = Any[Tables.getcolumn(table, name) for name in Tables.columnnames(table)]
        names = isnothing(headerrows) ? string.(Tables.columnnames(table)) : first(headerrows)
        stypes = isnothing(headerrows)
    end
    all(length(row) >= length(cols) for row in something(headerrows, [names])) || throw(ArgumentError("Header length does not match table columns"))
    ncols = length(cols)
    nrows = ncols == 0 ? 0 : length(first(cols))
    all(length(col) == nrows for col in cols) || throw(ArgumentError("Unequal column lengths"))

    cells = Vector{Vector{String}}(undef, ncols)
    for j = 1:ncols
        cells[j] = Vector{String}(undef, nrows)
        for i = 1:nrows
            value = cols[j][i]
            if !isnothing(formatter)
                value = formatter(value, i, j)
            end
            cells[j][i] = string(value)
        end
    end

    types = string.(eltype.(cols))
    widths = Vector{Int}(undef, ncols)
    aligns = Vector{Symbol}(undef, ncols)
    for j = 1:ncols
        widths[j] = isnothing(headerrows) ? textwidth(names[j]) : maximum(textwidth(row[j]) for row in headerrows)
        stypes && (widths[j] = max(widths[j], textwidth(types[j])))
        for cell in cells[j]
            widths[j] = max(widths[j], textwidth(cell))
        end
        aligns[j] = data isa AbstractDict || eltype(cols[j]) <: Number || all(x -> x isa Number, cols[j]) ? :right : :left
    end

    function printborder()
        for j = 1:ncols
            print(io, " ", "-"^(widths[j] + 2))
        end
        println(io, " ")
    end
    function printrow(values, header = false)
        for j = 1:ncols
            value = values[j]
            if aligns[j] == :right
                print(io, " ", lpad(value, widths[j] + 1))
            else
                print(io, " ", rpad(value, widths[j] + 1))
            end
            j < ncols && print(io, " ")
        end
        println(io)
    end

    ncols == 0 && return nothing
    printborder()
    if isnothing(headerrows)
        printrow(names, true)
    else
        for row in headerrows
            printrow(row, true)
        end
    end
    stypes && printrow(types)
    if nrows == 0
        printborder()
        return nothing
    end
    printborder()
    for i = 1:nrows
        printrow([cells[j][i] for j = 1:ncols])
    end
    printborder()
    return nothing
end
