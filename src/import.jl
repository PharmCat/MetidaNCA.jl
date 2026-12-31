# Fills dictionary d with indexes of individual values

function nonunique(v)
    cm = Dict{eltype(v), Int}()
    for x in v
        cm[x] = get(cm, x, 0) + 1
    end
    return [x for x in unique(v) if cm[x] > 1]
end

function checkuniquetime(timevals)
    allunique(timevals) && return nothing
    throw(ErrorException("Not all time values is unique ($(nonunique(timevals)))"))
end



parse_gkw(s::String) = [Symbol(s)]
parse_gkw(s::Symbol) = [s]
parse_gkw(s::AbstractVector{<:AbstractString}) = Symbol.(s)
parse_gkw(s::AbstractVector{Symbol}) = s


checkblq(blq::AbstractFloat)  = isnan(blq) ? NaN : error("Wrong BLQ value: $blq")
checkblq(blq::AbstractString) = blq == "NaN" ? NaN : blq
checkblq(::Nothing)           = nothing
checkblq(blq)                 = error("Wrong BLQ value: $blq")

obsvalue(x::Number, ::AbstractFloat)             = float(x)
obsvalue(x::Number, ::Any)                       = (y = float(x); isnan(y) ? missing : y)
obsvalue(s::AbstractString, blq::AbstractString) = s == blq ? NaN : obsvalue(tryparse(Float64, s), blq)
obsvalue(s::AbstractString, blq)                 = obsvalue(tryparse(Float64, s), blq)
obsvalue(::Any, ::Any)                           = missing

# Returns a new vector, `vec` is not changed.
function checkobsvec(vec::AbstractVector, warn, blq)
    b = checkblq(blq)
    T = nonmissingtype(eltype(vec))
    if warn
        T !== Union{} && T <: Integer && @warn "Concentration values transformed to float."
        T <: Number || @warn "Some concentration values maybe not a number, try to fix."
    end
    out = [obsvalue(x, b) for x in vec]
    if warn && !(T <: Number)
        for (x, y) in zip(vec, out)
            ismissing(y) && !ismissing(x) && !(x isa Number) && @warn "Value $x parsed as missing"
        end
    end
    return out
end


function checktimevec(vec::AbstractVector)
    timevals = identity.(vec)
    eltype(timevals) <: Number || error("Some time values not a number ($(eltype(timevals))))!")
    any(x -> !isfinite(x), timevals) && throw(ArgumentError("Time values must be finite"))
    return timevals
end

function checkvalues!(timevals_sp, obsvals; warn = true, blq = NaN)
    timevals = checktimevec(timevals_sp)
    
    obsvals = checkobsvec.(obsvals, warn, blq)
    
    timevals, obsvals
end

function makedosetimevec(::Nothing, v)
    [DoseTime(NaN, v, NaN)] 
end
function makedosetimevec(x::DoseTime, ::Any)
    [x] 
end
function makedosetimevec(x::AbstractVector{<: DoseTime}, ::Any) 
    x
end

"""
    pkimport(data, time, obs, sort;
        blq = NaN,
        covars = [],
        elimrange = nothing,
        dosetime = nothing,
        warn = true,
        units = nothing)

Import PK data from table `data`.

* `time` - time column;
* `obs` - concentration column(s);
* `sort` - subject sorting columns.

Returns a `DataSet` of `PKSubject`s grouped by the `sort` columns.

Keywords:
* `blq` - BLQ value, can be only `NaN` or a string label, by default `blq = NaN`;
* `covars` - covariate columns;
* `elimrange` - set elimination range settings;
* `dosetime` - set dose and dose time; `nothing` (default) creates a dose time of zero with dose `NaN`;
* `warn` - `false` to suppress warnings;
* `units` - `NCAUnits` attached to the resulting dataset metadata.

Time values must be unique within a subject; an error is raised otherwise. Observations are converted to float; BLQ values are stored as `NaN`, non-numeric values as `missing`. To process BLQ/missing values during the analysis use a [`LimitRule`](@ref) with [`nca!`](@ref) or [`applylimitrule!`](@ref) — the import functions do not accept `limitrule`.

!!! note

    BLQ replacement:
    1. `NaN` - internal representation of BLQ value;
    2. if `blq` is a string and values are strings - replace `"NaN"` -> `missing`, then the `blq` label -> `NaN`;
    3. if `blq` is a string and values are numeric - `NaN` -> `missing`, the `blq` label -> `NaN` (only for string values).

See also: [`ElimRange`](@ref), [`DoseTime`](@ref), [`LimitRule`](@ref).
"""
function pkimport(data, time, obs, sort;
    blq = NaN,
    covars = [],
    elimrange = nothing,
    dosetime = nothing, 
    warn = true, 
    nutcfunk = last,
    units::Union{Nothing, NCAUnits} = nothing)

    checkblq(blq)
    
    sort = parse_gkw(sort)
    obs  = parse_gkw(obs)

    if length(covars) > 0
        covars = parse_gkw(covars)
    end

    Tables.istable(data) || error("Data not a table!")

    cols   = Tables.columns(data)
    cdata  = Tuple(Tables.getcolumn(cols, y) for y in sort)
    d      = Dict{Tuple{eltype.(cdata)...}, Vector{Int}}()
    indsdict!(d, cdata)

    timec = Tables.getcolumn(data, time)
    #concc = Tables.getcolumn(data, obs)

    dosetime_ = makedosetimevec(dosetime, zero(eltype(timec)))

    if !checkdosetime(dosetime_)
        warn && @warn "DoseTime sorted..."
        sort!(dosetime_, by = x -> x.time)
    end

    any(isnanormissing, timec) && error("Some time values is NaN or Missing!")

    sdata = Vector{PKSubject}(undef, length(d))
    i = one(Int)
    korder = sort!(collect(keys(d)), by = k -> first(d[k]))
    @inbounds for k in korder
        v = d[k]
        timevals = view(timec, v)

        if  !allunique(timevals)
            nuv      = nonunique(timevals) # non unique values
            error("Subject: $k, Not all time values is unique ($nuv)!")
        end

        permute!(v, sortperm(timevals))
        timevals_spv = view(timec, v)
        obsvals_spv  = [view(Tables.getcolumn(data, y), v) for y in obs]

        timevals_sp, obsvals_sp = checkvalues!(timevals_spv, obsvals_spv; warn = warn, blq = blq)

        if length(covars) > 0
            covars_v = (; zip(covars, [makecovariate(Tables.getcolumn(data, y)[v]) for y in covars])...)
        else
            covars_v = nothing
        end
        if isnothing(elimrange)
            T_TYPE      = eltype(timevals_sp)
            zero_t_type = zero(T_TYPE)
            elimrange_ = ElimRange(zero_t_type, zero_t_type, true, T_TYPE[])
        else
            elimrange_ = deepcopy(elimrange)
        end
        sdata[i] = PKSubject(timevals_sp, (; zip(obs, obsvals_sp)...), covars_v, elimrange_,  dosetime_, Dict(sort .=> k))
        i += one(Int)
    end
    ds = DataSet(identity.(sdata))

    if !(isnothing(units)) ds.metadata[:units] = units end
    return ds
end
"""
    pkimport(data, time, obs;
        blq = NaN,
        elimrange = nothing,
        dosetime = nothing,
        id = Dict{Symbol, Any}(),
        warn = true)

Import single-subject PK data from tabular data `data`, `time` - time column, `obs` - concentration column(s).

Keywords are the same as for the `pkimport(data, time, obs, sort; ...)` method; `id` sets the subject identifier dictionary.
"""
function pkimport(data, time, obs; 
    blq = NaN, elimrange = nothing, dosetime = nothing, id = Dict{Symbol, Any}(), warn = true)
    
    checkblq(blq)
    
    obs   = parse_gkw(obs)

    obsvals = [copy(Tables.getcolumn(data, y)) for y in obs]

    timevals, obsvals = checkvalues!(Tables.getcolumn(data, time), obsvals; warn = warn, blq = blq)
    checkuniquetime(timevals)
    
    dosetime_ = makedosetimevec(dosetime, zero(eltype(timevals)))

    if length(timevals) > 1
        for i = 1:length(timevals)-1
            if timevals[i] > timevals[i+1]
                spt = sortperm(timevals)
                for o in obsvals
                    permute!(o, spt)
                end
                permute!(timevals, spt)
                break
            end
        end
    end
    if !checkdosetime(dosetime_)
        warn && @warn "DoseTime sorted..."
        sort!(dosetime_, by = x -> x.time)
    end

    if isnothing(elimrange)
        T = eltype(timevals)
        elimrange = ElimRange(zero(T), zero(T), true, T[])
    end
    pks = PKSubject(timevals, (; zip(obs, obsvals)...), elimrange,  dosetime_, id)

    pks
end
"""
    pkimport(time, obs;
        blq = NaN,
        obsname = NCARESOBS,
        elimrange = nothing,
        dosetime = nothing,
        id = Dict{Symbol, Any}(),
        warn = true)

Import single-subject PK data from time vector `time` and concentration vector `obs`.

Keywords: `blq` - BLQ value (`NaN` or a string label, default `NaN`); `obsname` - name of the observation; `elimrange` - elimination range settings; `dosetime` - dose and dose time (`nothing` default creates a dose time of zero with dose `NaN`); `id` - subject identifier dictionary; `warn` - `false` to suppress warnings.
"""
function pkimport(time, obs; 
    blq = NaN, obsname = NCARESOBS, elimrange = nothing, dosetime = nothing, id = Dict{Symbol, Any}(), warn = true)
    
    checkblq(blq)

    timevals = checktimevec(time)
    checkuniquetime(timevals)
   
    obsvals  = checkobsvec(copy(obs), warn, blq)

    dosetime_ = makedosetimevec(dosetime, zero(eltype(timevals)))

    if !checkdosetime(dosetime_)
        warn && @warn "DoseTime sorted..."
        sort!(dosetime_, by = x -> x.time)
    end

    if length(timevals) > 1
        for i = 1:length(timevals)-1
            if timevals[i] > timevals[i+1]
                spt = sortperm(timevals)
                permute!(obsvals, spt)
                permute!(timevals, spt)
                break
            end
        end
    end
    if isnothing(elimrange)
        T = eltype(timevals)
        elimrange = ElimRange(zero(T), zero(T), true, T[])
    end
    pks = PKSubject(timevals, NamedTuple{(obsname,)}((obsvals,)), elimrange, dosetime_, id)

    pks
end

"""
    pkimport(data; time, conc, sort = nothing, kwargs...)

Keyword-based form of [`pkimport`](@ref): imports PK data from table `data` using the `time` and `conc` column names.

If `sort` is `nothing` (default) a single `PKSubject` is returned; otherwise a `DataSet` of subjects grouped by the `sort` columns. All other keywords are forwarded to the corresponding positional methods.
"""
function pkimport(data; time, conc, sort = nothing, kwargs...)
    if isnothing(sort)
        return pkimport(data, time, conc; kwargs...)
    end
    return pkimport(data, time, conc, sort; kwargs...)
end

"""
    upkimport(data, stime, etime, conc, vol, sort; kwargs...)

Import urine PK data from table `data`, grouped by the `sort` columns.

* `stime` - start time column;
* `etime` - end time column;
* `conc` - concentration column;
* `vol` - volume column;
* `sort` - subject sorting columns.

Returns a `DataSet` of `UPKSubject`s. Other keywords (e.g. `blq`, `elimrange`, `dosetime`, `warn`) are forwarded to the single-subject method.
"""
function upkimport(data, stime, etime, conc, vol, sort; kwargs...)
    
    sort = parse_gkw(sort)

    cols   = Tables.columns(data)
    cdata  = Tuple(Tables.getcolumn(cols, y) for y in sort)
    d      = Dict{Tuple{eltype.(cdata)...}, Vector{Int}}()
    indsdict!(d, cdata)

    tnames = Symbol.(Tables.columns(data)) 
    isa(stime, Symbol) || stime in tnames || error("column Start Time ($stime) not found")
    isa(etime, Symbol) || etime in tnames || error("column End Time ($etime) not found")
    isa(conc, Symbol) || conc in tnames || error("column Concentration ($conc) not found")
    isa(vol, Symbol) || vol in tnames || error("column Volume ($vol) not found")

    stimec = Tables.getcolumn(data, stime)
    etimec = Tables.getcolumn(data, etime)
    concc = Tables.getcolumn(data, conc)
    volc = Tables.getcolumn(data, vol)

    any(isnanormissing, stimec) && error("Some Start Time values is NaN or Missing!")
    any(isnanormissing, etimec) && error("Some End Time values is NaN or Missing!")

    sdata = Vector{UPKSubject}(undef, length(d))
    i = one(Int)
    korder = sort!(collect(keys(d)), by = k -> first(d[k]))
    @inbounds for k in korder
        v = d[k]
        stimevals = view(stimec, v)
        etimevals = view(etimec, v)
        concvals  = view(concc, v)
        volvals   = view(volc, v)

        sdata[i] = upkimport(stimevals, etimevals, concvals, volvals; id = Dict(sort .=> k), kwargs...)
        i += one(Int)
    end
    return DataSet(identity.(sdata))
end
"""
    upkimport(data, stime, etime, conc, vol; kwargs...)

Import single-subject urine PK data from table `data`.

* `stime` - start time column;
* `etime` - end time column;
* `conc` - concentration column;
* `vol` - volume column.

Keywords are the same as for the `upkimport(stime, etime, conc, vol; ...)` method.
"""
function upkimport(data, stime, etime, conc, vol; kwargs...)
    upkimport(Tables.getcolumn(data, stime), Tables.getcolumn(data, etime), Tables.getcolumn(data, conc), Tables.getcolumn(data, vol); kwargs...)
end
function checkupkvalues(time, conc, vol)
    for i = 1:length(time)
        start, stop = time[i]
        isfinite(start) && isfinite(stop) || throw(ArgumentError("UPK interval $i must have finite boundaries ($start, $stop)"))
        stop > start || throw(ArgumentError("UPK interval $i must have end time greater than start time ($start, $stop)"))
        if conc[i] isa Number && !isnanormissing(conc[i])
            isfinite(conc[i]) || throw(ArgumentError("UPK concentration must be finite at interval $i"))
        end
        if vol[i] isa Number && !isnanormissing(vol[i])
            isfinite(vol[i]) || throw(ArgumentError("UPK volume must be finite at interval $i"))
            vol[i] <= zero(vol[i]) && throw(ArgumentError("UPK volume must be positive at interval $i"))
        end
    end
    return nothing
end

"""
    upkimport(stime, etime, conc, vol;
        blq = NaN,
        elimrange = nothing,
        dosetime = nothing,
        id = Dict{Symbol, Any}(),
        warn = true)

Import single-subject urine PK data from vectors:

* `stime` - start times;
* `etime` - end times;
* `conc` - concentrations;
* `vol` - volumes.

Keywords:
* `blq` - BLQ value, `NaN` (default) or a string label; BLQ is stored as `NaN`, other non-numeric values as `missing`;
* `elimrange` - elimination range settings;
* `dosetime` - dose and dose time; `nothing` (default) creates a zero dose time with dose `NaN`;
* `id` - subject identifier dictionary;
* `warn` - `false` to suppress warnings.

Start and end times must be consecutive (the start of each interval must equal the end of the previous one) and are sorted by start time. Every interval must have finite boundaries with `end > start`; infinite concentrations and non-positive or infinite volumes are rejected with `ArgumentError`. Negative concentrations are preserved at import so that [`nca!`](@ref) can apply its `negative` policy; the default `negative = :error` raises `ArgumentError` during calculation. If `elimrange = nothing` (default), an automatic range with the observation time type is created.
"""
function upkimport(stime, etime, conc, vol;
    blq = NaN, 
    elimrange = nothing,
    dosetime = nothing, 
    id = Dict{Symbol, Any}(), 
    warn = true)

    checkblq(blq)

    length(stime) == length(etime) == length(conc) == length(vol) || throw(ArgumentError("UPK start, end, concentration and volume vectors must have equal lengths"))
    any(x -> isnanormissing(x) || isinf(x), stime) && error("Some Start Time values is NaN, Inf or Missing!")
    any(x -> isnanormissing(x) || isinf(x), etime) && error("Some End Time values is NaN, Inf or Missing!")
    timeranges = collect(zip(stime, etime))
    sp = sortperm(stime)
    timevals_sp = timeranges[sp]
    concvals_sp = checkobsvec(conc[sp], warn && !(nonmissingtype(eltype(conc)) <: Number), blq)
    volvals_sp  = vol[sp]

    #if isnothing(dosetime) dosetime = DoseTime(NaN, zero(promote_type(eltype(stimec), eltype(etimec))), NaN) end

    time_type = promote_type(typeof(zero(eltype(stime))), typeof(zero(eltype(etime))))
    zerotime  = zero(time_type)
    if isnothing(dosetime)
        dosetime = DoseTime(NaN, zerotime, NaN*zerotime)
    else
        if !(time_type <: typeof(dosetime.time)) && !(time_type <: Real)
            warn && @warn "Type of dose time can be wrong... try to fix it"
            dosetime = DoseTime(dosetime.dose, dosetime.time*oneunit(time_type), dosetime.tau)
        end
    end


    if length(timevals_sp) > 1
        for c = 2:length(timevals_sp)
            timevals_sp[c][1] == timevals_sp[c-1][2] || error("Start time ($(timevals_sp[c][1])) for observation $c not equal End time ($(timevals_sp[c-1][2])) for observation $(c-1)!")
        end
    end
    checkupkvalues(timevals_sp, concvals_sp, volvals_sp)
    if isnothing(elimrange)
        elimrange = ElimRange(zerotime, zerotime, true, time_type[])
    end
    UPKSubject(timevals_sp, concvals_sp, volvals_sp, elimrange,  dosetime, id)
end

"""
    pdimport(data, time, obs, sort;
        blq = nothing,
        bl = 0,
        th = 0,
        dosetime = nothing,
        warn = true)

Import pharmacodynamic data from table:

* `data` - data table;
* `time` - observation time column;
* `obs` - observation value column;
* `sort` - subject sorting columns.

Returns a `DataSet` of `PDSubject`s grouped by the `sort` columns.

Keywords:

* `blq` - BLQ value, `nothing` (default) or a string label; unlike `pkimport`/`upkimport` the default is `nothing`, so only string labels mark BLQ values (stored as `NaN`), other non-numeric values become `missing`;
* `bl` - baseline, 0 by default;
* `th` - threshold, 0 by default;
* `dosetime` - dose time; `nothing` (default) creates a zero dose time with dose `NaN`;
* `warn` - `false` to suppress warnings.

Time values must be unique within a subject; an error is raised otherwise.
"""
function pdimport(data, time, obs, sort; 
    blq = nothing, 
    bl = 0, 
    th = 0, 
    dosetime::Union{Nothing, DoseTime} = nothing, 
    warn = true)
    
    sort = parse_gkw(sort)

    Tables.istable(data) || error("Data not a table!")

    cols   = Tables.columns(data)
    cdata  = Tuple(Tables.getcolumn(cols, y) for y in sort)
    d      = Dict{Tuple{eltype.(cdata)...}, Vector{Int}}()
    indsdict!(d, cdata)

    timec = Tables.getcolumn(data, time)
    obsc  = Tables.getcolumn(data, obs)

    if isnothing(dosetime) dosetime = DoseTime(NaN, zero(eltype(timec)), NaN) end

    any(isnanormissing, timec) && error("Some time values is NaN or Missing!")

    sdata = Vector{PDSubject}(undef, length(d))
    i = one(Int)
    korder = sort!(collect(keys(d)), by = k -> first(d[k]))
    @inbounds for k in korder
        v = d[k]
        timevals = timec[v]
        obsvals  = obsc[v]

        if  !allunique(timevals)
            nuv      = nonunique(timevals) # non unique values
            error("Subject: $k, Not all time values is unique ($nuv)!")
        end
        sp = sortperm(timevals)
        timevals_spv = checktimevec(view(timevals, sp))
        obsvals_spv  = checkobsvec(obsvals[sp], warn, blq)
        sdata[i]     = PDSubject(timevals_spv, obsvals_spv, bl, th, dosetime, Dict(sort .=> k))
        i += one(Int)
    end
    ds = DataSet(identity.(sdata))

    ds
end

"""
    pdimport(data, time, obs;
        blq = nothing,
        bl = 0,
        th = 0,
        id = Dict{Symbol, Any}(),
        warn = true)

Import single-subject PD data from tabular data `data`, `time` - time column, `obs` - observations column.

Keywords are the same as for the `pdimport(data, time, obs, sort; ...)` method, plus `id` for the subject identifier dictionary.
"""
function pdimport(data, time, obs; blq = nothing, bl = 0, th = 0, dosetime::Union{Nothing, DoseTime} = nothing, id = Dict{Symbol, Any}(), warn = true)

    timevals = checktimevec(Tables.getcolumn(data, time))
    checkuniquetime(timevals)
    obsvals  = checkobsvec(copy(Tables.getcolumn(data, obs)), warn, blq)
    if isnothing(dosetime) dosetime = DoseTime(NaN, zero(eltype(timevals)), NaN) end

    spt = sortperm(timevals)
    permute!(obsvals, spt)
    permute!(timevals, spt)

    pds = PDSubject(timevals, obsvals, bl, th, dosetime, id)

    pds
end
"""
    pdimport(time, obs;
        blq = nothing,
        bl = 0,
        th = 0,
        id = Dict{Symbol, Any}(),
        warn = true)

Import single-subject PD data from time vector `time` and observations vector `obs`.

Keywords are the same as for the `pdimport(data, time, obs; ...)` method.
"""
function pdimport(time, obs; blq = nothing, bl = 0, th = 0, dosetime::Union{Nothing, DoseTime} = nothing, id = Dict{Symbol, Any}(), warn = true)
    timevals = checktimevec(time)
    checkuniquetime(timevals)
    obsvals  = checkobsvec(copy(obs), warn, blq)
    if isnothing(dosetime) dosetime = DoseTime(NaN, zero(eltype(timevals)), NaN) end

    spt = sortperm(timevals)
    permute!(obsvals, spt)
    permute!(timevals, spt)

    pds = PDSubject(timevals, obsvals, bl, th, dosetime, id)

    pds
end
