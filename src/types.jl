abstract type AbstractNCAResult{T} <: AbstractSubjectResult{T} end
# Elimination data
struct KelData{S<:Number, E<:Number}
    s::Vector{S}
    e::Vector{E}
    a::Vector{Float64}
    b::Vector{Float64}
    r::Vector{Float64}
    ar::Vector{Float64}
    n::Vector{Int}
    function KelData(s::Vector{S}, e::Vector{E}, a::Vector{A}, b::Vector{B}, r, ar, n)::KelData where S <: Number where E <: Number where A where B
        new{S, E}(s, e, a, b, r, ar, n)::KelData
    end
    function KelData()::KelData
        KelData(Float64[], Float64[], Float64[], Float64[], Float64[], Float64[], Int[])
    end
end

function resize!(keldata::KelData)
    resize!(keldata, 0)
end
function resize!(keldata::KelData, i::Int)
    resize!(keldata.s, i)
    resize!(keldata.e, i)
    resize!(keldata.a, i)
    resize!(keldata.b, i)
    resize!(keldata.r, i)
    resize!(keldata.ar, i)
    resize!(keldata.n, i)
    keldata
end

function Base.push!(keldata::KelData, s, e, a, b, r, ar, n)
    push!(keldata.s, s)
    push!(keldata.e, e)
    push!(keldata.a, a)
    push!(keldata.b, b)
    push!(keldata.r, r)
    push!(keldata.ar, ar)
    push!(keldata.n, n)
end

function  Base.length(keldata::KelData)
    return length(keldata.a)
end

# Elimination settings
"""
    ElimRange(kelstart::T, kelend::T, kelexcl::Vector{T}) where T
    ElimRange(kelstart::T, kelend::T, kelauto::Bool, kelexcl::Vector{T}) where T
    ElimRange(;kelstart = 0.0, kelend = 0.0, kelauto = true, kelexcl = nothing)

Elimination settings for PK subject.

* `kelstart` - start time of the elimination range;
* `kelend` - end time of the elimination range;
* `kelauto` - if `true`, the elimination range is selected automatically; default `true`;
* `kelexcl` - vector of time points excluded from the elimination range; `nothing` (empty) by default.

In the three-argument form `kelauto` is set automatically: `false` if `kelstart < kelend`, otherwise `true`.

Keyword constructor defaults: `kelstart = 0.0`, `kelend = 0.0`, `kelauto = true`, `kelexcl = nothing` (converted to an empty `Float64` vector).

"""
mutable struct ElimRange{T}
    kelstart::T
    kelend::T
    kelauto::Bool
    kelexcl::Vector{T}
    function ElimRange(kelstart::T, kelend::T, kelauto::Bool, kelexcl::Vector{T})::ElimRange where T
        if !kelauto
            if kelend <= kelstart error("Start point: $(kelstart) end point: $(kelend), check that kelend > kelstart") end
        end
        if kelstart > kelend throw(ArgumentError("Kel start > kel end")) end
        if kelstart in kelexcl || kelend in kelexcl throw(ArgumentError("Kel start or kel end in exclusions")) end
        new{T}(kelstart, kelend, kelauto, kelexcl)::ElimRange
    end
    function ElimRange(kelstart::T, kelend::T, kelexcl::Vector{T})::ElimRange where T
        if kelstart < kelend
            kelauto = false
        else
            kelauto = true
        end
        if T <: Int return ElimRange(float(kelstart), float(kelend), kelauto, float.(kelexcl)) end
        return ElimRange(kelstart, kelend, kelauto, kelexcl)
    end
    function ElimRange(;kelstart = zero(Float64), kelend = zero(Float64), kelauto::Bool = true, kelexcl = nothing)
        exclusions = isnothing(kelexcl) ? () : Tuple(kelexcl)
        values = promote(kelstart, kelend, exclusions...)
        if first(values) isa Integer
            values = float.(values)
        end
        T = typeof(first(values))
        ElimRange(values[1], values[2], kelauto, T[values[3:end]...])
    end
end

function ElimRange(kelstart, kelend, kelauto::Bool, kelexcl::AbstractVector)
    values = promote(kelstart, kelend, Tuple(kelexcl)...)
    if first(values) isa Integer
        values = float.(values)
    end
    T = typeof(first(values))
    ElimRange(values[1], values[2], kelauto, T[values[3:end]...])
end

function ElimRange(kelstart, kelend, kelexcl::AbstractVector)
    values = promote(kelstart, kelend, Tuple(kelexcl)...)
    if first(values) isa Integer
        values = float.(values)
    end
    T = typeof(first(values))
    ElimRange(values[1], values[2], values[1] >= values[2], T[values[3:end]...])
end

abstract type AbstractCovariate end

struct ConstantCovariate{T} <: AbstractCovariate
    val::T
end
struct TimeVaryingCovariate{T} <: AbstractCovariate
    val::T
end
function makecovariate(v::AbstractVector)
    if length(v) == 1
        return ConstantCovariate(first(v))
    elseif all(x-> first(v) == x, v)
        return ConstantCovariate(first(v))
    else
        return TimeVaryingCovariate(v)
    end
end
value(v::AbstractCovariate) = v.val
Base.getindex(v::ConstantCovariate, ::Any) = v.val
Base.getindex(v::TimeVaryingCovariate, i) = v.val[i]
Base.length(::ConstantCovariate) = 1
Base.length(v::TimeVaryingCovariate) = length(value(v))

# Dose settings

_dtfloat(x) = x isa Integer ? float(x) : x
"""
    DoseTime(dose::D, time::T, tau::TAU) where D <: Number where T <: Number where TAU <: Number
    DoseTime(;dose = NaN, time = 0.0, tau = NaN, rate = 0.0, route = nothing)

Dose settings.

* `dose` - dose; default `NaN`;
* `time` - dose time; default `0.0`;
* `tau` - tau (τ) for steady-state calculation; default `NaN`;
* `rate` - infusion rate; default `0.0` (infusion administration is not implemented yet, the value is stored but not used in calculations);
* `route` - administration route; default `nothing`.

Dose time set 0 by default. Dose time can't be less than zero.
"""
struct DoseTime{D <: Number, T <: Number, TAU <: Number, R <: Number, RO}
    dose::D
    time::T
    tau::TAU
    rate::R
    route::RO
    function DoseTime(dose::D, time::T, tau::TAU, rate::R, route::RO) where D <: Number where T <: Number where TAU <: Number where R <: Number where RO
        if time < zero(T) throw(ArgumentError("Dose time can't be less zero!")) end
        new{D, T, TAU, R, RO}(dose, time, tau, rate, route)::DoseTime
    end
    function DoseTime(dose, time, tau)
        DoseTime(_dtfloat(dose), _dtfloat(time), _dtfloat(tau), 0.0, nothing)
    end
    function DoseTime(;dose = NaN, time = 0.0, tau = NaN, rate = 0.0, route = nothing)
        DoseTime(_dtfloat(dose), _dtfloat(time), _dtfloat(tau), _dtfloat(rate), route)
    end
end

function Base.convert(::Type{<: DoseTime{D,T,TAU,R,RO}}, x::DT) where D <: Number where T <: Number where TAU <: Number where R <: Number where RO where DT <: DoseTime
    DoseTime(one(D)*x.dose, one(T)*x.time, one(TAU)*x.tau, one(R)*x.rate, x.route)
end

function Base.convert(::Type{<: Union{DoseTime, Vector{DoseTime}}}, x::Vector{DT}) where DT <: DoseTime
    return Vector{DoseTime}(x)
end

#Base.first(x::DoseTime) = x

#function checkdosetime(dt::DoseTime)
#    true
#end
#function checkdosetime(::Nothing)
#    true
#end

function checkdosetime(dt::Vector{<:DoseTime})
    if length(dt) == 0 
        error("DoseTime can't be empty.") 
    elseif length(dt) == 1 
        return true
    else
        for i = 2:length(dt)
            if dt[i].time < dt[i-1].time return false end
        end
        return true
    end
end

# PK subject
"""
    PKSubject(time::Vector{T}, conc::O, covars::C, kelrange::ElimRange, dosetime::Vector{<:DoseTime}, id::Dict{Symbol, V} = Dict{Symbol, Any}()) where T <: Number where O where C where V
    PKSubject(time::Vector{T}, conc::O, kelrange::ElimRange, dosetime::Vector{<:DoseTime}, id::Dict{Symbol, V}) where T <: Number where O where V

Pharmacokinetic subject.

Fields:

* time::Vector{T} - time values;
* obs::O - observations; a vector for a single observation channel, or a named collection (e.g. `Dict`) for multiple observation channels;
* covars::C - covariates (can be `nothing`);
* kelrange::ElimRange - elimination range settings;
* dosetime::Vector{DoseTime} - dose events; must be sorted by time;
* id::Dict{Symbol, V} - subject identifiers.

"""
mutable struct PKSubject{T <: Number, O, C <: Any, V <: Any} <: AbstractSubject
    time::Vector{T}
    obs::O
    covars::C
    kelrange::ElimRange
    dosetime::Vector{DoseTime}
    id::Dict{Symbol, V}
    function PKSubject(time::Vector{T}, conc::O, covars::C, kelrange::ElimRange, dosetime::Vector{<:DoseTime}, id::Dict{Symbol, V} = Dict{Symbol, Any}())  where T <: Number where O where C  where V
        if !checkdosetime(dosetime) error("DoseTime Vector should be sorted.") end
        new{T, O, C, V}(time, conc, covars, kelrange, dosetime, id)::PKSubject
    end
    function PKSubject(time::Vector{T}, conc, kelrange::ElimRange, dosetime::Vector{<:DoseTime}, id)  where T 
        PKSubject(time, conc, nothing, kelrange, dosetime, id)
    end

end

function Base.length(obj::T) where T <: AbstractSubject
    length(obj.time)
end


struct NCAOptions{P <: Union{AbstractVector, Nothing}}
    adm::Symbol
    calcm::Symbol
    intpm::Symbol
    partials::P
    prtext::Symbol
    verbose::Int
    warn::Bool
    io::IO
    modify!::Function
    function NCAOptions(adm, calcm, intpm, partials::P, prtext, verbose, warn, io, modify!) where P
        new{P}(adm, calcm, intpm, partials, prtext, verbose, warn, io, modify!)
    end
    function NCAOptions(;adm = :ev, calcm = :lint, intpm = :calcm, partials = nothing, prtext = :err, verbose  = 0, warn = true, io = stdout, modify! = identity)
        NCAOptions(adm, calcm, intpm, partials, prtext, verbose, warn, io, modify!) 
    end
end

"""
    NCAPKResult(subject::T, options, obsname::Symbol, keldata::KelData, kelrange::ElimRange, result::Dict{Symbol, U}) where T <: AbstractSubject where U

NCA PK/UPK results.

Fields:

* data::T
* options::Dict{Symbol}
* obsname::Symbol
* keldata::KelData
* kelrange::ElimRange
* result::Dict{Symbol, U}
"""
struct NCAPKResult{T, U} <: AbstractNCAResult{T}
    data::T
    options::Dict{Symbol}
    obsname::Symbol
    keldata::KelData
    kelrange::ElimRange
    result::Dict{Symbol, U}
    function NCAPKResult(subject::T, options, obsname::Symbol, keldata::KelData, kelrange::ElimRange, result::Dict{Symbol, U}) where T <: AbstractSubject where U 
        new{T, U}(subject, options, obsname, keldata, kelrange, result)
    end
    function NCAPKResult(subject, options, result)
        NCAPKResult(subject, options, NCARESOBS, KelData(), ElimRange(), result)
    end
end
"""
    NCAPDResult(subject::T, options, obsname::Symbol, result::Dict{Symbol, U}) where T <: AbstractSubject where U 

NCA PD results.

Fields:

* data::T
* options::Dict{Symbol}
* obsname::Symbol
* result::Dict{Symbol, U}
"""
struct NCAPDResult{T, U} <: AbstractNCAResult{T}
    data::T
    options::Dict{Symbol}
    obsname::Symbol
    result::Dict{Symbol, U}
    function NCAPDResult(subject::T, options, obsname::Symbol, result::Dict{Symbol, U}) where T <: AbstractSubject where U 
        new{T, U}(subject, options, obsname, result)
    end
    function NCAPDResult(subject, options, result)
        NCAPDResult(subject, options, NCARESOBS, result)
    end
end

"""
    LimitRule(lloq::T, btmax, atmax, replace_blq::Bool, drop_missing::Bool)

    LimitRule(lloq::Int, btmax, atmax, replace_blq::Bool, drop_missing::Bool)

    LimitRule(;replace_blq = true, lloq = 0, btmax = NaN, atmax = NaN,  drop_missing::Bool = false)

* `lloq` - LLOQ - low limit of quantification;
* `btmax` - value for points before Tmax;
* `atmax` - value for points after Tmax;
* `replace_blq` - if `true`, NaN and values < lloq are replaced with `btmax` (before Tmax) and `atmax` (after Tmax);
* `drop_missing` - if `true`, all missing values are dropped.

Rule for PK subject.

* STEP 1: if `replace_blq`, NaN or values < lloq are replaced with `btmax` and `atmax` values;
* STEP 2: if `drop_missing`, all missing values are dropped.

See also: [`applylimitrule!`](@ref)
"""
struct LimitRule{T<:Number}
    lloq::T
    btmax::T
    atmax::T
    replace_blq::Bool
    drop_missing::Bool
    # Need to rewrite intervals 
    # drop before dosetime
    # dosetieme - first
    # first - Cmax
    # aftet Cmax - last
    # first afer last
    # other 
    function LimitRule(lloq::T, btmax, atmax, replace_blq::Bool, drop_missing::Bool) where T <: Number
        new{T}(lloq, T(btmax), T(atmax), replace_blq, drop_missing)::LimitRule
    end
    function LimitRule(lloq::Int, btmax, atmax, replace_blq::Bool, drop_missing::Bool)
        new{Float64}(Float64(lloq), Float64(btmax), Float64(atmax), replace_blq, drop_missing)::LimitRule
    end
    function LimitRule(;replace_blq = true, lloq = 0, btmax = NaN, atmax = NaN,  drop_missing::Bool = false)
        LimitRule(lloq, btmax, atmax, replace_blq, drop_missing)
    end
end
#=
function isapplicable(lr::LimitRule)
    !isnan(lr.lloq) || !isnan(lr.nan) || lr.rm ? true : false
end
=#
#Urine PK subject
"""
    UPKSubject(time, conc, vol, kelrange, dosetime, id = Dict{Symbol, Any}())

Urine pharmacokinetic subject. `time` contains `(start, end)` collection intervals,
`conc` and `vol` contain concentrations and volumes for the same intervals.
Usually constructed by [`upkimport`](@ref), which sorts intervals and applies BLQ rules.
`kelrange` controls terminal-rate regression and `dosetime` stores dose information;
`id` contains subject identifiers.
"""
mutable struct UPKSubject{T <: Tuple{Number, Number}, O <: Union{Number, Missing}, VOL <: Union{Number, Missing}, V <: Any} <: AbstractSubject
    time::Vector{T}
    obs::Vector{O}
    vol::Vector{VOL}
    kelrange::ElimRange
    dosetime::Vector{DoseTime}
    #keldata::KelData
    id::Dict{Symbol, V}
    function UPKSubject(time::Vector{T}, conc::Vector{O}, vol::Vector{VOL}, kelrange::ElimRange, dosetime::AbstractVector{<:DoseTime}, id::Dict{Symbol, V} = Dict{Symbol, Any}()) where T <: Tuple{Number, Number} where O <: Union{Number, Missing} where VOL <: Union{Number, Missing} where V
        new{T, O, VOL, V}(time, conc, vol, kelrange, Vector{DoseTime}(dosetime), id)
    end
    function UPKSubject(time::AbstractVector{Tuple{S,E}}, conc::Vector, vol::Vector, kelrange::ElimRange, dosetime::AbstractVector{<:DoseTime}, id::Dict{Symbol, V}) where V where S where E
        ttype = promote_type(S, E)
        converted = Vector{Tuple{ttype, ttype}}(undef, length(time))
        for i = 1:length(time)
            converted[i] = (convert(ttype, time[i][1]), convert(ttype, time[i][2]))
        end
        UPKSubject(converted, conc, vol, kelrange, dosetime, id)
    end
    function UPKSubject(time, conc, vol, kelrange, dosetime::DoseTime, id = Dict{Symbol, Any}())
        UPKSubject(time, conc, vol, kelrange, [dosetime], id )
    end
end

# PD subject
"""
    PDSubject(time, conc, bl, th, dosetime, id = Dict{Symbol, Any}())

Pharmacodynamic subject with observation times `time`, responses `conc`, baseline
`bl` and threshold `th`. `dosetime` stores dose information and `id` contains
subject identifiers. Usually constructed by [`pdimport`](@ref).
"""
mutable struct PDSubject{T <: Number, O <: Union{Number, Missing}, V <: Any} <: AbstractSubject
    time::Vector{T}
    obs::Vector{O}
    bl::Float64
    th::Float64
    dosetime::DoseTime
    id::Dict{Symbol, V}
    function PDSubject(time::Vector{T}, conc::Vector{O}, bl, th, dosetime::DoseTime, id::Dict{Symbol, V} = Dict{Symbol, Any}()) where T <: Number where O <: Union{Number, Missing} where V
        new{T, O, V}(time, conc, bl, th, dosetime, id)::PDSubject
    end
    function PDSubject(time::Vector, conc::Vector, bl, th, id::Dict{Symbol, V}) where V
        PDSubject(time, conc, bl, th, DoseTime(), id)
    end
end





function gettime(subj::T) where T <: AbstractSubject
    getfield(subj, :time)
end
#
# GET OBSERVATION
#
function getobs(subj::T, obs::Symbol = NCARESOBS) where T <: PKSubject
    o = getfield(subj, :obs)
    if o isa AbstractVector
        return o
    elseif length(o) > 1 && obs == NCARESOBS 
        error("Multiple observation used. No name provided.")
    elseif length(o) == 1 && obs == NCARESOBS 
        return first(o)
    else
        return o[obs]
    end
end
function getobs(subj::T, obs::Symbol = NCARESOBS) where T <: AbstractSubject
    return getfield(subj, :obs)
end
function getobstype(subj::T, obs::Symbol = NCARESOBS) where T <: AbstractSubject
    return eltype(getobs(subj, obs))
end





function getfirstkey(subj::PKSubject)
    getfirstkey_(subj.obs)
end
function getfirstkey_(obsvals::AbstractVector)
    nothing
end
function getfirstkey_(obsvals)
    first(keys(obsvals))
end


function ismultobs(subj::PKSubject)
   ismultobs_(subj.obs)
end
function ismultobs_(obsvals::AbstractVector)
    false
end
function ismultobs_(obsvals)
    true
end

function obsnumber(subj::PKSubject)
   obsnumber_(subj.obs)
end
function obsnumber_(obsvals::AbstractVector)
    1
end
function obsnumber_(obsvals)
    length(obsvals)
end

function obsnames(subj::PKSubject)
   obsnames_(subj.obs)
end
function obsnames_(obsvals::AbstractVector)
    nothing
end
function obsnames_(obsvals)
    keys(obsvals)
end



struct NCAUnits{T, O, D, V}
    time::T
    obs::O
    dose::D
    vol::V
end

#=
function gettime(subj::PKSubject)
end
function getobs(subj::PKSubject)
end
function gettime(subj::UPKSubject)
end
function getobs(subj::UPKSubject)
end
=#
