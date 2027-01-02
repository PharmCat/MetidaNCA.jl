# Pharmacokinetics
# Makoid C, Vuchetich J, Banakar V. 1996-1999. Basic Pharmacokinetics.

const NCA_CALC_METHODS = (:lint, :logt, :luld, :luldt)
const NCA_NEGATIVE_MODES = (:keep, :zero, :drop, :error, :warn)

function checkncakwargs(kwargs)
    isempty(kwargs) || throw(ArgumentError("Unsupported NCA keyword arguments: $(join(sort!(collect(keys(kwargs))), ", "))"))
    return nothing
end

function checkncamethod(calcm)
    calcm in NCA_CALC_METHODS || throw(ArgumentError("Unsupported AUC calculation method: $calcm"))
    return nothing
end

function checkncasettings(adm, calcm, intpm, prtext)
    adm in (:ev, :iv) || throw(ArgumentError("Unsupported administration route: $adm"))
    checkncamethod(calcm)
    if !isnothing(intpm) && intpm != :calcm && !(intpm in NCA_CALC_METHODS)
        throw(ArgumentError("Unsupported interpolation method: $intpm"))
    end
    if !isnothing(prtext) && !(prtext in (:err, :nan, :last, :extr, :pred))
        throw(ArgumentError("Unsupported partial extrapolation method: $prtext"))
    end
    return nothing
end


function validobs(obs::T, dropnegative::Bool = true) where T
    !(ismissing(obs) || (dropnegative && obs < zero(T)) || obs == one(T)*Inf || obs == -one(T)*Inf)
end
function validobsn(time::Vector, obs::Vector, dropnegative::Bool = true) #?
    if length(time) != length(obs) 
        error("Vector length `time` not equal `obs`") 
    end
    n = 0
    @inbounds for i = 1:length(time)
        if !ismissing(time[i]) && isfinite(time[i]) && validobs(obs[i], dropnegative) n+=1 end
    end
    n
end

function checkpkinput(time, obs)
    length(time) == length(obs) || throw(ArgumentError("Vector length `time` not equal `obs`"))
    for i in eachindex(time, obs)
        isfinite(time[i]) || throw(ArgumentError("Time must be finite at observation $i"))
        value = obs[i]
        ismissing(value) && continue
        value isa Number || throw(ArgumentError("PK concentration must be numeric or missing at observation $i"))
        isnan(value) && continue
        isfinite(value) || throw(ArgumentError("PK concentration must be finite or NaN (BLQ) at observation $i"))
    end
    return nothing
end

function applynegativepolicy(time, obs, negative; warn = true)
    negative in NCA_NEGATIVE_MODES || throw(ArgumentError("Unsupported negative concentration policy: $negative"))
    neginds = Int[]
    for i in eachindex(time, obs)
        value = obs[i]
        if !ismissing(value) && !isnan(value) && value < zero(value)
            push!(neginds, i)
        end
    end
    if negative == :error && !isempty(neginds)
        i = first(neginds)
        throw(ArgumentError("Negative concentration at observation $i (time = $(time[i])): $(obs[i])"))
    elseif negative == :warn && warn && !isempty(neginds)
        @warn "Negative concentrations preserved in NCA working data" count = length(neginds) times = time[neginds]
    end
    obs_cp = copy(obs)
    keep = trues(length(obs_cp))
    negmask = falses(length(obs_cp))
    negmask[neginds] .= true
    if negative == :zero
        for i in neginds
            obs_cp[i] = zero(obs_cp[i])
        end
    elseif negative == :drop
        keep[neginds] .= false
    end
    return obs_cp, keep, negmask
end

function isncablq(value, lloq)
    !ismissing(value) && (isnan(value) || (value >= zero(value) && value < lloq))
end

function firstobs(time::Vector{T}, obs::Vector, dosetime) where T <: Number
    @inbounds for i = 1:length(time)
        if time[i] >= dosetime && !ismissing(obs[i]) return i end #unitful dosetime?
    end
    error("Observations not found")
end
function firstobs(time::Vector{<:Tuple}, obs, vol, dosetime)
    @inbounds for i = 1:length(time)
        if time[i][1] >= dosetime && !ismissing(obs[i]) && !ismissing(vol[i]) return i end
    end
    error("Observations not found")
end

function lastobs(time::Vector{T}, obs::Vector, lasttime) where T <: Number
    @inbounds for i = length(time):-1:1
        if time[i] <= lasttime && !ismissing(obs[i])  return i end #unitful dosetime?
    end
    error("Observations not found")
end
function lastobs(time::Vector{<:Tuple}, obs, vol, lasttime)
    @inbounds for i = length(time):-1:1
        if time[i][2] <= lasttime && !ismissing(obs[i]) && !ismissing(vol[i]) return i end
    end
    error("Observations not found")
end
#=
function ctauminmax(time::AbstractVector, obs::AbstractVector, taulastp::Int)
    fi = 0
    min = obs[1]
    max = obs[1]
    for i = 1:taulastp
        if !isnanormissing(obs[i])
            fi = i
            min = obs[i]
            max = obs[i]
            break
        end
    end
    if length(obs) == 1 return min, max end
    @inbounds for i = fi:taulastp
        if !isnanormissing(obs[i]) && obs[i] < min  min = obs[i] end
        if !isnanormissing(obs[i]) && obs[i] > max  max = obs[i] end
    end
    min, max
end
=#

function ctmax(time::AbstractVector{T}, obs::AbstractVector{O}, taulastp::Int = length(obs)) where T where O
    0 <= taulastp <= length(obs) || throw(ArgumentError("Tau window is outside observation bounds"))
    tmaxn = 0
    cmax  = -oneunit(O)*Inf
    cmin  = oneunit(O)*Inf
    @inbounds for i = 1:taulastp
        if validobs(obs[i], false) && !isnan(obs[i])
            if obs[i] > cmax
                cmax  = obs[i]
                tmaxn = i
            end
            if obs[i] < cmin
                cmin = obs[i]
            end
        end
    end
    if tmaxn != 0 && isfinite(cmax) && isfinite(cmin)
        return cmax, time[tmaxn], tmaxn, cmin
    end
    return oneunit(O)*NaN, oneunit(T)*NaN, 0, oneunit(O)*NaN
end
gettmaxn(time::AbstractVector, obs::AbstractVector, taulastp = length(obs)) = ctmax(time, obs, taulastp)[3]

function gettaulastp(time, dosetime, tau)
    taulastp = findlast(x -> x <= dosetime + tau, time)
    if isnothing(taulastp)
        throw(ArgumentError("Tau interval ($dosetime, $(dosetime + tau)) does not overlap observations ($(first(time)), $(last(time)))"))
    end
    return taulastp
end
#=
    ctmax(data::PKSubject, dt::Int = 0)

Cmax, Tmax, index of Cmax and Cmin for a subject. Window from dose time `dt` to
`tau` if `tau` set, else to the last observation. Returns the same four values
as the vector method.
=#
function ctmax(data::PKSubject, dt::Int = 0)
    if dt == 0 dt = length(data.dosetime) end
    datadt = data.dosetime[dt]
    time   = gettime(data)
    obs    = getobs(data)
    fobs   = firstobs(time, obs, datadt.time)
    taulastp = datadt.tau > 0 ? gettaulastp(time, datadt.time, datadt.tau) : length(data)
    taulastp < fobs && throw(ArgumentError("Tau interval ($(datadt.time), $(datadt.time + datadt.tau)) does not overlap observations"))
    cmax, tmax, tmaxn, cmin = ctmax(view(time, fobs:taulastp), view(obs, fobs:taulastp))
    return cmax, tmax, tmaxn + fobs - 1, cmin
end

function logtpredict(c₁, c₂, cx, t₁, t₂)
    return log(cx/c₁)/log(c₂/c₁)*(t₂-t₁)+t₁
end

function logcpredict(t₁, t₂, tx, c₁::T, c₂::T) where T
    return exp(log(c₁/oneunit(c₁)) + (tx-t₁)/(t₂-t₁)*(log(c₂/oneunit(c₂)) - log(c₁/oneunit(c₁))))*oneunit(c₁)
end

#Linear trapezoidal auc
function linauc(t₁, t₂, c₁, c₂)
    return (t₂-t₁)*(c₁+c₂)/2
end
#Linear trapezoidal aumc
function linaumc(t₁, t₂, c₁, c₂)
    return (t₂-t₁)*(t₁*c₁+t₂*c₂)/2
end
#Log trapezoidal auc
function _logratio(c₁, c₂)
    r = c₂ / c₁
    isfinite(r) && !iszero(r) && return log(r)
    return log(c₂ / oneunit(c₂)) - log(c₁ / oneunit(c₁))
end
function logauc(t₁, t₂, c₁, c₂)
    h = t₂ - t₁
    Δ = (c₂ - c₁) / c₁
    if abs(Δ) < 0.5
        Δ == 0 && return h * c₁
        return h * c₁ * Δ / log1p(Δ)
    else
        return h * (c₂ - c₁) / _logratio(c₁, c₂)
    end
end
#Log trapezoidal aumc
function logaumc(t₁, t₂, c₁, c₂)
    h = t₂ - t₁
    Δ = (c₂ - c₁) / c₁
    u = abs(Δ) < 0.5 ? log1p(Δ) : _logratio(c₁, c₂)
    if abs(u) < 0.005
        a = 1 + u * (1/2 + u * (1/6 + u * (1/24 + u / 120)))              # expm1(u) / u
        b = 1/2 + u * (1/3 + u * (1/8 + u * (1/30 + u / 144)))            # (exp(u)*(u-1)+1) / u^2
        return c₁ * h * (t₁ * a + h * b)
    else
        L = (c₂ - c₁) / u
        return h * (t₁ * L + h * (c₂ - L) / u)
    end
end
#Intrapolation
#linear prediction bx from ax, a1 < ax < a2
function linpredict(a₁, a₂, ax, b₁, b₂)
    return (ax - a₁) / (a₂ - a₁)*(b₂ - b₁) + b₁
end
#=
function slope(x::AbstractVector{X}, y::AbstractVector{Y}; funk::Function = identity) where X where Y
    XYT = promote_type(X, Y)
    if length(x) != length(y) throw(ArgumentError("Unequal vector length!")) end
    n   = length(x)
    if n < 2 throw(ArgumentError("n < 2!")) end
    Σxy = zero(XYT)
    Σx  = zero(X)
    Σy  = zero(Y)
    Σx2 = zero(X)
    Σy2 = zero(Y)
    @inbounds for i = 1:n
        xi = x[i]
        yi = funk(y[i])
        Σxy += xi  * yi
        Σx  += xi
        Σy  += yi
        Σx2 += xi^2
        Σy2 += yi^2
    end
    a   = (n * Σxy - Σx * Σy)/(n * Σx2 - Σx^2)
    b   = (Σy * Σx2 - Σx * Σxy)/(n * Σx2 - Σx^2)
    r2  = (n * Σxy - Σx * Σy)^2/((n * Σx2 - Σx^2)*(n * Σy2 - Σy^2))

    n > 2 ? ar  = 1 - (1 - r2)*(n - 1)/(n - 2) : ar = NaN

    return a, b, r2, ar, n
end
=#
# Двухпроходная центрированная схема

function slope(x::AbstractVector{X}, y::AbstractVector{Y}; funk::Function = identity) where X where Y
    XYT = promote_type(X, Y)
    if length(x) != length(y) throw(ArgumentError("Unequal vector length!")) end
    n   = length(x)
    if n < 2 throw(ArgumentError("n < 2!")) end
    Σx  = zero(X)
    Σy  = zero(Y)
    @inbounds for i = 1:n
        Σx += x[i]
        Σy += funk(y[i])
    end
    x̄ = Σx/n
    ȳ = Σy/n
    Σxy = zero(XYT)
    Σx2 = zero(X)
    Σy2 = zero(Y)
    @inbounds for i = 1:n
        Δx = x[i] - x̄
        Δy = funk(y[i]) - ȳ
        Σxy += Δx * Δy
        Σx2 += Δx^2
        Σy2 += Δy^2
    end
    a   = Σxy/Σx2
    b   = ȳ - a*x̄
    r2  = Σxy^2/(Σx2*Σy2)

    n > 2 ? ar  = 1 - (1 - r2)*(n - 1)/(n - 2) : ar = NaN

    return a, b, r2, ar, n
end

function bestkelint(keldata, tie = 0.0001)
    best = maximum(x for x in keldata.ar if !isnan(x); init = -Inf)
    argmax(i -> (keldata.ar[i] >= best - tie, keldata.n[i]), eachindex(keldata.ar))
end
#=
function logslope(x, y)
    if length(x) != length(y) throw(ArgumentError("Unequal vector length!")) end
    n   = length(x)
    if n < 2 throw(ArgumentError("n < 2!")) end
    Σxy = zero(Float64)
    Σx  = zero(Float64)
    Σy  = zero(Float64)
    Σx2 = zero(Float64)
    Σy2 = zero(Float64)
    @inbounds for i = 1:n
        xi = x[i]
        yi = log(y[i])
        Σxy += xi * yi
        Σx  += xi
        Σy  += yi
        Σx2 += xi^2
        Σy2 += yi^2
    end
    a   = (n * Σxy - Σx * Σy)/(n * Σx2 - Σx^2)
    b   = (Σy * Σx2 - Σx * Σxy)/(n * Σx2 - Σx^2)
    r2  = (n * Σxy - Σx * Σy)^2/((n * Σx2 - Σx^2)*(n * Σy2 - Σy^2))

    n > 2 ? ar  = 1 - (1 - r2)*(n - 1)/(n - 2) : ar = NaN

    return a, b, r2, ar, n
end #end slope
=#
#---------------------------------------------------------------------------
function aucpart(t₁, t₂, c₁, c₂, calcm, aftertmax)
    if calcm == :lint || c₁ <= zero(c₁) && c₂ <= zero(c₂)
        auc   =  linauc(t₁, t₂, c₁, c₂)
    elseif calcm == :logt && aftertmax && c₁ > zero(c₁) && c₂ > zero(c₂) && c₁ != c₂ # or check c₁ > c₂ > 0
        auc   =  logauc(t₁, t₂, c₁, c₂)
    elseif calcm == :luld &&  c₁ > c₂ > zero(c₂)
        auc   =  logauc(t₁, t₂, c₁, c₂)
    elseif calcm == :luldt && aftertmax && c₁ > c₂ > zero(c₂)
        auc   =  logauc(t₁, t₂, c₁, c₂)
    else
        auc   =  linauc(t₁, t₂, c₁, c₂)
    end
    return auc
end
function aumcpart(t₁, t₂, c₁, c₂, calcm, aftertmax)
    if calcm == :lint || c₁ <= zero(c₁) && c₂ <= zero(c₂)
        aumc  = linaumc(t₁, t₂, c₁, c₂)
    elseif calcm == :logt && aftertmax && c₁ > zero(c₁) && c₂ > zero(c₂) && c₁ != c₂ 
        aumc  = logaumc(t₁, t₂, c₁, c₂)
    elseif calcm == :luld &&  c₁ > c₂ > zero(c₂)
        aumc  = logaumc(t₁, t₂, c₁, c₂)
    elseif calcm == :luldt && aftertmax && c₁ > c₂ > zero(c₂)
        aumc  = logaumc(t₁, t₂, c₁, c₂)
    #elseif calcm == :log && c₁ > zero(T) && c₂ > zero(T)
        #aumc  = logaumc(t₁, t₂, c₁, c₂)
    else
        aumc  = linaumc(t₁, t₂, c₁, c₂)
    end
    return aumc
end
#---------------------------------------------------------------------------
function interpolate(t₁, t₂, tx, c₁, c₂, intpm, aftertmax)
    if intpm == :lint || c₁ <= zero(c₁) || c₂ <= zero(c₂)
        c = linpredict(t₁, t₂, tx, c₁, c₂)
    elseif intpm == :logt && aftertmax && c₁ > zero(c₁) && c₂ > zero(c₂)
        c = logcpredict(t₁, t₂, tx, c₁, c₂)
    elseif intpm == :luld && c₁ > c₂ > zero(c₂)
        c = logcpredict(t₁, t₂, tx, c₁, c₂)
    elseif intpm == :luldt && aftertmax && c₁ > c₂ > zero(c₂)
        c = logcpredict(t₁, t₂, tx, c₁, c₂)
    #elseif intpm == :log && c₁ > zero(T) && c₂ > zero(T)
        #c = logcpredict(t₁, t₂, tx, c₁, c₂)
    else
        c = linpredict(t₁, t₂, tx, c₁, c₂)
    end
    return c
end

# Time interpolation
function tinterpolate(c₁, c₂, cx, t₁, t₂, intpm, aftertmax)
    if intpm == :lint || c₁ <= zero(c₁) || c₂ <= zero(c₂)
        t = linpredict(c₁, c₂, cx, t₁, t₂)
    elseif intpm == :logt && aftertmax && c₁ > zero(c₁) && c₂ > zero(c₂)
        t = logtpredict(c₁, c₂, cx, t₁, t₂)
    elseif intpm == :luld && c₁ > c₂ > zero(c₂)
        t = logtpredict(c₁, c₂, cx, t₁, t₂)
    elseif intpm == :luldt && aftertmax && c₁ > c₂ > zero(c₂)
        t = logtpredict(c₁, c₂, cx, t₁, t₂)
    #elseif intpm == :log && c₁ > zero(T) && c₂ > zero(T)
        #t = logtpredict(c₁, c₂, cx, t₁, t₂)
    else
        t = linpredict(c₁, c₂, cx, t₁, t₂)
    end
    return t
end

################################################################################
# STEPS
################################################################################
# 1
# Make observation vector and time vector, no points befor Dosetime and nopoints after last nonmissing concentration
# drop missings 
function step_1_filterpksubj(_time::AbstractVector{T1}, _obs::AbstractVector{T2}, dosetime, lasttime, dropnegative::Bool = true) where T1 where T2
    fobs     = firstobs(_time, _obs, dosetime)
    li       = lastobs(_time, _obs, lasttime)
    if li < fobs
        error("Wrong observations range; first number = $fobs, last observation namer = $li")
    end
    inds = Int[]
    for i = fobs:li
        if validobs(_obs[i], dropnegative)
            push!(inds, i)
        end
    end
    time = _time[inds]
    obs  = Vector{typeof(zero(T2))}(undef, length(inds))
    copyto!(obs, view(_obs, inds))
    time, obs, inds  # return time, obs, inds
end
#2
#=
function step_2_interpolate!(time, obs::AbstractVector{T}, inds, tmaxn, intpm) where T
    if length(inds) > 0
        vals = Vector{T}(undef, length(inds))
        for i = 1:length(inds)
            aftertmax = inds[i] > tmaxn
            i₁ = findlast(!isnanormissing, obs[1:inds[i] - 1])
            i₂ = findfirst(!isnanormissing, obs[inds[i] + 1:end]) + inds[i]
            vals[i] = interpolate(time[i₁], time[i₂], time[inds[i]], obs[i₁], obs[i₂], intpm, aftertmax)
        end
        for i = 1:length(inds)
            obs[inds[i]] = vals[i]
        end
    end
end
=#

function getstimep(time_cp, excl::ElimRange)
    return findfirst(x -> x >= excl.kelstart, time_cp)
end
function getetimep(time_cp,  excl::ElimRange)
    return findlast(x -> x <= excl.kelend, time_cp)
end

@inline function kahanadd(sum, compensation, value)
    y = value - compensation
    t = sum + y
    compensation = (t - sum) - y
    return t, compensation
end

# 3
# Elimination, TlastN, Tlast
# obs_cp should not include NaN or Missing!
function step_3_elim!(result, adm, einds, tmaxn, time_cp::AbstractVector{T}, obs_cp::AbstractVector{O}, keldata, kelrange) where T where O
    resize!(keldata)

    obsnum = length(time_cp)
    # data.kelrange.kelexcl - indexes; excltime - time values
    excltime  =  kelrange.kelexcl
    # Unitful values
    r_time_cp = reinterpret(typeof(one(T)), time_cp)
    r_obs_cp  = reinterpret(typeof(one(O)), obs_cp)

    # with no measurable observation Tlast is not defined
    tlastn   = something(findlast(i -> r_obs_cp[i] > zero(r_obs_cp[i]) && i ∉ einds, eachindex(r_obs_cp)), 0)
    tlast    = tlastn == 0 ? NaN * one(T) : r_time_cp[tlastn]

    if kelrange.kelauto
        if (adm != :iv && obsnum - tmaxn > 2) || (adm == :iv && obsnum - tmaxn > 1)
            # Points prior to Cmax are not used. The Cmax point itself is used for a bolus model only.
            if adm == :iv
                stimep = tmaxn
            else
                stimep = tmaxn + 1
            end
            timep = collect(stimep:obsnum) # time points (and conc) - indexes for time vector from start to end
            # Esclude all indexes in kelrange.kelexcl
            if length(excltime) > 0
                filter!(x-> time_cp[x] ∉ excltime , timep)
            end
            #  exclude concentrations <= 0 from time vector
            filter!(x-> obs_cp[x] > zero(O), timep)

            if length(timep) > 2
                xview = view(r_time_cp, timep)
                yview = log.(view(r_obs_cp, timep))
                XYT = promote_type(eltype(xview), eltype(yview))
                xref = last(xview)
                yref = last(yview)
                Σx = zero(XYT)
                Σy = zero(XYT)
                Σxy = zero(XYT)
                Σx2 = zero(XYT)
                Σy2 = zero(XYT)
                cx = cy = cxy = cx2 = cy2 = zero(XYT)
                for i = length(timep):-1:1
                    Δx = xview[i] - xref
                    Δy = yview[i] - yref
                    Σx, cx = kahanadd(Σx, cx, Δx)
                    Σy, cy = kahanadd(Σy, cy, Δy)
                    Σxy, cxy = kahanadd(Σxy, cxy, Δx * Δy)
                    Σx2, cx2 = kahanadd(Σx2, cx2, Δx^2)
                    Σy2, cy2 = kahanadd(Σy2, cy2, Δy^2)
                    n = length(timep) - i + 1
                    if n > 2
                        x̄ = xref + Σx / n
                        ȳ = yref + Σy / n
                        xy = Σxy - Σx * Σy / n
                        x2 = Σx2 - Σx^2 / n
                        y2 = Σy2 - Σy^2 / n
                        a = xy / x2
                        b = ȳ - a * x̄
                        r2 = xy^2 / (x2 * y2)
                        ar = 1 - (1 - r2) * (n - 1) / (n - 2)
                        if a < 0
                            push!(keldata, time_cp[timep[i]], time_cp[timep[end]], a, b, r2, ar, n)
                        end
                    end
                end
            end
        end
    else
        stimep = getstimep(time_cp, kelrange)
        if isnothing(stimep)
            @warn "Start-time not found - automatic kel calclation used."
            kelrange.kelauto = true
            return step_3_elim!(result, adm, einds, tmaxn, time_cp, obs_cp, keldata, kelrange)
        end
        etimep = getetimep(time_cp, kelrange)
        if isnothing(etimep)
            @warn "End-time not found - automatic kel calclation used."
            kelrange.kelauto = true
            return step_3_elim!(result, adm, einds,tmaxn, time_cp, obs_cp, keldata, kelrange)
        end

        timep = collect(stimep:etimep)
        # Esclude all indexes in kelrange.kelexcl
        if length(excltime) > 0
            filter!(x-> time_cp[x] ∉ excltime, timep)
        end
        #  exclude concentrations <= 0 from time vector
        filter!(x-> obs_cp[x] > zero(O), timep)

        if length(timep) > 2
            sl = slope(view(r_time_cp, timep), view(r_obs_cp, timep), funk = log)
            push!(keldata, time_cp[first(timep)], time_cp[last(timep)], sl[1], sl[2], sl[3], sl[4], sl[5])
        end
    end
    # keldata - New KelData, excltime excluded time values, t last N and tlast
    keldata, excltime, tlastn, tlast
end
# 6
function step_6_areas(time_cp::AbstractVector{T}, obs_cp::AbstractVector{O}, calcm, tmaxn, tlastn) where T where O
    obsnum     = length(time_cp)
    auctype    = typeof(zero(T)*zero(O))
    aumctype   = typeof(zero(T)^2*zero(O))
    aucpartl   = Array{auctype, 1}(undef, obsnum - 1)
    aumcpartl  = Array{aumctype, 1}(undef, obsnum - 1)
    #Calculate all AUC/AUMC part based on data
    for i = 1:(obsnum - 1)
        aucpartl[i]  = aucpart(time_cp[i], time_cp[i + 1], obs_cp[i], obs_cp[i + 1], calcm, i >= tmaxn)
        aumcpartl[i] = aumcpart(time_cp[i], time_cp[i + 1], obs_cp[i], obs_cp[i + 1], calcm, i >= tmaxn)
    end

    #-----------------------------------------------------------------------
    #-----------------------------------------------------------------------
    auclast  = NaN * zero(auctype)
    aumclast = NaN * zero(aumctype)
    if tlastn > 0
        auclast  = zero(auctype)
        aumclast = zero(aumctype)
        @inbounds for i = 1:tlastn-1
            auclast  += aucpartl[i]
            aumclast += aumcpartl[i]
        end
    end
    aucall = zero(auctype)
    @inbounds for i = 1:obsnum-1
        aucall += aucpartl[i]
    end
    aucpartl, aumcpartl, auclast, aumclast, aucall
end
"""
    nca(args...; type = :bps, blq = NaN, elimrange = nothing, dosetime = DoseTime(), warn = true, kwargs...)

    nca(data, time, obs, sort; type = :bps, blq = NaN, elimrange = nothing, dosetime = DoseTime(), warn = true, kwargs...)

    nca(data, time, obs; type = :bps, blq = NaN, elimrange = nothing, dosetime = DoseTime(), warn = true, kwargs...)

    nca(time, obs; type = :bps, blq = NaN, elimrange = nothing, dosetime = DoseTime(), warn = true, kwargs...)

Import data and perform NCA analysis.

Import syntax is the same as in [`pkimport`](@ref), [`upkimport`](@ref) or
[`pdimport`](@ref), depending on `type`. After import [`nca!`](@ref) is applied
to imported data set.

**Keywords**

* `type` - analysis type:
    - `:bps` - blood/plasma/serum pharmacokinetic data (imported with `pkimport`);
    - `:ur` - urine pharmacokinetic data (imported with `upkimport`);
    - `:pd` - pharmacodynamic data (imported with `pdimport`);
* `blq` - value used to replace observations below the limit of quantification (`NaN` by default);
* `bl` - baseline for PD data (`0` by default);
* `th` - threshold for PD data (`0` by default);
* `elimrange` - initial elimination range ([`ElimRange`](@ref));
* `dosetime` - dose time information ([`DoseTime`](@ref));
* `warn` - show warnings (`true` by default).

Other `kwargs` are passed to [`nca!`](@ref) (e.g. `adm`, `calcm`, `intpm`,
`partials`, `prtext`, `blqextr`, `limitrule`, `negative`, `modify!`).

See also: [`ElimRange`](@ref), [`DoseTime`](@ref), [`LimitRule`](@ref).
"""
function nca(args...; blq = NaN, type::Symbol = :bps, bl = 0, th = 0, elimrange = nothing, dosetime = DoseTime(), warn = true, kwargs...)
    if !(type in (:bps, :ur, :pd)) error("Unknown type") end
    if type == :bps
        pki    = pkimport(args...; blq = blq, elimrange = elimrange, dosetime = dosetime, warn = warn)
    elseif type == :ur
        pki    = upkimport(args...; blq = blq, elimrange = elimrange, dosetime = dosetime, warn = warn)
    elseif type == :pd
        pki    = pdimport(args...; blq = blq, th = th, bl = bl, dosetime = dosetime, warn = warn)
    end
    nca!(pki; warn = warn, kwargs...)
end

"""
    nca!(data::DataSet{Subj}, obs::Symbol = Symbol(); wm::Bool = false, io = stdout, kwargs...) where Subj <: AbstractSubject

Apply non-compartmental (NCA) analysis to each subject of `data` and return a new
`DataSet` of results (`NCAPKResult` or `NCAPDResult`).

**Arguments**

* `data` - DataSet to analyze;
* `obs` - observation (column name) to use as a PK metric; by default the first
  observations vector is used (see [`nca!`](@ref) for `PKSubject`).

**Keywords**

* `wm` - write verbose output to DataSet metadata (`:ncalog` key) instead of stdout;
* `io` - output stream for verbose output (`stdout` by default).

Other `kwargs` are the same as in the `nca!` method for `PKSubject`, `UPKSubject`
or `PDSubject`, depending on the DataSet element type.
"""
function nca!(data::DataSet{Subj}, obs::Symbol = Symbol();
    wm::Bool = false, 
    io = stdout, 
    kwargs...) where Subj <: AbstractSubject

    writetostdout = false
    if wm
        if io == stdout
            io = IOBuffer()
            writetostdout = true
        end
    end

    ds = map(x -> nca!(x, obs; io = io, kwargs...), data)
    
    if wm
        io2 = deepcopy(io)
        ds.metadata[:ncalog] = String(take!(io2))
        if writetostdout 
            write(stdout, String(take!(io))) 
        end
    end
    ds
end

"""
    nca!(data::PKSubject{T, OBS}, obs::Symbol = NCARESOBS; limitrule = LimitRule(; replace_blq = true, lloq = 0, btmax = 0, atmax = 0, drop_missing = true), negative = :error, adm = :ev, calcm = :lint, usedose::Int = 0, intpm = :calcm, partials = nothing, prtext = :err, blqextr = :ignore, verbose = 0, warn = true, io::IO = stdout, modify! = identity) where T where OBS

Non-compartmental (NCA) analysis of a single PK subject.

**Arguments**

* `data` - PK Subject to analyze;
* `obs` - observation (column name) to use as a PK metric; by default the first
  observations vector is used.

**Keywords**

* `limitrule` - [`LimitRule`](@ref) applied to observations before calculation;
  by default BLQ values are replaced with zero and missing observations are
  removed. Numeric values strictly below `lloq` are BLQ; values equal to `lloq`
  are quantifiable;
* `negative` - negative-concentration handling before BLQ replacement:
    - `:error` (default) - raise `ArgumentError`;
    - `:keep` - preserve negative values in the working data;
    - `:zero` - replace negative values with zero;
    - `:drop` - remove negative values and their times as missing observations;
    - `:warn` - preserve negative values and issue one warning per subject;
* `adm` - route of administration:
    - `:ev` - extravascular (default);
    - `:iv` - intravascular bolus;
* `calcm` - AUC/AUMC calculation method:
    - `:lint` - linear trapezoidal (default);
    - `:luld` - linear up log down;
    - `:luldt` - linear up log down after Tmax;
    - `:logt` - log-trapezoidal after Tmax (not recommended);
* `usedose` - number of the dose used for calculation; if `usedose = 0` (default)
  the last dose is used;
* `intpm` - interpolation method for interval boundaries and partial AUC:
    - `:calcm` - same as `calcm` (default);
    - `:lint` - linear trapezoidal;
    - `:luld` - linear up log down;
    - `:luldt` - linear up log down after Tmax;
    - `:logt` - log-trapezoidal after Tmax;
* `partials` - `nothing` (default) or vector of partial AUC time intervals
  (vectors, tuples or pairs, e.g. `partials = [(1, 2), (3, 4)]`); each partial
  AUC is calculated from dose time, so times are given in absolute scale and
  must not be less than the dose time; the result is stored as a parameter
  named `AUC_<start>_<end>` with the same absolute times (e.g. `AUC_1_2`);
* `prtext` - extrapolation rule for partial AUC when interval end is after the
  last observation time:
    - `:err` (default) - throw an error;
    - `:nan` - return `NaN` for the affected partial AUC;
    - `:last` - no extrapolation, partial AUC up to the last observation;
    - `:extr` - extrapolate with the elimination slope according to `blqextr`;
    - `:pred` - analytically integrate the terminal exponential model from
      `Clast_pred`, using the `:ignore` terminal-BLQ semantics;
  `:extr` and `:pred` return `NaN` if `Kel` is not calculated, except for
  `blqextr = :zero` with a terminal BLQ run, which does not require `Kel`;
* `blqextr` - terminal-BLQ handling for `prtext = :extr`:
    - `:ignore` (default) - ignore the tail after the last positive quantifiable
      observation (`Tlast`) and extrapolate from actual `Clast`;
    - `:zero` - integrate observations through the first terminal BLQ (`Tzero`)
      using their limit-rule replacement value, then use a zero tail beyond
      `Tzero`; a measured zero before `Tzero` remains an observation;
    - `:keep` - compatibility mode: retain terminal BLQ working concentrations
      and extrapolate from the last observation;
  without a terminal BLQ run all modes are equivalent; `blqextr` does not affect
  `:pred`, `AUClast`, `AUCall`, `AUCinf`, or `Ctau`;
* `verbose` - print details to `io`: 1 - partial areas table; 2 - 1 and results;
* `warn` - show warnings (`true` by default); `false` also suppresses the
  `negative = :warn` warning;
* `io` - output stream for verbose output (`stdout` by default);
* `modify!` - function to modify the output result object; called as
  `modify!(ncaresult)` if defined (`identity` by default).

### Route of administration (`adm`)

| Value | Behavior |
|:---|:---|
| `:ev` | extravascular administration (default) |
| `:iv` | intravascular bolus |

### AUC/AUMC calculation methods (`calcm`)

| Value | Behavior |
|:---|:---|
| `:lint` | linear trapezoidal (default) |
| `:luld` | linear up, log down |
| `:luldt` | linear up, log down after Tmax |
| `:logt` | log-trapezoidal after Tmax (not recommended) |

### Interpolation methods (`intpm`)

| Value | Behavior |
|:---|:---|
| `:calcm` | same as `calcm` (default) |
| `:lint` | linear |
| `:luld` | linear up, log down |
| `:luldt` | linear up, log down after Tmax |
| `:logt` | log-trapezoidal after Tmax |

### Negative concentration policy (`negative`)

| Value | Behavior |
|:---|:---|
| `:error` | raise `ArgumentError` (default) |
| `:keep` | preserve negative values in the working data |
| `:zero` | replace negative values with zero |
| `:drop` | remove negative values and their times as missing observations |
| `:warn` | preserve negative values and issue one warning per subject |

### BLQ and missing policy (`limitrule`)

| Field | Behavior |
|:---|:---|
| `lloq` | lower limit of quantification; numeric values strictly below `lloq` are BLQ |
| `replace_blq` | replace BLQ (NaN and values below `lloq`) with `btmax`/`atmax` |
| `btmax` | BLQ replacement value before and at Tmax |
| `atmax` | BLQ replacement value after Tmax |
| `drop_missing` | in `applylimitrule!` preprocessing, remove missing observations; a direct `nca!` always drops missing from its working list |

### Partial AUC extrapolation (`prtext`)

| Value | Behavior |
|:---|:---|
| `:err` | raise an error when the window end exceeds the last observation (default) |
| `:nan` | return `NaN` for the affected partial AUC |
| `:last` | truncate integration at the last observation |
| `:extr` | extrapolate with the elimination slope according to `blqextr` |
| `:pred` | integrate the terminal exponential model analytically from `Clast_pred` |

### Terminal BLQ handling (`blqextr`)

| Value | Behavior |
|:---|:---|
| `:ignore` | ignore the tail after `Tlast` and extrapolate from actual `Clast` (default) |
| `:zero` | integrate observations through `Tzero` using their replacement value, then zero tail beyond `Tzero` |
| `:keep` | retain terminal BLQ working concentrations and extrapolate from the last observation |

Results:

* Cmax
* Tmax
* Cdose
* Tlag
* Clast
* AUClast
* AUMClast
* AUCall
* Rsq
* ARsq
* Kel
* HL
* LZint
* NpLZ
* Clast_pred
* AUCinf
* AUCinf_pred
* AUMCinf
* AUMCinf_pred
* AUCpct
* MRTlast
* MRTinf
* MRTinf_pred
* Tlast
* Dose
* Obsnum
* Rsqn
* LZ
* Cllast

Intravascular administration (`adm = :iv`):

* Cl
* Cl_pred
* Vz
* Vz_pred
* Vss
* Vss_pred

Extravascular administration (`adm = :ev`):

* Cl_F
* Cl_F_pred
* Vz_F
* Vz_F_pred

Steady-state parameters (tau used):

* AUCtau
* AUMCtau
* Ctau
* Ctaumin
* Cavg
* Accind
* Fluc
* Fluctau
* Swing
* Swingtau
* MRTtauinf
* MRTtauinf_pred
* Cltau (`adm = :iv`)
* Cltau_F (`adm = :ev`)
* Vsstau (`adm = :iv`)
* Vsstau_pred (`adm = :iv`)
* Vztau (`adm = :iv`)
* Vztau_F (`adm = :ev`)

With tau, `Vztau` and `Vztau_F` are computed from `AUCtau`.

!!! note
    Parameters are included in the result only when they can be calculated:
    elimination-dependent parameters (`Kel`, `HL`, `AUCinf`, etc.) require a
    successful elimination slope estimation, dose-dependent parameters require
    a positive dose value, and steady-state parameters require `tau > 0`.

"""
function nca!(data::PKSubject{T, OBS}, obs::Symbol = NCARESOBS;
    limitrule::LimitRule = LimitRule(;replace_blq = true, lloq = zero(getobstype(data, obs)), btmax = zero(getobstype(data, obs)), atmax = zero(getobstype(data, obs)),  drop_missing = true),
    negative = :error,
    adm = :ev, calcm = :lint, usedose::Int = 0,
    intpm = :calcm,  
    partials = nothing, 
    prtext = :err, 
    blqextr = :ignore,
    verbose = 0, 
    warn = true, 
    io::IO = stdout, 
    modify! = identity,
    kwargs...) where T where OBS

    checkncakwargs(kwargs)
    checkncasettings(adm, calcm, intpm, prtext)
    blqextr in (:ignore, :zero, :keep) || throw(ArgumentError("Unsupported terminal BLQ extrapolation policy: $blqextr"))

    # O — тип концентрации (элемент выбранного канала наблюдений).
    O = eltype(getobs(data, obs))

    # zeroauc — нуль площади (время × концентрация).
    zeroauc  = zero(T)*zero(O)
    # zeroaumc — нуль первого момента (время² × концентрация).
    zeroaumc = zero(T)^2*zero(O)

    # kelrange — копия диапазона элиминации субъекта.
    kelrange = deepcopy(data.kelrange)

    # ptype — продвигаемый вещественный тип для словаря результата.
    ptype  = promote_type(Float64, T, O)

    # result — словарь вычисленных параметров.
    result   = Dict{Symbol, ptype}()

    if intpm == :calcm intpm = calcm end

    # options — словарь фактических настроек для воспроизводимости.
    options =  Dict(:obsname => obs, :type => :bps, :adm => adm, :calcm => calcm, :intpm => intpm, :partials => deepcopy(partials), :prtext => prtext, :blqextr => blqextr, :limitrule => limitrule, :negative => negative, :verbose => verbose, :warn => warn, :modify! => modify!)

    if usedose == 0
        usedose = length(data.dosetime)
    else
        if usedose < 0 || usedose > length(data.dosetime) error("Wrong 'usedose' value.") end
    end
    # options[:usedose] — фактически разрешённый индекс дозы (0 → последняя).
    options[:usedose] = usedose

    # used_dosetime_tau/time/dose — параметры выбранной дозы.
    used_dosetime_tau  = data.dosetime[usedose].tau
    used_dosetime_time = data.dosetime[usedose].time
    used_dosetime_dose = data.dosetime[usedose].dose
    
    # lasttime — время следующей дозы (или последнего наблюдения) — горизонт фильтра.
    if usedose < length(data.dosetime)
        lasttime = data.dosetime[usedose + 1].time
    else
        lasttime = last(gettime(data))
    end

    if verbose > 0
        println(io, "  Non-compartmental Pharmacokinetic Analysis")
        if length(data.id) > 0
            print(io, "    Subject: ")
            for (k,v) in data.id
                print(io, "$(k) => $(v); ")
            end
            println(io, "")
        end
        println(io, "    Settings:")
        println(io, "    Method: $(calcm); Dose: $(used_dosetime_dose); Dose time: $(used_dosetime_time)")
        if used_dosetime_tau > 0
            println(io, "    Tau: $(used_dosetime_tau)")
        end
    end

    
################################################################################
    # STEP 1 FILTER ALL BEFORE DOSETIME AND AFTER LAST TIME
    checkpkinput(gettime(data), getobs(data, obs))
    # obs_negative — наблюдения после политики отрицательных значений;
    # negativekeep — маска сохранения (для negative=:drop);
    # negmask — маска исходно отрицательных индексов (не переклассифицировать как BLQ).
    obs_negative, negativekeep, negmask = applynegativepolicy(gettime(data), getobs(data, obs), negative; warn = warn)
    # time_negative — время после применения negativekeep.
    time_negative = gettime(data)[negativekeep]
    obs_negative = obs_negative[negativekeep]
    negmask = negmask[negativekeep]
    if validobsn(time_negative, obs_negative, false) == 0 # Если нет наблюдений кроме пропущенных возвращаем результат с указанием - 0 наблюдений
        result[:Obsnum] = 0
        return NCAPKResult(data, options, result)
    end
    # 1.1 
    # Удаляем missing, Inf,  -Inf
    # time_cp — рабочее время (после фильтра; далее сдвинуто относительно дозы);
    # obs_cp — рабочие концентрации; inds — индексы, пережившие step_1_filterpksubj.
    time_cp, obs_cp, inds = step_1_filterpksubj(time_negative, obs_negative, used_dosetime_time, lasttime, false)
    negmask = negmask[inds]
    
################################################################################
    # STEP 2 - CMAX TMAX FOR TAU RANGE Clast Tlast;
    # 2.1 tmaxn (предварительно)
    # taulastp — индекс последнего наблюдения в окне tau.
    if  used_dosetime_tau > zero(typeof(used_dosetime_tau))
        taulastp = gettaulastp(time_cp, used_dosetime_time, used_dosetime_tau)
    else
        taulastp = length(obs_cp)
    end
    # tmaxn — индекс Cmax (первый максимум).
    tmaxn = gettmaxn(time_cp, obs_cp, taulastp)
    # 2.2 apply BLQ policy
    # einds — индексы BLQ-наблюдений.
    einds = Int[] # Индексы BLQ
    for i = 1:length(obs_cp)
        negmask[i] && continue
        if isncablq(obs_cp[i], limitrule.lloq)
            if limitrule.replace_blq
                if i <= tmaxn
                    obs_cp[i] = limitrule.btmax
                else
                    obs_cp[i] = limitrule.atmax
                end
            end
            push!(einds, i)
        end
    end
    # 2.3 remove NaN
    # naninds — индексы оставшихся NaN после замены BLQ.
    naninds = findall(isnan, obs_cp)
    if length(naninds) > 0
        # keep — временная булева маска для удаления NaN.
        keep = trues(length(obs_cp))
        keep[naninds] .= false
        # newinds — пересчёт индексов после удаления NaN.
        newinds = cumsum(keep)
        einds = [newinds[i] for i in einds if keep[i]]
        deleteat!(time_cp, naninds)
        deleteat!(obs_cp, naninds)
    end
    if isempty(obs_cp)
        result[:Obsnum] = 0
        return NCAPKResult(data, options, result)
    end
    sort!(einds)
    # 2.4 If TAU set, calculates start and end timepoints for AUCtau
    # recalculate  taulastp, Cmax, Tmax, tmaxn, Ctaumin
    if  used_dosetime_tau > zero(typeof(used_dosetime_tau))
        taulastp = gettaulastp(time_cp, used_dosetime_time, used_dosetime_tau)
        result[:Cmax], result[:Tmax], tmaxn, result[:Ctaumin] = ctmax(time_cp, obs_cp, taulastp)
    else
        taulastp = length(obs_cp)
        # _cmin — неиспользуемое значение Cmin, когда tau не задан.
        result[:Cmax], result[:Tmax], tmaxn, _cmin = ctmax(time_cp, obs_cp, taulastp)
    end
    # tauexact — совпадает ли наблюдение точно с (доза + tau) в абсолютной шкале.
    tauexact = used_dosetime_tau > zero(typeof(used_dosetime_tau)) &&
               time_cp[taulastp] == used_dosetime_time + used_dosetime_tau
    result[:Obsnum] = length(obs_cp)

    # Если одно наблюдение
    # Cmax - само наблюдение
    # Clast - если не BLQ
    if length(obs_cp) == 1
        result[:Cmax] = obs_cp[1]
        if isempty(einds) && obs_cp[1] > zero(O)
            result[:Clast] = obs_cp[1]
            result[:Tlast] = time_cp[1]
        else
            result[:AUCall] = zeroauc
        end
        return NCAPKResult(data, options, result)
    end

################################################################################
    # STEP 3
    # Elimination, add interpolated inds to elimination exclusion
    # Get last concentration
    if length(einds) > 0
        for ei in einds
            if time_cp[ei] ∉ kelrange.kelexcl push!(kelrange.kelexcl, time_cp[ei]) end # Внесение BLQ в список игнорирования
        end
        sort!(kelrange.kelexcl)
        if (kelrange.kelstart in kelrange.kelexcl || kelrange.kelend in kelrange.kelexcl) && kelrange.kelauto == false
            println(io, "    Elimination range bounds in exclusions, set kelauto = true;")
            kelrange.kelauto = true
        end
    end


    # keldata — набор кандидатов терминальной элиминации;
    # excltime — времена исключений элиминации;
    # tlastn — индекс Tlast (последняя положительная количественно определяемая);
    # tlast — время Tlast (абсолютная шкала).
    keldata, excltime, tlastn, tlast = step_3_elim!(result, adm, einds, tmaxn, time_cp, obs_cp, KelData(T[], T[], Float64[], Float64[], Float64[], Float64[], Int[]), kelrange)
    # C last and T last are defined only for a quantifiable positive observation
    if tlastn > 0
        result[:Tlast] = time_cp[tlastn]
        result[:Clast] = obs_cp[tlastn]
    end


################################################################################
    # STEP 4
    if  used_dosetime_time > zero(used_dosetime_time)
        time_cp .-= used_dosetime_time
    end
################################################################################
    # STEP 5
    # Dose concentration
    # Dosetime is first point
    # cdoseins — 0/1: была ли вставлена точка времени дозирования.
    cdoseins = zero(Int)
    if  iszero(first(time_cp))
        result[:Cdose] = first(obs_cp)
    # Dosetime before first point
    else
        if adm == :iv
            if  first(obs_cp) > obs_cp[2] > zero(O)
                result[:Cdose] = logcpredict(first(time_cp), time_cp[2], zero(T), first(obs_cp), obs_cp[2])
            else
                result[:Cdose] = first(obs_cp)
            end
        else
            if  used_dosetime_tau > zero(typeof(used_dosetime_tau))
                result[:Cdose] = result[:Ctaumin]
            else
                result[:Cdose] = zero(O)
            end
        end
        cdoseins = 1
        pushfirst!(time_cp, zero(T))
        pushfirst!(obs_cp, result[:Cdose])
        # if time-zero point added some points shoud be shifted
        taulastp += 1
        tmaxn += 1
        if tlastn > 0
            tlastn += 1
        end
        einds .+= 1
    end
################################################################################
    # STEP 6
    # Areas
    # aucpartl — AUC по сегментам; aumcpartl — AUMC по сегментам;
    # auclast — AUClast; aumclast — AUMClast; aucall — AUCall.
    aucpartl, aumcpartl, auclast, aumclast, aucall = step_6_areas(time_cp, obs_cp, calcm, tmaxn, tlastn)
    if tlastn > 0
        result[:AUClast]  = auclast
        result[:AUMClast] = aumclast
    end
    result[:AUCall] = aucall
################################################################################
    # STEP 7
    # Other parameters
    #---------------------------------------------------------------------------
    if tlastn > 0
        result[:MRTlast] = result[:AUMClast] / result[:AUClast]
    end
    #---------------------------------------------------------------------------
    if used_dosetime_dose > zero(used_dosetime_dose)
        if tlastn > 0
            result[:Cllast] = used_dosetime_dose / result[:AUClast]
        end
        result[:Dose] = used_dosetime_dose
    end
    #-----------------------------------------------------------------------
    #-----------------------------------------------------------------------
    # Tlag only for extravascular
    if adm == :ev
        # tlagn — индекс первого ненулевого наблюдения (для определения Tlag).
        tlagn = findfirst(!iszero, obs_cp)
        # Time of the last point below the limit of quantification before the
        # first measurable observation. A measurable first point gives zero.
        if isnothing(tlagn)
            result[:Tlag] = NaN*zero(T)
        elseif tlagn > 1
            result[:Tlag] = time_cp[tlagn-1]
        else
            result[:Tlag] = zero(T)
        end
    end

    if  length(keldata) > 0
        #data.keldata             = keldata
        # rsqn — индекс лучшего интервала элиминации.
        rsqn                     = bestkelint(keldata)
        if keldata.a[rsqn] < zero(eltype(keldata.a))
            result[:ARsq]            = keldata.ar[rsqn]
            result[:Rsq]             = keldata.r[rsqn]
            #kel                      = abs(keldata.a[rsqn])
            result[:Kel]             = abs(keldata.a[rsqn]) / oneunit(T)
            result[:LZ]              = keldata.a[rsqn]
            result[:LZint]           = keldata.b[rsqn]
            result[:Rsqn]            = rsqn
            result[:NpLZ]            = keldata.n[rsqn]
            result[:Clast_pred]      = exp(result[:LZint] + result[:LZ] * tlast) * oneunit(O)
            result[:HL]              = LOG2 / result[:Kel]
            result[:AUCinf]          = result[:AUClast] + result[:Clast] / result[:Kel]
            result[:AUCinf_pred]     = result[:AUClast] + result[:Clast_pred] / result[:Kel]
            result[:AUCpct]          = (result[:AUCinf] - result[:AUClast]) / result[:AUCinf] * 100
            result[:AUMCinf]         = result[:AUMClast] + (result[:Tlast] - used_dosetime_time) * result[:Clast] / result[:Kel] + result[:Clast] / result[:Kel] ^ 2
            result[:AUMCinf_pred]    = result[:AUMClast] + (result[:Tlast] - used_dosetime_time) * result[:Clast_pred] / result[:Kel] + result[:Clast_pred] / result[:Kel] ^ 2
            result[:MRTinf]          = result[:AUMCinf] / result[:AUCinf]
            result[:MRTinf_pred]     = result[:AUMCinf_pred] / result[:AUCinf_pred]
            if used_dosetime_dose > zero(used_dosetime_dose)
                if adm == :iv
                    result[:Vz]              = used_dosetime_dose / result[:AUCinf] / result[:Kel]
                    result[:Vz_pred]         = used_dosetime_dose / result[:AUCinf_pred] / result[:Kel]
                    result[:Cl]              = used_dosetime_dose / result[:AUCinf]
                    result[:Cl_pred]         = used_dosetime_dose / result[:AUCinf_pred]
                    result[:Vss]             = result[:Cl] * result[:MRTinf]
                    result[:Vss_pred]        = result[:Cl_pred] * result[:MRTinf_pred]
                elseif adm == :ev
                    result[:Vz_F]              = used_dosetime_dose / result[:AUCinf] / result[:Kel]
                    result[:Vz_F_pred]         = used_dosetime_dose / result[:AUCinf_pred] / result[:Kel]
                    result[:Cl_F]              = used_dosetime_dose / result[:AUCinf]
                    result[:Cl_F_pred]         = used_dosetime_dose / result[:AUCinf_pred]
                end
            end
        else
            result[:Kel] = NaN / oneunit(T)
        end
    elseif tlastn > 0
        result[:Kel] = NaN / oneunit(T)
    end
    # haskel — вычислен ли Kel успешно.
    haskel = haskey(result, :Kel) && !isnan(result[:Kel])
    # Steady-state parameters
    if used_dosetime_tau > zero(used_dosetime_tau) && (tauexact || used_dosetime_tau <= time_cp[end] || haskel)
        # eaucpartl / eaumcpartl — частичные вклады AUC/AUMC для границы tau.
        eaucpartl  = zeroauc
        eaumcpartl = zeroaumc
        if tauexact
            result[:Ctau] = obs_cp[taulastp]
        elseif time_cp[taulastp] < used_dosetime_tau < time_cp[end]
            # o₁, o₂ — концентрации исходного сегмента для интерполяции/линейного fallback.
            o₁ = obs_cp[taulastp]; o₂ = obs_cp[taulastp + 1]
            result[:Ctau] = interpolate(time_cp[taulastp], time_cp[taulastp + 1], used_dosetime_tau, o₁, o₂, intpm, true)
            if intpm == calcm && (o₁ <= zero(o₁) || o₂ <= zero(o₂))
                eaucpartl  = linauc(time_cp[taulastp], used_dosetime_tau, o₁, result[:Ctau])
                eaumcpartl = linaumc(time_cp[taulastp], used_dosetime_tau, o₁, result[:Ctau])
            else
                eaucpartl  = aucpart(time_cp[taulastp], used_dosetime_tau, o₁, result[:Ctau], calcm, true)
                eaumcpartl = aumcpart(time_cp[taulastp], used_dosetime_tau, o₁, result[:Ctau], calcm, true)
            end
                #remoove part after tau
        elseif used_dosetime_tau > time_cp[end] && haskel
                #extrapolation
            result[:Ctau] = exp(result[:LZint] + result[:LZ] / oneunit(T) * (used_dosetime_tau + used_dosetime_time)) * oneunit(O)
            eaucpartl = aucpart(time_cp[end], used_dosetime_tau, obs_cp[end], result[:Ctau], calcm, true)
            eaumcpartl = aumcpart(time_cp[end], used_dosetime_tau, obs_cp[end], result[:Ctau], calcm, true)
        else
            result[:Ctau] = obs_cp[taulastp]
        end

        # auctau — накопитель AUCtau; aumctau — накопитель AUMCtau.
        auctau   = eaucpartl
        aumctau  = eaumcpartl
        @inbounds for i = 1:taulastp-1
            auctau  += aucpartl[i]
            aumctau += aumcpartl[i]
        end
        result[:AUCtau]   = auctau
        result[:AUMCtau]  = aumctau

        result[:Cavg]     = result[:AUCtau]/used_dosetime_tau
        if !iszero(result[:Ctaumin])
            result[:Swing]    = (result[:Cmax] - result[:Ctaumin])/result[:Ctaumin]
        end
        if haskey(result, :Ctau) && !iszero(result[:Ctau])
            result[:Swingtau] = (result[:Cmax] - result[:Ctau])/result[:Ctau]
        end
        if !iszero(result[:Cavg])
            result[:Fluc]     = (result[:Cmax] - result[:Ctaumin])/result[:Cavg] * 100
            result[:Fluctau]  = (result[:Cmax] - result[:Ctau])/result[:Cavg] * 100
        end
        #If Kel calculated
        if !iszero(result[:AUCtau])
            if adm == :iv
                result[:Cltau]           = used_dosetime_dose / result[:AUCtau]
            elseif adm == :ev
                result[:Cltau_F]         = used_dosetime_dose / result[:AUCtau]
            end
        end
        if haskel
            result[:Accind]          = 1 / (1 - (exp(-result[:Kel] * used_dosetime_tau)))
            if !iszero(result[:AUCtau])
                result[:MRTtauinf]       = (result[:AUMCtau] + used_dosetime_tau * (result[:AUCinf] - result[:AUCtau])) / result[:AUCtau]
                result[:MRTtauinf_pred]  = (result[:AUMCtau] + used_dosetime_tau * (result[:AUCinf_pred] - result[:AUCtau])) / result[:AUCtau]
                if adm == :iv
                    result[:Vztau]        = used_dosetime_dose / result[:AUCtau] / result[:Kel]
                    result[:Vsstau]       = result[:Cltau] * result[:MRTtauinf]
                    result[:Vsstau_pred]  = result[:Cltau] * result[:MRTtauinf_pred]
                elseif adm == :ev
                    result[:Vztau_F]      = used_dosetime_dose / result[:AUCtau] / result[:Kel]
                end
            end
        end


    end
    #partials
    if !isnothing(partials)
        # ptmax — Tmax относительно времени дозы.
        ptmax = result[:Tmax] - used_dosetime_time
        # terminalblq — есть ли терминальный BLQ-хвост, заканчивающийся последним наблюдением.
        terminalblq = !isempty(einds) && last(einds) == length(obs_cp)
        # firstblqn — индекс первого терминального BLQ.
        firstblqn = 0
        if terminalblq
            # blqn — счётчик обратного прохода терминального BLQ-хвоста.
            blqn = length(einds)
            while blqn > 1 && einds[blqn - 1] == einds[blqn] - 1
                blqn -= 1
            end
            firstblqn = einds[blqn]
        end
        # observedpart — вложенная функция наблюдаемой частичной AUC.
        function observedpart(stime, etime)
            etime <= stime && return zeroauc
            # firstp / lastp — индексы сегментов, окружающих окно.
            firstp = findfirst(x -> x >= stime, time_cp)
            lastp  = findlast(x -> x <= etime, time_cp)
            if firstp == lastp + 1
                # aftertmax — сегмент после Tmax.
                aftertmax = time_cp[lastp] >= ptmax
                o₁ = obs_cp[lastp]; o₂ = obs_cp[firstp]
                # cstart / cend — интерполированные граничные концентрации.
                cstart = interpolate(time_cp[lastp], time_cp[firstp], stime, o₁, o₂, intpm, aftertmax)
                cend   = interpolate(time_cp[lastp], time_cp[firstp], etime, o₁, o₂, intpm, aftertmax)
                if intpm == calcm && (o₁ <= zero(o₁) || o₂ <= zero(o₂))
                    return linauc(stime, etime, cstart, cend)
                end
                return aucpart(stime, etime, cstart, cend, calcm, aftertmax)
            end
            # firstpart / lastpart — левая/правая частичные трапеции.
            firstpart = zeroauc
            lastpart  = zeroauc
            if stime < time_cp[firstp]
                o₁ = obs_cp[firstp - 1]; o₂ = obs_cp[firstp]
                # firstpartc — интерполированная граничная концентрация для левой части.
                firstpartc = interpolate(time_cp[firstp - 1], time_cp[firstp], stime, o₁, o₂, intpm, stime > ptmax)
                if intpm == calcm && (o₁ <= zero(o₁) || o₂ <= zero(o₂))
                    firstpart += linauc(stime, time_cp[firstp], firstpartc, o₂)
                else
                    firstpart += aucpart(stime, time_cp[firstp], firstpartc, o₂, calcm, stime > ptmax)
                end
            end
            if etime > time_cp[lastp]
                o₁ = obs_cp[lastp]; o₂ = obs_cp[lastp + 1]
                # lastpartc — интерполированная граничная концентрация для правой части.
                lastpartc = interpolate(time_cp[lastp], time_cp[lastp + 1], etime, o₁, o₂, intpm, time_cp[lastp] >= ptmax)
                if intpm == calcm && (o₁ <= zero(o₁) || o₂ <= zero(o₂))
                    lastpart += linauc(time_cp[lastp], etime, o₁, lastpartc)
                else
                    lastpart += aucpart(time_cp[lastp], etime, o₁, lastpartc, calcm, time_cp[lastp] >= ptmax)
                end
            end
            # aucpartial — накопитель полных средних сегментов.
            aucpartial = zeroauc
            if firstp != lastp
                for i = firstp:lastp - 1
                    aucpartial += aucpart(time_cp[i], time_cp[i + 1], obs_cp[i], obs_cp[i + 1], calcm, time_cp[i] >= ptmax)
                end
            end
            aucpartial + firstpart + lastpart
        end
        # predictconc — вложенная функция прогноза концентрации по регрессии.
        predictconc(time) = exp(result[:LZint] + result[:LZ] / oneunit(T) * (time + used_dosetime_time)) * oneunit(O)
        for prt in partials
            # stimeobs / etimeobs — абсолютные границы окна.
            stimeobs = prt[1]
            etimeobs = prt[2]
            if !isfinite(stimeobs) || !isfinite(etimeobs)
                throw(ArgumentError("Partial AUC start and end times must be finite"))
            end
            if stimeobs < used_dosetime_time error("Start time can't be less than dose time!") end
            if etimeobs < used_dosetime_time error("End time can't be less than dose time!") end
            if etimeobs <= stimeobs error("End time can't be less or equal start time!") end
            # suffix — суффикс имени результата.
            suffix = "_"*string(stimeobs)*"_"*string(etimeobs)
            # stime / etime — границы окна относительно времени дозы.
            stime = stimeobs - used_dosetime_time
            etime = etimeobs - used_dosetime_time
            if etime > last(time_cp) && prtext == :err error("End time can't be greater than last time point ($(last(time_cp)+used_dosetime_time))! Use keyword `prtext=:nan`, `prtext=:last`, `prtext=:extr` or `prtext=:pred`...") end
            if stime > last(time_cp) error("Start time can't be greater than last time point ($(last(time_cp)+used_dosetime_time))!") end
            if etime <= last(time_cp) && !(prtext == :pred && tlastn > 0 && etime > time_cp[tlastn])
                aucpartial = observedpart(stime, etime)
            elseif prtext == :nan || isnothing(prtext)
                aucpartial = NaN * zeroauc
            elseif prtext == :last
                aucpartial = observedpart(stime, last(time_cp))
            elseif prtext == :extr && blqextr == :zero && terminalblq
                aucpartial = observedpart(stime, time_cp[firstblqn])
            else
                # tailn — индекс начала наблюдаемого хвоста (tlastn или последнее наблюдение).
                if prtext == :pred || (prtext == :extr && blqextr == :ignore && terminalblq)
                    tailn = tlastn
                else
                    tailn = length(time_cp)
                end
                if tailn > 0
                    # tailstart — время начала хвоста.
                    tailstart = time_cp[tailn]
                    aucpartial = observedpart(stime, tailstart)
                    if haskel
                        # tstart — max(stime, tailstart).
                        tstart = max(stime, tailstart)
                        # cstart — левая граничная концентрация хвоста.
                        if prtext == :extr && tstart == tailstart
                            cstart = obs_cp[tailn]
                        else
                            cstart = predictconc(tstart)
                        end
                        if prtext == :pred
                            aucpartial += cstart / result[:Kel] * (-expm1(-result[:Kel] * (etime - tstart)))
                        else
                            # cend — правая граничная концентрация хвоста.
                            cend = predictconc(etime)
                            aucpartial += aucpart(tstart, etime, cstart, cend, calcm, tstart > ptmax)
                        end
                    else
                        aucpartial = NaN * zeroauc
                    end
                else
                    aucpartial = NaN * zeroauc
                end
            end
            result[Symbol("AUC"*suffix)] = aucpartial
            if verbose > 2
                println(io, "    Partial $(prt[1]) - $(prt[2]): $aucpartial")
            end
        end
    end 
################################################################################
    # Verbose output
    if verbose > 0
        # aucpartlsum / aumcpartlsum — кумулятивные AUC/AUMC по сегментам.
        aucpartlsum  = similar(aucpartl)
        aumcpartlsum = similar(aumcpartl)
        @inbounds for i = 1:length(aucpartl)
            aucpartlsum[i]  = sum(view(aucpartl, 1:i))
            aumcpartlsum[i] = sum(view(aumcpartl, 1:i))
        end
        if  used_dosetime_time > zero(used_dosetime_time)
            time_cp .+= used_dosetime_time
        end

        # hnames — заголовки таблицы.
        hnames = [:Time, :Concentrtion, :AUC, :AUC_cum, :AUMC, :AUMC_cum, :Info]
        # mx — печатаемая таблица.
        mx = metida_table(time_cp, obs_cp, pushfirst!(aucpartl, zeroauc),  pushfirst!(aucpartlsum, zeroauc), pushfirst!(aumcpartl, zeroaumc),  pushfirst!(aumcpartlsum, zeroaumc), fill("", length(obs_cp));
        names = hnames)
        if cdoseins > 0
            mx[1, 7] = "D*"
        else
            mx[1, 7] = "D"
        end
        if haskel
            @inbounds for i = 1:length(time_cp)
                if time_cp[i] >= keldata.s[rsqn] && time_cp[i] <= keldata.e[rsqn]
                    if length(kelrange.kelexcl) > 0
                        if time_cp[i] in excltime
                            mx[i, 7] = "Excl"
                        else
                            mx[i, 7] = "E"
                        end
                    else
                        mx[i, 7] = "E"
                    end
                end
                if i in einds
                    mx[i, 7] *= "@"
                end
            end
        end
        hnames = (["Time" "Conc." "AUC"  "AUC" "AUMC" "AUMC" "Info"],
                  ["" "" "" "(cum.)" "" "(cum.)" ""])
        _pretty_table(io, mx, header = hnames, formatter = ft_siground(4))
        println(io, "")
        println(io, "    Cdose: $(result[:Cdose]), Dose time: $(used_dosetime_time)")
        if !haskel
            println(io, "    Elimination not calculated")
        else
            println(io, "    Kel start: $(keldata.s[rsqn]); end: $(keldata.e[rsqn])")
        end
        if length(einds) > 0
            println(io, "    @ - Interpolated points ($(length(einds)))")
        end
        println(io, "")
        if !isnan(used_dosetime_tau) && used_dosetime_tau < time_cp[end] && used_dosetime_tau > zero(used_dosetime_time)
            println(io, "    Tau + dosetime is less then end time. Interpolation used.")
            println(io, "    Ctau: $(result[:Ctau])")
            println(io, "    AUC  final part: $(eaucpartl)")
            println(io, "    AUMC final part: $(eaumcpartl)")
            println(io, "")
        end

        if verbose > 1
            println(io, "    Results:")
            _pretty_table(io, result, header = ["Parameter", "Value"], formatter = ft_siground(6))
        end
    end
################################################################################

    # ncares — итоговый объект NCAPKResult.
    ncares = NCAPKResult(data, options, obs, keldata, kelrange, result)
    modify!(ncares)

    #-----------------------------------------------------------------------
    return ncares
end


################################################################################
# Urine data
################################################################################

#=
    midtime(subj::UPKSubject)

Midpoint of every collection interval, `(t_start + t_end) / 2`.

This is the time coordinate of the excretion rate. Taking the start or the end
of the interval instead shifts the whole excretion-rate curve, and with it
`TmaxRate`, by up to half a collection interval.
=#
midtime(subj::UPKSubject) = map(x -> (x[1] + x[2]) / 2, gettime(subj))

#=
    excretionrate(subj::UPKSubject; obsname = NCARESOBS)

Excretion rate of every collection interval, `C · Vol / (t_end - t_start)`,
computed from the actual interval boundaries.
=#
excretionrate(subj::UPKSubject; obsname::Symbol = NCARESOBS) =
    exrate(gettime(subj), getobs(subj, obsname), subj.vol)

function exrate(time::AbstractVector{Tuple{S, E}}, conc::AbstractVector{C}, vol::AbstractVector{V})  where S where E where C where V
    T = promote_type(S, E)
    length(time) == length(conc) == length(vol) || error("")
    er = Vector{typeof(oneunit(C)*oneunit(V)/oneunit(T))}(undef, length(time))
    @inbounds for i = 1:length(time)
        er[i] = conc[i]*vol[i]/(time[i][2] - time[i][1])
    end
    er
end



function step_1_filterupksubj(time, obs, vol, dosetime, dropnegative = true)
    fobs     = firstobs(time, obs, vol, dosetime)
    inds     =  Int[]
    @inbounds for i = fobs:length(obs)
        if validobs(obs[i], dropnegative) && validobs(vol[i], dropnegative)
            push!(inds, i)
        end
    end
    time_cp = time[inds]
    obs_cp  = obs[inds]
    vol_cp  = vol[inds]
    time_cp, obs_cp, vol_cp, inds
end

"""
    nca!(data::UPKSubject, obs::Symbol = NCARESOBS; limitrule = LimitRule(; replace_blq = true, lloq = 0, btmax = 0, atmax = 0, drop_missing = true), negative = :error, usedose::Int = 0, adm = :ev, calcm = :lint, intpm = nothing, verbose = 0, warn = true, io::IO = stdout, modify! = identity)

Non-compartmental (NCA) analysis of pharmacokinetic urine data.

**Arguments**

* `data` - UPK subject to analyze;
* `obs` - observation (column name) to use; by default the first observations
  vector is used.

**Keywords**

* `limitrule` - [`LimitRule`](@ref); by default BLQ concentrations become zero,
  their intervals and volumes are retained, and missing intervals are removed;
* `negative` - negative-concentration handling before BLQ replacement:
  `:error` (default), `:keep`, `:zero`, `:drop`, or `:warn`; `:drop` removes the
  whole collection interval, including its volume, while `:warn` preserves the
  values and issues one warning per subject;
* `usedose` - number of the dose used for calculation; `0` (default) selects
  the last dose;
* `adm` - route of administration (`:ev` - extravascular by default; `:iv` - intravascular bolus);
* `calcm` - AUC calculation method (`:lint` - linear trapezoidal by default;
  see [`nca!`](@ref) for `PKSubject` for other methods);
* `intpm` - interpolation method (`nothing` by default, the same as `calcm`);
* `verbose` - print details to `io` (`0` by default);
* `warn` - show warnings (`true` by default); `false` also suppresses the
  `negative = :warn` warning;
* `io` - output stream (`stdout` by default);
* `modify!` - function to modify the output result object (`identity` by default).

!!! note
    `usedose` sets the start of the calculation and the denominator of `Prec`,
    but it does **not** truncate the horizon at the next dose: collection
    intervals are considered from the selected dose to the end of the data.
    For a multi-dose study, the treatment of intervals crossing the next dose
    boundary must be defined in the SAP; automatic proportional splitting is not
    performed.

Results (excretion rates are calculated at the mid-point of each collection interval):

* AR - amount recovered (total excreted amount, concentration × volume);
* Vol - total urine volume;
* Prec - percent of dose excreted (if dose > 0);
* Maxrate - maximum excretion rate;
* Tmax - mid-point time of the interval with maximum excretion rate;
* AUCall - AUC of the excretion rate curve to the last interval;
* Rlast - last positive quantifiable excretion rate; BLQ and trailing zero rates
  do not define it, and `AUClast` is calculated to its interval midpoint;
* AUClast - AUC of the excretion rate curve to the last measurable rate;
* Rsq - coefficient of determination of the elimination slope;
* ARsq - adjusted coefficient of determination;
* Kel - elimination rate constant;
* LZ - elimination slope;
* LZint - intercept of the elimination slope;
* NpLZ - number of points used for the elimination slope;
* Rsqn - number of the best elimination interval;
* HL - elimination half-life;
* AUCinf - AUC extrapolated to infinity;
* AUCpct - percent of `AUCinf` covered by `AUClast`.

!!! note
    Elimination parameters (`Kel`, `HL`, `AUCinf`, etc.) are included in the
    result only when the elimination slope is estimated successfully.
"""
function nca!(data::UPKSubject{Tuple{S, E}, O, VOL, V}, obs::Symbol = NCARESOBS;
    limitrule::LimitRule = LimitRule(;replace_blq = true, lloq = zero(getobstype(data, obs)), btmax = zero(getobstype(data, obs)), atmax = zero(getobstype(data, obs)),  drop_missing = true),
    negative = :error,
    usedose::Int = 0,
    adm = :ev,
    calcm = :lint,
    intpm = nothing,
    verbose = 0,
    warn = true,
    io::IO = stdout,
    modify! = identity, kwargs...) where S where E where O where VOL where V

    checkncakwargs(kwargs)
    checkncasettings(adm, calcm, intpm, nothing)

    ptype  = promote_type(Float64, S, E, O, VOL)
    ttype  = promote_type(S, E)
    result   = Dict{Symbol, ptype}()
    kelrange = deepcopy(data.kelrange)

    options =  Dict(:obsname => obs, :type => :urine, :adm => adm, :calcm => calcm, :intpm => intpm, :limitrule => limitrule, :negative => negative, :verbose => verbose, :warn => warn, :modify! => modify!)

    if usedose == 0
        usedose = length(data.dosetime)
    else
        if usedose < 0 || usedose > length(data.dosetime) error("Wrong 'usedose' value.") end
    end
    # options[:usedose] — фактически разрешённый индекс дозы (0 → последняя).
    options[:usedose] = usedose

    used_dosetime_tau  = data.dosetime[usedose].tau
    used_dosetime_time = data.dosetime[usedose].time
    used_dosetime_dose = data.dosetime[usedose].dose


    if verbose > 0
        println(io, "  Non-compartmental Pharmacokinetic Analysis")
        println(io, "  Matrix: urine")
        if length(data.id) > 0
            print(io, "    Subject: ")
            for (k,v) in data.id
                print(io, "$(k) => $(v); ")
            end
            println(io, "")
        end
        println(io, "    Settings:")
        println(io, "    Method: $(calcm); Dose: $(used_dosetime_dose); Dose time: $(used_dosetime_time)")
    end
    if isnothing(intpm) intpm = calcm end
    # 1. Filter Subjects
    checkupkvalues(gettime(data), getobs(data, obs), data.vol)
    obs_negative, negativekeep, negmask = applynegativepolicy(gettime(data), getobs(data, obs), negative; warn = warn)
    time_negative = gettime(data)[negativekeep]
    obs_negative = obs_negative[negativekeep]
    vol_negative = data.vol[negativekeep]
    negmask = negmask[negativekeep]
    isempty(time_negative) && throw(ArgumentError("No valid urine observations after missing-value filtering"))
    time, obsvals, vol, inds = step_1_filterupksubj(time_negative, obs_negative, vol_negative, used_dosetime_time, false)
    negmask = negmask[inds]
    isempty(time) && throw(ArgumentError("No valid urine observations after missing-value filtering"))
    # mean time
    mtime  = map(x-> (x[1]+x[2])/2, time)
    # rate
    exr    = exrate(time, obsvals, vol)

    # 2. BLQ policy
    tmaxn = gettmaxn(mtime, exr)

    einds = Int[] # Индексы BLQ
    for i = 1:length(obsvals)
        negmask[i] && continue
        if isncablq(obsvals[i], limitrule.lloq)
            if limitrule.replace_blq
                if i <= tmaxn
                    obsvals[i] = limitrule.btmax
                else
                    obsvals[i] = limitrule.atmax
                end
            end
            push!(einds, i)
        end
    end

    # 2.2 remove NaN
    naninds = findall(isnan, obsvals)
    if length(naninds) > 0
        keep = trues(length(obsvals))
        keep[naninds] .= false
        newinds = cumsum(keep)
        einds = [newinds[i] for i in einds if keep[i]]
        deleteat!(time, naninds)
        deleteat!(obsvals, naninds)
        deleteat!(vol, naninds)
    end
    isempty(time) && throw(ArgumentError("No urine observations remain after BLQ handling"))
    sort!(einds)
    mtime = map(x-> (x[1]+x[2])/2, time)
    exr = exrate(time, obsvals, vol)

    # recovery
    result[:AR]   = obsvals' * vol
    # volume
    result[:Vol]  = sum(vol)

    if time[1][1] > used_dosetime_time
        pushfirst!(mtime, used_dosetime_time)
    else
        pushfirst!(mtime, time[1][1])
    end
    pushfirst!(obsvals, zero(O))
    pushfirst!(vol, zero(VOL))
    pushfirst!(exr, zero(eltype(exr)))
    einds .+= 1

    result[:Maxrate], result[:Tmax], tmaxn, rmin = ctmax(mtime, exr)

    if used_dosetime_dose > zero(used_dosetime_dose)
        result[:Prec]  = result[:AR]/used_dosetime_dose * 100
    end
    obsnum = length(exr)

    for ei in einds
        if mtime[ei] ∉ kelrange.kelexcl push!(kelrange.kelexcl, mtime[ei]) end
    end
    sort!(kelrange.kelexcl)

    # STEP 3
    # Elimination
    keldata, excltime, lastobs, tlast = step_3_elim!(result, adm, einds, tmaxn, mtime, exr, KelData(ttype[], ttype[], Float64[], Float64[], Float64[], Float64[], Int[]), kelrange)

    #result[:Kel]
    #result[:HL]
    aucpartl  = Vector{typeof(zero(eltype(exr))*zero(ttype))}(undef, obsnum - 1)
    #Calculate all AUC part based on data
    for i = 1:(obsnum - 1)
        aucpartl[i] = aucpart(mtime[i], mtime[i + 1], exr[i], exr[i + 1], calcm, i >= tmaxn)
    end

    result[:AUCall]  = sum(aucpartl)
    if lastobs > 0
        result[:AUClast] = sum(aucpartl[1:lastobs-1])
        result[:Rlast]   = exr[lastobs]
    end

    if  length(keldata) > 0 && lastobs > 0
        rsqn                     = bestkelint(keldata)
        if keldata.a[rsqn] < zero(eltype(keldata.a))
            result[:ARsq]            = keldata.ar[rsqn]
            result[:Rsq]             = keldata.r[rsqn]
            result[:Kel]             = abs(keldata.a[rsqn]) / oneunit(ttype)
            result[:LZ]              = keldata.a[rsqn]
            result[:LZint]           = keldata.b[rsqn]
            result[:Rsqn]            = rsqn
            result[:NpLZ]            = keldata.n[rsqn]
            result[:HL]              = LOG2 / result[:Kel]

            result[:AUCinf]          = result[:AUClast] + result[:Rlast] / result[:Kel]
            result[:AUCpct]          = (result[:AUCinf] - result[:AUClast]) / result[:AUCinf] * 100
        end
    end

    ncares = NCAPKResult(data, options, obs, keldata, kelrange, result)
    modify!(ncares)
    #-----------------------------------------------------------------------
    return ncares
end


function auctspl(c1, c2, t1, t2, sl, calcm)
    slu = sl*oneunit(c1)
    if c1 >= slu && c2 >= slu
        auca = aucpart(t1, t2, c1, c2, calcm, true) - (t2 - t1)*slu
        aucb = zero(auca)
        ta   = t2 - t1
        tb   = zero(ta)
    elseif c1 <= slu && c2 <= slu
        aucb = (t2 - t1)*slu - aucpart(t1, t2, c1, c2, calcm, true)
        auca = zero(aucb)
        tb   = t2 - t1
        ta   = zero(tb)
    else
        tint = tinterpolate(c1, c2, slu, t1, t2, calcm, true)
        l = aucpart(t1, tint, c1, slu, calcm, true)
        r = aucpart(tint, t2, slu, c2, calcm, true)
        if c1 > slu && c2 < slu
            auca = l - (tint - t1)*slu
            aucb = (t2 - tint)*slu - r
            ta   = tint - t1
            tb   = t2 - tint
        elseif c1 < slu && c2 > slu
            auca = r - (t2 - tint)*slu
            aucb = (tint - t1)*slu - l
            ta   = t2 - tint
            tb   = tint - t1
        else
            error("!!")
        end
    end
    auca, aucb, ta, tb
end

function auctblth(c1, c2, t1, t2, bl, th, calcm)

    aucabl, aucbbl, tabl, tbbl = auctspl(c1, c2, t1, t2, bl, calcm)

    aucath, aucbth, tath, tbth = auctspl(c1, c2, t1, t2, th, calcm)

    if th > bl
        aucbtw = aucabl - aucath
    else
        aucbtw = aucbbl - aucbth
    end

    aucabl, aucbbl, tabl, tbbl, aucath, aucbth, tath, tbth, aucbtw
end

"""
    nca!(data::PDSubject{T,O}, obs::Union{Symbol, Nothing} = nothing; calcm = :lint, intpm = nothing, verbose = 0, warn = true, io::IO = stdout, modify! = identity) where T where O

Non-compartmental (NCA) analysis of pharmacodynamic data.

**Arguments**

* `data` - PD subject to analyze;
* `obs` - observation to use (by default the first observations vector).

**Keywords**

* `calcm` - AUC calculation method (`:lint` - linear trapezoidal by default;
  see [`nca!`](@ref) for `PKSubject` for other methods);
* `intpm` - accepted for API compatibility with the PK method, but not used in PD
  analysis: interpolation of `NaN`/`missing` response values is always linear
  (`:lint`), and interpolation at the dose time/tau boundaries uses `calcm`;
* `verbose` - print details to `io` (`0` by default);
* `warn` - show warnings (`true` by default);
* `io` - output stream (`stdout` by default);
* `modify!` - function to modify the output result object (`identity` by default).

Baseline and threshold values are taken from the subject (`setbl!`/`setth!`).

Results:

* Obsnum - number of observations;
* BL - baseline value;
* TH - threshold value;
* Rmax - maximum response;
* Rmin - minimum response;
* Tmax - time of maximum response;
* AUCABL - AUC above baseline;
* AUCBBL - AUC below baseline;
* AUCATH - AUC above threshold;
* AUCBTH - AUC below threshold;
* AUCNETB - AUCABL - AUCBBL;
* AUCNETT - AUCATH - AUCBTH;
* TABL - time above baseline;
* TBBL - time below baseline;
* TATH - time above threshold;
* TBTH - time below threshold;
* AUCBTW - AUC between baseline and threshold;
* TIMEBTW - time between baseline and threshold.

If `tau > 0`, the same parameters are additionally calculated for the dosing
interval and returned with the `tau` suffix (e.g. `AUCABLtau`, `TABLtau`).
"""
function nca!(data::PDSubject{T,O}, obs::Union{Symbol, Nothing} = nothing; 
    calcm = :lint, intpm = nothing, 
    verbose = 0, 
    warn = true, 
    io::IO = stdout, 
    modify! = identity, kwargs...) where T where O

    checkncakwargs(kwargs)
    checkncasettings(:ev, calcm, intpm, nothing)
    
    ptype  = promote_type(Float64, T, O)

    result   = Dict{Symbol, ptype}()

    if isnothing(intpm) intpm = calcm end

    options =  Dict(:type => :pd, :calcm => calcm, :intpm => intpm, :verbose => verbose, :warn => warn, :modify! => modify!)

    if verbose > 0
        println(io, "  Pharmacodynamic Analysis")
        if length(data.id) > 0
            print(io, "    Subject: ")
            for (k,v) in data.id
                print(io, "$(k) => $(v); ")
            end
            println(io, "")
        end
        println(io, "    Settings:")
        println(io, "    Method: $(calcm);")
    end

    auctype  = promote_type(eltype(gettime(data)), eltype(getobs(data)))


################################################################################
    # STEP 1 FILTER ALL BEFORE DOSETIME AND ALL NAN OR MISSING VALUES
    if validobsn(gettime(data), getobs(data)) == 0
        result[:Obsnum] = 0
        return NCAPDResult(data, options, result)
    end
    time_cp, obs_cp, _ = step_1_filterpksubj(gettime(data), getobs(data), first(gettime(data)), last(gettime(data)), false)
    if length(obs_cp) < 2
        return NCAPDResult(data, options, result)
    end
    # Правила BLQ не используются NaN - удаляются
    naninds = findall(isnan, obs_cp)
    if length(naninds) > 0
        deleteat!(time_cp, naninds)
        deleteat!(obs_cp, naninds)
    end


################################################################################
    result[:Obsnum] = obsnum = length(obs_cp)

    result[:BL] = data.bl
 
    result[:TH] = data.th


    result[:Rmax], result[:Tmax], tmaxn, result[:Rmin] = ctmax(time_cp, obs_cp, length(obs_cp))


    # ALL NAN AND MISSING VALUES LINEAR INTERPOLATED
    #step_2_interpolate!(time_cp, obs_cp, einds, 1, :lint)

    aucpartabl  = Array{ptype, 1}(undef, obsnum - 1)
    aucpartbbl  = Array{ptype, 1}(undef, obsnum - 1)
    aucpartath  = Array{ptype, 1}(undef, obsnum - 1)
    aucpartbth  = Array{ptype, 1}(undef, obsnum - 1)
    tpartabl    = Array{ptype, 1}(undef, obsnum - 1)
    tpartbbl    = Array{ptype, 1}(undef, obsnum - 1)
    tpartath    = Array{ptype, 1}(undef, obsnum - 1)
    tpartbth    = Array{ptype, 1}(undef, obsnum - 1)
    aucpartbtw  = Array{ptype, 1}(undef, obsnum - 1)

    for i = 1:(obsnum - 1)
        aucpartabl[i], aucpartbbl[i], tpartabl[i], tpartbbl[i], aucpartath[i], aucpartbth[i], tpartath[i], tpartbth[i], aucpartbtw[i] = auctblth( obs_cp[i], obs_cp[i + 1], time_cp[i], time_cp[i + 1], data.bl, data.th, calcm)
    end

    result[:AUCABL] = sum(aucpartabl)
    result[:AUCBBL] = sum(aucpartbbl)
    result[:AUCATH] = sum(aucpartath)
    result[:AUCBTH] = sum(aucpartbth)
    result[:TABL]   = sum(tpartabl)
    result[:TBBL]   = sum(tpartbbl)
    result[:TATH]   = sum(tpartath)
    result[:TBTH]   = sum(tpartbth)
    result[:AUCBTW] = sum(aucpartbtw)

    result[:AUCNETB] = result[:AUCABL] - result[:AUCBBL]
    result[:AUCNETT] = result[:AUCATH] - result[:AUCBTH]

    if data.th > data.bl
        result[:TIMEBTW] = result[:TBTH] - result[:TBBL]
    else
        result[:TIMEBTW] = result[:TBBL] - result[:TBTH]
    end

   
    # Tau parameters
    if data.dosetime.tau > zero(data.dosetime.tau)
        taufirstp = findfirst(x -> x >= data.dosetime.time, time_cp)
        taulastp  = findlast(x -> x <= data.dosetime.time + data.dosetime.tau, time_cp)
        if isnothing(taufirstp) || isnothing(taulastp)
            throw(ArgumentError("Tau interval ($(data.dosetime.time), $(data.dosetime.time + data.dosetime.tau)) does not overlap observations ($(first(time_cp)), $(last(time_cp)))"))
        end
        taupn = taulastp - taufirstp

        aucpartabl_tau  = Array{ptype, 1}(undef, taupn)
        aucpartbbl_tau  = Array{ptype, 1}(undef, taupn)
        aucpartath_tau  = Array{ptype, 1}(undef, taupn)
        aucpartbth_tau  = Array{ptype, 1}(undef, taupn)
        tpartabl_tau    = Array{ptype, 1}(undef, taupn)
        tpartbbl_tau    = Array{ptype, 1}(undef, taupn)
        tpartath_tau    = Array{ptype, 1}(undef, taupn)
        tpartbth_tau    = Array{ptype, 1}(undef, taupn)
        aucpartbtw_tau  = Array{ptype, 1}(undef, taupn)

        for i = taufirstp:taulastp-1
            j = i - taufirstp + 1
            aucpartabl_tau[j], aucpartbbl_tau[j], tpartabl_tau[j], tpartbbl_tau[j], aucpartath_tau[j], aucpartbth_tau[j], tpartath_tau[j], tpartbth_tau[j], aucpartbtw_tau[j] = auctblth(obs_cp[i], obs_cp[i + 1], time_cp[i], time_cp[i + 1], data.bl, data.th, calcm)
        end
        # before first responce point
        if data.dosetime.time < time_cp[taufirstp]
            if taufirstp > 1
                # Interpolate responce between observations
                intpmr  = interpolate(time_cp[taufirstp-1], time_cp[taufirstp], data.dosetime.time, obs_cp[taufirstp-1], obs_cp[taufirstp], calcm, true)
                aucpartabl_, aucpartbbl_, tpartabl_, tpartbbl_, aucpartath_, aucpartbth_, tpartath_, tpartbth_, aucpartbtw_ = auctblth(intpmr, obs_cp[taufirstp], data.dosetime.time, time_cp[taufirstp], data.bl, data.th, calcm)
            else # else set first point to zero
                aucpartabl_, aucpartbbl_, tpartabl_, tpartbbl_, aucpartath_, aucpartbth_, tpartath_, tpartbth_, aucpartbtw_ = auctblth(0, obs_cp[taufirstp], data.dosetime.time, time_cp[taufirstp], data.bl, data.th, calcm)
            end
            pushfirst!(aucpartabl_tau, aucpartabl_)
            pushfirst!(aucpartbbl_tau, aucpartbbl_)
            pushfirst!(aucpartath_tau, aucpartath_)
            pushfirst!(aucpartbth_tau, aucpartbth_)
            pushfirst!(tpartabl_tau, tpartabl_)
            pushfirst!(tpartbbl_tau, tpartbbl_)
            pushfirst!(tpartath_tau, tpartath_)
            pushfirst!(tpartbth_tau, tpartbth_)
            pushfirst!(aucpartbtw_tau, aucpartbtw_)
        end
        # after last responce point
        if data.dosetime.time + data.dosetime.tau > time_cp[taulastp]
            if  taulastp < length(time_cp)
                # Interpolate responce between observations
                intpmr  = interpolate(time_cp[taulastp], time_cp[taulastp+1], data.dosetime.time + data.dosetime.tau, obs_cp[taulastp], obs_cp[taulastp+1], calcm, true)

                aucpartabl_, aucpartbbl_, tpartabl_, tpartbbl_, aucpartath_, aucpartbth_, tpartath_, tpartbth_, aucpartbtw_ = auctblth(obs_cp[taulastp], intpmr, time_cp[taulastp], data.dosetime.time + data.dosetime.tau, data.bl, data.th, calcm)
            else # else set first point to zero
                aucpartabl_, aucpartbbl_, tpartabl_, tpartbbl_, aucpartath_, aucpartbth_, tpartath_, tpartbth_, aucpartbtw_ =  auctblth(obs_cp[taulastp], 0, time_cp[taulastp], data.dosetime.time + data.dosetime.tau, data.bl, data.th, calcm)
            end
            push!(aucpartabl_tau, aucpartabl_)
            push!(aucpartbbl_tau, aucpartbbl_)
            push!(aucpartath_tau, aucpartath_)
            push!(aucpartbth_tau, aucpartbth_)
            push!(tpartabl_tau, tpartabl_)
            push!(tpartbbl_tau, tpartbbl_)
            push!(tpartath_tau, tpartath_)
            push!(tpartbth_tau, tpartbth_)
            push!(aucpartbtw_tau, aucpartbtw_)
        end

        result[:AUCABLtau] = sum(aucpartabl_tau)
        result[:AUCBBLtau] = sum(aucpartbbl_tau)
        result[:AUCATHtau] = sum(aucpartath_tau)
        result[:AUCBTHtau] = sum(aucpartbth_tau)
        result[:TABLtau]   = sum(tpartabl_tau)
        result[:TBBLtau]   = sum(tpartbbl_tau)
        result[:TATHtau]   = sum(tpartath_tau)
        result[:TBTHtau]   = sum(tpartbth_tau)
        result[:AUCBTWtau] = sum(aucpartbtw_tau)
    end

    # Verbose output
    if verbose > 0
        hnames = [:Time, :Observation, :AUCABL, :AUCBBL, :AUCATH, :AUCBTH]
        mx = metida_table(collect(time_cp),
        collect(obs_cp),
        pushfirst!(aucpartabl, zero(first(aucpartabl))),
        pushfirst!(aucpartbbl, zero(first(aucpartbbl))),
        pushfirst!(aucpartath, zero(first(aucpartath))),
        pushfirst!(aucpartbth, zero(first(aucpartbth)));
        names = hnames)

        hnames = (["Time" "Obs." "AUCABL"  "AUCBBL" "AUCATH" "AUCBTH"],
                  ["" "" "" "" "" "" ""])
        _pretty_table(io, mx, header = hnames, formatter = ft_siground(4))
        println(io, "")
        if verbose > 1
            println(io, "    Results:")
            _pretty_table(io, result, header = ["Parameter", "Value"], formatter = ft_siground(6))
        end
    end

    ncares = NCAPDResult(data, options, result)
    modify!(ncares)
    #-----------------------------------------------------------------------
    return ncares
end
