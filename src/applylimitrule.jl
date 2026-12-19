#Subject
"""
    applylimitrule!(data::Union{PKSubject, PDSubject}, rule::LimitRule)

Apply `rule` to subject `data` (PK or PD).

* STEP 1: if `rule.replace_blq` is `true`, NaN or values <= `rule.lloq` are replaced with `rule.btmax` (at or before `tmax`) or `rule.atmax` (after `tmax`).

* STEP 2: if `rule.drop_missing` is `true`, all missing values are dropped.

For a `PKSubject` with multiple observation channels, `rule.drop_missing` cannot
be used: an error is thrown, because observations cannot be removed consistently.
"""
function applylimitrule!(data::PKSubject, rule::LimitRule)
    if rule.drop_missing && length(getfield(data, :obs)) != 1 error("Can't remove observations if multiple data provided.") end
    applylimitrule!(data.time, getobs(data), rule)
    data
end
function applylimitrule!(data::PDSubject, rule::LimitRule)
    applylimitrule!(data.time, getobs(data), rule)
    data
end
"""
    applylimitrule!(f::Function, data::DataSet{T}, rule::LimitRule) where T <: Union{PKSubject, PDSubject}

Apply `rule` to subjects for which `f(subj)` returns `true`.
"""
function applylimitrule!(f::Function, data::DataSet{T}, rule::LimitRule) where T <: Union{PKSubject, PDSubject}
    for i in data
        if f(i) applylimitrule!(i, rule) end
    end
    data
end
#DS ind Int
"""
    applylimitrule!(data::DataSet{T}, rule::LimitRule, ind::Int) where T <: Union{PKSubject, PDSubject}

Apply `rule` to subject `ind` in `data`.
"""
function applylimitrule!(data::DataSet{T}, rule::LimitRule, ind::Int) where T <: Union{PKSubject, PDSubject}
    applylimitrule!(data[ind], rule)
    data
end
#DS iter Int
"""
    applylimitrule!(data::DataSet{T}, rule::LimitRule, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}}) where T <: Union{PKSubject, PDSubject}

Apply `rule` to all subjects in range or vector `inds` in `data`.
"""
function applylimitrule!(data::DataSet{T}, rule::LimitRule, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}}) where T <: Union{PKSubject, PDSubject}
    for i in inds
        applylimitrule!(data[i], rule)
    end
    data
end
#DS all
"""
    applylimitrule!(data::DataSet{T}, rule::LimitRule) where T <: Union{PKSubject, PDSubject}

Apply `rule` to all subjects in `data`.
"""
function applylimitrule!(data::DataSet{T}, rule::LimitRule) where T <: Union{PKSubject, PDSubject}
    for i = 1:length(data)
        applylimitrule!(data[i], rule)
    end
    data
end
#DS Dict
"""
    applylimitrule!(data::DataSet{T}, rule::LimitRule, sort::Dict) where T <: Union{PKSubject, PDSubject}

Apply `rule` only to subjects which `sort` ⊆ `id` is `true`.
"""
function applylimitrule!(data::DataSet{T}, rule::LimitRule, sort::Dict) where T <: Union{PKSubject, PDSubject}
    for i = 1:length(data)
        if sort ⊆ data[i].id applylimitrule!(data[i], rule) end
    end
    data
end
"""
    applylimitrule!(time, obs, rule::LimitRule)

Low-level method: apply `rule` to `time` and `obs` vectors in place and return them.
If no valid observations exist, returns empty vectors.
"""
function applylimitrule!(time, obs, rule::LimitRule)
    if validobsn(time, obs) == 0 return Float64[], Float64[] end
    cmax, tmax, tmaxn = ctmax(time, obs)
    #NaN Rule
    obsn = length(obs)
    #Replace BLQ  rule
    if rule.replace_blq
        for i = 1:obsn
            if !ismissing(obs[i]) && (isnan(obs[i]) || obs[i] <= rule.lloq)
                if i <= tmaxn
                    obs[i] = rule.btmax
                else
                    obs[i] = rule.atmax
                end
            end
        end
    end
    #Missing Remove rule
    if rule.drop_missing
        inds = findall(ismissing, obs)
        deleteat!(time, inds)
        deleteat!(obs, inds)
    end
    time, obs
end
