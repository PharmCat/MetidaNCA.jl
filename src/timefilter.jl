
function valinrange(val, range::AbstractRange)
    first(range) <= val <= last(range)
end

"""
    timefilter(subj::PKSubject, time::AbstractRange)

**Internal**, not exported: subject and DataSet filtering by time is not part of
the public API.

Return a `deepcopy` of `subj` with all observations outside `time` removed
(across all observation channels). If any point of the elimination range
(`kelstart`, `kelend` or `kelexcl`) falls outside `time`, the elimination
settings are reset to automatic (`ElimRange()` with `kelauto = true`).
Subject covariates are not filtered.
"""
function timefilter(subj::PKSubject, time::AbstractRange)
    subj_ = deepcopy(subj)
    inds = Int[]
    for n = 1:length(subj_)
        if !(valinrange(gettime(subj_)[n], time)) push!(inds, n) end
    end
    deleteat!(gettime(subj_), inds)
    obsn = obsnames(subj_)
    if isnothing(obsn)
        deleteat!(getobs(subj_), inds)
    else
        for n in obsn
            deleteat!(getobs(subj_, n), inds)
        end
    end
    if !(valinrange(subj_.kelrange.kelstart, time)) || !(valinrange(subj_.kelrange.kelend, time)) || any(x-> !(valinrange(x, time)), subj_.kelrange.kelexcl)
        subj_.kelrange = ElimRange()
        subj_.kelrange.kelauto = true
    end
    subj_
end

"""
    timefilter(subj::PKSubject, time::Tuple{<:Number, <:Number})

**Internal**, not exported. Same as the `AbstractRange` method with
`time = (first, last)`.
"""
function timefilter(subj::PKSubject, time::Tuple{<:Number, <:Number})
    timefilter(subj, LinRange(time[1], time[2], 2))
end
"""
    timefilter(data::DataSet{<: PKSubject}, time)

**Internal**, not exported. Return a new `DataSet` with each subject filtered by `timefilter`.
"""
function timefilter(data::DataSet{<: PKSubject}, time)
    subj  = getdata(data)
    data_ = similar(subj)
    for i in 1:length(subj)
        data_[i] = timefilter(subj[i], time)
    end
    DataSet(data_)
end
