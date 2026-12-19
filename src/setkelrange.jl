#Subject
"""
    setkelrange!(data::T, range::ElimRange; kelauto = false) where T <: PKSubject

Set `range` for subject `data`. If `kelauto` is `false` (default), the range is
used as given and validated (`kelend > kelstart`); if `kelauto` is `true`, the
range is adjusted automatically during `nca!`.
"""
function setkelrange!(data::T, range::ElimRange; kelauto = false) where T <: PKSubject
    data.kelrange = range
    setkelauto!(data, kelauto)
    data
end
#DS ind Int
"""
    setkelrange!(data::DataSet{T}, range::ElimRange, ind::Int; kelauto = false) where T <: PKSubject

Set `range` for subject `ind` in `data`.
"""
function setkelrange!(data::DataSet{T}, range::ElimRange, ind::Int; kelauto = false) where T <: PKSubject
    setkelrange!(data[ind], range; kelauto = kelauto)
    data
end
#DS iter Int
"""
    setkelrange!(data::DataSet{T}, range::ElimRange, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}}; kelauto = false) where T <: PKSubject

Set `range` for all subjects in range or vector `inds` in `data`.
"""
function setkelrange!(data::DataSet{T}, range::ElimRange, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}}; kelauto = false) where T <: PKSubject
    for i in inds
        setkelrange!(data[i], range; kelauto = kelauto)
    end
    data
end
#DS all
"""
    setkelrange!(data::DataSet{T}, range::ElimRange; kelauto = false) where T <: PKSubject

Set `range` for all subjects in `data`.
"""
function setkelrange!(data::DataSet{T}, range::ElimRange; kelauto = false) where T <: PKSubject
    for i = 1:length(data)
        setkelrange!(data[i], range; kelauto = kelauto)
    end
    data
end
#DS Dict
"""
    setkelrange!(data::DataSet{T}, range::ElimRange, sort::Dict; kelauto = false) where T <: PKSubject

Set `range` only for subjects which `sort` ⊆ `id` is `true`.
"""
function  setkelrange!(data::DataSet{T}, range::ElimRange, sort::Dict; kelauto = false) where T <: PKSubject
    for i = 1:length(data)
        if sort ⊆ data[i].id setkelrange!(data[i], range; kelauto = kelauto) end
    end
    data
end
#GET subj
"""
    getkelrange(data::T) where T <: PKSubject

Return `ElimRange` of subject `data`.
"""
function getkelrange(data::T) where T <: PKSubject
    data.kelrange
end
