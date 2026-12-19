#Subject
"""
    setkelauto!(data::T, kelauto::Bool) where T <: PKSubject

Enable or disable automatic selection of the elimination range for `data`.

If `kelauto` is `false` (manual mode), the current `ElimRange` is validated:
an error is thrown when `kelend <= kelstart`. See also `setkelrange!`.

* `data`     - PK subject;
* `kelauto`  - if `true`, the elimination range is chosen automatically during `nca!`.
"""
function setkelauto!(data::PKSubject, kelauto::Bool)
    if !kelauto
        if data.kelrange.kelend <= data.kelrange.kelstart  error("Start point: $(data.kelrange.kelstart) end point: $(data.kelrange.kelend), check that data.kelrange.kelend > data.kelrange.kelstart") end
    end
    data.kelrange.kelauto = kelauto
    data
end

#DS ind Int
"""
    setkelauto!(data::DataSet{T}, kelauto::Bool, ind::Int) where T <: PKSubject

Set `kelauto` for subject `ind` in `data`.
"""
function setkelauto!(data::DataSet{<: PKSubject}, kelauto::Bool, ind::Int)
    setkelauto!(data[ind], kelauto)
    data
end
#DS iter Int
"""
    setkelauto!(data::DataSet{T}, kelauto::Bool, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}}) where T <: PKSubject

Set `kelauto` for all subjects in range or vector `inds` in `data`.
"""
function setkelauto!(data::DataSet{<: PKSubject}, kelauto::Bool, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}})
    for i in inds
        setkelauto!(data[i], kelauto)
    end
    data
end
#DS all
"""
    setkelauto!(data::DataSet{T}, kelauto::Bool) where T <: PKSubject

Set `kelauto` for all subjects in `data`.
"""
function setkelauto!(data::DataSet{<: PKSubject}, kelauto::Bool)
    for i = 1:length(data)
        setkelauto!(data[i], kelauto)
    end
    data
end
#DS Dict
"""
    setkelauto!(data::DataSet{T}, kelauto::Bool, sort::Dict) where T <: PKSubject

Set `kelauto` only for subjects which `sort` ⊆ `id` is `true`.
"""
function setkelauto!(data::DataSet{<: PKSubject}, kelauto::Bool, sort::Dict)
    for i = 1:length(data)
        if sort ⊆ data[i].id setkelauto!(data[i], kelauto) end
    end
    data
end

#GET subj
"""
    getkelauto(data::T) where T <: PKSubject

Return `kelauto` flag of subject `data`.
"""
function getkelauto(data::PKSubject) 
    data.kelrange.kelauto
end
