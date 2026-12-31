#Subject
"""
    setdosetime!(data::AbstractSubject, dosetime)

Set dose time `dosetime` for subject `data`.
"""
function setdosetime!(data::AbstractSubject, dosetime)
    data.dosetime = dosetime
    data
end


#Subject
"""
    setdosetime!(data::PKSubject, dosetime::AbstractVector{<:DoseTime})

Set dose time `dosetime` for subject `data`.
"""
function setdosetime!(data::PKSubject, dosetime::AbstractVector{<:DoseTime})
    data.dosetime = dosetime
    data
end

#Subject
"""
    setdosetime!(data::PKSubject, dosetime::DoseTime)

Set dose time `dosetime` for subject `data`. A single `DoseTime` is wrapped into a vector.
"""
function setdosetime!(data::PKSubject, dosetime::DoseTime)
    setdosetime!(data, [dosetime])
    data
end

function setdosetime!(data::UPKSubject, dosetime::AbstractVector{<:DoseTime})
    data.dosetime = Vector{DoseTime}(dosetime)
    data
end

function setdosetime!(data::UPKSubject, dosetime::DoseTime)
    setdosetime!(data, [dosetime])
end

#DS ind Int
"""
    setdosetime!(data::DataSet{T}, dosetime::DoseTime, ind::Int) where T <: AbstractSubject

Set dose time `dosetime` for subject `ind` in `data`.
"""
function setdosetime!(data::DataSet{<:AbstractSubject}, dosetime::DoseTime, ind::Int)
    setdosetime!(data[ind], dosetime)
    data
end
#DS iter Int
"""
    setdosetime!(data::DataSet{T}, dosetime::DoseTime, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}}) where T <: AbstractSubject

Set dose time `dosetime` for all subjects in range or vector `inds` in `data`.
"""
function setdosetime!(data::DataSet{<:AbstractSubject}, dosetime::DoseTime, inds::Union{Vector{Int}, UnitRange{Int}, Tuple{Vararg{Int}}})
    for i in inds
        setdosetime!(data[i], dosetime)
    end
    data
end
#DS all
"""
    setdosetime!(data::DataSet{T}, dosetime::DoseTime) where T <: AbstractSubject

For all subjects in DataSet.
"""
function setdosetime!(data::DataSet{<:AbstractSubject}, dosetime::DoseTime)
    for i = 1:length(data)
        setdosetime!(data[i], dosetime)
    end
    data
end
#DS Dict
"""
    setdosetime!(data::DataSet{T}, dosetime::DoseTime, sort::Dict) where T <: AbstractSubject

Set dose time `dosetime` for subjects if `sort` ⊆ subject's `id`.
"""
function setdosetime!(data::DataSet{<:AbstractSubject}, dosetime::DoseTime, sort::Dict)
    for i = 1:length(data)
        if sort ⊆ data[i].id setdosetime!(data[i], dosetime) end
    end
    data
end
#GET subj
"""
    getdosetime(data::T) where T <: AbstractSubject

Return dose time (`DoseTime` or vector of `DoseTime`) of subject `data`.
"""
function getdosetime(data::AbstractSubject)
    data.dosetime
end

function getdosetime(data::UPKSubject)
    length(data.dosetime) == 1 ? only(data.dosetime) : data.dosetime
end


#Subject
#DS ind Int
#DS iter Int
#DS all
#DS Dict
#GET subj
