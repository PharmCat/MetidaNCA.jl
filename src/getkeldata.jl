function getkeldata(data::T) where T <: PKSubject
    error("Method deprecated...")
end
"""
    getkeldata(ncar::NCAPKResult)

Get elimination (Kel) regression data from NCA PK result.

!!! warning
    `getkeldata` for a non-calculated `PKSubject` is deprecated and throws an error. Use the `NCAPKResult` produced by `nca!`/`nca`.
"""
function getkeldata(ncar::T) where T <: NCAPKResult
    ncar.keldata
end
