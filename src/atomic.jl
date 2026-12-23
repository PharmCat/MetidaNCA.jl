

"""
    cmax(time::AbstractVector, obs::AbstractVector)

Return Cmax (maximum observed concentration).

!!! note
    This function is internal and is not exported; call it only as
    `MetidaNCA.cmax(...)` or after `import MetidaNCA: cmax`.
"""
function cmax(time::AbstractVector, obs::AbstractVector)
    length(time) == length(obs) || error("length(time) != length(obs)")
    cmax, tmax, tmaxn = ctmax(time, obs)
    cmax
end

"""
    tmax(time::AbstractVector, obs::AbstractVector)

Return Tmax (time of maximum observed concentration).

!!! note
    This function is internal and is not exported; call it only as
    `MetidaNCA.tmax(...)` or after `import MetidaNCA: tmax`.
"""
function tmax(time::AbstractVector, obs::AbstractVector)
    length(time) == length(obs) || error("length(time) != length(obs)")
    cmax, tmax, tmaxn = ctmax(time, obs)
    tmax
end

"""
    auc(time::AbstractVector, obs::AbstractVector;  calcm = :lint)

Return AUC. All concentration points included in calculation.

* `calcm` - AUC/AUMC calculation method:
    - `:lint` - linear trapezoidal;
    - `:logt` - log-trapezoidal after Tmax;
    - `:luld` - linear up log down;
    - `:luldt` - linear up log down after Tmax;

!!! note
    This function is internal and is not exported; call it only as
    `MetidaNCA.auc(...)` or after `import MetidaNCA: auc`.
    It doesn't contain `NaN`, `missing` or dosing time checks.

"""
function auc(time::AbstractVector, obs::AbstractVector;  calcm = :lint)
    checkncamethod(calcm)
    length(time) == length(obs) || error("length(time) != length(obs)")
    length(time) >= 2 || error("length(time) >= 2")
    auc_ = 0.0
    if calcm == :lint
        @inbounds for i = 1:(length(time) - 1)
            auc_  += linauc(time[i], time[i + 1], obs[i], obs[i+1])
        end
    else
        cmax, tmax, tmaxn = ctmax(time, obs)
        @inbounds for i = 1:(length(time) - 1)
            auc_  += aucpart(time[i], time[i + 1], obs[i], obs[i + 1], calcm, i >= tmaxn)
        end
    end

    auc_
end
