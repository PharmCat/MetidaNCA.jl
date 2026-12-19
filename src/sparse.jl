"""
    auc_sparse(time, obs)

AUC for sparse data (Bailer's method).

```math
w_1 = (t_2 - t_1) / 2
```

```math
w_j = (t_{j+1} - t_{j-1}) / 2  (2 \\leq j \\leq J - 1)
```

```math
w_J = (t_J - t_{J-1}) / 2
```

```math
AUC = \\sum_{j=1}^J \\mu_j w_j
```

where ``\\mu_j`` is the mean drug concentration at time `t_j`.

**Important:** `obs` must already contain the per-time-point means `\\mu_j` computed
from individual subject concentrations — the function does not perform the
averaging itself, so concentration variance is not available internally and only
the point estimate of AUC is returned (no variance or confidence interval; see
Nedelman et al. for confidence intervals on sparse AUC).

Requirements and limitations:

* `time` and `obs` must have the same length, at least 2 points;
* `time` must be strictly increasing (common time points for all pooled means);
* `NaN`/`missing` values are not handled and will propagate to the result;
* no variance or confidence interval is calculated.

Reference: Bailer A.J. (1988), "Testing for the equality of area under the curves
when using destructive measurement techniques", DOI 10.1007/BF01062139.
"""
function auc_sparse(time::AbstractVector{T}, obs::AbstractVector) where T
    if length(time) < 2 error("length(time) < 2") end
    if length(time) != length(obs) error("length(time) != length(obs)") end
    for i = 1:length(time) - 1
        if time[i+1] <= time[i] error("Unsorted observations!") end
    end
    wts = Vector{typeof(oneunit(T) / 2)}(undef, length(time))
    wts[1]   = (time[2] - time[1]) / 2
    wts[end] = (time[end] - time[end-1]) / 2
    if length(time) > 2
        for i = 2:length(time) - 1
            wts[i] = (time[i+1] - time[i-1]) / 2
        end
    end
    return obs' * wts
end

