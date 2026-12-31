# API

Calculation policies are documented separately for
[missing and BLQ concentrations](@ref blq_policy),
[negative concentrations](@ref negative_policy),
[extrapolation beyond observations](@ref extrapolation_policy), and
[terminal BLQ values](@ref terminal_blq_policy). See also the
[filtering description](@ref current_blq_analysis).

## Main

### nca!

```@docs
MetidaNCA.nca!
```

### nca

```@docs
MetidaNCA.nca
```

### pkimport

```@docs
MetidaNCA.pkimport
```

### upkimport

```@docs
MetidaNCA.upkimport
```

### pdimport

```@docs
MetidaNCA.pdimport
```

## Types

### DoseTime

```@docs
MetidaNCA.DoseTime
```

### ElimRange

```@docs
MetidaNCA.ElimRange
```

### LimitRule

```@docs
MetidaNCA.LimitRule
```

### MetidaNCA.PKSubject

```@docs
MetidaNCA.PKSubject
```

### MetidaNCA.UPKSubject

```@docs
MetidaNCA.UPKSubject
```

### MetidaNCA.PDSubject

```@docs
MetidaNCA.PDSubject
```

### MetidaNCA.NCAPKResult

```@docs
MetidaNCA.NCAPKResult
```

### MetidaNCA.NCAPDResult

```@docs
MetidaNCA.NCAPDResult
```

## Functions

### applylimitrule!

```@docs
MetidaNCA.applylimitrule!
```

### getbl

```@docs
MetidaNCA.getbl
```

### getdosetime

```@docs
MetidaNCA.getdosetime
```

### getkelauto

```@docs
MetidaNCA.getkelauto
```

### getkelrange

```@docs
MetidaNCA.getkelrange
```

### getkeldata

```@docs
MetidaNCA.getkeldata
```

### getth

```@docs
MetidaNCA.getth
```

## Tables

### metida_table

```@docs
MetidaNCA.metida_table_
```

`metida_table` is reexported from MetidaBase; the generic table interface is described
in the [MetidaBase documentation](https://pharmcat.github.io/MetidaBase.jl/stable/).
For `DataSet{<:Union{PKSubject, PDSubject}}` MetidaNCA extends it with the local
`obstime` keyword (see the docstring above); `DataSet{<:UPKSubject}` is not supported.

### subset

`subset` is reexported from MetidaBase without changes; see the
[MetidaBase documentation](https://pharmcat.github.io/MetidaBase.jl/stable/) for the
generic subsetting interface. It is used to select subjects of a `DataSet` by id keys.

## Plots

### pkplot

```@docs
MetidaNCA.pkplot
```

### vpcplot

```@docs
MetidaNCA.vpcplot
```

### NoPageSort

```@docs
MetidaNCA.NoPageSort
```

!!! note "Plot recipes"
    The recipe functions `subjectplot`, `pkelimpplot`, `pkelimppoints` and
    `pkelimpdroppoints` (and their `!`-variants) are generated automatically by
    `@userplot` and are considered internal helpers for building `pkplot` output.
    They are not part of the documented public API and may change without notice.

### setbl!

```@docs
MetidaNCA.setbl!
```

### setdosetime!

```@docs
MetidaNCA.setdosetime!
```

### setkelauto!

```@docs
MetidaNCA.setkelauto!
```

### setkelrange!

```@docs
MetidaNCA.setkelrange!
```

### setth!

```@docs
MetidaNCA.setth!
```

### timefilter

```@docs
MetidaNCA.timefilter
```

## Atomic

!!! warning "Non-exported atomic functions"
    `cmax`, `tmax` and `auc` are **not exported**. Use
    `import MetidaNCA: cmax, tmax, auc` to access them.

### auc_sparse

```@docs
MetidaNCA.auc_sparse
```

### auc

```@docs
MetidaNCA.auc
```

### cmax

```@docs
MetidaNCA.cmax
```

### tmax

```@docs
MetidaNCA.tmax
```
