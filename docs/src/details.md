# Details

## Data import

### Observation values

[`pkimport`](@ref), [`upkimport`](@ref) and [`pdimport`](@ref) convert every observation to one of three kinds:

* a number - a measured value; integer values are converted to float;
* `NaN` - a value below the limit of quantification (BLQ); `NaN` is the internal representation of BLQ;
* `missing` - no value: a missing cell, an empty string, any string that is not a number and is not the BLQ label.

The `blq` keyword sets the label of BLQ values in the source data. It can be `NaN` (default for `pkimport`), a string, or `nothing` (default for `pdimport`).

| Value in the data            | `blq = NaN`   | `blq = "BLQ"` | `blq = nothing` |
|:-----------------------------|:--------------|:--------------|:----------------|
| number                       | number        | number        | number          |
| `NaN`                        | `NaN` (BLQ)   | `missing`     | `missing`       |
| `missing`, `nothing`         | `missing`     | `missing`     | `missing`       |
| string `"BLQ"`               | `missing`     | `NaN` (BLQ)   | `missing`       |
| string `"NaN"`               | `NaN` (BLQ)   | `missing`     | `missing`       |
| numeric string, e.g. `"1.5"` | `1.5`         | `1.5`         | `1.5`           |
| any other string, `""` too   | `missing`     | `missing`     | `missing`       |

`blq = "NaN"` works as `blq = NaN`. If `blq` is not `NaN`, `NaN` values in the data are not BLQ and become `missing`.

The label is compared with the string in the data exactly: case and spaces matter, so `"BLQ "` and `"blq"` do not match `blq = "BLQ"` and become `missing`. Numeric strings are parsed with `tryparse(Float64, s)`, which accepts leading and trailing spaces. See the [missing and BLQ policy](@ref blq_policy) warning on laboratory BLQ codes for the analysis consequences of an unrecognised label.

```julia
ds = pkimport(data, :Time, :Concentration, :Subject; blq = "BLQ")
```

With `warn = true` a string column gives the warning `Some concentration values maybe not a number, try to fix.` and one warning `Value ... parsed as missing` for each string that becomes `missing`; an integer column gives `Concentration values transformed to float.`

[`upkimport`](@ref) applies the same conversion policy to urine concentrations. Its `blq` default is `NaN`; volume columns are not BLQ-processed. BLQ intervals remain in the imported subject as `NaN`; during NCA their concentrations are replaced by zero by default and their volumes are retained. Missing concentrations or volumes remove the whole collection interval.

### Time values

Time values must be finite numbers and must be unique within a subject. `pkimport` raises an error for a subject with repeated time values and names the subject and the repeated values. Time values are sorted, observations follow their time values. The source table is not changed.

### [BLQ and missing values in the analysis](@id current_blq_analysis)

The [missing and BLQ policy](@ref blq_policy) defines the current 0.10 behavior.
For plasma PK, [`nca!`](@ref) uses a zero-replacement [`LimitRule`](@ref) by
default:

* `missing` observations and their times are removed from the working list;
* NaN/BLQ values are replaced by zero and remain retained observations;
* numeric values strictly below `lloq` are BLQ, while a value equal to `lloq`
  is quantifiable;
* BLQ values are excluded from terminal elimination and cannot define `Tlast`;
* `AUClast` stops at the last positive quantifiable observation, while `AUCall`
  includes trailing BLQ samples as zeros.

The import functions (`pkimport`, `upkimport`, `pdimport`) do not accept a
`limitrule` keyword. Pass the rule to [`nca!`](@ref) or apply it explicitly with
[`applylimitrule!`](@ref).

## Using LimitRule

The effective plasma-PK default is equivalent to the following rule with an
LLOQ of zero:

```julia
m13a_zero_rule = LimitRule(; lloq = 0.0, btmax = 0.0, atmax = 0.0,
    replace_blq = true, drop_missing = true)
```

Set the study-specific LLOQ explicitly when numeric values below a positive
limit must also be treated as BLQ:

```julia
m13a_zero_rule = LimitRule(; lloq = 0.1, btmax = 0.0, atmax = 0.0,
    replace_blq = true, drop_missing = true)
```

If `replace_blq = true`, NaN values and numeric values strictly below `lloq`
are replaced by `btmax` before and at Tmax and by `atmax` after Tmax. Missing
observations are removed from the NCA working list together with their time
points. In the standalone mutating rule, this removal is controlled by
`drop_missing`. If replacement leaves NaN values in the working list, those BLQ
observations are removed rather than interpolated as missing samples.

```julia
# Research example, not M13A: BLQ before Tmax -> 0, after Tmax -> NaN
ll = LimitRule(; lloq = 0.1, btmax = 0.0, atmax = NaN, replace_blq = true)
```

For a `PKSubject` with multiple observation channels, BLQ replacement is applied only to the channel selected by `obs` (for example, `applylimitrule!(subject, rule, :C1)`); replacement without a selected channel raises `ArgumentError`. With `drop_missing = true`, a row is removed only when every channel is missing at that row, evaluated after replacement. NaN (BLQ) values are never deleted by the standalone replacement step. Applying the rule mutates the subject; passing `limitrule` to [`nca!`](@ref) does not mutate the source subject.

See also: [`applylimitrule!`](@ref).

## Using DoseTime

```julia

dt = DoseTime(dose = 200.0, time = 0.0)

```

DoseTime can be applied to each subject or dataset and can be used with [`pkimport`](@ref).  


```julia

ds = pkimport(pkdata2, :Time, :Concentration, [:Subject, :Formulation]; dosetime = dt)

```

DoseTime for steady-state PK:

```julia
dt = DoseTime(dose = 100.0, time = 0.25, tau = 9.0)
```

See also: [`setdosetime!`](@ref).


## Calculation steps for PK NCA

### Step 1

Filter values outside the selected dose interval and remove missing observations. Apply the `negative` policy before BLQ replacement: by default a negative PK concentration raises `ArgumentError`; `:keep`, `:zero`, `:drop`, and `:warn` provide the alternatives described in the [negative-concentration policy](@ref negative_policy). Infinite concentrations and non-finite times raise `ArgumentError` under every mode.
If TAU is set, calculate the observation window for AUCtau; a non-overlapping tau interval raises `ArgumentError`.

!!! note
    By default last `DoseTime` used to get dose time. For using another dose time - set `usedose` keyword as number of this dose.

### Step 2

Apply the BLQ rule, then calculate Cmax, Tmax and, with tau, Ctaumin from actual retained observations. Missing samples are absent; default BLQ values contribute zero.

!!! note
    If more than one maximum - only first observation used for define Tmax.

### Step 3

Exclude BLQ and explicitly excluded times from elimination. Calculate elimination parameters and find the last positive quantifiable concentration and its time.

!!! note
    If `kelstart` or `kelend` in `excltime` then `kelauto` set to `true`.


!!! note
    If `kelauto` is `true` than range of observations for elimination will start from Tmax if administration set as `iv`, and from next observation after Tmax in other cases.

Adjusted R square user to choose best fit.

```math
R^2_{adj} = 1 - \frac{(1 - R^2) \cdot (n - 1)}{(n - 2)}
```

### Step 4

Shift all time values by dose time.

### Step 5

Calculate dose concentration (Cdose).

!!! note
    If there is no concentration for dosing time:
    * If administration set as `iv` if 1st observation > than 2nd and both > 0 - Dose concentration is log-extrapolated, else set as 1st observation.
    * If administration not `iv`, than if Tau used  Dose concentration set as minimal concentration, in other case set as 0.  

### Step 6

Calculate areas. `AUClast` and `AUMClast` end at the last positive quantifiable observation; `AUCall` includes all retained observations, including trailing BLQ zeros.
If no positive quantifiable observation exists, last-observation, elimination and infinity parameters are not calculated; observed areas over an all-BLQ profile are zero.

### Step 7

Calculate steady-state parameters.

!!! note
    If end of tau interval lies between two observation, than interpolation used to compute Ctau and partial AUCs; `intpm` keyword used to define interpolation method.
    If end of tau interval lies after all observation, than extrapolation used to compute Ctau and partial AUCs. Extrapolation based on using elimination parameters.


## [Unitful details](@id unitful_details)

!!! warning
  **Unitful.jl** MetidaNCA can work with [Unitful.jl](https://painterqubits.github.io/Unitful.jl/stable/). There is no guarantee that all functions will work without errors. All validation procedures with Unitful should be done manually before use.


!!! warning
  **Dose and time settings** If you are using Unitful, check `dositime` settings: `DoseTime(dose = 100u"mg", time = 0u"hr")`. For properly results all values should have units (including time and concentration data in data table).
