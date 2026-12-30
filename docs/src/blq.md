# [Missing and BLQ handling](@id blq_policy)

!!! info "MetidaNCA 0.10 policy"
    This page describes the implemented plasma-PK default and the explicit UPK
    conventions for version 0.10. The analytical examples below are covered by
    regression tests. [Implementation status](@ref blq_implementation_status)
    lists the remaining limitation.

## Purpose and scope

The policy distinguishes missing samples from concentrations below the lower
limit of quantification (BLQ). Its default plasma-PK approach follows ICH M13A:
BLQ concentrations are set to zero for observed pharmacokinetic calculations and
are excluded from terminal elimination estimation. Parameter definitions are
aligned with documented Phoenix NCA computation rules where applicable.

M13A concerns bioequivalence studies of immediate-release solid oral products.
It is not a universal rule for urinary excretion (UPK), pharmacodynamic (PD), or
all research NCA workflows. The M13A default in this policy applies to plasma
PK. A custom [`LimitRule`](@ref) remains a research option and must not be
described as M13A-compliant when it uses different rules.

Phoenix provides configurable BLQ handling. This page does not claim that
Phoenix has one universal BLQ default or that MetidaNCA is numerically
equivalent to Phoenix without independent Phoenix reference output.

## Observation classification

- **Missing (`missing`)**: no usable concentration was obtained or parsed. The
  sample is removed from the working calculation list before NCA. It is not
  replaced by zero, does not extend the observed time range, and is not restored
  as an observation by interpolation.
- **BLQ marker (`NaN`)**: an explicitly identified BLQ concentration, not a
  missing value. Under the default PK policy it becomes zero and remains a
  retained observation.
- **Numeric BLQ**: a concentration strictly below `LLOQ`. A concentration equal
  to `LLOQ` is quantifiable.
- **Quantifiable**: a concentration greater than or equal to `LLOQ`. Terminal
  elimination and `Tlast` additionally require a positive concentration.
- **Retained observation**: an actual observation remaining after missing-value
  removal. A BLQ value replaced by zero is retained.
- **Inserted point**: a synthetic dose-time point used to start integration. It
  is not an actual observation.

Without a specified `LLOQ`, numeric concentrations must not be guessed to be
BLQ. Only explicit BLQ markers are classified without it. `LLOQ` and
concentrations must use compatible units. A measured zero is not missing.

Negative source concentrations are not BLQ values. The policy defines the
following handling modes:

| Option | Behavior |
|:---|:---|
| `:keep` | Preserve the original negative values. |
| `:zero` | Replace negative values with zero; retain the observations as measured zeros, not BLQ markers. |
| `:drop` | Handle each negative value as missing: remove the concentration and its associated time from the working calculation list. |
| `:error` | Raise an error and stop the calculation. |
| `:warn` | Preserve the original negative values and issue a warning. |

Select the mode with `nca!(subject; negative = ...)` for PK or UPK; the default
is `negative = :error`. Negative-value handling is applied before BLQ
replacement. Modes `:keep` and `:warn` are research workflows: retained
negative concentrations can affect observed extrema and integration, and cannot
enter logarithmic transformations or terminal regression. Mode `:zero` creates
an ordinary numeric zero, not an explicit BLQ marker. Mode `:drop` does not
extend the observed time range. Mode `:warn` issues one warning per subject;
`warn = false` suppresses it.

The source subject is not mutated, and `result.options[:negative]` records the
selected mode. `±Inf`, non-numeric values, and incompatible units remain invalid
input under every mode. A separate, explicit baseline-correction preprocessing
rule for endogenous substances may justify `:zero`; negative values must not
silently disappear from a PK profile. PD calculations and the standalone
`applylimitrule!` API do not use this keyword.

Missing, NaN, or infinite times and duplicate times are input errors. Unordered
unique times are sorted together with their observations during import. Dose and
`tau` settings must use time units compatible with the observations; a `tau`
interval that does not overlap the observations raises `ArgumentError`.

## Default M13A policy and custom rules

The effective default for `nca!(::PKSubject)` is equivalent to:

- `replace_blq = true`;
- `btmax = 0` and `atmax = 0`;
- unconditional removal of missing concentrations from the working list.

The same `BLQ -> 0` rule applies before `Tmax`, between quantifiable
observations, and after the last quantifiable observation. BLQ values never
enter `Kel`, half-life, regression diagnostics, or a logarithm.

A custom `LimitRule` can define another research workflow. Such a workflow is
not M13A when it drops, imputes, or differently replaces BLQ values.

For reproducibility, `result.options` preserves the effective rule, `LLOQ`,
selected observation channel, and calculation settings. Original BLQ markers
remain in `result.data`; zeros belong to the working representation. Counts of
missing, BLQ, and retained observations are recommended for a higher-level
audit trail.

## Parameter rules

| Parameter or group | Rule |
|:-------------------|:------------|
| `Cmax`, `Tmax` | Maximum of actual retained observations after `BLQ -> 0`; the first time is used for ties. An inserted dose-time point is excluded. |
| `Ctaumin` (`Cmin` in steady-state terminology) | Minimum of actual observations in `[dose time, dose time + tau]`, including BLQ and measured zeros. Missing values and an inserted dose-time point are excluded. If `Tmin` is added, it uses the first minimum time. |
| `Ctau` | Actual observation at `tau`, including BLQ as zero. If no sample exists at `tau`, use the general interpolation or extrapolation rule; this does not restore a missing sample. |
| `Clast`, `Tlast` | Last actual quantifiable positive concentration and its time. Trailing BLQ values, zeros, and predicted points do not define `Tlast`. |
| `AUClast`, `AUMClast`, `MRTlast` | Integrate from dose time to `Tlast`; later BLQ values are excluded. |
| `AUCall` | Integrate from dose time to the last actual valid observation, including all trailing BLQ values as zeros. Missing values do not extend the horizon. An inserted dose-time point may start integration but does not increase `Obsnum`. |
| `AUCinf(_pred)`, `AUMCinf(_pred)`, `MRTinf(_pred)`, clearance and volume parameters | Use `AUClast`/`AUMClast` and `Clast` or `Clast_pred`. `AUCall` is not used for the infinity tail. `AUCinf = AUClast + Clast/Kel`. |
| `Kel`, `LZ`, `LZint`, `HL`, `Rsq`, `ARsq`, `NpLZ`, `Clast_pred` | Use actual positive quantifiable terminal observations within the selected range and exclusions. At least three eligible points are required. BLQ values and zeros are removed before logarithmic transformation. |
| `Tlag` | For extravascular administration, the time immediately before the first quantifiable/nonzero concentration. Missing samples are skipped. A measurable first retained sample gives `Tlag = 0`; with no measurable sample, `Tlag` is undefined. |
| `Cdose` | A computational insertion, not BLQ imputation: zero for single-dose EV, `Ctaumin` for steady-state EV, and back-extrapolation from the first two suitable positive quantifiable observations for IV bolus with a documented fallback. It is excluded from `Cmax`, `Cmin`, `Kel`, and `Obsnum`. |
| `Obsnum` | Number of actual retained observations after missing removal, including BLQ values replaced by zero, but excluding an inserted dose-time point. BLQ and missing counts may be reported separately. |
| `AUCtau`, `AUMCtau`, `Cavg` | Include every BLQ value inside the dosing interval as zero. The `tau` boundary may be interpolated under the general rules. |
| `Swing`, `Swingtau`, `Fluc`, `Fluctau`, clearance ratios | A parameter with a zero denominator is not calculated and must not be reported as `Inf`; it is absent or `NaN` according to the API convention. |
| `AUCpct` | `100 * (AUCinf - AUClast) / AUCinf`. M13A AUC coverage is `100 - AUCpct`. |

When a logarithmic trapezoid or logarithmic interpolation has a nonpositive or
equal endpoint, the linear rule is used. Neither BLQ nor zero is passed to a
logarithm.

## Partial AUC

- A BLQ value inside the requested window contributes zero. Missing samples are
  absent. Each interval uses `calcm`, with linear fallback for nonpositive
  endpoints.
- A window boundary between retained observations is interpolated using
  `intpm`. This calculates an integration boundary; it does not restore a
  missing sample.
- An endpoint after `Tlast` but within the observed range, including trailing
  BLQ samples, uses ordinary observed integration and does not require `Kel`.
### Extrapolation beyond observations

For an endpoint beyond the last actual numeric observation, `prtext` defines
the following policy. Missing observations do not extend this boundary;
retained BLQ observations replaced by zero do extend it.

| Value | Rule |
|:---|:---|
| `:err` | Raise an exception when the requested range extends beyond the observations. |
| `:nan` | Return `NaN` for the affected partial AUC when the requested range extends beyond the observations. |
| `:last` | Limit integration to the last available numeric observation. |
| `:extr` | Extrapolate using the terminal regression. |
| `:pred` | Analytically integrate the terminal tail from the last predicted concentration. |

The default is `:err`. With `:last`, truncation at a trailing BLQ sample
corresponds to `AUCall`, not `AUClast`, for a window starting at dose time.
With `:extr`, actual values, including BLQ as zero, are used inside the
observed range. Beyond the last actual observation, `Kel` is required and the
terminal regression determines the extrapolated segment, with predicted
concentrations at its boundaries or an analytic exponential integral. An
observed trailing BLQ zero is not the starting concentration of an
exponential tail. Without `Kel`, the partial AUC is not calculated.

With `:pred`, the tail starts at `Tlast` from `Clast_pred` and requires a
successful terminal regression. For a finite endpoint `t`, its area is
`Clast_pred / Kel * (1 - exp(-Kel * (t - Tlast)))`; the infinite tail is
`Clast_pred / Kel`. No trapezoid from an observed trailing BLQ zero is added.
Thus `:pred` follows the primary `:ignore` semantics for a terminal BLQ run.

`:nan` and `:pred` are documented target extensions. The current 0.10
implementation accepts only `:err`, `:last`, and `:extr`; passing `:nan` or
`:pred` raises `ArgumentError`.

### Terminal BLQ during extrapolation

Terminal BLQ values are the uninterrupted BLQ run after the last positive
quantifiable observation. When `prtext = :extr` crosses this run, the
extrapolation policy defines the following modes:

| Value | Rule |
|:---|:---|
| `:ignore` | Extrapolate from the last quantifiable observation preceding the terminal BLQ run; terminal BLQ values do not anchor or truncate the extrapolated profile. |
| `:zero` | Set the concentration to zero starting at the first terminal BLQ; no positive exponential tail is added after that point. |
| `:keep` | Compatibility mode: extrapolate the concentration while treating terminal BLQ values as ordinary working concentrations (zero under the default BLQ replacement). |

The primary policy is `:ignore`. The `:keep` mode is retained only for
compatibility and is not the main M13A workflow. Without a terminal BLQ run,
all three modes are equivalent. This choice affects extrapolation only; it does
not change `AUClast`, `AUCall`, or the observed-extrema rules.

The current 0.10 `:extr` behavior is closest to compatibility mode `:keep`:
it retains terminal BLQ zeros and starts the beyond-last-observation segment
from the last observed zero. The primary `:ignore` mode and the `:zero` mode
are documented target extensions; no dedicated public keyword currently
exposes these choices.

- An interval containing only trailing BLQ observations within the observed
  range has zero area.
- A start before dose time, an end not later than the start, or a start beyond
  the permitted range is an error. The same BLQ/missing policy applies to
  partial AUMC if that parameter is added.

## All-BLQ profiles and other boundaries

The following are MetidaNCA conventions, not explicit M13A requirements:

- For an all-BLQ profile, `Cmax = Ctaumin = 0`; `Tmax`, and `Tmin` if added, use
  the first actual retained observation under the first-maximum/minimum rule.
- `AUCall = 0` and `AUCtau = 0` when the corresponding interval is covered by
  actual observations; `Cavg = 0`.
- `Clast`, `Tlast`, `AUClast`, `AUMClast`, `Kel`, and dependent elimination,
  infinity, MRT, and clearance parameters are not calculated because no
  quantifiable `Tlast` exists.
- The last BLQ sample must not be reported as `Clast = 0` and then used to
  present `AUClast = 0` as a valid result.

For multiple observation channels, BLQ replacement applies only to the selected
channel; an unspecified channel is an error. In the standalone mutating
multi-channel API, a row is removed only when every channel is missing. NaN/BLQ
is not missing. For `nca!`, a missing value on the selected channel is excluded
from that calculation without mutating the source subject.

UPK and PD require their own explicit policies. Plasma-PK definitions of
`Tlast`, `AUClast`, and the M13A default do not automatically apply to them.

## Analytical example

For times `t = 0:7`, `LLOQ = 1`, and concentrations

```text
[BLQ, 10, BLQ, 8, 4, 2, BLQ, BLQ]
```

the `BLQ -> 0` policy and linear trapezoidal integration give:

- `Cmax = 10`, `Tmax = 1`;
- `Clast = 2`, `Tlast = 5`;
- `AUClast = 23`, `AUCall = 24`;
- `Kel = log(2)` from `(3, 8), (4, 4), (5, 2)`;
- with `tau = 7`: `AUCtau = 24`, `Ctau = 0`, `Ctaumin = 0`;
- partial AUC: `AUC_0_5 = 23`, `AUC_0_6 = AUC_0_7 = 24`,
  `AUC_4_6 = 4`, and `AUC_5_7 = 1`.

If the internal BLQ at `t = 2` is changed to `missing`, that row is removed
rather than replaced by zero. Linear trapezoidal integration then gives
`AUClast = 32` and `AUCall = 33`. This demonstrates why BLQ and missing values
must not be treated as equivalent.

These analytical expectations are regression-tested package behavior, not a new
Phoenix reference.

## Urinary excretion (UPK)

UPK uses a separate library convention; the plasma M13A default is not a
standard for urinary excretion:

- The default rule also replaces a BLQ concentration with zero. The collection
  interval and its volume are retained, its recovered amount is zero, and the
  excretion rate is recalculated after replacement.
- A missing concentration or volume removes the whole interval, including its
  volume, from `AR`, `Vol`, the rate profile, and integration.
- The same `negative` modes are available as for plasma PK. With `:drop`, the
  whole interval and its volume are removed; with `:keep` or `:warn`, its signed
  recovered amount and excretion rate are retained. If no intervals remain after
  filtering, UPK calculation raises `ArgumentError`.
- BLQ intervals are excluded from terminal regression and cannot define
  `Rlast`, including when a custom rule replaces them with a positive value.
- For an all-BLQ profile, `AR = 0` and `AUCall = 0`; `Vol` is the sum of retained
  collection volumes. `Rlast`, `AUClast`, `Kel`, and dependent parameters are
  not calculated.

## [Implementation status](@id blq_implementation_status)

The plasma default, all five negative-concentration modes for PK and UPK,
strict `< LLOQ` boundary, separate `AUClast`/`AUCall` handling, all-BLQ
behavior, UPK rules above, input validation, and analytical examples are
implemented and covered by the package test set.

One partial-AUC limitation remains: with `prtext = :extr`, extrapolation beyond
an observed trailing BLQ sample currently starts that segment from the observed
zero rather than constructing the entire exponential tail from `Clast`. Thus
the current behavior is closest to compatibility mode `:keep`; the primary
`:ignore` mode and alternative `:zero` mode are not implemented. Use
`prtext = :err` or `:last`, or restrict the requested endpoint to the observed
range, when this distinction matters. This case is not claimed to follow the
primary extrapolation rule above.

## References

- [ICH M13A, section 2.2.2.2](https://database.ich.org/sites/default/files/ICH_M13A_Step4_Final_Guideline_2024_0723.pdf):
  BLQ concentrations are set to zero in PK calculations and excluded from
  `kel`/`t1/2` estimation.
- [Phoenix NCA computation rules](https://onlinehelp.certara.com/phoenix/8.2/topics/ncacomprules.htm):
  observation filtering, elimination, interpolation, and partial-AUC rules.
- [Phoenix NCA parameter formulas](https://onlinehelp.certara.com/phoenix/8.3/topics/NCA_parameter_formulas.htm):
  `N_Samples`, `Tlast`/`Clast`, `AUClast`/`AUCall`, `AUCINF_obs`, `Cmin`, and
  `Ctau` definitions.
- [IQ NCA method documentation](https://iqnca.intiquan.com/book/method-documentation.html):
  comparison of BLQ, TLST, and AUCall conventions.
- [Certara: What to do with those BLQs](https://www.certara.com/blog/what-to-do-with-those-blqs/):
  discussion of zero replacement and missing-value approaches.
