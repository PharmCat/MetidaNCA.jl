# [Missing and BLQ handling](@id blq_policy)

!!! info "MetidaNCA 0.10 policy"
    This page describes the implemented plasma-PK default and the explicit UPK
    conventions for version 0.10. The analytical examples below are covered by
    regression tests. [Implementation status](@ref blq_implementation_status)
    summarizes the covered behavior.

Separate pages describe [negative concentrations](@ref negative_policy),
[extrapolation beyond observations](@ref extrapolation_policy), and
[terminal BLQ values during extrapolation](@ref terminal_blq_policy).

## Purpose and scope

The policy distinguishes missing samples from concentrations below the lower
limit of quantification (BLQ). Its default plasma-PK approach follows ICH M13A:
BLQ concentrations are set to zero for observed pharmacokinetic calculations and
are excluded from terminal elimination estimation. General NCA definitions
follow the textbook and review literature listed in
[References](@ref policy_references) where applicable.

M13A concerns bioequivalence studies of immediate-release solid oral products.
It is not a universal rule for urinary excretion (UPK), pharmacodynamic (PD), or
all research NCA workflows. The M13A default in this policy applies to plasma
PK. A custom [`LimitRule`](@ref) remains a research option and must not be
described as M13A-compliant when it uses different rules.

BLQ handling is configurable across NCA software. This page describes the
MetidaNCA conventions and does not assume numerical equivalence with another
implementation without independent reference output.

## Observation classification

- **Missing (`missing`)**: no usable concentration was obtained or parsed. The
  sample is removed from the working calculation list before NCA. It is not
  replaced by zero, does not extend the observed time range, and is not restored
  as an observation by interpolation.
- **BLQ marker (`NaN`)**: an explicitly identified BLQ concentration, not a
  missing value. Under the default PK policy it becomes zero and remains a
  retained observation.
- **Numeric BLQ**: any concentration below `LLOQ`, including a measured zero
  (`0`). A concentration equal to `LLOQ` is quantifiable.
- **Quantifiable**: a concentration greater than or equal to `LLOQ`. Terminal
  elimination and `Tlast` additionally require a positive concentration.
- **Retained observation**: an actual observation remaining after missing-value
  removal. A BLQ value replaced by zero is retained.
- **Inserted point**: a synthetic dose-time point used to start integration. It
  is not an actual observation.

Without a specified `LLOQ`, numeric concentrations must not be guessed to be
BLQ. Only explicit BLQ markers are classified without it. `LLOQ` and
concentrations must use compatible units. A measured zero is not missing; it is
a numeric BLQ below `LLOQ`.

Negative source concentrations are not BLQ values. They are processed before
BLQ replacement according to the separate
[negative-concentration policy](@ref negative_policy) and are not reclassified
as BLQ afterward.

!!! warning "Laboratory BLQ codes"
    A non-numeric concentration string that does not match the `blq` label is
    imported as `missing` and removed from the working list. A missing or
    mis-specified BLQ code therefore changes `AUCall`, `AUClast`, and dependent
    parameters: for `["0", "10", "BLQ", "4", "2"]`, `AUCall` is `15` with
    `blq = "BLQ"` but `22` when the label is not passed. The label is compared
    exactly (case and spaces matter). Control laboratory codes
    organisationally and always pass `blq`, or normalise the source data before
    import; do not rely on silent row removal.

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
| `Ctau` | Actual observation at `tau`, including BLQ as zero. If no sample exists at `tau`, use the general interpolation or [extrapolation policy](@ref extrapolation_policy); this does not restore a missing sample. |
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

## Partial AUC within observations

- A BLQ value inside the requested window contributes zero. Missing samples are
  absent. Each interval uses `calcm`, with linear fallback for nonpositive
  endpoints.
- A window boundary between retained observations is interpolated using
  `intpm`. This calculates an integration boundary; it does not restore a
  missing sample.
- An endpoint after `Tlast` but within the observed range, including trailing
  BLQ samples, uses ordinary observed integration and does not require `Kel`,
  except for `prtext = :pred`, whose modeling starts at `Tlast`.
- An interval containing only trailing BLQ observations within the observed
  range has zero area under ordinary integration (`:last`/`:extr`). With
  `prtext = :pred`, the part after `Tlast` follows the terminal regression, so
  such an interval is not necessarily zero.

For endpoints beyond the observed range, see the
[extrapolation policy](@ref extrapolation_policy) and the
[terminal-BLQ policy](@ref terminal_blq_policy).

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

These analytical expectations are regression-tested package behavior, not an
external software reference. Extrapolated values for the same profile are given
in the [extrapolation example](@ref extrapolation_example).

## Urinary excretion (UPK)

UPK uses a separate library convention; the plasma M13A default is not a
standard for urinary excretion:

- The default rule also replaces a BLQ concentration with zero. The collection
  interval and its volume are retained, its recovered amount is zero, and the
  excretion rate is recalculated after replacement.
- A missing concentration or volume removes the whole interval, including its
  volume, from `AR`, `Vol`, the rate profile, and integration.
- Negative concentrations follow the [UPK negative-value rules](@ref negative_upk).
- BLQ intervals are excluded from terminal regression and cannot define
  `Rlast`, including when a custom rule replaces them with a positive value.
- For an all-BLQ profile, `AR = 0` and `AUCall = 0`; `Vol` is the sum of retained
  collection volumes. `Rlast`, `AUClast`, `Kel`, and dependent parameters are
  not calculated.

## [Implementation status](@id blq_implementation_status)

The plasma default, strict `< LLOQ` boundary, separate `AUClast`/`AUCall`
handling, all-BLQ behavior, UPK rules above, input validation, and analytical
examples are implemented and covered by the package test set. Partial AUC within
the observed range includes trailing-BLQ windows and linear fallback for
nonpositive endpoints. Negative concentrations and extrapolation have separate
implementation-status sections on their respective pages.

## [References](@id policy_references)

- [ICH M13A, section 2.2.2.2](https://database.ich.org/sites/default/files/ICH_M13A_Step4_Final_Guideline_2024_0723.pdf):
  BLQ concentrations are set to zero in PK calculations and excluded from
  `kel`/`t1/2` estimation.
- [Gabrielsson J, Weiner D. Non-compartmental analysis (2012)](https://pubmed.ncbi.nlm.nih.gov/23007438/),
  PMID 23007438, DOI 10.1007/978-1-62703-050-2_16: general NCA definitions,
  AUC integration, terminal elimination, and urinary excretion analysis.
