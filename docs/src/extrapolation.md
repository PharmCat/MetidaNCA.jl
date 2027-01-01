# [Extrapolation beyond observations](@id extrapolation_policy)

This page defines the `prtext` policy for a partial-AUC endpoint beyond the last
actual numeric observation. Missing observations do not extend this boundary;
retained BLQ observations replaced by zero do extend it. Rules for endpoints
inside the observed range are given in [Missing and BLQ handling](@ref blq_policy).

## Options

The default is `prtext = :err`.

| Value | Rule |
|:---|:---|
| `:err` | Raise an exception when the requested range extends beyond the observations. |
| `:nan` | Return `NaN` for the affected partial AUC when the requested range extends beyond the observations. |
| `:last` | Limit integration to the last available numeric observation. |
| `:extr` | Extrapolate using the terminal regression. |
| `:pred` | Analytically integrate the terminal tail from the last predicted concentration. |

With `:last`, truncation at a trailing BLQ sample corresponds to `AUCall`, not
`AUClast`, for a window starting at dose time. `:nan` affects only the window
whose endpoint crosses the observed range; other windows in the same call are
calculated normally.

## Terminal-regression modes

With `:extr`, the terminal regression determines predicted concentrations at
the extrapolated boundaries and `calcm` integrates that segment. `blqextr`
selects the observed base and the start of this segment according to the
[terminal-BLQ policy](@ref terminal_blq_policy).

With `:pred`, observed integration stops at `Tlast`; the tail starts from
`Clast_pred` and is integrated analytically. For a start
`t_start = max(t1, Tlast)` and finite endpoint `t2`, its area is
`Cpred(t_start) / Kel * (1 - exp(-Kel * (t2 - t_start)))`. No trapezoid from an
observed trailing BLQ zero is added, and `blqextr` does not change `:pred`.

`:extr` and `:pred` return `NaN` for the affected window without a successful
terminal regression. The exception is `:extr` with `blqextr = :zero` and an
actual terminal BLQ run: its zero tail and observed area do not require `Kel`.

Additivity of partial AUC across the terminal-BLQ boundary is described in the
[terminal-BLQ policy](@ref terminal_blq_policy). In short: `:pred` is additive
when boundary interpolation and integration are consistent
(`intpm = :calcm`); `:extr` is not additive in general — the discrepancy depends
on `blqextr`, `calcm`, and `atmax`, and is not removed merely by choosing a
logarithmic `calcm`.

Because the `:extr` tail is integrated with `calcm`, `calcm = :lint` produces a
linear chord. This chord is non-monotone for `blqextr = :keep` (it starts from a
zero BLQ value, so the area can decrease as the window lengthens) and diverges
from the standard exponential tail for long windows: for example `AUC_0_100`
with `:extr` is `23 + 96 * (1 + 2^-96) ≈ 119`, while `:pred` gives
`23 + 2 * (1 - 2^-96) / log(2) ≈ 25.885`. Use `:pred` for a fully regression-
consistent exponential tail.

A start before dose time, an end not later than the start, or a start beyond the
permitted range is an error. The same BLQ/missing policy applies to partial AUMC
if that parameter is added.

## [Analytical example](@id extrapolation_example)

For times `t = 0:7`, `LLOQ = 1`, and concentrations

```text
[BLQ, 10, BLQ, 8, 4, 2, BLQ, BLQ]
```

the observed results are `AUClast = 23`, `AUCall = 24`, `Tlast = 5`, and
`Kel = log(2)`; see the [BLQ analytical example](@ref blq_policy). For
`AUC_0_8`, the regression gives `Cpred(8) = 0.25`, and the extrapolation modes
give:

- `:last = 24`;
- `:nan = NaN`;
- `:extr` with `blqextr = :ignore` gives `26.375`;
- `:extr` with `blqextr = :zero` gives `24`;
- `:extr` with `blqextr = :keep` gives `24.125`;
- `:pred = 23 + 1.75/log(2) ≈ 25.524716321555686`.

These analytical expectations are regression-tested package behavior, not an
external software reference.

## [Implementation status](@id extrapolation_implementation_status)

Partial AUC supports all five `prtext` modes, including shifted time origins,
Unitful values, and profiles without terminal regression. `result.options`
records `partials`, `prtext`, and `blqextr`. The three `blqextr` modes are
covered by the [terminal-BLQ implementation status](@ref terminal_blq_implementation_status).
