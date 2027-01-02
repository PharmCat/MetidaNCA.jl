# [Terminal BLQ during extrapolation](@id terminal_blq_policy)

This page defines how `blqextr` handles a terminal BLQ run when
`prtext = :extr` crosses the last observation. The general extrapolation options
and analytical tail formulas are described in the
[extrapolation policy](@ref extrapolation_policy).

## Terminal BLQ run

A terminal BLQ run is the uninterrupted BLQ suffix ending at the last retained
observation. It is identified from BLQ markers, not replacement values, so a
custom positive `atmax` does not change its classification. A measured zero
before the first BLQ is not part of this suffix.

## Options

The default and primary policy is `blqextr = :ignore`.

| Value | Rule |
|:---|:---|
| `:ignore` | Exclude the tail after the last positive quantifiable observation (`Tlast`, `Clast`), including measured zeros and terminal BLQ values; extrapolate from actual `Clast` using predicted boundary concentrations. |
| `:zero` | Integrate observations through the first terminal BLQ (`Tzero`) using their limit-rule replacement values, and use a zero tail beyond `Tzero`; a measured zero before `Tzero` remains an observation, and no regression-based tail is added. |
| `:keep` | Compatibility mode: retain terminal BLQ values as ordinary working concentrations (zero under the default replacement) and extrapolate from the last observation. |

The `:keep` mode is retained for compatibility with earlier `:extr` results and
is not the main M13A workflow. Without a terminal BLQ run, all three modes are
equivalent.

This choice affects partial AUC only; it does not change `AUClast`, `AUCall`,
`AUCinf`, `Ctau`, or observed-extrema rules. `prtext = :pred` always follows
`:ignore` semantics independently of `blqextr`.

With `:zero` and an actual terminal BLQ run, the zero tail and observed area do
not require `Kel`. The other regression-based modes return `NaN` for the
affected window when no successful terminal regression is available.

!!! note "Migration from 0.10.0"
    In 0.10.1 `prtext = :pred` stops the observed integration at `Tlast` for
    any endpoint beyond `Tlast`, including endpoints inside a trailing BLQ run.
    A window ending inside that run therefore uses the analytic tail and
    requires `Kel` (otherwise the result is `NaN`), whereas 0.10.0 used ordinary
    observed integration there. Compare affected subjects and record the
    modeling start before migrating.

## Validation example

For the profile in the [extrapolation example](@ref extrapolation_example), the
last quantifiable observation is at `Tlast = 5`, and terminal BLQ values occur at
`t = 6` and `t = 7`. For `AUC_0_8`, `:ignore` gives `26.375`, `:zero` gives `24`,
and `:keep` gives `24.125`. The predicted-concentration mode `:pred` is
independent of `blqextr` and gives approximately `25.524716321555686`.

## Additivity

Partial AUC with `prtext = :pred` is additive: observed integration stops at
`Tlast` for any endpoint beyond `Tlast`, and the analytic tail is a fixed
exponential, so `AUC(a,d) = AUC(a,c) + AUC(c,d)` for any allowed split `c`. This
holds when boundary interpolation and integration are consistent — use
`intpm = :calcm`. A mixed `intpm ≠ calcm` builds the split boundary with a
different model than the observed segment, so whole-profile additivity is not
guaranteed; the same mixed settings can also make accumulated partial AUC and
`AUCtau` non-monotone as the window endpoint moves. For the steady-state
`AUCtau` scenario prefer `intpm = :calcm`.

Partial AUC with `prtext = :extr` is **not** additive across the terminal-BLQ
boundary in general. The discrepancy `AUC(a,d) - AUC(a,c) - AUC(c,d)` depends on
`blqextr`, `calcm`, and the limit-rule replacement `atmax`; it is zero only in
particular configurations, for example `:extr` with `blqextr = :keep` on the
observed portion, or `:extr` with `blqextr = :zero` when the terminal BLQ
contributes zero. Changing `calcm` to `:luld`/`:logt`/`:luldt` does **not** by
itself restore additivity for `blqextr = :ignore`, because the observed base
changes at `Tlast` independently of the tail trapezoid rule.

## [Implementation status](@id terminal_blq_implementation_status)

All three `blqextr` modes are implemented and covered by the package test set,
including shifted time origins, Unitful values, custom BLQ replacement, profiles
without terminal regression, and independence of `prtext = :pred` from
`blqextr`. `result.options` records the selected mode.
