# [Negative concentration handling](@id negative_policy)

This page defines the implemented negative-concentration policy for plasma PK
and urinary excretion (UPK). Negative values are distinct from missing samples
and BLQ markers and are processed before BLQ replacement. For the subsequent
classification and replacement steps, see [Missing and BLQ handling](@ref blq_policy).

## Options

Select the mode with `nca!(subject; negative = ...)` for PK or UPK. The default
is `negative = :error`.

| Option | Behavior |
|:---|:---|
| `:keep` | Preserve the original negative values. |
| `:zero` | Replace negative values with zero; retain the observations as measured zeros, not BLQ markers. |
| `:drop` | Handle each negative value as missing: remove the concentration and its associated time from the working calculation list. |
| `:error` | Raise an error and stop the calculation. |
| `:warn` | Preserve the original negative values and issue a warning. |

Modes `:keep` and `:warn` are research workflows: retained negative
concentrations can affect observed extrema and integration, and cannot enter
logarithmic transformations or terminal regression. Mode `:zero` creates an
ordinary numeric zero, not an explicit BLQ marker. Mode `:drop` does not extend
the observed time range. Mode `:warn` issues one warning per subject;
`warn = false` suppresses it.

A separate, explicit baseline-correction preprocessing rule for endogenous
substances may justify `:zero`; negative values must not silently disappear
from a PK profile.

## Scope and validation

The source subject is not mutated, and `result.options[:negative]` records the
selected mode. `±Inf`, non-numeric values, and incompatible units remain invalid
input under every mode. PD calculations and the standalone `applylimitrule!`
API do not use this keyword.

Negative-value handling is applied before BLQ replacement. Consequently,
`:zero` produces measured zeros rather than values that can later be classified
as BLQ, while `:drop` removes the observation before the BLQ working list is
constructed.

## [Urinary excretion](@id negative_upk)

The same five modes are available for UPK, with interval-wise consequences:

- With `:drop`, the whole collection interval and its volume are removed.
- With `:keep` or `:warn`, the signed recovered amount and excretion rate are
  retained.
- With `:zero`, the interval and volume are retained and its recovered amount is
  zero.
- If no intervals remain after filtering, UPK calculation raises
  `ArgumentError`.

The general UPK missing and BLQ rules are described in
[Missing and BLQ handling](@ref blq_policy).

## [Implementation status](@id negative_implementation_status)

All five modes for PK and UPK, application before BLQ replacement, warning
suppression, interval-wise UPK filtering, source-subject immutability, and option
recording are implemented and covered by the package test set.
