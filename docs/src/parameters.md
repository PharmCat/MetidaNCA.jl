# [Parameter list](@id parameter_list)

!!! info "Calculation policies"
    The [missing and BLQ policy](@ref blq_policy) defines how these values affect
    the parameters below. See also the policies for
    [negative concentrations](@ref negative_policy),
    [extrapolation](@ref extrapolation_policy), and
    [terminal BLQ values](@ref terminal_blq_policy).

## Basic parameters

### :Cmax

Maximum concentration from dose time to dose time + tau (if tau > 0). First observation used.

### :Tmax

Time at maximum concentration from dose time to dose time + tau (if tau > 0). First observation used.

### :Clast

Last observed concentration (>0).

### :Tlast

Time of the last positive quantifiable observation. Trailing BLQ values and
predicted points are excluded; see the [BLQ policy](@ref blq_policy).

### :Tlag

Time of the last observation below the limit of quantification before the first
measurable observation. Calculated for extravascular administration only. If the
first observation is measurable, there is no earlier time in the profile and
`Tlag` is set to zero.

### :Cdose

By default dose time is 0. If concentration at dose time present in observation list - this concentration will be used.
For extravascular setting (:ev) if τ used (τ > 0) Cdose set as minimum concentration from dose time to τ time [:Ctaumin](#:Ctaumin), else set equal to zero.
For IV (:iv) if 1-st observation > 2-nd observation > 0 then logarithmic extrapolation used, else set equal to 1-st observation.

If dose time falls between sampling points, a point with that time and with the
concentration given by the rules above is inserted into the profile, and the
area is calculated from it. Concentration at dose time is not interpolated from
the neighbouring observations: for extravascular administration without `tau` it
is equal to zero.

### AUC / AUMC

Area under Curve / Area under the Moment Curve.

```math
AUC = \sum_{n=1}^N AUC_{n}
```

```math
AUMC = \sum_{n=1}^N AUMC_{n}
```

Where `AUCn`/`AUMCn`- partial AUC/AUMC.

#### Linear trapezoidal rule

```math
AUC\mid_{t_1}^{t_2} = \delta t \times \frac{C_1 + C_2}{2}
```

```math
AUMC\mid_{t_1}^{t_2} = \delta t \times \frac{t_1 \times C_1 + t_2 \times C_2}{2}
```

#### Logarithmic trapezoidal rule

```math
AUC\mid_{t_1}^{t_2} =   \delta t \times \frac{ C_2 - C_1}{ln(C_2/C_1)}
```

```math
AUMC\mid_{t_1}^{t_2} = \delta t \times \frac{t_2 \times C_2 - t_1 \times C_1}{ln(C_2/C_1)} -  \delta t^2 \times \frac{ C_2 - C_1}{ln(C_2/C_1)^2}
```

#### Interpolation

##### Linear interpolation rule

```math
C_x = C_1 + \frac{(t_x-t_1)\times(C_2 - C_1)}{t_2 - t_1}
```

##### Logarithmic interpolation rule

```math
C_x = exp\left(ln(C_1) + \frac{(t_x-t_1)\times(ln(C_2) - ln(C_1))}{t_2 - t_1}\right)
```

#### :AUClast

Area under the curve from dose time to the last positive quantifiable
observation; later BLQ values are excluded.

#### :AUMClast

Area under the Moment Curve from dose time to last observed concentration (>0).
Dose time is the starting point for this calculation.

#### :AUCall

Area under the curve through the last actual retained observation. Trailing BLQ
values contribute zero; missing observations do not extend the horizon.

### :Kel

𝝺z - elimination constant. Linear regression at the terminal phase used for logarithmic transformed concentration data.
The [BLQ policy](@ref blq_policy) excludes BLQ values before logarithmic
transformation and uses only positive quantifiable observations.

The interval is selected automatically if `kelauto = true`. Regressions are run
over the last three points with non-zero concentration, then over the last four,
five and so on. Points prior to `Cmax` are not used; the `Cmax` point itself
enters the interval for a bolus model (`adm = :iv`) only. Points with zero
concentration are excluded. Of the intervals obtained, the one with the highest
adjusted coefficient of determination is taken, and where values agree within
0.0001 the one with more points is taken. Only regressions with a **negative
slope** (decreasing concentration) are accepted; if no such interval exists,
`:Kel` is `NaN` and the dependent parameters (`:HL`, `:AUCinf`, `:AUCpct`,
`:MRTinf`, clearance and volume parameters) are not calculated. The interval bounds returned by
`getkeldata` are the points actually used, with excluded and zero points
dropped.

### :HL

Half-Life; T1/2

```math
HL = ln(2) / \lambda_z
```

### :Rsq

 Coefficient of determination (R²).

### :ARsq

Adjusted coefficient of determination (R²).

### :NpLZ

Number of points for elimination calculation.

### :MRTlast

Mean residence time (MRT) from the dose time to the time of the last observed concentration.

```math
MRT_{last} = AUMC_{last} / AUC_{last}
```

## If :Kel calculated

### :AUCinf

AUC extrapolated from the last observed concentration to infinity.

```math
AUC_\infty = AUC_{last} + \frac{C_{last}}{\lambda_z}
```

### :AUMCinf

AUMC extrapolated from the last observed concentration to infinity. Here `t_last`
is the time of the last observed concentration **relative to the dose time**
(`Tlast - dose_time`), consistent with the dose-relative time scale of
`AUMClast`.

```math
AUMC_\infty =  AUMC_{last} + \frac{t_{last}\times C_{last}}{\lambda_z} + \frac{C_{last}}{\lambda_z^2}
```

### :AUCpct

Percentage of AUCinf due to extrapolation from the last observed concentration to infinity.

```math
AUCpct = (AUC_\infty - AUC_{last}) / AUC_\infty * 100 \%
```

#### :AUCinf_pred

AUC extrapolated to infinity from the predicted concentration.

```math
AUC_{\infty pred} = AUC_{last} + \frac{C_{last pred}}{\lambda_z}
```

`C_{last pred}` (`:Clast_pred`) is the concentration at `Tlast` predicted by the terminal phase regression.

### :MRTinf

Mean residence time extrapolated to infinity. `:MRTinf_pred` uses `AUCinf_pred` and `AUMCinf_pred`.

```math
MRT_\infty = AUMC_\infty / AUC_\infty
```

## If Dose used

### Clearance

#### :Cllast

```math
CL_{last} = Dose / AUC_{last}
```

#### :Cl, :Cl_F

Total body clearance, calculated if `:Kel` is calculated. `:Cl` is reported for
intravascular administration (`adm = :iv`). For extravascular administration
(`adm = :ev`) the bioavailability is unknown, so the apparent clearance `:Cl_F`
(CL/F) is reported instead. `:Cl_pred` and `:Cl_F_pred` use `AUCinf_pred`.

```math
CL = Dose / AUC_\infty
```

### Volume of distribution

#### :Vz, :Vz_F

Volume of distribution based on the terminal phase. `:Vz` is reported for
`adm = :iv` and the apparent volume `:Vz_F` (Vz/F) for `adm = :ev`.
`:Vz_pred` and `:Vz_F_pred` use `AUCinf_pred`.

```math
V_z = \frac{Dose}{\lambda_z \times AUC_\infty}
```

#### :Vss

Volume of distribution at steady state, for `adm = :iv` only. `:Vss_pred` uses
`:Cl_pred` and `:MRTinf_pred`.

```math
V_{ss} = CL \times MRT_\infty
```

##  Steady-state parameters (If τ used)

For `Ctaumin`, `Ctau`, `AUCtau`, and zero-denominator cases, see
[Missing and BLQ handling](@ref blq_policy). If `tau` extends beyond the last
observation, steady-state parameters require a successful terminal slope for
extrapolation; otherwise they are not calculated.

τ-time = dose_time + τ

### :AUCtau

Area under the curve from dose time to τ-time.

### :AUMCtau

Area under the Moment Curve from the dose time to τ-time.

### :Ctau

Concentration at τ-time.

### :Ctaumin

Minimum concentration from the dose time to τ-time.

### :Cavg

```math
C_{avg} = AUC_\tau / \tau
```

### :Fluc

Fluctuation

```math
Fluc = ( C_{max} - C_{\tau min} ) / C_{avg} * 100 \%
```

### :Fluctau

Fluctuation Tau

```math
Fluc\tau = ( C_{max} - C_{\tau} ) / C_{avg} * 100 \%
```

### :Cltau, :Cltau_F

Clearance at steady state. `:Cltau` is reported for `adm = :iv` and `:Cltau_F`
for `adm = :ev`.

```math
CL_\tau = Dose / AUC_\tau
```

### :Vztau, :Vztau_F

Terminal phase volume of distribution at steady state, if `:Kel` is calculated.
`:Vztau` is reported for `adm = :iv` and `:Vztau_F` for `adm = :ev`.
These are internal MetidaNCA conventions; there is no external Phoenix reference
parameter for `Vztau`/`Vsstau`, so they should not be treated as externally
validated values.

```math
V_{z\tau} = \frac{Dose}{\lambda_z \times AUC_\tau}
```

### :Vsstau

Volume of distribution at steady state for `adm = :iv`, if `:Kel` is calculated.
Internal convention, see the note at `:Vztau`.
`:Vsstau_pred` uses `:MRTtauinf_pred`.

```math
V_{ss\tau} = CL_\tau \times MRT_{\tau\inf}
```

### :Accind

Accumulation index.

```math
Accind = \frac{1}{1 - exp(-\lambda_z \tau)}
```

### :MRTtauinf

```math
MRT_{\tau\inf} = \frac{AUMC_\tau + \tau * (AUC_\infty - AUC_\tau)}{AUC_\tau}
```
!!! note
    Equal with Phoenix WinNonlin parameter `MRTINF_obs` calculated for steady-state data.

### :MRTtauinf_pred

```math
MRT_{\tau\inf} = \frac{AUMC_\tau + \tau * (AUC_{\infty pred} - AUC_\tau)}{AUC_\tau}
```

!!! note
    Equal with Phoenix WinNonlin parameter `MRTINF_pred` calculated for steady-state data. 


### :Swing

```math
Swing = (C_{max} - C_{\tau min}) / C_{\tau min}
```

### :Swingtau

```math
Swing_{\tau} = (C_{max} - C_{\tau}) / C_{\tau}
```

!!! note "Zero denominators"
    `:Swing` and `:Swingtau` are absent when their denominator
    (`C_{\tau min}` or `C_\tau`) is zero. `:Fluc`, `:Fluctau`, clearance and
    other ratio parameters are absent when their denominator is zero; infinite
    ratios are not reported.

## Partial AUC (AUC_<t1>_<t2>)

Partial AUC between two arbitrary times `t1` and `t2` can be requested with
`partials = [(t1, t2)]` in `nca!`. The result is stored as `AUC_<t1>_<t2>`.
The [BLQ policy](@ref blq_policy) defines interpolation across missing samples
and trailing-BLQ windows. Points outside the measured profile are handled
according to `prtext`:

- `:err` — an error is raised if the requested end time exceeds the last observation;
- `:nan` — the affected partial AUC is `NaN`;
- `:last` — integration stops at the last observation;
- `:extr` — the terminal-phase regression extrapolates beyond the last observation
  according to `blqextr`;
- `:pred` — the terminal exponential model is integrated analytically from
  `Clast_pred` at `Tlast`, independently of `blqextr`.

For `prtext = :extr`, `blqextr = :ignore` (default) excludes the tail after the
last positive quantifiable observation (`Tlast`), `:zero` integrates observations
through the first terminal BLQ (`Tzero`) using its limit-rule replacement value
and then uses a zero tail beyond `Tzero`, and
`:keep` preserves the earlier behavior of extrapolating from the last working
observation. `:extr` and `:pred` return `NaN` without terminal regression;
`:zero` with a terminal BLQ run does not require `Kel`. See the
[extrapolation policy](@ref extrapolation_policy) for boundary rules and analytical
examples and the [terminal-BLQ policy](@ref terminal_blq_policy) for `blqextr`.
The selected `partials`, `prtext`, and `blqextr` are recorded in
`result.options`.

## Urinary excretion (UPK) parameters

Urinary data are imported with `upkimport` from collection intervals
(`start`/`end` times), concentrations and volumes. A subject is a
`UPKSubject`; calculation is performed with `nca!`, producing the same
elimination-regression parameters as PK (`:Kel`, `:HL`, `:LZ`, `:LZint`,
`:Rsq`, `:ARsq`, `:NpLZ`, `:AUCpct`).

### Preprocessing

- A zero initial excretion point is added at zero time when the first interval
  starts after dose time, or at the start of the first interval otherwise.
- Intervals before dose time are filtered out. A missing concentration or volume
  removes the whole interval, including its volume.
- The default BLQ rule replaces a NaN/BLQ concentration with zero but retains
  the interval and volume. Excretion rates are recalculated after replacement.
  BLQ intervals are excluded from terminal regression even if a custom rule
  assigns them a positive replacement.
- Negative concentrations are accepted by `upkimport` and processed by the
  `negative` keyword of `nca!` before BLQ replacement. The default `:error`
  raises `ArgumentError`; `:keep` preserves values, `:zero` replaces them with
  zero, `:warn` preserves them with a warning, and `:drop` removes the whole
  interval, including its volume. An empty profile after filtering is an error.
- Infinite concentrations and non-positive or infinite volumes are rejected
  with `ArgumentError`.

### Excretion rate and midpoint

For each interval the excretion rate is calculated as

```math
rate = C \times Vol / \Delta t
```

where `Δt` is the interval length; the interval midpoint
`t_mid = (t_{start} + t_{end}) / 2` is used as the time coordinate for the
rate profile and the elimination regression.

### :AR, :Vol, :Prec

`:AR` is the amount recovered, the sum of `C × Vol` over valid intervals;
`:Vol` is the total volume over the same intervals. `:Prec` is the percentage
of the administered dose recovered: `100 × AR / Dose`.

### :Maxrate, :Tmax

Maximum excretion rate and its midpoint time.

### :Rlast

Last positive quantifiable excretion rate. Trailing zero and BLQ intervals do not
define `Rlast`; if none exists, `Rlast`, `AUClast` and dependent parameters are
absent.

### :AUClast, :AUCall, :AUCinf

`:AUClast` integrates the rate profile through the midpoint of the last interval
with a positive quantifiable rate; `:AUCall` uses all retained points. When
`:Kel` is available, `AUCinf = AUClast + Rlast / Kel` and `:AUCpct` is the
extrapolated percentage. For an all-BLQ profile, `AR` and `AUCall` are zero,
`Vol` includes the retained collection volumes, and terminal parameters are
absent.

!!! note
    The UPK rate method and midpoint convention follow the standard urinary
    excretion rate approach (see Gabrielsson & Weiner, *Non-compartmental
    analysis*, 2012, PMID 23007438, and the secondary source at
    boomer.org); the implementation is additionally confirmed against Phoenix
    reference fixtures.

End-to-end example:

```julia
ds = upkimport(data, :stime, :etime, :conc, :vol)
nca!(ds)
```

## Pharmacodynamic (PD) parameters

PD data are imported with `pdimport`; a subject is a `PDSubject`. Baseline and
threshold are set with `setbl!` and `setth!`. Parameters are defined here as
MetidaNCA conventions, not as a single external standard.

### :AUCABL

AUC above the baseline.

### :AUCBBL

AUC below the baseline.

### :AUCATH

AUC above the threshold.

### :AUCBTH

AUC below the threshold.

### :AUCNETB, :AUCNETT

Net areas are calculated as `AUCNETB = AUCABL - AUCBBL` and
`AUCNETT = AUCATH - AUCBTH`.

### Time parameters

`:TABL` and `:TBBL` are times above and below the baseline; `:TATH` and `:TBTH`
are times above and below the threshold. `:AUCBTW` is the area between baseline
and threshold, and `:TIMEBTW` is the corresponding signed time difference.
Tau variants use the suffix `tau`.

!!! note "`intpm` limitation"
    Although `intpm` is accepted by the PD calculation method, interpolation
    of NaN/missing observations always uses `:lint`, and tau calculations use
    `calcm`. `intpm` should not be understood as a general interpolation
    method for PD data.

## Sparse sampling (`auc_sparse`)

`auc_sparse` computes an AUC from a vector `obs` of **mean concentrations per
time point** across subjects (destructive sampling design). It accepts the
already-averaged vector; averaging of subject-level data is not performed
inside the function.

Requirements and limitations:

- time points must be strictly increasing;
- at least two points are required;
- NaN/missing values are not handled and must be removed beforehand;
- only the point estimate AUC is returned — no variance or confidence
    interval is computed.

Example:

```julia
auc_sparse(time, conc_mean)
```

The method follows Bailer AJ, *Testing for the equality of area under the
curves when using destructive measurement techniques*, 1988, DOI
10.1007/BF01062139; confidence-interval extensions are described in Nedelman
JR, Gibiansky E, Lau DTW, *Applying Bailer's Method for AUC Confidence
Intervals to Sparse Sampling*, DOI 10.1023/A:1016255124336.

## References

- [Gabrielsson J, Weiner D. Non-compartmental analysis (2012)](https://pubmed.ncbi.nlm.nih.gov/23007438/),
  PMID 23007438, DOI 10.1007/978-1-62703-050-2_16.
- MonolixSuite PKanalix parameters —
  <https://monolixsuite.slp-software.com/pkanalix/2024R1/parameters>.
- Bailer AJ (1988), DOI 10.1007/BF01062139; Nedelman JR et al., DOI
  10.1023/A:1016255124336.
- Urinary excretion rate method —
  <https://www.boomer.org/c/p4/c05/c0506.php>.
