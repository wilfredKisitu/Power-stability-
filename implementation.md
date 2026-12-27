# IEEE-39 synthetic inertia study: methodology and results

The full typeset report is available in [`implementation.tex`](implementation.tex).

## Status and main conclusion

This document separates two experiments that must not be conflated:

1. **Legacy IEEE-14 surrogate study.** The original `main.py` uses a coherent
   single-frequency model and generated measurements. Its random-stream and
   ZIP-fit defects were corrected; these experiments remain software
   self-tests, not evidence about a multi-machine grid.
2. **IEEE-39 dynamic event study.** `ieee39_dynamic_study.py` uses the
   packaged ANDES IEEE-39 dynamic case, represents the 19 static loads with
   57 frequency/voltage-dependent `FLoad` devices, applies a known load step,
   and compares two inertia-estimation approaches. It is an **event-based
   synthetic study**, not an ambient-data experiment.

The direct load-step/RoCoF estimator is not reliable across the tested
frequency channels, sample rates, and slope windows. A multi-machine
swing-equation regression is substantially more accurate **when the
simulator's rotor-speed and mechanical/electrical-torque signals are
available**. Those are internal model signals, not PMU-only measurements;
this is an equation-consistency benchmark and an instrumentation-dependent
candidate, not field validation.

The workspace has no real PMU or disturbance recordings. A converged
grid-forming (GFM) inverter model is also not included in the results. Those
limitations cannot honestly be marked solved by synthetic data or invented
controller parameters.

## Research question and benchmark scope

The proposal asks whether ambient observations can identify inertia and
stability behavior while separating synchronous machines, inverter response,
and voltage-dependent loads. To move beyond the original IEEE-14 coherent
frequency surrogate, this iteration uses ANDES 2.0.0's packaged
`ieee39/ieee39_full.xlsx` dynamic case [1]. ANDES `GENROU` represents
synchronous-machine rotor dynamics; its `M` parameter is the machine startup
time \(2H\), and its rotor-speed equation has the form
\[
  M_i \dot{\omega}_i
  = T_{m,i}-T_{e,i}-D_i(\omega_i-1).
\]
The code's simulation reference is therefore
\[
  H_{\mathrm{ref}}=\frac{1}{2}\sum_i M_i u_i
  =906.92469\ {\rm s},
\]
on the ANDES system base. This large equivalent value is strongly affected
by the case's GENROU machine at bus 39; it should be read as a property of
this packaged case and parameterization, not as a generic IEEE-39 target.

The public IEEE/MATPOWER case establishes a network test case, not a
validated dynamic parameter set [9]. IEEE Std 1110-2019 is relevant to
synchronous-machine modeling and parameter verification, but it does not
certify this packaged model or give an estimator pass/fail percentage [7].
The ENTSO-E RoCoF report describes inertia assessment and the effects of
load response and controls; it likewise does not define a universal
estimation-error tolerance [6]. NERC MOD-033-3 model-validation practice
calls for comparing model behavior with actual system behavior, including
dynamic event data; this workspace cannot perform that comparison [5].

IEEE C37.118.1 defines synchrophasor, frequency, and RoCoF measurement
accuracy tests. Its steady-state frequency-error limit is 0.005 Hz [4].
The injected \(10^{-4}\) pu frequency-noise scale at 60 Hz equals 0.006 Hz,
near/slightly above that limit, while \(10^{-5}\) pu equals 0.0006 Hz.
These are only scale comparisons: this study adds Gaussian noise directly
to simulator signals and does not run C37.118.1 compliance tests or model a
PMU algorithm.

## IEEE-39 dynamic experiment

### Operating point and load model

- Base frequency: 60 Hz; system base: 100 MVA.
- Network: 39 buses, 10 online `GENROU` machines, 19 original active-power
  loads, and the packaged exciters/governors.
- Each original load is represented by three linked `FLoad` components with
  shares \(0.25, 0.25, 0.50\) and active-power voltage exponents \(2,1,0\).
  The three shares sum to one, so the static load is replaced rather than
  duplicated. ANDES documents `FLoad` as replacing its linked static PQ load
  and evaluating power from voltage and frequency [3].
- Active-load frequency exponent \(b_p\) is either 0 or 1; reactive
  frequency exponent remains 0.
- A system-wide load increase is scheduled at \(t=1\) s. Event magnitudes
  are 1%, 2%, and 5% of the 58.564 pu base active load, giving nominal
  increments 0.58564, 1.17128, and 2.92820 pu.
- Every one of the six power-flow and time-domain simulation cases
  converged. ANDES still prints ACEc bias-correction and GENROU leakage
  reactance diagnostics; convergence is not a claim that the packaged
  parameters have been independently validated.

This is a known-event test. It does **not** excite the system with stochastic
ambient load or estimate inertia from ambient-only data.

### Baseline event/RoCoF estimator

The event estimator uses the known nominal load increment and a linear fit
to per-unit frequency after the step:
\[
  \widehat{H}_{\mathrm{RoCoF}}
  =-\frac{\Delta P_{\mathrm{load}}}{2\,\widehat{\dot f}_{\mathrm{pu}}}.
\]
It is evaluated with (a) the unweighted mean of seven selected bus-frequency
channels, (b) the unweighted mean of all 39 bus-frequency channels, and
(c) ANDES's inertia-weighted center-of-inertia (COI) rotor-speed reference.
The COI is an oracle comparison channel, not an observable PMU measurement.
The ablations vary 10/30 samples per second, 0.1/0.25/0.5 s slope windows,
three additive-noise levels, event size, and load-frequency response. Each
cell uses 20 fixed-seed replicates.

The 2% event with \(b_p=0\) demonstrates why a single RoCoF window is not a
reliable estimate. The following table uses noiseless measurements; the
reference is \(906.92469\) s.

| Sampling rate | Slope window | Sparse-bus mean bias | All-bus mean bias | COI reference bias |
|---:|---:|---:|---:|---:|
| 10 Hz | 0.10 s | -39.13% | -48.67% | +11.68% |
| 10 Hz | 0.25 s | +2.51% | -13.17% | +18.78% |
| 10 Hz | 0.50 s | +45.77% | +35.28% | +36.21% |
| 30 Hz | 0.10 s | -37.99% | -46.86% | +11.75% |
| 30 Hz | 0.25 s | +61.67% | +39.77% | +21.37% |
| 30 Hz | 0.50 s | +72.36% | +63.16% | +36.89% |

Increasing the number of averaged buses did not remove the bias. COI bias
also grows as the fitting window includes more governor and load response.
When \(b_p=1\), frequency-sensitive load response is an additional
confounder for the initial-step formula.

### Swing-equation telemetry regression

The improved synthetic benchmark fits each machine's \(M_i\) and \(D_i\)
from
\[
  T_{m,i}-T_{e,i}
  = M_i\dot{\omega}_i+D_i(\omega_i-1),
  \qquad M_i\geq0,\quad D_i\geq0,
\]
using bounded least squares. The aggregate estimate is
\(\widehat H=\tfrac12\sum_i\widehat M_i\). Rotor-speed derivatives are
computed by a second-order Savitzky-Golay filter. The fitter excludes the
first 0.05 s after the event. The ablation compares 10/30 Hz resampling,
0.3/0.5/0.75 s filter spans, noise standard deviations 0, \(10^{-5}\), and
\(10^{-4}\) pu, both \(b_p\) settings, all three event sizes, and 20
replicates per cell. The same independent Gaussian noise scale is applied
to rotor speed and both torque signals.

This procedure uses the internal ANDES \(\omega,T_m,T_e\) outputs. It does
not estimate those signals from the seven/all-bus PMU channels. Its
near-truth result validates equation wiring and numerical recovery when
these additional telemetry channels are assumed available; it is not an
independent model validation result.

Across the six event/exponent cases, the 0.5 s filter results are:

| Sampling rate | Noise std (pu) | Mean bias | Mean RMSE | Worst cell RMSE |
|---:|---:|---:|---:|---:|
| 10 Hz | 0 | +3.99% | 3.99% | 4.03% |
| 30 Hz | 0 | +3.14% | 3.14% | 3.16% |
| 10 Hz | \(10^{-5}\) | +2.57% | 3.38% | 3.92% |
| 30 Hz | \(10^{-5}\) | +2.23% | 2.61% | 3.11% |
| 10 Hz | \(10^{-4}\) | -38.89% | 40.30% | 70.96% |
| 30 Hz | \(10^{-4}\) | -28.47% | 30.08% | 59.54% |

The 30 Hz, 0.5 s, \(10^{-5}\) pu condition is the best tested balance for
the selected low-noise comparison; its worst cell RMSE is 3.11%. It is
below the study's chosen 5% engineering comparison gate at zero and
\(10^{-5}\) pu noise, but that gate is not a threshold from IEEE, NERC, or
ENTSO-E. Performance at \(10^{-4}\) pu is unacceptable under that gate.
The result is highly conditional on the simulator exposing rotor speed and
torque and should not be presented as a validated PMU-only estimator.

## Legacy IEEE-14 and ZIP results

The legacy implementation in `main.py` remains a coherent-frequency
surrogate around pandapower's IEEE-14 power flow, not a multi-machine
dynamic simulation. The following fixes are retained:

1. Ambient frequency, device-measurement, and ZIP-measurement streams use
   distinct deterministic seeds. Reusing the same seed had correlated
   synthetic disturbance and measurement noise and produced about 6%
   downward inertia bias at the configured noise.
2. ZIP coefficient fitting directly minimizes residual over the feasible
   simplex \(a_Z\geq0,\ a_I\geq0,\ a_Z+a_I\leq1\), rather than normalizing
   an independently bounded fit.

For the five legacy PV scenarios, the generated aggregate-inertia errors
were -0.109%, -0.109%, -0.226%, -0.016%, and +0.248% at 0%, 20%, 40%, 60%,
and 80% PV penetration. These are recovery checks against parameters used
to construct the same model, not independently measured grid results.
The ZIP ablation found poor coefficient identifiability at voltage
excitation std 0.003 (median design condition number about 2866); raising
excitation to 0.03 reduced it to about 292 and substantially improved
coefficient errors. Power residual alone is not evidence that individual
ZIP fractions are identified. Full legacy results remain in
[`results/ablation_results.csv`](results/ablation_results.csv).

## Benchmark interpretation and limitations

The numerical comparison gate used for the telemetry regression is
\(\mathrm{RMSE}\leq5\%\) across the six tested event/exponent cells at
\(10^{-5}\) pu noise. This is a declared study criterion, not a standards
requirement. IEEE C37.118.1's measurement accuracy tests apply to PMU
measurement devices, not this additive-noise simulator. IEEE Std 1110
informs synchronous-generator modeling and parameter verification; it does
not certify the ANDES test case. NERC MOD-033-3 model validation requires
comparison to actual system behavior for its applicable planning process;
no such field data are available here. The references are used for their
stated scope only.

Remaining gaps:

- **Ambient-data study:** current IEEE-39 experiment is a known load event,
  not stochastic ambient excitation.
- **External validation:** no field PMU or disturbance records are present.
- **PMU-only estimator:** event RoCoF has large window/channel bias; the
  lower-error regression depends on internal rotor speed and mechanical and
  electrical torque telemetry.
- **GFM/GFL comparison:** no stable, sourced inverter dynamic parameter set
  is integrated. Prior `REGCV1` integration attempts did not produce a
  converged time-domain case; no inverter results are claimed.
- **Case fidelity:** the packaged IEEE-39 dynamic parameters and model
  diagnostics have not been independently validated; bus 39's very large
  `M` dominates the reference inertia.
- **ZIP validation:** dynamic ZIP representation is synthetic and fixed to
  selected fractions/exponents; no load survey identifies actual fractions.

These are unresolved research/data requirements, not code defects that can
be closed by tuning the present synthetic result. The next valid steps are
to add an ambient excitation protocol with a held-out seed/operating point,
use a documented and converged inverter model, compare against an
independent simulator or measurement set, and obtain field event data
before making operational claims.

## Reproduction

From the project directory:

```bash
.venv/bin/python -m unittest discover -v
.venv/bin/python run_ablations.py
MPLBACKEND=Agg .venv/bin/python main.py
.venv/bin/python ieee39_dynamic_study.py
```

The IEEE-39 script writes
[`results/ieee39_event_summary.csv`](results/ieee39_event_summary.csv) and
[`results/ieee39_ablation_results.csv`](results/ieee39_ablation_results.csv).
The result grid contains 432 aggregated cells (20 noise replicates per
cell). The script checks this expected count and aborts on a missing cell.
The environment used Python 3.14.4, ANDES 2.0.0, NumPy 2.4.6, pandas 2.3.3,
SciPy 1.18.1, pandapower 3.5.6, and Matplotlib 3.11.2.

## References

1. CURENT, ANDES, packaged
   [`ieee39_full.xlsx`](https://github.com/CURENT/andes/blob/master/andes/cases/ieee39/ieee39_full.xlsx)
   and [IEEE-39 case files](https://github.com/CURENT/andes/tree/master/andes/cases/ieee39).
2. ANDES, [SynGen model reference](https://docs.andes.app/en/latest/reference/models/SynGen.html);
   see also the installed ANDES 2.0.0 source
   `andes/models/synchronous/genbase.py` for the rotor-speed state equation.
3. ANDES, [DynLoad model reference](https://docs.andes.app/en/latest/reference/models/DynLoad.html).
4. IEEE, [IEEE C37.118.1-2011](https://standards.ieee.org/ieee/C37.118.1/4902/),
   *IEEE Standard for Synchrophasor Measurements for Power Systems*.
5. NERC, [MOD-033-3](https://www.nerc.com/globalassets/standards/reliability-standards/mod/mod-033-3.pdf),
   *Steady-State and Dynamic System Model Validation*.
6. ENTSO-E, [*Inertia and Rate of Change of Frequency (RoCoF)*](https://www.entsoe.eu/Documents/SOC%20documents/Inertia%20and%20RoCoF_v17_clean.pdf),
   2020.
7. IEEE, [IEEE Std 1110-2019](https://standards.ieee.org/content/ieee-standards/en/standard/1110-2019.html),
   *Guide for Synchronous Generator Modeling Practices and Parameter
   Verification*.
8. IEEE Task Force on Load Representation for Dynamic Performance, “Load
   representation for dynamic performance analysis (of power systems),”
   *IEEE Transactions on Power Systems*, vol. 8, no. 2, pp. 472–482, 1993,
   [doi:10.1109/59.260837](https://doi.org/10.1109/59.260837).
9. MATPOWER, [case39 description](https://matpower.org/docs/ref/matpower5.0/case39.html).
10. SciPy, [`scipy.optimize.lsq_linear`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.lsq_linear.html)
    and [`scipy.signal.savgol_filter`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.savgol_filter.html).
