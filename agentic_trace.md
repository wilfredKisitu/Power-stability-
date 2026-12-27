# Research activity and reproducibility log

## Scope and recording policy

This log records inputs, commands, observed outcomes, implementation
decisions, and unresolved items. It is an auditable activity record, not a
private chain-of-thought transcript.

The original task was to investigate `reference/main.pdf`, improve the
existing inertia/ZIP experiments, use defensible benchmarks, and document
methods and results. The follow-up asked to resolve the identified
limitations. The user selected synthetic ANDES IEEE-39 simulations because
field PMU/event data are not available in the workspace.

## Inputs and observed implementation

- Read `reference/main.pdf`, `main.py`, the original output CSVs, and the
  existing ZIP fitting code/tests.
- The proposal describes an IEEE-39 multi-machine problem. The original code
  instead used a pandapower IEEE-14 power flow and a coherent-frequency
  synthetic model, with illustrative generation/inertia assumptions.
- The packaged ANDES 2.0.0 case
  `andes/cases/ieee39/ieee39_full.xlsx` contains a 39-bus dynamic network,
  10 `GENROU` machines, and the packaged governor/exciter models.
- Inspected the installed ANDES sources:
  - `andes/models/synchronous/genbase.py`: `M` is used as the time constant
    of rotor-speed state `omega`; the equation is
    `M * d(omega)/dt = tm - te - D * (omega - 1)`.
  - `andes/models/dynload/fload.py`: `FLoad` replaces a linked static PQ
    load and uses voltage/frequency exponents.
- In the packaged case, `sum(GENROU.M * GENROU.u) / 2` is
  906.92469 s. The bus-39 generator contributes a dominant share. This is
  case truth for the installed model, not an independently validated
  real-system inertia value.

## Prior IEEE-14 synthetic fixes

The previous iteration made these changes and checks:

- `main.py`: independent deterministic random streams for ambient-frequency,
  device-measurement, and ZIP-measurement generation.
- `main.py`: direct constrained-simplex ZIP least-squares fitting instead
  of post-fit normalization.
- `run_ablations.py`: seeded noise-stream/duration/noise and ZIP
  excitation/noise ablations.
- `test_zip_fit.py`: tests for interior recovery, the sum-to-one boundary,
  and zero excitation.
- Earlier validation commands:

  ```bash
  .venv/bin/python -m unittest -v
  .venv/bin/python run_ablations.py
  MPLBACKEND=Agg .venv/bin/python main.py
  ```

- Three focused ZIP tests passed; the noiseless recovery assertions passed;
  all five IEEE-14 scenario power flows converged.
- The legacy results are self-consistency checks because the generated
  responses and estimator use the same synthetic assumptions.

## IEEE-39 investigation and implementation

### Commands and source checks

```bash
.venv/bin/python - <<'PY'
import andes, pathlib
print(pathlib.Path(andes.__file__).parent)
PY
```

Returned the installed package path under `.venv/lib/python3.14/site-packages/andes`.
The installed model equations and `FLoad` semantics were read from the files
listed above. External source checks covered:

- IEEE C37.118.1 frequency/RoCoF measurement scope and accuracy limits:
  <https://standards.ieee.org/ieee/C37.118.1/4902/>
- NERC MOD-033-3 model validation:
  <https://www.nerc.com/globalassets/standards/reliability-standards/mod/mod-033-3.pdf>
- ENTSO-E inertia/RoCoF guidance:
  <https://www.entsoe.eu/Documents/SOC%20documents/Inertia%20and%20RoCoF_v17_clean.pdf>
- IEEE Std 1110-2019 synchronous-generator modeling and parameter
  verification:
  <https://standards.ieee.org/content/ieee-standards/en/standard/1110-2019.html>
- ANDES SynGen and DynLoad references, and the CURENT-hosted IEEE-39
  dynamic workbook. The use of these sources is scoped in
  `implementation.md`; none provides a numeric accuracy gate for this
  synthetic estimator.

### Model and measurement experiment

`ieee39_dynamic_study.py`:

- Adds a `BusFreq` device at all 39 buses.
- Replaces each original PQ load with three linked `FLoad` devices using
  ZIP shares 25/25/50 and voltage exponents 2/1/0. Active load-frequency
  exponent is 0 or 1.
- Schedules 1%, 2%, and 5% total active-load steps at 1 s. The known step
  estimator is compared across sparse-bus frequency, all-bus frequency,
  and the model's inertia-weighted COI reference.
- Adds a separate bounded least-squares fit to the ANDES swing equation,
  estimating per-machine `M` and `D` from sampled internal rotor-speed,
  mechanical-torque, and electrical-torque signals.
- Varies 10/30 Hz sampling, sensor-noise proxy levels 0/1e-5/1e-4 pu,
  three RoCoF windows, three Savitzky-Golay spans, both load-frequency
  exponents, and 20 fixed-seed replicates.
- Produces six converged dynamic event cases and 432 aggregated ablation
  rows (108 rows per estimator channel).

### Commands run

Focused tests and syntax checks:

```bash
.venv/bin/python -m unittest -v test_zip_fit test_ieee39_estimator
.venv/bin/python -m py_compile ieee39_dynamic_study.py test_ieee39_estimator.py
```

The focused suite passed six tests: three ZIP tests and three swing-equation
tests, including exact noiseless recovery and explicit rejection of a
rank-deficient regression. One intermediate run caught an indentation error
in the study runner; the block was moved into the sample-rate loop and
`py_compile`, tests, and the full run then passed.

Full study and output check:

```bash
PYTHONWARNINGS=ignore .venv/bin/python ieee39_dynamic_study.py
.venv/bin/python - <<'PY'
import pandas as pd
df = pd.read_csv("results/ieee39_ablation_results.csv")
summary = pd.read_csv("results/ieee39_event_summary.csv")
print(len(df), df.measurement_channel.value_counts().to_dict())
print(summary[["power_flow_converged", "tds_converged"]].all())
PY
```

`ieee39_dynamic_study.py` printed ANDES ACEc bias-correction and GENROU
leakage-reactance diagnostics. All six PFlow/TDS cases nevertheless
converged. CSV inspection found 432 rows, 108 for each of the four reported
channels, and all summary convergence flags were true.

The full study was repeated after generation. SHA-256 digests computed
before and after the repeat were unchanged:

- `results/ieee39_event_summary.csv`:
  `001df72db97ff922b8a68610a8d14c942d0e1831e0d9c9179ba012deabdf57be`
- `results/ieee39_ablation_results.csv`:
  `7c9d5efed9b3a928b3b9da6246f1c270147a26b9324411474417f9085c679a53`

### Measured decisions and results

- The direct event/RoCoF estimator showed large channel and window bias.
  At a 2% event with zero noise, the sparse-bus bias ranged from -39.13% to
  +45.77% at 10 Hz and -37.99% to +72.36% at 30 Hz across 0.1–0.5 s
  windows. Averaging all 39 buses did not consistently improve the result.
- ANDES `GENROU` defines its `M` parameter as the \(2H\) time scale in the
  rotor-speed equation. This established the per-machine regression target
  and the aggregate reference \(\sum_i M_i u_i/2\).
- A pilot using generator-terminal `BusFreq` in place of rotor speed did not
  reproduce the machine-level swing regression. Consequently, the improved
  regression is explicitly described as requiring simulator rotor-speed
  and torque telemetry, not as a PMU-only method.
- At 0.5 s smoothing, 30 Hz, and 1e-5 pu additive noise, the telemetry
  regression had 2.61% mean RMSE across six event/exponent cases; worst cell
  RMSE was 3.11%. At 10 Hz the corresponding mean/worst-cell RMSE was
  3.38%/3.92%. At 1e-4 pu, 30 Hz mean RMSE was 30.08%, so the method does
  not pass the chosen 5% study gate at that noise level.
- Increasing the exploratory simulation duration to 6 s did not materially
  improve robustness at 1e-4 pu; it was not adopted. The retained simulation
  duration is 3 s.
- The 5% comparison gate is a study criterion, not a standard requirement.
  IEEE C37.118.1's PMU accuracy limits do not certify the study's direct
  Gaussian signal-noise model.

### Remaining limitations

- IEEE-39 experiment is a known-event study, not ambient-data estimation.
- No field PMU or disturbance recordings are available for external
  validation.
- The low-error regression uses internal ANDES \(\omega,T_m,T_e\) outputs.
  The bus-frequency-only RoCoF method remains window/channel-sensitive.
- Stable GFM/GFL dynamic integration remains outstanding. Earlier
  `REGCV1` attempts did not yield a converged time-domain case; no GFM
  results are reported.
- The packaged dynamic case's parameters and warnings are not independently
  validated; bus 39 dominates the aggregate inertia reference.
- The synthetic ZIP fractions/exponents are assumptions, not a fitted
  representation of measured loads.

These are retained as explicit limitations in `implementation.md`, rather
than being hidden by tuning or described as solved.

## Reproduction

Run from the project directory:

```bash
.venv/bin/python -m unittest discover -v
.venv/bin/python run_ablations.py
MPLBACKEND=Agg .venv/bin/python main.py
.venv/bin/python ieee39_dynamic_study.py
```

The first three commands reproduce the legacy IEEE-14 synthetic work. The
last command regenerates the IEEE-39 event summary and ablation CSVs.
