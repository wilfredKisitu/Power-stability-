"""IEEE 39-bus dynamic event and synthetic-PMU validation using ANDES."""

import os

import andes
import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear
from scipy.signal import savgol_filter


RESULTS_DIR = "results"
CASE_NAME = "ieee39/ieee39_full.xlsx"
BASE_FREQUENCY_HZ = 60.0
EVENT_TIME_S = 1.0
SIMULATION_END_S = 3.0
SENSOR_BUSES = (1, 8, 14, 20, 25, 32, 39)
ZIP_COMPONENTS = ((0.25, 2.0), (0.25, 1.0), (0.50, 0.0))
EVENT_FRACTIONS = (0.01, 0.02, 0.05)
LOAD_FREQUENCY_EXPONENTS = (0.0, 1.0)
SENSOR_NOISE_LEVELS_PU = (0.0, 1e-5, 1e-4)
SAMPLE_RATES_HZ = (10.0, 30.0)
SLOPE_WINDOWS_S = (0.1, 0.25, 0.5)
SWING_FILTER_WINDOWS_S = (0.3, 0.5, 0.75)
SWING_FIT_START_OFFSET_S = 0.05
NOISE_REPLICATES = 20
RANDOM_SEED = 5100


def build_dynamic_case(event_fraction, load_frequency_exponent):
    """Build the public ANDES IEEE-39 case with ZIP loads and a load step."""
    case_path = andes.get_case(CASE_NAME)
    system = andes.load(case_path, setup=False, no_output=True)

    bus_frequency_devices = {
        int(bus): idx
        for bus, idx in zip(system.BusFreq.bus.v, system.BusFreq.idx.v)
    }
    for bus in system.Bus.idx.v:
        bus_number = int(bus)
        if bus_number not in bus_frequency_devices:
            bus_frequency_devices[bus_number] = system.add(
                "BusFreq", bus=bus_number
            )

    original_loads = []
    for row, pq_id in enumerate(system.PQ.idx.v.copy()):
        bus = int(system.PQ.bus.v[row])
        p0 = float(system.PQ.p0.v[row])
        q0 = float(system.PQ.q0.v[row])
        original_loads.append((str(pq_id), bus, p0, q0))

    zip_load_devices = []
    for pq_id, bus, p0, _ in original_loads:
        for fraction, voltage_exponent in ZIP_COMPONENTS:
            load_id = system.add(
                "FLoad",
                pq=pq_id,
                busf=bus_frequency_devices[bus],
                kp=100.0 * fraction,
                kq=100.0 * fraction,
                ap=voltage_exponent,
                aq=voltage_exponent,
                bp=load_frequency_exponent,
                bq=0.0,
            )
            zip_load_devices.append((load_id, p0 * fraction))

    for load_id, _ in zip_load_devices:
        system.add(
            "Alter",
            model="FLoad",
            dev=load_id,
            src="pv0",
            t=EVENT_TIME_S,
            method="*",
            amount=1.0 + event_fraction,
            u=1,
        )

    if not system.setup():
        raise RuntimeError("ANDES failed to set up the IEEE-39 case")
    system.PFlow.run()
    if not system.PFlow.converged:
        raise RuntimeError("IEEE-39 power flow did not converge")

    system.TDS.config.tf = SIMULATION_END_S
    system.TDS.run()
    if not system.TDS.converged:
        raise RuntimeError(
            f"IEEE-39 dynamic simulation failed at {system.dae.t:.6f} s"
        )

    if not set(SENSOR_BUSES).issubset(bus_frequency_devices):
        raise RuntimeError("A requested synthetic PMU bus was not configured")

    machine_inertia_pu_s = float(
        np.sum(system.GENROU.M.v * system.GENROU.u.v)
    )
    if machine_inertia_pu_s <= 0.0:
        raise RuntimeError("The benchmark has no online synchronous inertia")

    base_load_pu = sum(p0 for _, _, p0, _ in original_loads)
    expected_load_step_pu = base_load_pu * event_fraction

    bus_frequency = system.TDS.get_timeseries(system.BusFreq.f)
    bus_by_device = dict(
        zip(system.BusFreq.idx.v, system.BusFreq.bus.v)
    )
    selected_devices = [
        idx for idx, bus in bus_by_device.items()
        if int(bus) in SENSOR_BUSES
    ]
    if len(selected_devices) != len(SENSOR_BUSES):
        raise RuntimeError("Synthetic PMU bus mapping is incomplete")
    frequency_values = bus_frequency[selected_devices].to_numpy()
    all_bus_frequency_values = bus_frequency.to_numpy()
    time_values = bus_frequency.index.to_numpy(dtype=float)

    rotor_speed = system.TDS.get_timeseries(system.GENROU.omega).to_numpy()
    mechanical_torque = system.TDS.get_timeseries(
        system.GENROU.tm
    ).to_numpy()
    electrical_torque = system.TDS.get_timeseries(
        system.GENROU.te
    ).to_numpy()
    rotor_inertia_weights = system.GENROU.M.v * system.GENROU.u.v
    coi_frequency = (
        rotor_speed @ rotor_inertia_weights
    ) / np.sum(rotor_inertia_weights)

    return {
        "time": time_values,
        "bus_frequency_pu": frequency_values,
        "all_bus_frequency_pu": all_bus_frequency_values,
        "coi_frequency_pu": coi_frequency,
        "rotor_speed_pu": rotor_speed,
        "mechanical_torque_pu": mechanical_torque,
        "electrical_torque_pu": electrical_torque,
        "true_h_eq_s": machine_inertia_pu_s / 2.0,
        "load_step_pu": expected_load_step_pu,
        "power_flow_converged": bool(system.PFlow.converged),
        "tds_converged": bool(system.TDS.converged),
        "online_synchronous_machines": int(
            np.count_nonzero(system.GENROU.u.v)
        ),
        "bus_count": int(len(system.Bus.idx.v)),
        "load_count": int(len(original_loads)),
        "zip_component_count": int(len(zip_load_devices)),
    }


def _deduplicate_times(time, signals):
    """Keep the post-event sample when ANDES stores duplicate event times."""
    keep = np.r_[time[1:] != time[:-1], True]
    return time[keep], signals[keep]


def _window_slope(time, signal, rate_hz, window_s):
    sample_count = int(np.floor(window_s * rate_hz + 1e-9))
    if sample_count < 1:
        raise ValueError("The slope window must contain at least two samples")

    target_time = EVENT_TIME_S + np.arange(sample_count + 1) / rate_hz
    sample_time, sample_signal = _deduplicate_times(time, signal)
    if target_time[-1] > sample_time[-1]:
        raise ValueError("The requested slope window exceeds the simulation")
    sampled = np.interp(target_time, sample_time, sample_signal)
    return float(np.polyfit(target_time - EVENT_TIME_S, sampled, 1)[0])


def _inertia_from_step(load_step_pu, frequency_slope_pu_per_s):
    """Estimate H from known load-step power and initial frequency RoCoF."""
    if not np.isfinite(frequency_slope_pu_per_s) or frequency_slope_pu_per_s >= 0:
        return np.nan
    return -load_step_pu / (2.0 * frequency_slope_pu_per_s)


def _fit_machine_swing_parameters(rotor_speed, acceleration, net_torque):
    """Fit nonnegative M and D in M*d(omega)/dt + D*(omega-1) = torque."""
    design = np.column_stack([acceleration, rotor_speed - 1.0])
    if design.shape[0] < 2 or np.linalg.matrix_rank(design) < 2:
        raise ValueError("Swing-equation regression is not identifiable")
    fit = lsq_linear(design, net_torque, bounds=(0.0, np.inf))
    if not fit.success:
        raise RuntimeError(f"Swing-equation regression failed: {fit.message}")
    return fit.x


def _swing_inertia_estimate(
    time,
    rotor_speed,
    mechanical_torque,
    electrical_torque,
    sample_rate_hz,
    noise_std_pu,
    filter_window_s,
    rng,
):
    """Estimate aggregate H from sampled machine speed and torque telemetry."""
    machine_count = rotor_speed.shape[1]
    signals = np.concatenate(
        [rotor_speed, mechanical_torque, electrical_torque], axis=1
    )
    sample_time, signals = _deduplicate_times(time, signals)
    sample_times = np.arange(
        EVENT_TIME_S,
        SIMULATION_END_S + 1e-9,
        1.0 / sample_rate_hz,
    )
    sampled = np.column_stack([
        np.interp(sample_times, sample_time, signals[:, column])
        for column in range(signals.shape[1])
    ])
    sampled += rng.normal(0.0, noise_std_pu, sampled.shape)

    window_length = max(
        5, int(np.ceil(filter_window_s * sample_rate_hz)) + 1
    )
    if window_length % 2 == 0:
        window_length += 1
    max_odd_length = (
        len(sample_times)
        if len(sample_times) % 2
        else len(sample_times) - 1
    )
    window_length = min(window_length, max_odd_length)
    if window_length < 5:
        raise ValueError("The simulation is too short for swing filtering")

    measured_speed = sampled[:, :machine_count]
    measured_mechanical = sampled[:, machine_count:2 * machine_count]
    measured_electrical = sampled[:, 2 * machine_count:]
    smoothed_speed = savgol_filter(
        measured_speed,
        window_length=window_length,
        polyorder=2,
        axis=0,
        mode="interp",
    )
    acceleration = savgol_filter(
        measured_speed,
        window_length=window_length,
        polyorder=2,
        deriv=1,
        delta=1.0 / sample_rate_hz,
        axis=0,
        mode="interp",
    )

    fit_mask = sample_times >= (
        EVENT_TIME_S + SWING_FIT_START_OFFSET_S
    )
    estimated_m = []
    for machine in range(machine_count):
        parameters = _fit_machine_swing_parameters(
            smoothed_speed[fit_mask, machine],
            acceleration[fit_mask, machine],
            (
                measured_mechanical[fit_mask, machine]
                - measured_electrical[fit_mask, machine]
            ),
        )
        estimated_m.append(parameters[0])

    return float(np.sum(estimated_m) / 2.0)


def _evaluate_channel(
    time,
    signals,
    channel,
    load_step_pu,
    true_h_eq_s,
    sample_rate_hz,
    noise_std_pu,
    window_s,
):
    errors = []
    estimates = []

    for replicate in range(NOISE_REPLICATES):
        rng = np.random.default_rng(
            RANDOM_SEED
            + replicate
            + int(sample_rate_hz * 10)
            + int(noise_std_pu * 1e9)
        )

        if channel in ("sparse_bus_mean", "all_bus_mean"):
            source_key = (
                "bus_frequency_pu"
                if channel == "sparse_bus_mean"
                else "all_bus_frequency_pu"
            )
            measurement = signals[source_key]
            target_noise = rng.normal(
                0.0, noise_std_pu, measurement.shape
            )
            measurement = np.mean(measurement + target_noise, axis=1)
        else:
            measurement = signals["coi_frequency_pu"]
            measurement = measurement + rng.normal(
                0.0, noise_std_pu, measurement.shape
            )

        slope = _window_slope(
            time, measurement, sample_rate_hz, window_s
        )
        estimate = _inertia_from_step(load_step_pu, slope)
        estimates.append(estimate)
        errors.append(100.0 * (estimate - true_h_eq_s) / true_h_eq_s)

    errors = np.asarray(errors, dtype=float)
    estimates = np.asarray(estimates, dtype=float)
    finite = np.isfinite(errors)
    if not np.any(finite):
        raise RuntimeError("All inertia estimates were invalid")
    errors = errors[finite]
    estimates = estimates[finite]

    return {
        "replicates": int(len(estimates)),
        "mean_estimated_h_eq_s": float(np.mean(estimates)),
        "bias_percent": float(np.mean(errors)),
        "rmse_percent": float(np.sqrt(np.mean(errors**2))),
        "mae_percent": float(np.mean(np.abs(errors))),
        "error_std_percent": (
            float(np.std(errors, ddof=1)) if len(errors) > 1 else 0.0
        ),
    }


def _evaluate_swing_regression(
    signals, sample_rate_hz, noise_std_pu, filter_window_s, seed
):
    errors = []
    estimates = []
    for replicate in range(NOISE_REPLICATES):
        rng = np.random.default_rng(seed + replicate)
        estimate = _swing_inertia_estimate(
            signals["time"],
            signals["rotor_speed_pu"],
            signals["mechanical_torque_pu"],
            signals["electrical_torque_pu"],
            sample_rate_hz,
            noise_std_pu,
            filter_window_s,
            rng,
        )
        estimates.append(estimate)
        errors.append(
            100.0
            * (estimate - signals["true_h_eq_s"])
            / signals["true_h_eq_s"]
        )
    errors = np.asarray(errors, dtype=float)
    estimates = np.asarray(estimates, dtype=float)
    return {
        "replicates": int(len(estimates)),
        "mean_estimated_h_eq_s": float(np.mean(estimates)),
        "bias_percent": float(np.mean(errors)),
        "rmse_percent": float(np.sqrt(np.mean(errors**2))),
        "mae_percent": float(np.mean(np.abs(errors))),
        "error_std_percent": float(np.std(errors, ddof=1)),
    }


def run_study():
    rows = []
    case_summaries = []

    for exponent_index, load_frequency_exponent in enumerate(
        LOAD_FREQUENCY_EXPONENTS
    ):
        for event_index, event_fraction in enumerate(EVENT_FRACTIONS):
            signals = build_dynamic_case(
                event_fraction, load_frequency_exponent
            )
            case_summaries.append({
                "event_fraction_of_base_load": event_fraction,
                "load_frequency_exponent_bp": load_frequency_exponent,
                "true_h_eq_s": signals["true_h_eq_s"],
                "load_step_pu": signals["load_step_pu"],
                "power_flow_converged": signals["power_flow_converged"],
                "tds_converged": signals["tds_converged"],
                "online_synchronous_machines":
                    signals["online_synchronous_machines"],
                "bus_count": signals["bus_count"],
                "load_count": signals["load_count"],
                "zip_component_count": signals["zip_component_count"],
            })

            for sample_rate_hz in SAMPLE_RATES_HZ:
                for noise_std_pu in SENSOR_NOISE_LEVELS_PU:
                    for window_s in SLOPE_WINDOWS_S:
                        for channel in (
                            "sparse_bus_mean",
                            "all_bus_mean",
                            "coi_reference",
                        ):
                            metrics = _evaluate_channel(
                                signals["time"],
                                signals,
                                channel,
                                signals["load_step_pu"],
                                signals["true_h_eq_s"],
                                sample_rate_hz,
                                noise_std_pu,
                                window_s,
                            )
                            rows.append({
                                "event_fraction_of_base_load": event_fraction,
                                "load_frequency_exponent_bp":
                                    load_frequency_exponent,
                                "sample_rate_hz": sample_rate_hz,
                                "sensor_noise_std_pu": noise_std_pu,
                                "rocof_window_s": window_s,
                                "measurement_channel": channel,
                                "true_h_eq_s": signals["true_h_eq_s"],
                                "load_step_pu": signals["load_step_pu"],
                                **metrics,
                            })

                for noise_index, noise_std_pu in enumerate(
                    SENSOR_NOISE_LEVELS_PU
                ):
                    for filter_index, filter_window_s in enumerate(
                        SWING_FILTER_WINDOWS_S
                    ):
                        seed = (
                            RANDOM_SEED
                            + event_index * 100000
                            + exponent_index * 10000
                            + int(sample_rate_hz * 100)
                            + noise_index * 100
                            + filter_index * 10
                        )
                        metrics = _evaluate_swing_regression(
                            signals,
                            sample_rate_hz,
                            noise_std_pu,
                            filter_window_s,
                            seed,
                        )
                        rows.append({
                            "event_fraction_of_base_load": event_fraction,
                            "load_frequency_exponent_bp":
                                load_frequency_exponent,
                            "sample_rate_hz": sample_rate_hz,
                            "sensor_noise_std_pu": noise_std_pu,
                            "rocof_window_s": np.nan,
                            "measurement_channel":
                                "rotor_speed_and_torque_regression",
                            "filter_window_s": filter_window_s,
                            "true_h_eq_s": signals["true_h_eq_s"],
                            "load_step_pu": signals["load_step_pu"],
                            **metrics,
                        })

    expected_cells = (
        len(LOAD_FREQUENCY_EXPONENTS)
        * len(EVENT_FRACTIONS)
        * len(SAMPLE_RATES_HZ)
        * len(SENSOR_NOISE_LEVELS_PU)
        * (
            len(SLOPE_WINDOWS_S) * 3
            + len(SWING_FILTER_WINDOWS_S)
        )
    )
    if len(rows) != expected_cells:
        raise RuntimeError(
            f"Expected {expected_cells} ablation rows, generated {len(rows)}"
        )

    os.makedirs(RESULTS_DIR, exist_ok=True)
    ablation_path = os.path.join(
        RESULTS_DIR, "ieee39_ablation_results.csv"
    )
    summary_path = os.path.join(
        RESULTS_DIR, "ieee39_event_summary.csv"
    )
    pd.DataFrame(rows).to_csv(
        ablation_path, index=False, float_format="%.10g"
    )
    pd.DataFrame(case_summaries).to_csv(
        summary_path, index=False, float_format="%.10g"
    )

    print("ANDES IEEE-39 dynamic study")
    print(f"Case: {andes.get_case(CASE_NAME)}")
    print(f"Event cases: {len(case_summaries)}")
    print(f"Ablation cells: {len(rows)}")
    print(f"Summary: {summary_path}")
    print(f"Ablations: {ablation_path}")
    selected = pd.DataFrame(rows)
    selected = selected[
        (selected["event_fraction_of_base_load"] == 0.02)
        & (selected["load_frequency_exponent_bp"] == 0.0)
        & (selected["sensor_noise_std_pu"] == 1e-5)
        & (selected["measurement_channel"] == "sparse_bus_mean")
    ]
    print("\n2% load step, bp=0, 1e-5 pu sensor noise, sparse-bus frequency:")
    print(selected[[
        "sample_rate_hz", "rocof_window_s", "bias_percent",
        "rmse_percent", "mae_percent",
    ]].to_string(index=False, float_format=lambda x: f"{x:.5g}"))
    selected_swing = pd.DataFrame(rows)
    selected_swing = selected_swing[
        (selected_swing["event_fraction_of_base_load"] == 0.02)
        & (selected_swing["load_frequency_exponent_bp"] == 0.0)
        & (selected_swing["measurement_channel"]
           == "rotor_speed_and_torque_regression")
    ]
    print("\n2% load step, bp=0, swing-equation telemetry regression:")
    print(selected_swing[[
        "sample_rate_hz", "sensor_noise_std_pu", "filter_window_s",
        "bias_percent", "rmse_percent",
    ]].to_string(index=False, float_format=lambda x: f"{x:.5g}"))


if __name__ == "__main__":
    run_study()
