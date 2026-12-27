"""Reproducible synthetic recovery and identifiability ablations."""

import os

import numpy as np
import pandas as pd

import main


INERTIA_REPLICATES = 20
ZIP_REPLICATES = 12
PENETRATION = 0.4
SEED_START = 100


def _inertia_trial(
    sg_resources,
    vi_resources,
    duration,
    noise_std,
    seed,
    noise_stream_policy,
):
    _, _, total_true = main.calculate_true_inertia(
        sg_resources, vi_resources
    )
    frequency = main.simulate_ambient_frequency(
        total_true, duration=duration, seed=seed
    )
    device_seed = (
        seed if noise_stream_policy == "reused" else seed + 10000
    )
    measurements = main.generate_device_measurements(
        frequency,
        sg_resources,
        vi_resources,
        seed=device_seed,
        measurement_noise_std=noise_std,
    )
    estimates = main.estimate_resource_inertia(frequency, measurements)
    _, _, total_est = main.aggregate_estimated_inertia(
        estimates, sg_resources, vi_resources
    )

    truth = {
        r["name"]: r["H"] for r in sg_resources + vi_resources
    }
    estimates_by_name = estimates.set_index("resource")["H_est"]
    resource_errors = np.array([
        100.0 * (estimates_by_name[name] - value) / value
        for name, value in truth.items()
    ])
    total_error = 100.0 * (total_est - total_true) / total_true

    return total_true, total_est, total_error, resource_errors


def _run_inertia_ablations(sg_resources, vi_resources):
    rows = []
    noise_levels = [0.0, 1e-4, 2e-4, 5e-4]
    durations = [30.0, 120.0]
    stream_policies = ["independent", "reused"]

    for duration in durations:
        for noise_std in noise_levels:
            for stream_policy in stream_policies:
                trial_errors = []
                resource_errors = []
                total_true = None
                estimates = []

                for replicate in range(INERTIA_REPLICATES):
                    result = _inertia_trial(
                        sg_resources,
                        vi_resources,
                        duration,
                        noise_std,
                        SEED_START + replicate,
                        stream_policy,
                    )
                    total_true, total_est, error, resource_error = result
                    estimates.append(total_est)
                    trial_errors.append(error)
                    resource_errors.extend(resource_error)

                errors = np.asarray(trial_errors)
                rows.append({
                    "experiment": "inertia",
                    "duration_s": duration,
                    "noise_stream_policy": stream_policy,
                    "device_power_noise_std_pu": noise_std,
                    "voltage_excitation_std_pu": np.nan,
                    "load_power_noise_std_pu": np.nan,
                    "voltage_sensor_noise_std_pu": np.nan,
                    "replicates": INERTIA_REPLICATES,
                    "true_total_inertia_s": total_true,
                    "mean_estimated_total_inertia_s": np.mean(estimates),
                    "aggregate_bias_percent": np.mean(errors),
                    "aggregate_rmse_percent": np.sqrt(np.mean(errors**2)),
                    "aggregate_mae_percent": np.mean(np.abs(errors)),
                    "aggregate_error_std_percent": np.std(errors, ddof=1),
                    "resource_mae_percent": np.mean(np.abs(resource_errors)),
                    "mean_zip_aZ_mae": np.nan,
                    "mean_zip_aI_mae": np.nan,
                    "mean_zip_aP_mae": np.nan,
                    "mean_zip_sensitivity_mae": np.nan,
                    "median_zip_condition_number": np.nan,
                    "mean_zip_fit_rmse": np.nan,
                })
    return rows


def _run_zip_ablations(net, duration):
    rows = []
    excitation_levels = [0.0, 0.003, 0.01, 0.03]
    power_noise_levels = [0.0, 2e-4, 1e-3]
    voltage_sensor_noise_levels = [0.0, 2e-4]
    time = np.arange(0.0, duration, main.Config.DT)
    frequency = {"time": time}

    for excitation_std in excitation_levels:
        for power_noise_std in power_noise_levels:
            for voltage_noise_std in voltage_sensor_noise_levels:
                z_errors = []
                i_errors = []
                p_errors = []
                sensitivity_errors = []
                conditions = []
                fit_rmses = []

                for replicate in range(ZIP_REPLICATES):
                    loads = main.generate_zip_measurements(
                        net,
                        frequency,
                        seed=SEED_START + replicate,
                        voltage_excitation_std=excitation_std,
                        power_noise_std=power_noise_std,
                        voltage_sensor_noise_std=voltage_noise_std,
                    )
                    estimates = main.estimate_zip_parameters(loads)
                    z_errors.extend(
                        np.abs(estimates["aZ_est"] - main.Config.ZIP_Z)
                    )
                    i_errors.extend(
                        np.abs(estimates["aI_est"] - main.Config.ZIP_I)
                    )
                    p_errors.extend(
                        np.abs(estimates["aP_est"] - main.Config.ZIP_P)
                    )
                    true_sensitivity = (
                        2.0 * main.Config.ZIP_Z + main.Config.ZIP_I
                    )
                    sensitivity_errors.extend(
                        np.abs(
                            estimates["voltage_sensitivity_est"]
                            - true_sensitivity
                        )
                    )
                    conditions.extend(
                        estimates["design_condition_number"]
                    )
                    fit_rmses.extend(estimates["RMSE"])

                rows.append({
                    "experiment": "zip",
                    "duration_s": duration,
                    "noise_stream_policy": "independent",
                    "device_power_noise_std_pu": np.nan,
                    "voltage_excitation_std_pu": excitation_std,
                    "load_power_noise_std_pu": power_noise_std,
                    "voltage_sensor_noise_std_pu": voltage_noise_std,
                    "replicates": ZIP_REPLICATES,
                    "true_total_inertia_s": np.nan,
                    "mean_estimated_total_inertia_s": np.nan,
                    "aggregate_bias_percent": np.nan,
                    "aggregate_rmse_percent": np.nan,
                    "aggregate_mae_percent": np.nan,
                    "aggregate_error_std_percent": np.nan,
                    "resource_mae_percent": np.nan,
                    "mean_zip_aZ_mae": np.mean(z_errors),
                    "mean_zip_aI_mae": np.mean(i_errors),
                    "mean_zip_aP_mae": np.mean(p_errors),
                    "mean_zip_sensitivity_mae": np.mean(sensitivity_errors),
                    "median_zip_condition_number": np.median(conditions),
                    "mean_zip_fit_rmse": np.mean(fit_rmses),
                })
    return rows


def _check_exact_recovery(sg_resources, vi_resources, net):
    total_true = main.calculate_true_inertia(
        sg_resources, vi_resources
    )[2]
    frequency = main.simulate_ambient_frequency(total_true, seed=7)
    measurements = main.generate_device_measurements(
        frequency,
        sg_resources,
        vi_resources,
        seed=8,
        measurement_noise_std=0.0,
    )
    estimates = main.estimate_resource_inertia(frequency, measurements)
    truth = {
        r["name"]: r["H"] for r in sg_resources + vi_resources
    }
    for row in estimates.itertuples():
        if not np.isclose(row.H_est, truth[row.resource], atol=1e-9):
            raise AssertionError(
                f"Noiseless inertia recovery failed for {row.resource}"
            )

    loads = main.generate_zip_measurements(
        net,
        frequency,
        seed=9,
        voltage_excitation_std=0.03,
        power_noise_std=0.0,
        voltage_sensor_noise_std=0.0,
    )
    zip_estimates = main.estimate_zip_parameters(loads)
    for column, target in (
        ("aZ_est", main.Config.ZIP_Z),
        ("aI_est", main.Config.ZIP_I),
        ("aP_est", main.Config.ZIP_P),
    ):
        if not np.allclose(zip_estimates[column], target, atol=1e-8):
            raise AssertionError(f"Noiseless ZIP recovery failed for {column}")


def main_run():
    os.makedirs(main.Config.RESULTS_DIR, exist_ok=True)
    net, pv_units, _ = main.build_ieee14_network(PENETRATION)
    sg_resources, vi_resources, _ = main.configure_dynamic_resources(
        net, pv_units, PENETRATION
    )
    _check_exact_recovery(sg_resources, vi_resources, net)

    rows = _run_inertia_ablations(sg_resources, vi_resources)
    rows.extend(_run_zip_ablations(net, main.Config.DURATION))
    results = pd.DataFrame(rows)
    output = os.path.join(main.Config.RESULTS_DIR, "ablation_results.csv")
    results.to_csv(output, index=False, float_format="%.10g")

    print(f"Power flow converged: {net.converged}")
    print("Exact-recovery checks: PASS")
    print(f"Ablation results written to {output}")
    inertia = results[results["experiment"] == "inertia"]
    print("\nInertia ablations:")
    print(inertia[[
        "duration_s",
        "noise_stream_policy",
        "device_power_noise_std_pu",
        "aggregate_bias_percent",
        "aggregate_rmse_percent",
        "resource_mae_percent",
    ]].to_string(index=False, float_format=lambda x: f"{x:.5g}"))
    zip_summary = results[results["experiment"] == "zip"]
    print("\nZIP ablation selection:")
    baseline = zip_summary[
        (zip_summary["voltage_excitation_std_pu"] == 0.003)
        & (zip_summary["load_power_noise_std_pu"] == 2e-4)
        & (zip_summary["voltage_sensor_noise_std_pu"] == 2e-4)
    ]
    improved = zip_summary[
        (zip_summary["voltage_excitation_std_pu"] == 0.03)
        & (zip_summary["load_power_noise_std_pu"] == 2e-4)
        & (zip_summary["voltage_sensor_noise_std_pu"] == 0.0)
    ]
    print(pd.concat([baseline, improved])[[
        "voltage_excitation_std_pu",
        "load_power_noise_std_pu",
        "voltage_sensor_noise_std_pu",
        "mean_zip_aZ_mae",
        "mean_zip_aI_mae",
        "mean_zip_aP_mae",
        "mean_zip_sensitivity_mae",
        "median_zip_condition_number",
    ]].to_string(index=False, float_format=lambda x: f"{x:.5g}"))


if __name__ == "__main__":
    main_run()
