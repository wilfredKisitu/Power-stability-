
"""
IEEE 14-BUS MULTI-SCENARIO INERTIA ESTIMATION
================================================

Components:
    1. IEEE 14-bus AC network using pandapower
    2. Synchronous generator fleet
    3. PV systems at configurable penetration levels
    4. Grid-forming PV virtual inertia
    5. Grid-following PV (no virtual inertia)
    6. ZIP voltage-dependent loads
    7. Ambient small-signal frequency excitation
    8. SG and GFM resource-level response measurements
    9. Least-squares parameter estimation
   10. Scenario-wise validation and plotting

IMPORTANT:
The dynamic measurement layer is a reduced-order coherent-frequency
surrogate. It is NOT an electromagnetic transient or full AC
multi-machine dynamic simulation.

The network power flow is calculated using pandapower.
"""

import copy
import os
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pandapower as pp
import pandapower.networks as pn

from scipy.optimize import lsq_linear
import warnings
warnings.filterwarnings("ignore", message="FigureCanvasAgg is non-interactive")





# ============================================================
# 1. GLOBAL CONFIGURATION
# ============================================================

class Config:

    # Network
    F_BASE = 50.0
    S_BASE = 100.0

    # PV penetration levels (fraction of total active load)
    PV_PENETRATIONS = [0.0, 0.2, 0.4, 0.6, 0.8]

    # PV connection buses (pandapower uses zero-based indices)
    PV_BUSES = [4, 8, 10]

    # PV distribution across connection buses
    PV_WEIGHTS = [0.40, 0.35, 0.25]

    # PV inverter configuration
    PV_POWER_FACTOR = 0.98

    # Fraction of PV capacity operated as GFM
    GFM_FRACTION = 0.5

    # Virtual inertia constant, seconds
    H_VI = 2.5

    # Virtual damping
    D_VI = 1.0

    # Synchronous generator ratings.
    # These are illustrative study assumptions, NOT inferred
    # nameplate ratings from the IEEE 14-bus benchmark.
    SG_RATINGS_MVA = [100.0, 80.0, 50.0, 50.0]

    # Assumed synchronous generator inertia constants
    SG_INERTIA = [4.0, 3.5, 3.0, 3.0]

    # Assumed synchronous generator damping
    SG_DAMPING = [1.0, 1.0, 1.0, 1.0]

    # Fraction of the synchronous fleet retained as PV
    # penetration increases.
    #
    # This is a capacity-displacement scenario assumption.
    # Change this function if your study uses a different
    # synchronous-generator retirement schedule.

    # Ambient simulation
    DT = 0.02
    DURATION = 120.0

    # Small-signal stochastic excitation
    AMBIENT_NOISE_STD = 0.002

    # Aggregate damping used by the coherent-frequency model
    D_SYSTEM = 1.0

    # Measurement noise
    FREQUENCY_NOISE_STD = 1e-5
    DEVICE_POWER_NOISE_STD = 2e-4
    LOAD_POWER_NOISE_STD = 2e-4
    VOLTAGE_NOISE_STD = 2e-4

    # ZIP load fractions
    ZIP_Z = 0.25
    ZIP_I = 0.25
    ZIP_P = 0.50

    # Reproducibility
    RANDOM_SEED = 42

    # Output
    RESULTS_DIR = "results"
    FIGURES_DIR = "figures"


# ============================================================
# 2. NETWORK CONSTRUCTION
# ============================================================

def build_ieee14_network(pv_penetration):

    """
    Construct the IEEE 14-bus system.

    PV penetration is defined as:

        PV penetration = PV active power / total active load

    Existing synchronous generator dispatch is scaled to
    represent displacement by PV generation.

    The external grid remains as the power-flow slack source.
    Its inertia is NOT included in the finite SG fleet estimate.

    The effective SG installed capacity is also scaled by
    (1 - PV penetration) in the illustrative displacement model.
    """

    net = pn.case14()

    # Total base active load
    total_load = net.load.p_mw.sum()

    # --------------------------------------------------------
    # 2.1 Configure ZIP loads
    # --------------------------------------------------------

    net.load["const_z_p_percent"] = Config.ZIP_Z * 100.0
    net.load["const_i_p_percent"] = Config.ZIP_I * 100.0

    net.load["const_z_q_percent"] = Config.ZIP_Z * 100.0
    net.load["const_i_q_percent"] = Config.ZIP_I * 100.0

    # --------------------------------------------------------
    # 2.2 Scale existing synchronous generator dispatch
    # --------------------------------------------------------

    if len(net.gen) > 0:

        net.gen.loc[:, "p_mw"] *= (1.0 - pv_penetration)

    # --------------------------------------------------------
    # 2.3 Introduce PV generation
    # --------------------------------------------------------

    pv_total_mw = pv_penetration * total_load

    pv_weights = np.asarray(Config.PV_WEIGHTS, dtype=float)
    pv_weights = pv_weights / pv_weights.sum()

    pv_units = []

    for bus, weight in zip(Config.PV_BUSES, pv_weights):

        pv_p = pv_total_mw * weight

        pv_q = 0.0

        pv_s = pv_p / Config.PV_POWER_FACTOR if pv_p > 0 else 0.0

        pp.create_sgen(
            net,
            bus=bus,
            p_mw=pv_p,
            q_mvar=pv_q,
            sn_mva=pv_s,
            name=f"PV_Bus_{bus}"
        )

        pv_units.append({
            "bus": bus,
            "p_mw": pv_p,
            "s_mva": pv_s
        })

    # --------------------------------------------------------
    # 2.4 AC power flow
    # --------------------------------------------------------

    pp.runpp(
        net,
        algorithm="nr",
        init="auto",
        max_iteration=30
    )

    if not net.converged:
        raise RuntimeError(
            f"Power flow failed at PV penetration "
            f"{pv_penetration:.2f}"
        )

    return net, pv_units, total_load


# ============================================================
# 3. DYNAMIC RESOURCE CONFIGURATION
# ============================================================

def configure_dynamic_resources(net, pv_units, penetration):

    """
    Assign inertia and damping parameters to each resource.

    Synchronous generator inertia:
        H_i [seconds]

    PV GFM virtual inertia:
        H_vi [seconds]

    GFL PV:
        No virtual inertia is assigned.

    Note:
    The SG capacity displacement assumption is applied to
    effective machine ratings, not by dynamically removing
    individual generator models from the AC network.
    """

    sg_resources = []

    sg_capacity_factor = 1.0 - penetration

    for i, (_, gen) in enumerate(net.gen.iterrows()):

        rating_index = i % len(Config.SG_RATINGS_MVA)

        s_rated = Config.SG_RATINGS_MVA[rating_index]

        s_effective = s_rated * sg_capacity_factor

        H = Config.SG_INERTIA[rating_index]

        D = Config.SG_DAMPING[rating_index]

        if s_effective <= 0:
            continue

        sg_resources.append({
            "name": f"SG_{i+1}",
            "bus": int(gen.bus),
            "s_mva": s_effective,
            "H": H,
            "D": D
        })

    # --------------------------------------------------------
    # PV inverter configuration
    # --------------------------------------------------------

    vi_resources = []

    gfl_resources = []

    for i, pv in enumerate(pv_units):

        s_pv = pv["s_mva"]

        s_gfm = s_pv * Config.GFM_FRACTION

        s_gfl = s_pv * (1.0 - Config.GFM_FRACTION)

        if s_gfm > 0:

            vi_resources.append({
                "name": f"GFM_{i+1}",
                "bus": pv["bus"],
                "s_mva": s_gfm,
                "H": Config.H_VI,
                "D": Config.D_VI
            })

        if s_gfl > 0:

            gfl_resources.append({
                "name": f"GFL_{i+1}",
                "bus": pv["bus"],
                "s_mva": s_gfl
            })

    return sg_resources, vi_resources, gfl_resources


# ============================================================
# 4. AGGREGATE INERTIA CALCULATION
# ============================================================

def calculate_true_inertia(sg_resources, vi_resources):

    """
    Calculate the capacity-weighted equivalent inertia.

    H_eq = sum(H_i * S_i) / S_base
         + sum(H_vi * S_vi) / S_base
    """

    H_sg = sum(
        r["H"] * r["s_mva"]
        for r in sg_resources
    ) / Config.S_BASE

    H_vi = sum(
        r["H"] * r["s_mva"]
        for r in vi_resources
    ) / Config.S_BASE

    return H_sg, H_vi, H_sg + H_vi


# ============================================================
# 5. AMBIENT SMALL-SIGNAL FREQUENCY SIMULATION
# ============================================================

def simulate_ambient_frequency(
    H_total,
    duration=Config.DURATION,
    dt=Config.DT,
    seed=Config.RANDOM_SEED
):

    """
    Simulate a coherent-frequency reduced-order model.

    Swing equation:

        2 * H_total * dx/dt = DeltaP - D_system*x

    where:

        x = Delta f / f_base

    DeltaP is a low-amplitude stochastic active-power
    imbalance.

    This model is intended to test the estimator, not
    substitute for a network dynamic simulation.
    """

    rng = np.random.default_rng(seed)

    t = np.arange(0.0, duration, dt)

    n = len(t)

    x = np.zeros(n)

    disturbance = rng.normal(
        0.0,
        Config.AMBIENT_NOISE_STD,
        n
    )

    M = 2.0 * H_total

    # Avoid division by zero in a deliberately zero-inertia case
    if M <= 1e-8:
        raise ValueError(
            "Total inertia is approximately zero. "
            "A separate zero-inertia model is required."
        )

    for k in range(n - 1):

        dx = (
            disturbance[k] - Config.D_SYSTEM * x[k]
        ) / M

        x[k + 1] = x[k] + dt * dx

    # Frequency deviation in per unit
    df_pu = x

    # Frequency deviation in Hz
    df_hz = Config.F_BASE * df_pu

    # Frequency in Hz
    frequency = Config.F_BASE + df_hz

    # Numerical derivative
    ddf_pu = np.gradient(df_pu, dt)

    return {
        "time": t,
        "df_pu": df_pu,
        "df_hz": df_hz,
        "frequency": frequency,
        "ddf_pu": ddf_pu,
        "disturbance": disturbance
    }


# ============================================================
# 6. DEVICE-LEVEL MEASUREMENT GENERATION
# ============================================================

def generate_device_measurements(
    frequency_data,
    sg_resources,
    vi_resources,
    seed=Config.RANDOM_SEED,
    measurement_noise_std=None
):

    """
    Generate resource-level active-power response measurements.

    Inertial injection convention:

        P_inj = -2*H*df_pu/dt - D*df_pu

    The response is measured on each resource's own
    per-unit power base.

    In an actual study, replace these generated measurements
    with SG and inverter controller telemetry.
    """

    rng = np.random.default_rng(seed)

    if measurement_noise_std is None:
        measurement_noise_std = Config.DEVICE_POWER_NOISE_STD

    x = frequency_data["df_pu"]

    dx = frequency_data["ddf_pu"]

    measurements = {}

    for resource in sg_resources + vi_resources:

        name = resource["name"]

        H = resource["H"]

        D = resource["D"]

        power = -2.0 * H * dx - D * x

        noise = rng.normal(
            0.0,
            measurement_noise_std,
            len(x)
        )

        measurements[name] = power + noise

    return measurements


# ============================================================
# 7. ZIP LOAD MEASUREMENT GENERATION
# ============================================================

def generate_zip_measurements(
    net,
    frequency_data,
    seed=123,
    voltage_excitation_std=0.003,
    power_noise_std=None,
    voltage_sensor_noise_std=None
):

    """
    Generate voltage and active-load power measurements.

    ZIP equation:

        P/P0 = aZ*V^2 + aI*V + aP

    The voltage perturbations are generated independently
    at each load bus as low-amplitude stochastic signals.

    Actual studies should use measured or dynamically
    simulated bus voltages and load powers.
    """

    rng = np.random.default_rng(seed)

    if power_noise_std is None:
        power_noise_std = Config.LOAD_POWER_NOISE_STD

    if voltage_sensor_noise_std is None:
        voltage_sensor_noise_std = Config.VOLTAGE_NOISE_STD

    t = frequency_data["time"]

    n = len(t)

    load_data = {}

    aZ = Config.ZIP_Z

    aI = Config.ZIP_I

    aP = Config.ZIP_P

    for idx, load in net.load.iterrows():

        bus = int(load.bus)

        p0 = float(load.p_mw)

        if p0 <= 0:
            continue

        # Small voltage perturbations
        voltage_noise = rng.normal(
            0.0,
            voltage_excitation_std,
            n
        )

        # Smooth the perturbations slightly
        kernel = np.ones(9) / 9.0

        voltage_noise = np.convolve(
            voltage_noise,
            kernel,
            mode="same"
        )

        voltage = 1.0 + voltage_noise

        # ZIP load active power
        p_load = p0 * (
            aZ * voltage**2
            + aI * voltage
            + aP
        )

        # Measurement noise
        p_load += rng.normal(
            0.0,
            power_noise_std * p0,
            n
        )

        # Voltage measurement noise
        voltage_measured = voltage + rng.normal(
            0.0,
            voltage_sensor_noise_std,
            n
        )

        load_data[idx] = {
            "bus": bus,
            "p0": p0,
            "voltage": voltage_measured,
            "power": p_load
        }

    return load_data


def _fit_zip_coefficients(X, y):
    """Solve the two-parameter ZIP fit over the coefficient simplex."""
    candidates = []

    unconstrained, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    if (
        np.all(unconstrained >= 0.0)
        and unconstrained.sum() <= 1.0
    ):
        candidates.append(unconstrained)

    # The feasible set is a triangle; the convex least-squares minimum
    # is either interior or on one of its three edges.
    for axis in range(2):
        direction = np.zeros(2)
        direction[axis] = 1.0
        edge_column = X @ direction
        denominator = np.dot(edge_column, edge_column)
        scale = (
            np.dot(edge_column, y) / denominator
            if denominator > 0.0
            else 0.0
        )
        candidate = np.zeros(2)
        candidate[axis] = np.clip(scale, 0.0, 1.0)
        candidates.append(candidate)

    edge_start = np.array([0.0, 1.0])
    edge_direction = np.array([1.0, -1.0])
    edge_column = X @ edge_direction
    denominator = np.dot(edge_column, edge_column)
    scale = (
        np.dot(edge_column, y - X @ edge_start) / denominator
        if denominator > 0.0
        else 0.0
    )
    scale = np.clip(scale, 0.0, 1.0)
    candidates.append(edge_start + scale * edge_direction)

    return min(
        candidates,
        key=lambda beta: np.linalg.norm(y - X @ beta) ** 2
    )


# ============================================================
# 8. INERTIA ESTIMATION
# ============================================================

def estimate_resource_inertia(
    frequency_data,
    device_measurements
):

    """
    Estimate H and D independently for each resource.

    Regression:

        P_inj = -2*H*dx/dt - D*x

    Parameter vector:

        theta = [H, D]

    Constrained least squares prevents negative estimates
    of H and D.
    """

    x = frequency_data["df_pu"]

    dx = frequency_data["ddf_pu"]

    # Regression matrix
    X = np.column_stack([
        -2.0 * dx,
        -x
    ])

    estimates = []

    for name, power in device_measurements.items():

        result = lsq_linear(
            X,
            power,
            bounds=(
                [0.0, 0.0],
                [15.0, 10.0]
            ),
            lsmr_tol="auto"
        )

        H_est = result.x[0]

        D_est = result.x[1]

        residual = power - X @ result.x

        rmse = np.sqrt(np.mean(residual**2))

        estimates.append({
            "resource": name,
            "H_est": H_est,
            "D_est": D_est,
            "RMSE": rmse,
            "success": result.success
        })

    return pd.DataFrame(estimates)


# ============================================================
# 9. ZIP PARAMETER ESTIMATION
# ============================================================

def estimate_zip_parameters(load_data):

    """
    Estimate ZIP fractions from voltage and power measurements.

    P/P0 - 1 =
        aZ*(V^2 - 1) + aI*(V - 1)

    Subject to:

        aZ >= 0, aI >= 0, aZ + aI <= 1

    aP = 1 - aZ - aI
    """

    results = []

    for load_id, data in load_data.items():

        voltage = data["voltage"]

        power = data["power"]

        p0 = data["p0"]

        y = power / p0 - 1.0

        X = np.column_stack([
            voltage**2 - 1.0,
            voltage - 1.0
        ])

        aZ, aI = _fit_zip_coefficients(X, y)

        aP = 1.0 - aZ - aI

        y_est = X @ np.array([aZ, aI])

        rmse = np.sqrt(np.mean((y - y_est)**2))
        condition_number = np.linalg.cond(X)

        results.append({
            "load_id": load_id,
            "bus": data["bus"],
            "aZ_est": aZ,
            "aI_est": aI,
            "aP_est": aP,
            "voltage_sensitivity_est": 2*aZ + aI,
            "RMSE": rmse,
            "design_condition_number": condition_number
        })

    return pd.DataFrame(results)


# ============================================================
# 10. ESTIMATED AGGREGATE INERTIA
# ============================================================

def aggregate_estimated_inertia(
    resource_estimates,
    sg_resources,
    vi_resources
):

    """
    Calculate estimated aggregate inertia using resource
    nameplate capacities and independently estimated H.

    H_eq = sum(H_est_i*S_i)/S_base
    """

    estimate_map = resource_estimates.set_index("resource")

    H_sg = 0.0

    H_vi = 0.0

    for r in sg_resources:

        name = r["name"]

        H_est = estimate_map.loc[name, "H_est"]

        H_sg += H_est * r["s_mva"] / Config.S_BASE

    for r in vi_resources:

        name = r["name"]

        H_est = estimate_map.loc[name, "H_est"]

        H_vi += H_est * r["s_mva"] / Config.S_BASE

    return H_sg, H_vi, H_sg + H_vi


# ============================================================
# 11. SINGLE SCENARIO EXECUTION
# ============================================================

def run_scenario(penetration, scenario_id=0):

    print("\n" + "=" * 65)

    print(f"SCENARIO: PV PENETRATION = {penetration*100:.1f}%")

    print("=" * 65)

    # 1. Build AC network
    net, pv_units, total_load = build_ieee14_network(
        penetration
    )

    # 2. Configure dynamic resources
    sg_resources, vi_resources, gfl_resources = (
        configure_dynamic_resources(
            net,
            pv_units,
            penetration
        )
    )

    # 3. Ground-truth inertia
    H_sg_true, H_vi_true, H_total_true = (
        calculate_true_inertia(
            sg_resources,
            vi_resources
        )
    )

    scenario_seed = Config.RANDOM_SEED + scenario_id

    # 4. Generate ambient frequency response
    frequency_data = simulate_ambient_frequency(
        H_total_true,
        seed=scenario_seed
    )

    # 5. Generate resource-level measurements
    device_measurements = generate_device_measurements(
        frequency_data,
        sg_resources,
        vi_resources,
        seed=scenario_seed + 1
    )

    # 6. Estimate device-level inertia
    resource_estimates = estimate_resource_inertia(
        frequency_data,
        device_measurements
    )

    # 7. Estimate aggregate inertia
    H_sg_est, H_vi_est, H_total_est = (
        aggregate_estimated_inertia(
            resource_estimates,
            sg_resources,
            vi_resources
        )
    )

    # 8. ZIP measurements
    load_data = generate_zip_measurements(
        net,
        frequency_data,
        seed=scenario_seed + 2
    )

    # 9. ZIP estimation
    zip_estimates = estimate_zip_parameters(
        load_data
    )

    # 10. Results
    inertia_results = {
        "PV_penetration": penetration,
        "PV_MW": sum(p["p_mw"] for p in pv_units),

        "H_SG_true": H_sg_true,
        "H_SG_est": H_sg_est,

        "H_VI_true": H_vi_true,
        "H_VI_est": H_vi_est,

        "H_total_true": H_total_true,
        "H_total_est": H_total_est,

        "H_total_error_percent":
            100.0 * (H_total_est - H_total_true)
            / max(abs(H_total_true), 1e-12),

        "Mean_ZIP_Z": zip_estimates["aZ_est"].mean(),
        "Mean_ZIP_I": zip_estimates["aI_est"].mean(),
        "Mean_ZIP_P": zip_estimates["aP_est"].mean(),

        "Mean_voltage_sensitivity":
            zip_estimates["voltage_sensitivity_est"].mean(),

        "Power_flow_converged": net.converged
    }

    # Return all relevant objects
    return {
        "summary": inertia_results,
        "resource_estimates": resource_estimates,
        "zip_estimates": zip_estimates,
        "frequency_data": frequency_data,
        "device_measurements": device_measurements,
        "load_data": load_data,
        "sg_resources": sg_resources,
        "vi_resources": vi_resources,
        "gfl_resources": gfl_resources,
        "network": net
    }


# ============================================================
# 12. MULTI-SCENARIO ANALYSIS
# ============================================================

def run_all_scenarios():

    os.makedirs(Config.RESULTS_DIR, exist_ok=True)

    os.makedirs(Config.FIGURES_DIR, exist_ok=True)

    scenario_results = []

    all_resource_results = []

    all_zip_results = []

    scenario_objects = {}

    for i, penetration in enumerate(
        Config.PV_PENETRATIONS
    ):

        result = run_scenario(
            penetration,
            scenario_id=i
        )

        scenario_objects[penetration] = result

        scenario_results.append(
            result["summary"]
        )

        resource_df = result["resource_estimates"].copy()

        resource_df["PV_penetration"] = penetration

        all_resource_results.append(resource_df)

        zip_df = result["zip_estimates"].copy()

        zip_df["PV_penetration"] = penetration

        all_zip_results.append(zip_df)

    # Consolidate results
    summary_df = pd.DataFrame(scenario_results)

    resource_df = pd.concat(
        all_resource_results,
        ignore_index=True
    )

    zip_df = pd.concat(
        all_zip_results,
        ignore_index=True
    )

    # Save outputs
    summary_df.to_csv(
        f"{Config.RESULTS_DIR}/scenario_results.csv",
        index=False
    )

    resource_df.to_csv(
        f"{Config.RESULTS_DIR}/inertia_estimates.csv",
        index=False
    )

    zip_df.to_csv(
        f"{Config.RESULTS_DIR}/load_estimates.csv",
        index=False
    )

    print("\nSCENARIO SUMMARY")

    print(
        summary_df.to_string(
            index=False,
            float_format=lambda x: f"{x:.5f}"
        )
    )

    return summary_df, resource_df, zip_df, scenario_objects


# ============================================================
# 13. VISUALIZATION
# ============================================================

def plot_scenario_results(summary_df, zip_df):

    penetration = summary_df["PV_penetration"] * 100

    # --------------------------------------------------------
    # Plot 1: Aggregate inertia
    # --------------------------------------------------------

    plt.figure(figsize=(9, 5))

    plt.plot(
        penetration,
        summary_df["H_total_true"],
        "o-",
        label="True total inertia"
    )

    plt.plot(
        penetration,
        summary_df["H_total_est"],
        "s--",
        label="Estimated total inertia"
    )

    plt.xlabel("PV penetration (%)")

    plt.ylabel("Equivalent inertia (s)")

    plt.title("Total Inertia versus PV Penetration")

    plt.grid(alpha=0.3)

    plt.legend()

    plt.tight_layout()

    plt.savefig(
        f"{Config.FIGURES_DIR}/total_inertia.png",
        dpi=300
    )

    plt.show()

    # --------------------------------------------------------
    # Plot 2: SG and VI inertia
    # --------------------------------------------------------

    plt.figure(figsize=(9, 5))

    plt.plot(
        penetration,
        summary_df["H_SG_true"],
        "o-",
        label="True SG inertia"
    )

    plt.plot(
        penetration,
        summary_df["H_SG_est"],
        "o--",
        label="Estimated SG inertia"
    )

    plt.plot(
        penetration,
        summary_df["H_VI_true"],
        "s-",
        label="True virtual inertia"
    )

    plt.plot(
        penetration,
        summary_df["H_VI_est"],
        "s--",
        label="Estimated virtual inertia"
    )

    plt.xlabel("PV penetration (%)")

    plt.ylabel("Equivalent inertia (s)")

    plt.title("Physical and Virtual Inertia Decomposition")

    plt.grid(alpha=0.3)

    plt.legend()

    plt.tight_layout()

    plt.savefig(
        f"{Config.FIGURES_DIR}/inertia_decomposition.png",
        dpi=300
    )

    plt.show()

    # --------------------------------------------------------
    # Plot 3: ZIP parameters
    # --------------------------------------------------------

    zip_grouped = zip_df.groupby(
        "PV_penetration"
    )[
        ["aZ_est", "aI_est", "aP_est"]
    ].mean()

    plt.figure(figsize=(9, 5))

    plt.plot(
        zip_grouped.index * 100,
        zip_grouped["aZ_est"],
        "o-",
        label="Constant impedance"
    )

    plt.plot(
        zip_grouped.index * 100,
        zip_grouped["aI_est"],
        "s-",
        label="Constant current"
    )

    plt.plot(
        zip_grouped.index * 100,
        zip_grouped["aP_est"],
        "^-",
        label="Constant power"
    )

    plt.xlabel("PV penetration (%)")

    plt.ylabel("Estimated ZIP fraction")

    plt.title("ZIP Load Parameter Estimates")

    plt.grid(alpha=0.3)

    plt.legend()

    plt.tight_layout()

    plt.savefig(
        f"{Config.FIGURES_DIR}/zip_estimates.png",
        dpi=300
    )

    plt.show()

    # --------------------------------------------------------
    # Plot 4: Frequency response
    # --------------------------------------------------------

    plt.figure(figsize=(10, 5))

    for p in [0.0, 0.4, 0.8]:

        # The caller can supply scenario objects separately
        pass

    plt.xlabel("Time (s)")

    plt.ylabel("Frequency (Hz)")

    plt.title("Frequency Response")

    plt.grid(alpha=0.3)

    plt.tight_layout()

    plt.savefig(
        f"{Config.FIGURES_DIR}/frequency_response_placeholder.png",
        dpi=300
    )

    plt.show()


# ============================================================
# 14. FREQUENCY RESPONSE COMPARISON
# ============================================================

def plot_frequency_responses(scenario_objects):

    plt.figure(figsize=(10, 5))

    for penetration in [0.0, 0.4, 0.8]:

        if penetration not in scenario_objects:
            continue

        data = scenario_objects[penetration]["frequency_data"]

        plt.plot(
            data["time"],
            data["frequency"],
            label=f"PV = {penetration*100:.0f}%"
        )

    plt.xlabel("Time (s)")

    plt.ylabel("Frequency (Hz)")

    plt.title("Ambient Frequency Responses Across Penetration Levels")

    plt.grid(alpha=0.3)

    plt.legend()

    plt.tight_layout()

    plt.savefig(
        f"{Config.FIGURES_DIR}/frequency_responses.png",
        dpi=300
    )

    plt.show()


# ============================================================
# 15. MAIN EXECUTION
# ============================================================

if __name__ == "__main__":

    warnings.filterwarnings(
        "ignore",
        category=RuntimeWarning
    )

    summary, resources, zip_results, scenarios = (
        run_all_scenarios()
    )

    plot_scenario_results(
        summary,
        zip_results
    )

    plot_frequency_responses(
        scenarios
    )

    print("\nExecution completed.")

    print(f"Results directory: {Config.RESULTS_DIR}")

    print(f"Figures directory: {Config.FIGURES_DIR}")
