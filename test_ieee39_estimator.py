import unittest

import numpy as np

from ieee39_dynamic_study import (
    _fit_machine_swing_parameters,
    _swing_inertia_estimate,
)


class SwingEstimatorTests(unittest.TestCase):
    def test_fits_inertia_and_damping_from_swing_equation(self):
        time = np.linspace(0.0, 3.0, 3001)
        rotor_speed = np.column_stack([
            1.0 + 0.002 * time + 0.0003 * time**2,
            1.0 + 0.001 * time + 0.0005 * time**2,
        ])
        acceleration = np.column_stack([
            0.002 + 0.0006 * time,
            0.001 + 0.001 * time,
        ])
        expected = np.array([12.0, 0.4])
        net_torque = (
            acceleration * expected[0]
            + (rotor_speed - 1.0) * expected[1]
        )

        estimate = _fit_machine_swing_parameters(
            rotor_speed[:, 0], acceleration[:, 0], net_torque[:, 0]
        )

        np.testing.assert_allclose(estimate, expected, atol=1e-10)

    def test_rejects_unidentifiable_swing_regression(self):
        speed = np.ones(8)
        acceleration = np.zeros(8)

        with self.assertRaisesRegex(ValueError, "not identifiable"):
            _fit_machine_swing_parameters(
                speed, acceleration, np.zeros(8)
            )

    def test_recovers_aggregate_inertia_from_noiseless_telemetry(self):
        time = np.arange(0.0, 3.001, 0.001)
        machine_m = np.array([80.0, 120.0])
        machine_d = np.array([0.2, 0.35])
        rotor_speed = np.column_stack([
            1.0 + 0.002 * time + 0.0003 * time**2,
            1.0 + 0.001 * time + 0.0005 * time**2,
        ])
        acceleration = np.column_stack([
            0.002 + 0.0006 * time,
            0.001 + 0.001 * time,
        ])
        torque_difference = (
            acceleration * machine_m
            + (rotor_speed - 1.0) * machine_d
        )

        estimate = _swing_inertia_estimate(
            time,
            rotor_speed,
            torque_difference,
            np.zeros_like(torque_difference),
            sample_rate_hz=10.0,
            noise_std_pu=0.0,
            filter_window_s=0.3,
            rng=np.random.default_rng(42),
        )

        self.assertAlmostEqual(estimate, np.sum(machine_m) / 2.0, places=7)


if __name__ == "__main__":
    unittest.main()
