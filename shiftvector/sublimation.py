"""Solar-thermal iodine sublimation and origami plenum pressurization model."""

from dataclasses import dataclass
import numpy as np

from .config import CubeSatConfig

GAS_CONSTANT_J_MOL_K = 8.314462618


@dataclass
class SublimationResult:
    """Time-series output of the solar accumulator and burst-valve cycle."""

    time_s: np.ndarray
    window_open: np.ndarray
    valve_open: np.ndarray
    plenum_pressure_kpa: np.ndarray
    propellant_mass_g: np.ndarray
    thrust_n: np.ndarray
    peak_pressure_kpa: float
    total_impulse_n_s: float
    propellant_consumed_g: float


class SolarSublimationSimulator:
    """Models electrochromic solar heating, solid-to-gas sublimation, and burst release."""

    def __init__(self, config: CubeSatConfig | None = None) -> None:
        self.cfg = config or CubeSatConfig()

    def simulate_cycle(
        self,
        charge_duration_s: float = 900.0,
        burst_duration_s: float = 16.0,
        dt_s: float = 0.5,
    ) -> SublimationResult:
        """Simulate solar charging into the origami plenum followed by a burst burn.

        During charging, the electrochromic window is switched clear (high transmittance)
        and the micro-valve is closed, accumulating sublimated I2 vapor in the
        deployed origami plenum. During the burst phase, the window switches opaque
        and the valve opens to deliver thrust.
        """
        total_time = charge_duration_s + burst_duration_s
        n_steps = int(round(total_time / dt_s)) + 1
        time_s = np.linspace(0.0, total_time, n_steps)

        window_open = np.zeros(n_steps, dtype=bool)
        valve_open = np.zeros(n_steps, dtype=bool)
        pressure_kpa = np.zeros(n_steps)
        mass_kg = np.zeros(n_steps)
        thrust_n = np.zeros(n_steps)

        m_gas = 0.0
        total_impulse = 0.0
        r_specific = GAS_CONSTANT_J_MOL_K / self.cfg.iodine_molar_mass_kg_mol

        for i, t in enumerate(time_s):
            is_charging = t < charge_duration_s
            window_open[i] = is_charging
            valve_open[i] = not is_charging

            trans = (
                self.cfg.window_transmittance_clear
                if is_charging
                else self.cfg.window_transmittance_opaque
            )
            p_abs = (
                self.cfg.solar_irradiance_w_m2
                * self.cfg.window_area_m2
                * trans
                * self.cfg.absorptivity
                * self.cfg.thermal_efficiency
            )
            dm_sub_dt = p_abs / self.cfg.iodine_sublimation_enthalpy_j_kg

            p_pa = (m_gas * r_specific * self.cfg.plenum_temperature_k) / (
                self.cfg.plenum_deployed_volume_m3
            )

            if not is_charging and p_pa > 0.0:
                # Choked-flow approximation for diatomic/heavy vapor (gamma ~ 1.3)
                gamma_factor = 0.667
                dm_out_dt = (
                    self.cfg.nozzle_discharge_coeff
                    * self.cfg.nozzle_throat_area_m2
                    * p_pa
                    * gamma_factor
                    / np.sqrt(r_specific * self.cfg.plenum_temperature_k)
                )
                dm_out_dt = min(dm_out_dt, m_gas / dt_s)
                f_n = dm_out_dt * self.cfg.exhaust_velocity_m_s
            else:
                dm_out_dt = 0.0
                f_n = 0.0

            pressure_kpa[i] = p_pa / 1000.0
            mass_kg[i] = m_gas
            thrust_n[i] = f_n

            if i < n_steps - 1:
                m_gas = max(0.0, m_gas + (dm_sub_dt - dm_out_dt) * dt_s)
                total_impulse += f_n * dt_s

        propellant_consumed_g = (mass_kg[np.argmax(mass_kg)] - mass_kg[-1]) * 1000.0
        return SublimationResult(
            time_s=time_s,
            window_open=window_open,
            valve_open=valve_open,
            plenum_pressure_kpa=pressure_kpa,
            propellant_mass_g=mass_kg * 1000.0,
            thrust_n=thrust_n,
            peak_pressure_kpa=float(np.max(pressure_kpa)),
            total_impulse_n_s=float(total_impulse),
            propellant_consumed_g=float(propellant_consumed_g),
        )
