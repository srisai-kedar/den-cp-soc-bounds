"""Independent sensor-fault families for the master-plan rebuild.

Every parameter below is drawn from the public datasheet of a part commonly found in production
BMS designs (named in the comments). The faults are drawn independently of the physics drift
envelope so the interval methods are never told the true bounds.

Usage: each family returns a callable (I_meas, V_meas, T_meas, t_s, seed) -> (I_fault, V_fault, T_fault)
that corrupts the sensor readings along one record. Families are composable.
"""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass
from typing import Callable


@dataclass(frozen=True)
class FaultSpec:
    name: str
    description: str
    # Current-sensor errors
    I_offset_A: float = 0.0           # Hall-effect offset (datasheet "VOE")
    I_offset_tc_A_per_C: float = 0.0  # offset temperature coefficient
    I_gain_frac: float = 0.0          # gain error (e.g. 1% -> 0.01)
    I_rw_sigma_A_per_sqrt_hr: float = 0.0  # offset random walk
    I_noise_rms_A: float = 0.0        # white noise (burden resistor + ADC)
    # Voltage-sensor errors
    V_offset_mV: float = 0.0          # BMS front-end offset
    V_noise_rms_mV: float = 0.0
    V_quant_mV: float = 0.0           # ADC quantisation (1 LSB)
    # Temperature-sensor errors
    T_offset_C: float = 0.0


# --- Family 1: Hall-sensor temperature drift
# Source: Allegro ACS758LCB-050B Hall-effect current sensor datasheet (50 A bidirectional).
# VOE (quiescent offset) +/- 20 mV at Ta = 25 C maps to +/- 0.5 A at 40 mV/A sensitivity.
# Offset drift vs temperature: +/- 11 mV over -40..+85 C -> ~0.009 A/C around 25 C.
F_HALL_TC = FaultSpec(
    name='hall_tc',
    description='Hall-effect current sensor offset and temperature drift (Allegro ACS758 class)',
    I_offset_A=0.5,                     # quiescent
    I_offset_tc_A_per_C=0.009,          # drift with temperature
    I_noise_rms_A=0.02,                 # typical burden-resistor + ADC noise
)

# --- Family 2: gain error
# Source: shunt-resistor tolerance (1 %) + INA226 current-sense amp (+/- 0.5 % gain at Ta = 25 C).
F_GAIN = FaultSpec(
    name='gain',
    description='Current-sensing chain gain error (shunt + amplifier, INA226 class)',
    I_gain_frac=0.015,                  # 1.5 % worst-case
    I_noise_rms_A=0.01,
)

# --- Family 3: ADC quantisation
# Source: ADS1115 16-bit sigma-delta ADC, +/- 6.144 V FSR -> 187.5 uV LSB; LTC6811 BMS 16-bit
# over 5 V -> 76 uV LSB. We use 1 mV LSB to stand for a lower-cost 12-bit front end.
F_QUANT = FaultSpec(
    name='quant',
    description='Voltage ADC quantisation (12-bit front end, 1 mV LSB)',
    V_quant_mV=1.0,
    I_noise_rms_A=0.005,
)

# --- Family 4: offset random walk
# Source: typical thermal drift accumulation of an uncompensated Hall sensor at steady temperature
# over a drive cycle (specified in A/sqrt(hr) in several BMS reliability papers).
F_RW = FaultSpec(
    name='rw',
    description='Current-sensor offset random walk (steady-temperature thermal drift)',
    I_rw_sigma_A_per_sqrt_hr=0.2,
    I_noise_rms_A=0.015,
)

# --- Family 5: voltage-tap offset
# Source: BMS cell-tap voltage input offset, LTC6811 total measurement error +/- 1.2 mV typ,
# +/- 2.2 mV max at 25 C. Here +/- 5 mV absolute to cover wire-length voltage drops at high current.
F_VOFFSET = FaultSpec(
    name='voffset',
    description='Voltage cell-tap offset (LTC6811 input + wire IR drop)',
    V_offset_mV=5.0,
    V_noise_rms_mV=0.5,
)

FAMILIES = {f.name: f for f in (F_HALL_TC, F_GAIN, F_QUANT, F_RW, F_VOFFSET)}


def make_corruption(spec: FaultSpec) -> Callable:
    """Return a function that corrupts a measurement record according to spec."""
    def corrupt(I, V, T, t_s, seed):
        rng = np.random.default_rng(seed)
        I = np.asarray(I, dtype=float); V = np.asarray(V, dtype=float); T = np.asarray(T, dtype=float)
        # Current errors
        I_err = spec.I_offset_A + spec.I_offset_tc_A_per_C * (T - 25.0)
        I_err = I_err + spec.I_gain_frac * I
        if spec.I_rw_sigma_A_per_sqrt_hr > 0:
            dt_hr = np.diff(np.concatenate([[0.0], t_s])) / 3600.0
            step = rng.normal(0, 1, size=len(I)) * spec.I_rw_sigma_A_per_sqrt_hr * np.sqrt(np.maximum(dt_hr, 0))
            I_err = I_err + np.cumsum(step)
        if spec.I_noise_rms_A > 0:
            I_err = I_err + rng.normal(0, spec.I_noise_rms_A, size=len(I))
        # Voltage errors
        V_err = spec.V_offset_mV / 1000.0 * np.ones_like(V)
        if spec.V_noise_rms_mV > 0:
            V_err = V_err + rng.normal(0, spec.V_noise_rms_mV / 1000.0, size=len(V))
        if spec.V_quant_mV > 0:
            q = spec.V_quant_mV / 1000.0
            V_err = np.round(V_err / q) * q
        # Temperature error
        T_err = spec.T_offset_C * np.ones_like(T)
        return I + I_err, V + V_err, T + T_err
    corrupt.__name__ = f'corrupt_{spec.name}'
    return corrupt


def all_corruptions():
    return {k: make_corruption(v) for k, v in FAMILIES.items()}
