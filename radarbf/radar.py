"""Simulated pulse radar: chirp pulses, one moving target, one jammer, noise."""
from dataclasses import dataclass

import numpy as np

from .array import steering_vector

LIGHT_SPEED = 299792458.0


@dataclass(frozen=True)
class Radar:
    frequency_hz: float
    elements: int
    bandwidth_hz: float
    pulse_s: float
    sample_rate_hz: float
    pulse_rate_hz: float
    pulses: int

    @property
    def wavelength_m(self):
        return LIGHT_SPEED / self.frequency_hz

    @property
    def samples_per_pulse(self):
        return round(self.sample_rate_hz / self.pulse_rate_hz)

    @property
    def max_range_m(self):
        """Echoes from farther away overlap with the next pulse."""
        return LIGHT_SPEED / (2 * self.pulse_rate_hz)

    @property
    def max_speed_m_s(self):
        """Faster targets appear at a wrong speed."""
        return self.wavelength_m * self.pulse_rate_hz / 4

    def chirp(self):
        """Pulse whose frequency sweeps across the bandwidth, with unit amplitude."""
        t = np.arange(round(self.pulse_s * self.sample_rate_hz)) / self.sample_rate_hz
        return np.exp(1j * np.pi * self.bandwidth_hz / self.pulse_s * (t - self.pulse_s / 2) ** 2)


@dataclass(frozen=True)
class Target:
    range_m: float
    speed_m_s: float  # positive when approaching
    angle_deg: float
    snr_db: float  # at one antenna, for one sample


def _noise(rng, shape):
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / np.sqrt(2)


def _jammer(rng, radar, angle_deg, jnr_db, samples):
    direction = steering_vector(angle_deg, radar.elements)
    return 10 ** (jnr_db / 20) * direction * _noise(rng, (1, samples))


def simulate(radar, target, jammer_deg, jammer_jnr_db, listening_samples=500, seed=0):
    """Return (echoes, listening). Noise power is 1 at every antenna.

    echoes has shape (elements, pulses, samples). listening has shape (elements, samples)
    and is recorded before transmitting, so it holds only jammer and noise.
    """
    rng = np.random.default_rng(seed)
    n = radar.samples_per_pulse
    chirp = radar.chirp()
    if not 0 <= target.range_m < radar.max_range_m - LIGHT_SPEED * radar.pulse_s / 2:
        raise ValueError("the echo does not fit between two pulses")

    delay = round(2 * target.range_m / LIGHT_SPEED * radar.sample_rate_hz)
    echo = np.zeros(n, complex)
    piece = chirp[: n - delay]
    echo[delay : delay + len(piece)] = piece
    doppler = 2 * target.speed_m_s / radar.wavelength_m
    over_pulses = np.exp(2j * np.pi * doppler * np.arange(radar.pulses) / radar.pulse_rate_hz)
    across_antennas = steering_vector(target.angle_deg, radar.elements)[:, 0]
    echoes = 10 ** (target.snr_db / 20) * np.einsum("e,p,s->eps", across_antennas, over_pulses, echo)

    echoes += _jammer(rng, radar, jammer_deg, jammer_jnr_db, radar.pulses * n).reshape(echoes.shape)
    echoes += _noise(rng, echoes.shape)
    listening = _jammer(rng, radar, jammer_deg, jammer_jnr_db, listening_samples)
    return echoes, listening + _noise(rng, listening.shape)
