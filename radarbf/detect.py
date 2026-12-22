"""Range-Doppler processing and the search for the strongest target."""
from dataclasses import dataclass

import numpy as np

from .array import steering_vector
from .radar import LIGHT_SPEED


@dataclass(frozen=True)
class Detection:
    range_m: float
    speed_m_s: float
    angle_deg: float
    above_noise_db: float


def range_doppler(data, radar):
    """Compress each pulse and separate speeds. data: (..., pulses, samples).

    Returns the complex map (noise power is kept), ranges in m and speeds in m/s.
    """
    n = data.shape[-1]
    chirp = radar.chirp()
    size = n + len(chirp) - 1  # padding stops late echoes wrapping to short range
    matched = np.fft.fft(chirp, size).conj() / np.sqrt(len(chirp))
    compressed = np.fft.ifft(np.fft.fft(data, size, axis=-1) * matched, axis=-1)[..., :n]
    window = np.hamming(radar.pulses)
    window /= np.sqrt((window**2).sum())
    spectrum = np.fft.fftshift(np.fft.fft(compressed * window[:, None], axis=-2), axes=-2)
    speeds = np.fft.fftshift(np.fft.fftfreq(radar.pulses, 1 / radar.pulse_rate_hz)) * radar.wavelength_m / 2
    ranges = np.arange(n) / radar.sample_rate_hz * LIGHT_SPEED / 2
    return spectrum, ranges, speeds


def find_target(echoes, radar, interference, angles_deg, loading=1.0):
    """Search every range, speed and angle for the strongest echo above the jammer.

    For each angle the output is scaled so that jammer plus noise has power 1. Pass an
    identity matrix as interference to get the conventional, non-adaptive search.
    """
    cube, ranges, speeds = range_doppler(echoes, radar)
    wanted = steering_vector(angles_deg, radar.elements)
    loaded = interference + loading * np.eye(radar.elements)
    solved = np.linalg.solve(loaded, wanted)
    weights = solved / np.sqrt(np.einsum("ea,ea->a", wanted.conj(), solved).real)
    flat = cube.reshape(radar.elements, -1)
    best = (-1.0, 0, 0)
    for a in range(len(angles_deg)):
        power = np.abs(weights[:, a].conj() @ flat) ** 2
        peak = int(power.argmax())
        if power[peak] > best[0]:
            best = (float(power[peak]), a, peak)
    power, a, peak = best
    pulse, sample = np.unravel_index(peak, cube.shape[1:])
    return Detection(float(ranges[sample]), float(speeds[pulse]), float(angles_deg[a]),
                     float(10 * np.log10(power)))
