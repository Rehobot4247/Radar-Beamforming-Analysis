"""Beamforming for a straight line of equally spaced antennas."""
import numpy as np


def steering_vector(angle_deg, elements, spacing_wavelengths=0.5):
    """Phase at each antenna for a wave from this angle. Shape (elements, angles)."""
    n = np.arange(elements)[:, None]
    angle = np.radians(np.atleast_1d(angle_deg))
    return np.exp(2j * np.pi * spacing_wavelengths * n * np.sin(angle))


def covariance(snapshots):
    """How the antennas' signals relate to each other. snapshots: (elements, samples)."""
    return snapshots @ snapshots.conj().T / snapshots.shape[1]


def conventional_weights(angle_deg, elements):
    """Add all antennas in phase towards one angle."""
    return steering_vector(angle_deg, elements)[:, 0] / elements


def adaptive_weights(angle_deg, interference, loading=1.0):
    """MVDR weights: keep the wanted angle, minimise everything else.

    interference is the covariance measured without the target. loading is added to its
    diagonal, in units of noise power, so that few samples do not distort the beam.
    """
    elements = len(interference)
    wanted = steering_vector(angle_deg, elements)[:, 0]
    solved = np.linalg.solve(interference + loading * np.eye(elements), wanted)
    return solved / (wanted.conj() @ solved)


def pattern_db(weights, angles_deg):
    """Beam strength in each direction, relative to the look direction."""
    response = weights.conj() @ steering_vector(angles_deg, len(weights))
    return 20 * np.log10(np.maximum(np.abs(response), 1e-9))


def output_sinr_db(weights, target_power, target_deg, interference):
    """Target power against jammer plus noise, after beamforming."""
    wanted = steering_vector(target_deg, len(weights))[:, 0]
    signal = target_power * np.abs(weights.conj() @ wanted) ** 2
    return 10 * np.log10(signal / (weights.conj() @ interference @ weights).real)
