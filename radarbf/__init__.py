"""Adaptive beamforming and range-Doppler processing for a small array radar."""
from .array import (adaptive_weights, conventional_weights, covariance, output_sinr_db,
                    pattern_db, steering_vector)
from .detect import Detection, find_target, range_doppler
from .radar import Radar, Target, simulate

__all__ = [
    "Detection", "Radar", "Target", "adaptive_weights", "conventional_weights", "covariance",
    "find_target", "output_sinr_db", "pattern_db", "range_doppler", "simulate",
    "steering_vector",
]
