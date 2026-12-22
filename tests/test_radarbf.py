import numpy as np
import pytest

from radarbf import (Radar, Target, adaptive_weights, conventional_weights, covariance,
                     find_target, output_sinr_db, pattern_db, range_doppler, simulate,
                     steering_vector)

RADAR = Radar(frequency_hz=3e9, elements=16, bandwidth_hz=4e6, pulse_s=10e-6,
              sample_rate_hz=5e6, pulse_rate_hz=5000, pulses=64)
TARGET = Target(range_m=12_000, speed_m_s=40, angle_deg=20, snr_db=-25)


def exact_interference(jammer_deg=-35, jnr=1e4, elements=16):
    a = steering_vector(jammer_deg, elements)
    return jnr * a @ a.conj().T + np.eye(elements)


def test_first_sidelobe_of_a_uniform_array():
    # Textbook value for a long uniform array: -13.26 dB.
    angles = np.linspace(0, 10, 20001)
    p = pattern_db(conventional_weights(0, 64), angles)
    first_null = np.flatnonzero(np.diff(p) > 0)[0]
    assert p[first_null:].max() == pytest.approx(-13.26, abs=0.05)


def test_without_interference_adaptive_equals_conventional():
    assert adaptive_weights(20, np.eye(16)) == pytest.approx(conventional_weights(20, 16))


def test_adaptive_beam_keeps_target_and_blocks_jammer():
    w = adaptive_weights(20, exact_interference(), loading=0)
    assert pattern_db(w, 20)[0] == pytest.approx(0, abs=1e-6)
    assert pattern_db(w, -35)[0] < -60


def test_adaptive_beam_reaches_the_theoretical_best():
    r = exact_interference()
    a = steering_vector(20, 16)[:, 0]
    best = 10 * np.log10((a.conj() @ np.linalg.solve(r, a)).real)
    assert output_sinr_db(adaptive_weights(20, r, loading=0), 1, 20, r) == pytest.approx(best)
    assert output_sinr_db(conventional_weights(20, 16), 1, 20, r) < best


def test_array_gain_in_noise_is_the_number_of_antennas():
    assert output_sinr_db(conventional_weights(20, 16), 1, 20, np.eye(16)) == pytest.approx(10 * np.log10(16))


def test_range_doppler_keeps_noise_power():
    rng = np.random.default_rng(1)
    shape = (RADAR.pulses, RADAR.samples_per_pulse)
    noise = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / np.sqrt(2)
    # The last samples hold only part of the pulse, so they are left out.
    clean = range_doppler(noise, RADAR)[0][:, :-60]
    assert np.mean(np.abs(clean) ** 2) == pytest.approx(1, abs=0.03)


def test_finds_target_next_to_jammer():
    echoes, listening = simulate(RADAR, TARGET, -35, 40)
    found = find_target(echoes, RADAR, covariance(listening), np.arange(-60, 61))
    assert found.range_m == pytest.approx(12_000, abs=30)
    assert found.speed_m_s == pytest.approx(40, abs=2)
    assert found.angle_deg == pytest.approx(20, abs=1)


def test_conventional_search_is_fooled_by_the_jammer():
    echoes, _ = simulate(RADAR, TARGET, -35, 40)
    found = find_target(echoes, RADAR, np.eye(16), np.arange(-60, 61), loading=0)
    assert abs(found.angle_deg - 20) > 5


def test_echo_beyond_maximum_range_is_rejected():
    with pytest.raises(ValueError):
        simulate(RADAR, Target(40_000, 0, 0, 0), -35, 40)
