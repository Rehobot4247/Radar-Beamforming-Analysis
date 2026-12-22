"""A weak target at 20 degrees, and a jammer 10,000 times stronger than the noise.

Run from the project folder:  python examples/find_target.py
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from radarbf import (Radar, Target, adaptive_weights, conventional_weights, covariance,
                     find_target, output_sinr_db, pattern_db, range_doppler, simulate,
                     steering_vector)

# An invented teaching example, not a real radar.
RADAR = Radar(frequency_hz=3e9, elements=16, bandwidth_hz=4e6, pulse_s=10e-6,
              sample_rate_hz=5e6, pulse_rate_hz=5000, pulses=64)
TARGET = Target(range_m=12_000, speed_m_s=40, angle_deg=20, snr_db=-25)
JAMMER_DEG, JAMMER_DB = -35, 40
TRIALS = 50


def main():
    print(f"Radar limits: {RADAR.max_range_m / 1000:.0f} km, {RADAR.max_speed_m_s:.0f} m/s")
    echoes, listening = simulate(RADAR, TARGET, JAMMER_DEG, JAMMER_DB)
    measured = covariance(listening)
    a = steering_vector(JAMMER_DEG, RADAR.elements)
    true = 10 ** (JAMMER_DB / 10) * a @ a.conj().T + np.eye(RADAR.elements)
    power = 10 ** (TARGET.snr_db / 10)
    beams = {"Conventional": conventional_weights(TARGET.angle_deg, RADAR.elements),
             "Adaptive": adaptive_weights(TARGET.angle_deg, measured)}
    for name, w in beams.items():
        print(f"{name:13s} beam towards jammer {pattern_db(w, JAMMER_DEG)[0]:6.1f} dB, "
              f"target against jammer and noise {output_sinr_db(w, power, TARGET.angle_deg, true):6.1f} dB")

    angles = np.arange(-60, 61)
    hits = {"Conventional": 0, "Adaptive": 0}
    for seed in range(TRIALS):
        e, l = simulate(RADAR, TARGET, JAMMER_DEG, JAMMER_DB, seed=seed)
        for name, r, load in (("Conventional", np.eye(RADAR.elements), 0), ("Adaptive", covariance(l), 1)):
            d = find_target(e, RADAR, r, angles, load)
            hits[name] += (abs(d.range_m - TARGET.range_m) < 60 and abs(d.angle_deg - TARGET.angle_deg) <= 2
                           and abs(d.speed_m_s - TARGET.speed_m_s) < 4)
            if seed == 0 and name == "Adaptive":
                print(f"\nFound: {d.range_m / 1000:.2f} km, {d.speed_m_s:.0f} m/s, {d.angle_deg:.0f} deg, "
                      f"{d.above_noise_db:.0f} dB above the noise")
    print("Correct in", ", ".join(f"{n}: {h} of {TRIALS}" for n, h in hits.items()))

    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(10, 8.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])
    top = fig.add_subplot(grid[0, :])
    fine = np.linspace(-90, 90, 3601)
    for (name, w), color in zip(beams.items(), ("#9a9a9a", "#1f4e79")):
        top.plot(fine, pattern_db(w, fine), color=color, lw=2, label=name)
    top.axvline(JAMMER_DEG, color="#b03a2e", ls="--", lw=1.5)
    top.axvline(TARGET.angle_deg, color="#2e7d4f", ls="--", lw=1.5)
    top.text(JAMMER_DEG - 1.5, 3, "jammer", color="#b03a2e", ha="right")
    top.text(TARGET.angle_deg + 1.5, 3, "target", color="#2e7d4f")
    top.set(ylim=(-80, 9), xlim=(-90, 90), xlabel="Angle (deg)", ylabel="Beam strength (dB)",
            title="The adaptive beam goes nearly deaf in the jammer's direction")
    top.legend(loc="lower right", framealpha=1, edgecolor="none")
    top.grid(alpha=0.25)
    for i, (name, w) in enumerate(beams.items()):
        rd, ranges, speeds = range_doppler(np.tensordot(w.conj(), echoes, axes=1), RADAR)
        level = 20 * np.log10(np.abs(rd) + 1e-12)
        level -= np.median(level)
        ax = fig.add_subplot(grid[1, i])
        im = ax.pcolormesh(ranges / 1000, speeds, level, vmin=0, vmax=22, cmap="viridis",
                           shading="nearest", rasterized=True)
        ax.set(xlabel="Range (km)", ylabel="Speed towards radar (m/s)", title=f"{name} beam",
               xlim=(11, 13), ylim=(0, 80))
        if name == "Adaptive":
            ax.annotate("target", (TARGET.range_m / 1000, TARGET.speed_m_s), xytext=(12.35, 65),
                        color="white", fontsize=12, arrowprops=dict(arrowstyle="->", color="white"))
    fig.colorbar(im, ax=fig.axes[1:], label="Above typical noise (dB)", extend="both")
    out = ROOT / "docs" / "find_target.png"
    fig.savefig(out, dpi=140)
    print(f"Chart saved: {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
