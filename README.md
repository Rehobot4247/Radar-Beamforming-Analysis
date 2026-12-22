# Radar Beamforming

A strong jammer can hide a weak target from a radar. This Python project shows how an array of 16 antennas can almost ignore the jammer's direction, and still find the target's distance, speed and angle.

![Beam patterns, and range-speed maps with and without adaptation](docs/find_target.png)

## Example

An invented 3 GHz radar looks for a target at 12 km, 40 m/s and 20°. The echo is 25 dB **below** the noise at each antenna. A jammer at -35° is 40 dB (10,000 times) **above** it.

| Result | Conventional beam | Adaptive beam |
|---|---|---|
| Beam strength towards the jammer | -25.4 dB | -80.9 dB |
| Target against jammer and noise, before pulse processing | -39.6 dB | -13.0 dB |
| Correct target found in 50 random trials | 0 | 50 |

The adaptive result is the best that theory allows for 16 antennas: they add 12 dB to the -25 dB echo.

## How it works

1. **Listen first.** Before transmitting, the radar records only jammer and noise, and learns how they arrive at the antennas.
2. **Shape the beam.** The adaptive (MVDR) weights keep full strength towards the target and minimise everything else.
3. **Combine 64 pulses.** Matched filtering gives distance, and the change from pulse to pulse gives speed.
4. **Search.** The program checks every distance, speed and angle, and reports the strongest echo.

## Run it

```bash
pip install -e ".[dev]"
python examples/find_target.py
pytest
```

The example takes about half a minute, because it repeats the search 50 times.

## Use it

```python
import numpy as np
from radarbf import Radar, Target, covariance, find_target, simulate

radar = Radar(frequency_hz=3e9, elements=16, bandwidth_hz=4e6, pulse_s=10e-6,
              sample_rate_hz=5e6, pulse_rate_hz=5000, pulses=64)
target = Target(range_m=12_000, speed_m_s=40, angle_deg=20, snr_db=-25)

echoes, listening = simulate(radar, target, jammer_deg=-35, jammer_jnr_db=40)
print(find_target(echoes, radar, covariance(listening), np.arange(-60, 61)))
```

## How it is checked

The tests compare the code with known theory: the -13.26 dB sidelobe of a uniform array, the gain of 16 antennas in noise, and the best possible signal-to-interference ratio. They also check that the full search finds the target, and that the conventional search does not.

## Limits

- All signals are simulated. No real radar data is used.
- One target, one jammer, and identical antennas that do not affect each other.
- No ground or weather echoes, and the target does not change distance during the 64 pulses.
- The jammer is present while the radar listens. One that starts later would not be blocked.

## Author

Rehobot Bekele Buruso, PhD · [LinkedIn](https://www.linkedin.com/in/bekeleburuso327)
