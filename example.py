"""Compare fatigue life from rainflow counting and from Dirlik's method.

All numbers are invented for this example. They describe no real component.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from vibfatigue import (
    Mode,
    SNCurve,
    count_cycles,
    dirlik_damage_rate,
    miner_damage,
    narrow_band_damage_rate,
    spectral_moments,
    stress_psd,
    time_series_from_psd,
)

G = 9.81  # m/s^2
DURATION = 600  # s
FS = 2048  # Hz

freq = np.arange(5, 400.01, 0.05)
base = np.where((freq >= 10) & (freq <= 300), 0.01, 0.0) * G**2
modes = [
    Mode(frequency=42, damping=0.03, stress_factor=2.4e4),
    Mode(frequency=155, damping=0.02, stress_factor=1.35e5),
]
curve = SNCurve.from_point(stress_range=100, cycles=2e6, m=5)

psd = stress_psd(freq, base, modes)
rms = spectral_moments(freq, psd)[0] ** 0.5

lives = []
for seed in range(10):
    t, stress = time_series_from_psd(freq, psd, DURATION, FS, seed=seed)
    ranges, counts = count_cycles(stress)
    lives.append(DURATION / miner_damage(ranges, counts, curve) / 3600)
rainflow_life = DURATION / 3600 / np.mean([DURATION / 3600 / x for x in lives])
dirlik_life = 1 / dirlik_damage_rate(freq, psd, curve) / 3600
narrow_life = 1 / narrow_band_damage_rate(freq, psd, curve) / 3600

print(f"Stress RMS:                 {rms:6.1f} MPa")
print(f"Life, rainflow (10 runs):   {rainflow_life:6.1f} h  "
      f"(single runs {min(lives):.1f} to {max(lives):.1f} h)")
print(f"Life, Dirlik:               {dirlik_life:6.1f} h  "
      f"({100 * (dirlik_life / rainflow_life - 1):+.0f} %)")
print(f"Life, narrow band:          {narrow_life:6.1f} h  "
      f"({100 * (narrow_life / rainflow_life - 1):+.0f} %)")

BLUE, ORANGE, GREY = "#2e4277", "#d9682b", "#6b7280"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left"})
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True)

window = t < 0.5
ax[0].plot(t[window], stress[window], color=BLUE, lw=1)
ax[0].set(title="Synthetic stress signal", xlabel="Time (s)", ylabel="Stress (MPa)")

ax[1].semilogy(freq, np.where(psd > 0, psd, np.nan), color=BLUE)
ax[1].set(title="Stress PSD, two modes", xlabel="Frequency (Hz)",
          ylabel="PSD (MPa²/Hz)", xlim=(0, 310))

names = ["Rainflow", "Dirlik", "Narrow band"]
values = [rainflow_life, dirlik_life, narrow_life]
bars = ax[2].bar(names, values, color=[BLUE, ORANGE, GREY], width=0.6)
ax[2].bar_label(bars, fmt="%.1f h", padding=3)
ax[2].set(title="Fatigue life by method", ylabel="Life (h)",
          ylim=(0, 1.15 * max(values)))

out = Path(__file__).parent / "images" / "comparison.png"
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=130)
