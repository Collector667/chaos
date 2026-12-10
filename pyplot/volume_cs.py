from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab4"
SAVE_DIR = BASE_DIR / "data" / "lab4"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(CSV_DIR / "volume_cs_CD.csv", na_values=["nan", "NaN", ""])
df.loc[df["diverged"] == 1, "vol"] = np.nan

cs = df["cs"].to_numpy(dtype=float)
v = df["vol"].to_numpy(dtype=float)
div = (df["diverged"] == 1).to_numpy()

finite = v[np.isfinite(v)]
print(f"CD: {len(df)} строк, V = {finite.min():.4f}..{finite.max():.4f}, "
      f"расхождений: {int(div.sum())}")

vmin, vmax = float(finite.min()), float(finite.max())
pad = 0.08 * (vmax - vmin) if vmax > vmin else 0.01

fig, ax = plt.subplots(figsize=(10, 6))

ax.plot(cs[~div], v[~div], color="tab:blue", lw=1.6, label="CD")

if div.any():
    ax.plot(cs[div], np.full(int(div.sum()), vmin - pad * 0.6), "x",
            color="crimson", ms=7, label="расхождение")
    ax.legend(frameon=False)

# Симметричная палиндромная схема.
ax.axvline(0.5, color="gray", ls="--", lw=0.9)
ax.annotate("cs = 0.5\nсимметричная схема", xy=(0.5, vmax),
            xytext=(6, -4), textcoords="offset points",
            va="top", ha="left", fontsize=9, color="0.35")

ax.set_xlabel("Коэффициент симметрии cs")
ax.set_ylabel("Фазовый объём V")
ax.set_title("Фазовый объём V(cs), метод CD")
ax.set_xlim(cs.min(), cs.max())
ax.set_ylim(vmin - pad, vmax + pad)
ax.grid(alpha=0.3)

fig.tight_layout()
out = SAVE_DIR / "volume_cs_CD.png"
fig.savefig(out, dpi=160)
plt.close(fig)
print(f"  -> {out}")
