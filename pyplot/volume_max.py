from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab4"
SAVE_DIR = BASE_DIR / "data" / "lab4"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

METHODS = ["midPoint", "rk4", "CD"]
COLORS = {"midPoint": "tab:blue", "rk4": "black", "CD": "tab:green"}
STYLES = {"midPoint": "-", "rk4": "--", "CD": "-"}

curves = {}

for method in METHODS:
    df = pd.read_csv(CSV_DIR / f"volume_a_{method}.csv",
                     na_values=["nan", "NaN", ""])
    df.loc[df["diverged"] == 1, "vol"] = np.nan

    vmax = df.groupby("p1", sort=True)["vol"].max()
    curves[method] = vmax

    print(f"{method}: max V = {vmax.max():.4f} при a = {vmax.idxmax():.4f}, "
          f"среднее по a = {vmax.mean():.4f}")

# Сводная таблица V_max(a) для отчёта.
table = pd.DataFrame({m: curves[m] for m in METHODS})
table.index.name = "a"
table.to_csv(SAVE_DIR / "volume_max_a.csv", float_format="%.9f")
print(f"  -> {SAVE_DIR / 'volume_max_a.csv'}")

fig, ax = plt.subplots(figsize=(10, 6))

for method in METHODS:
    ax.plot(curves[method].index, curves[method].to_numpy(),
            color=COLORS[method], ls=STYLES[method],
            lw=1.4 if method == "rk4" else 1.2,
            label=f"{method} (max по окнам)")

ax.set_xlabel("a (coefs[0])")
ax.set_ylabel("Максимальный фазовый объём V")
ax.set_title("Максимальный фазовый объём по окнам")
ax.grid(alpha=0.3)
ax.legend(frameon=False)

fig.tight_layout()
out = SAVE_DIR / "volume_max_a.png"
fig.savefig(out, dpi=160)
plt.close(fig)
print(f"  -> {out}")
