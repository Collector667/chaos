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

# Сначала читаем все файлы, чтобы задать общий диапазон по y.
data = {}
vmax = 0.0

for method in METHODS:
    df = pd.read_csv(CSV_DIR / f"volume_a_{method}.csv",
                     na_values=["nan", "NaN", ""])
    df.loc[df["diverged"] == 1, "vol"] = np.nan
    data[method] = df

    finite = df["vol"].to_numpy(dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size:
        vmax = max(vmax, float(finite.max()))

    print(f"{method}: {len(df)} строк, V = {np.nanmin(finite):.4f}..{np.nanmax(finite):.4f}, "
          f"расхождений: {int((df['diverged'] == 1).sum())}")

ylim_max = vmax * 1.05 if vmax > 0 else 1.0

for method in METHODS:
    df = data[method]
    a = df["p1"].to_numpy(dtype=float)
    v = df["vol"].to_numpy(dtype=float)
    div = (df["diverged"] == 1).to_numpy()

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(a[~div], v[~div], color=COLORS[method], lw=1.4)

    if div.any():
        ax.plot(a[div], np.full(int(div.sum()), ylim_max * 0.02), "x",
                color="crimson", ms=7, label="расхождение")
        ax.legend(frameon=False)

    ax.set_xlabel("a (coefs[0])")
    ax.set_ylabel("Фазовый объём V")
    ax.set_title(f"Фазовый объём V(a), {method}")
    ax.set_xlim(a.min(), a.max())
    ax.set_ylim(0.0, ylim_max)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    out = SAVE_DIR / f"volume_a_{method}.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f"  -> {out}")
