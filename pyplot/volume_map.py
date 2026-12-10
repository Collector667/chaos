from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm, Normalize

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab4"
SAVE_DIR = BASE_DIR / "data" / "lab4"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

METHODS = ["midPoint", "rk4", "CD"]

# Сначала читаем все файлы, чтобы задать общие шкалы цвета.
data = {}
vmin_pos = np.inf
vmax = 0.0

for method in METHODS:
    df = pd.read_csv(CSV_DIR / f"volume_a_{method}.csv",
                     na_values=["nan", "NaN", ""])
    df.loc[df["diverged"] == 1, "vol"] = np.nan

    pivot = df.pivot(index="window", columns="p1", values="vol").sort_index()
    data[method] = pivot

    finite = pivot.to_numpy(dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size:
        vmax = max(vmax, float(finite.max()))
        positive = finite[finite > 0]
        if positive.size:
            vmin_pos = min(vmin_pos, float(positive.min()))

    print(f"{method}: {len(df)} строк, V = {np.nanmin(finite):.4f}..{np.nanmax(finite):.4f}, "
          f"NaN = {int(np.isnan(pivot.to_numpy(dtype=float)).sum())}")

if not np.isfinite(vmin_pos) or vmin_pos <= 0:
    vmin_pos = 1e-6
if vmax <= 0:
    vmax = 1.0

norm_linear = Normalize(vmin=0.0, vmax=vmax)
norm_log = LogNorm(vmin=vmin_pos, vmax=vmax)

cmap = plt.get_cmap("viridis").copy()
cmap.set_bad("0.75")


def plot_map(method, pivot, norm, scale_name, suffix):
    a_values = pivot.columns.to_numpy(dtype=float)
    windows = pivot.index.to_numpy(dtype=float)

    values = pivot.to_numpy(dtype=float)
    if scale_name == "лог":
        values = np.ma.masked_where(~(values > 0), values)

    fig, ax = plt.subplots(figsize=(11, 5.2))

    mesh = ax.pcolormesh(
        a_values,
        windows,
        np.ma.masked_invalid(values),
        shading="nearest",
        cmap=cmap,
        norm=norm,
    )

    ax.set_xlabel("a (coefs[0])")
    ax.set_ylabel("Номер временного окна")
    ax.set_title(f"Фазовый объём V(a, окно), {method}, {scale_name} шкала")
    ax.set_yticks(windows)
    ax.set_ylim(windows.min() - 0.5, windows.max() + 0.5)

    cbar = fig.colorbar(mesh, ax=ax)
    cbar.set_label("Фазовый объём V")

    fig.tight_layout()
    out = SAVE_DIR / f"volume_map_{method}{suffix}.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f"  -> {out}")


for method in METHODS:
    plot_map(method, data[method], norm_linear, "линейная", "")
    plot_map(method, data[method], norm_log, "логарифмическая", "_log")
