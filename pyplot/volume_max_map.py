from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab4"
SAVE_DIR = BASE_DIR / "data" / "lab4"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

METHODS = ["midPoint", "rk4", "CD"]

# Читаем все три файла сразу, чтобы задать общую линейную шкалу цвета.
data = {}
vmax = 0.0

for method in METHODS:
    df = pd.read_csv(CSV_DIR / f"volume_a_{method}.csv",
                     na_values=["nan", "NaN", ""])
    df.loc[df["diverged"] == 1, "vol"] = np.nan

    # Строки — номер окна (1..8), столбцы — a.
    pivot = df.pivot(index="window", columns="p1", values="vol").sort_index()
    data[method] = pivot

    finite = pivot.to_numpy(dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size:
        vmax = max(vmax, float(finite.max()))

    print(f"{method}: {len(df)} строк, V = {np.nanmin(finite):.4f}..{np.nanmax(finite):.4f}, "
          f"NaN = {int(np.isnan(pivot.to_numpy(dtype=float)).sum())}")

norm = Normalize(vmin=0.0, vmax=vmax if vmax > 0 else 1.0)
cmap = plt.get_cmap("viridis").copy()
cmap.set_bad("0.75")

for method in METHODS:
    pivot = data[method]
    a_values = pivot.columns.to_numpy(dtype=float)
    windows = pivot.index.to_numpy(dtype=float)
    values = pivot.to_numpy(dtype=float)

    # Для каждого a — номер окна, в котором объём максимален.
    win_of_max = np.full(values.shape[1], np.nan)
    for j in range(values.shape[1]):
        col = values[:, j]
        if np.isfinite(col).any():
            win_of_max[j] = windows[int(np.nanargmax(col))]

    fig, ax = plt.subplots(figsize=(11, 5.2))

    mesh = ax.pcolormesh(
        a_values,
        windows,
        np.ma.masked_invalid(values),
        shading="nearest",
        cmap=cmap,
        norm=norm,
    )

    ax.plot(a_values, win_of_max, "o", ms=3.4, color="crimson",
            mec="white", mew=0.5, zorder=3,
            label="окно с максимальным объёмом")

    ax.set_xlabel("a (coefs[0])")
    ax.set_ylabel("Номер временного окна")
    ax.set_title(f"Фазовый объём V(a, окно), {method}")
    ax.set_yticks(windows)
    ax.set_ylim(windows.min() - 0.5, windows.max() + 0.5)

    ax.legend(frameon=False, loc="upper right", fontsize=9)

    cbar = fig.colorbar(mesh, ax=ax)
    cbar.set_label("Фазовый объём V")

    fig.tight_layout()
    out = SAVE_DIR / f"volume_max_map_{method}.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f"  -> {out}")
