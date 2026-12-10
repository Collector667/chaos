from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab4"
SAVE_DIR = BASE_DIR / "data" / "lab4"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

METHODS = ["midPoint", "rk4", "CD"]
COORDS = ["x", "y", "z"]


def save_fig(fig, out):
    # На Windows перезапись существующего PNG иногда падает с Errno 22.
    if out.exists():
        out.unlink()
    fig.savefig(out, dpi=160)
    plt.close(fig)


for method in METHODS:
    for coord in COORDS:
        path = CSV_DIR / f"continuation_{method}_{coord}.csv"
        if not path.exists():
            print(f"{path.name}: нет файла, пропуск")
            continue

        df = pd.read_csv(path, na_values=["nan", "NaN", ""])
        if (df["diverged"] == 1).any():
            print(f"{method} {coord}: траектория расходится, пропуск")
            continue

        t = df["time"].to_numpy(dtype=float)
        v = df["value"].to_numpy(dtype=float)
        finite = np.isfinite(v)
        t, v = t[finite], v[finite]
        t += 4000;

        pad = 0.08 * (v.max() - v.min()) if v.max() > v.min() else 0.01

        fig, ax = plt.subplots(figsize=(11, 6))
        ax.plot(t, v, "o", ms=1, color="tab:blue")

        ax.set_xlabel("Время t")
        ax.set_ylabel(f"Локальный максимум {coord}")
        ax.set_title(f"Локальные максимумы {coord}(t), {method}, dt = 0.01")
        ax.set_xlim(t.min(), t.max())
        ax.set_ylim(v.min() - pad, v.max() + pad)
        ax.grid(alpha=0.3)

        fig.tight_layout()
        out = SAVE_DIR / f"continuation_{method}_{coord}.png"
        save_fig(fig, out)

        dt = np.diff(t)
        print(f"{method:9} {coord}: {len(t)} максимумов, "
              f"{coord} = {v.min():.4f}..{v.max():.4f}, среднее {v.mean():.4f}, "
              f"средний интервал {dt.mean():.2f}  -> {out.name}")
