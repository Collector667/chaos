from pathlib import Path

import copy
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab4"
SAVE_DIR = BASE_DIR / "data" / "lab4"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

METHODS = ["midPoint", "rk4", "CD"]

# Сечение: (подпись, фиксированная координата, ось x, ось y).
PLANES = {
    "xy": ("z0 = 0", "x0", "y0"),
    "xz": ("y0 = 0", "x0", "z0"),
    "yz": ("x0 = 0", "y0", "z0"),
}

CMAP = ListedColormap(["tab:blue", "0.92"])
LEGEND = [
    Patch(facecolor="tab:blue", label="бассейн аттрактора"),
    Patch(facecolor="0.92", edgecolor="0.6", label="бассейн бесконечности"),
]


def save_fig(fig, out):
    # На Windows перезапись существующего PNG иногда падает с Errno 22.
    if out.exists():
        out.unlink()
    fig.savefig(out, dpi=160)
    plt.close(fig)


def parse_name(path):
    # basin_<method>_<plane>_dt_<dt>.csv
    parts = path.stem.split("_")
    return parts[1], parts[2], float(parts[4])


files = sorted(CSV_DIR.glob("basin_*_dt_0.010.csv"))
if not files:
    print("нет файлов basin_<method>_<plane>_dt_<dt>.csv")

for path in files:
    method, plane, dt = parse_name(path)
    if plane not in PLANES:
        print(f"{path.name}: неизвестное сечение, пропуск")
        continue

    fixed, xlabel, ylabel = PLANES[plane]

    df = pd.read_csv(path)
    df["umax"] = np.where(df["class"] == 0, (df["nx"] + df["ny"] + df["nz"]), -1)
    grid = df.pivot(index="p2", columns="p1", values="umax").sort_index()
    grid = grid.sort_index(axis=1)

    x = grid.columns.to_numpy(dtype=float)
    y = grid.index.to_numpy(dtype=float)
    z = grid.to_numpy(dtype=float)

    frac = float((z != -1).mean())
    print(f"{method:9} {plane} dt={dt:.3f}: {len(df)} точек, "
          f"бассейн аттрактора {100 * frac:.2f}%")

    cmap = copy.copy(plt.get_cmap("tab10"))
    cmap.set_under("black")

    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    im = ax.imshow(z, origin="lower", cmap=cmap, vmin=0, vmax=z.max(),
              extent=[x.min(), x.max(), y.min(), y.max()],
              interpolation="nearest", aspect="equal")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("umax")
    ax.set_xlabel(f"{xlabel}, фикс. {fixed}")
    ax.set_ylabel(ylabel)
    ax.set_title(f"Бассейн притяжения, {method}, dt = {dt:.3f}\n"
                 f"сечение ({xlabel}, {ylabel}), {fixed}")

    fig.tight_layout()
    out = SAVE_DIR / f"basin_{method}_{plane}_dt_{dt:.3f}.png"
    save_fig(fig, out)
    print(f"  -> {out}")
