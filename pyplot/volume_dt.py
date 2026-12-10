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

# Читаем все файлы, чтобы задать общий диапазон по y.
data = {}
vmin = np.inf
vmax = -np.inf

for method in METHODS:
    df = pd.read_csv(CSV_DIR / f"volume_dt_{method}.csv",
                     na_values=["nan", "NaN", ""])
    df.loc[df["diverged"] == 1, "vol"] = np.nan
    data[method] = df

    finite = df["vol"].to_numpy(dtype=float)
    finite = finite[np.isfinite(finite)]
    if finite.size:
        vmin = min(vmin, float(finite.min()))
        vmax = max(vmax, float(finite.max()))

    print(f"{method}: {len(df)} строк, V = {np.nanmin(finite):.4f}..{np.nanmax(finite):.4f}, "
          f"расхождений: {int((df['diverged'] == 1).sum())}")

y_lo = 0.0
y_hi = vmax * 1.05 if vmax > 0 else 1.0

# ---- отдельный график на каждый метод ----
for method in METHODS:
    df = data[method]
    dt = df["dt"].to_numpy(dtype=float)
    v = df["vol"].to_numpy(dtype=float)
    div = (df["diverged"] == 1).to_numpy()

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(dt[~div], v[~div], color=COLORS[method], lw=1.4)

    if div.any():
        ax.plot(dt[div], np.full(int(div.sum()), y_hi * 0.02), "x",
                color="crimson", ms=7, label="расхождение")
        ax.legend(frameon=False)

    ax.set_xlabel("Шаг интегрирования dt")
    ax.set_ylabel("Фазовый объём V")
    ax.set_title(f"Фазовый объём V(dt), {method}")
    ax.set_xlim(dt.min(), dt.max())
    ax.set_ylim(y_lo, y_hi)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    out = SAVE_DIR / f"volume_dt_{method}.png"
    fig.savefig(out, dpi=160)
    plt.close(fig)
    print(f"  -> {out}")

# ---- общий график для сравнения методов ----
fig, ax = plt.subplots(figsize=(10, 6))

for method in METHODS:
    df = data[method]
    dt = df["dt"].to_numpy(dtype=float)
    v = df["vol"].to_numpy(dtype=float)
    div = (df["diverged"] == 1).to_numpy()

    ax.plot(dt[~div], v[~div], color=COLORS[method], ls=STYLES[method],
            lw=1.4 if method == "rk4" else 1.2, label=method)

    if div.any():
        ax.plot(dt[div], np.full(int(div.sum()), y_hi * 0.02), "x",
                color=COLORS[method], ms=7)

ax.set_xlabel("Шаг интегрирования dt")
ax.set_ylabel("Фазовый объём V")
ax.set_title("Фазовый объём V(dt): сравнение методов")
ax.set_xlim(0.0, 1.0)
ax.set_ylim(y_lo, y_hi)
ax.grid(alpha=0.3)
ax.legend(frameon=False)

fig.tight_layout()
out = SAVE_DIR / "volume_dt.png"
fig.savefig(out, dpi=160)
plt.close(fig)
print(f"  -> {out}")
