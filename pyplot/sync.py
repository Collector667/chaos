"""Графики синхронизации для лабораторной работы №5.

Файлы:
  * csv/lab5/sync_pc_<method>_<tag>.csv — Пекopa–Кэрролл;
  * csv/lab5/sync_bi_<method>_<tag>.csv — двунаправленная синхронизация.
Для каждого прогона строятся:
  * <mode>_<method>_<tag>_traj.png — траектории двух систем;
  * <mode>_<method>_<tag>_err.png  — ошибки e_x, e_y, e_z и норма ошибки.

Запуск:
    python pyplot/sync.py          # только сохранить PNG в data/lab5
    python pyplot/sync.py --show   # сохранить PNG и показать графики на экране
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description="Графики синхронизации (лабораторная №5)")
parser.add_argument("--show", action="store_true",
                    help="показать графики на экране, а не только сохранить PNG")
args = parser.parse_args()

BASE_DIR = Path(__file__).resolve().parent.parent
CSV_DIR = BASE_DIR / "csv" / "lab5"
SAVE_DIR = BASE_DIR / "data" / "lab5"
SAVE_DIR.mkdir(parents=True, exist_ok=True)

# Описание сценариев по тегу в имени файла.
SCENARIOS = {
    "x": "связь по x",
    "y": "связь по y",
    "z": "связь по z",
}

# Подписи режимов синхронизации (префикс в имени CSV).
MODES = {
    "pc": "Пекopa–Кэрролл",
    "bi": "Двунаправленная",
}


def save_fig(fig, out):
    # На Windows перезапись существующего PNG иногда падает с Errno 22.
    if out.exists():
        out.unlink()
    fig.savefig(out, dpi=160)
    if not args.show:
        plt.close(fig)


def load_run(path):
    df = pd.read_csv(path, na_values=["nan", "NaN", ""])
    # Строку, на которой зафиксирована расходимость, в графики не берём.
    if "diverged" in df.columns:
        df = df[df["diverged"].fillna(0).astype(int) == 0]
    return df


def plot_trajectories(df, out, title, label_m="ведущая", label_s="ведомая"):
    t = df["time"].to_numpy(dtype=float)

    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(10, 7))
    for ax, c in zip(axes, "xyz"):
        ax.plot(t, df[f"{c}m"], color="C0", label=label_m)
        ax.plot(t, df[f"{c}s"], color="C3", linestyle="--", label=label_s)
        ax.set_ylabel(c)
        ax.grid(True, alpha=0.3)
    axes[0].set_title(title)
    axes[0].legend(loc="upper right")
    axes[-1].set_xlabel("t")
    fig.tight_layout()
    save_fig(fig, out)


def plot_errors(df, out, title):
    t = df["time"].to_numpy(dtype=float)

    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(10, 6))

    for c in "xyz":
        axes[0].plot(t, df[f"e{c}"], label=f"e_{c}")
    axes[0].set_ylabel("ошибка")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper right")

    err = df["err"].to_numpy(dtype=float)
    axes[1].semilogy(t, np.maximum(err, 1e-18), color="C0")
    axes[1].set_ylabel("|e|")
    axes[1].set_xlabel("t")
    axes[1].grid(True, which="both", alpha=0.3)

    axes[0].set_title(title)
    fig.tight_layout()
    save_fig(fig, out)


summary = []
for path in sorted(CSV_DIR.glob("sync_*.csv")):
    if path.name in ("sync_summary.csv", "sync_pc_summary.csv"):
        continue

    parts = path.stem.split("_")  # sync, mode, method, tag...
    if len(parts) < 4:
        continue
    mode = parts[1]
    if mode not in MODES:
        continue
    method = parts[2]
    tag = "_".join(parts[3:])
    if tag not in SCENARIOS:
        print(f"{path.name}: неизвестный сценарий, пропуск")
        continue

    df = load_run(path)
    if df.empty:
        print(f"{path.name}: нет пригодных строк, пропуск")
        continue

    title = f"{MODES[mode]} ({method}): {SCENARIOS[tag]}"
    prefix = f"{mode}_{method}_{tag}"

    label_m, label_s = ("ведущая", "ведомая") if mode == "pc" \
        else ("система 1", "система 2")

    plot_trajectories(df, SAVE_DIR / f"{prefix}_traj.png", title, label_m, label_s)
    plot_errors(df, SAVE_DIR / f"{prefix}_err.png", title)

    summary.append(
        {
            "mode": mode,
            "method": method,
            "run": tag,
            "final_err": float(df["err"].iloc[-1]),
            "min_err": float(df["err"].min()),
            "max_err": float(df["err"].max()),
            "t_end": float(df["time"].iloc[-1]),
        }
    )
    print(f"{path.name}: {len(df)} строк, |e|_final = {summary[-1]['final_err']:.3e}")

if summary:
    out = CSV_DIR / "sync_summary.csv"
    if out.exists():
        out.unlink()
    pd.DataFrame(summary).to_csv(out, index=False)
    print(f"сводка: {out.name}")

if args.show:
    plt.show()
