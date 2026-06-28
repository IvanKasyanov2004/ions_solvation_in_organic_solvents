#!/usr/bin/env python3
"""
Анализ Li–F расстояний по траектории CP2K AIMD.

Для каждой системы system_<i>/ (где есть 171_complex-pos-1.xyz):
  - находит единственный Li и все F (по кадру 0, порядок атомов в MD фиксирован);
  - для каждого F фиксирует «ближайшего соседа» = ближайший ТЯЖЁЛЫЙ атом (всё кроме
    H; Li тоже исключён) в кадре 0 — обычно это C, у S–F групп это S;
  - считает d(Li–F) и d(F–ближайший сосед) для КАЖДОГО F на каждом шаге траектории;
  - строит фигуру из двух панелей с общей осью t: сверху d(Li–F) (+ пунктирная
    огибающая минимума, звезда и подпись глобального минимума), снизу d(F–сосед);
    на нижней панели чёрным пунктиром выделена кривая F, ближайшего к Li в данный
    момент; вертикальная пунктирная линия на t* проходит через обе панели; цвет
    каждого F согласован между панелями;
  - сохраняет таблицу расстояний в CSV (Li–F и F–ближайший сосед).

Всё (PNG + CSV) складывается в папку Li-F_analysis/, плюс сводная таблица
summary_minLiF.csv с минимальным Li–F по каждой системе.

Заголовок графика: system_<i> | N_atoms | размер бокса (Å).
Запуск:  python3 analyze_lif.py
"""

import csv
import math
import os
import re
import shutil

import matplotlib
matplotlib.use("Agg")  # без дисплея, только файлы
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "Li-F_analysis")
POS_NAME = "171_complex-pos-1.xyz"
SCRIPT_NAME = "script"

TIME_RE = re.compile(r"time\s*=\s*([-+\d.Ee]+)")


def list_systems(prefix="system"):
    """Папки <prefix>_<i> или <prefix>_<i>_<run> с траекторией, по (idx, run)."""
    items = []
    for name in os.listdir(HERE):
        m = re.fullmatch(rf"{prefix}_(\d+)(?:_(\d+))?", name)
        if m and os.path.isfile(os.path.join(HERE, name, POS_NAME)):
            run = int(m.group(2)) if m.group(2) else 0
            items.append((int(m.group(1)), run, name))
    return [name for _, _, name in sorted(items)]


def read_box(folder):
    """Сторона кубической ячейки из строки '      A <val> 0.00 0.00' в script."""
    path = os.path.join(folder, SCRIPT_NAME)
    if not os.path.isfile(path):
        return None
    for line in open(path):
        m = re.match(r"\s*A\s+([-+\d.Ee]+)\s", line)
        if m:
            return float(m.group(1))
    return None


def parse_trajectory(path):
    """
    Возвращает:
      elements : list[str]          — символы атомов (из кадра 0),
      times    : np.array[n_frames] — время, фс,
      coords   : np.array[n_frames, n_atoms, 3].
    """
    times, frames, elements = [], [], None
    with open(path) as f:
        lines = f.readlines()
    i, N = 0, len(lines)
    while i < N:
        if not lines[i].strip():
            i += 1
            continue
        nat = int(lines[i].split()[0])
        comment = lines[i + 1]
        m = TIME_RE.search(comment)
        times.append(float(m.group(1)) if m else float(len(times)))
        els, xyz = [], []
        for k in range(nat):
            parts = lines[i + 2 + k].split()
            els.append(parts[0])
            xyz.append((float(parts[1]), float(parts[2]), float(parts[3])))
        if elements is None:
            elements = els
        frames.append(xyz)
        i += 2 + nat
    return elements, np.array(times), np.array(frames)


def analyze_system(folder_name, prefix="system"):
    folder = os.path.join(HERE, folder_name)
    idx = int(folder_name.split("_")[1])
    label = folder_name          # имя для вывода: system_<i> или complex_<i>_<run>
    elements, times, coords = parse_trajectory(os.path.join(folder, POS_NAME))
    n_atoms = len(elements)
    box = read_box(folder)

    li_ids = [j for j, e in enumerate(elements) if e == "Li"]
    f_ids = [j for j, e in enumerate(elements) if e == "F"]
    if len(li_ids) != 1:
        raise SystemExit(f"{folder_name}: ожидался 1 Li, найдено {len(li_ids)}")
    li = li_ids[0]

    # d(Li–F_k) по всем кадрам: форма [n_frames, n_F]
    li_pos = coords[:, li, :]                      # [n_frames, 3]
    f_pos = coords[:, f_ids, :]                    # [n_frames, n_F, 3]
    d = np.linalg.norm(f_pos - li_pos[:, None, :], axis=2)

    # партнёр каждого F = ближайший ТЯЖЁЛЫЙ атом (всё кроме H; Li тоже исключаем —
    # он субъект верхней панели) в КАДРЕ 0; фиксируем на всю траекторию.
    xyz0 = coords[0]
    partners = []
    for fj in f_ids:
        cand = [(np.linalg.norm(xyz0[j] - xyz0[fj]), j)
                for j, e in enumerate(elements) if j != fj and e not in ("H", "Li")]
        partners.append(min(cand)[1])
    plabels = [f"{elements[p]}{p + 1}" for p in partners]  # напр. 'C7', 'S3'
    dX = np.linalg.norm(coords[:, f_ids, :] - coords[:, partners, :], axis=2)

    # глобальный минимум d(Li–F) по всем F и кадрам
    fr_min, k_min = np.unravel_index(np.argmin(d), d.shape)
    dmin = d[fr_min, k_min]
    t_min = times[fr_min]
    fmin_atom = f_ids[k_min] + 1  # 1-based номер атома в файле
    # начальное (t=0) расстояние ТОГО ЖЕ F, что достигает минимума, и его изменение
    d_init = d[0, k_min]
    delta = d_init - dmin         # на сколько сократилось Li–F (>0 = подошёл ближе)

    # максимум «чёрной пунктирной» кривой нижней панели: длина связи F с атомом
    # молекулы для F, ближайшего к Li в каждый момент → максимальное удаление этого
    # F от своего атома за траекторию (большое значение = связь порвалась).
    k_closest = np.argmin(d, axis=1)
    max_FX = float(dX[np.arange(len(times)), k_closest].max())
    # начальное (t=0) значение той же «чёрной пунктирной» кривой и её удлинение:
    # на сколько связь F–атом-молекулы вытянулась относительно старта (= max − init).
    init_FX = float(dX[0, k_closest[0]])
    elong_FX = max_FX - init_FX

    _plot(label, n_atoms, box, times, d, dX, f_ids, plabels,
          (t_min, dmin, fmin_atom))
    _save_csv(label, times, d, dX, f_ids, plabels)
    # копия траектории в папку анализа под именем <label>.xyz
    shutil.copy(os.path.join(folder, POS_NAME),
                os.path.join(OUT, f"{label}.xyz"))

    return {
        "system": folder_name, "idx": idx, "n_atoms": n_atoms,
        "box": box, "n_F": len(f_ids), "d_init": d_init, "min_LiF": dmin,
        "delta": delta, "max_FX": max_FX,
        "init_FX": init_FX, "elong_FX": elong_FX,
        "t_min_fs": t_min, "closest_F_atom": fmin_atom,
    }


def _plot(label, n_atoms, box, times, d, dX, f_ids, plabels, gmin):
    t_min, dmin, fmin_atom = gmin
    ncol = 1 if len(f_ids) <= 6 else 2
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 8.5), sharex=True)

    # --- верхняя панель: d(Li–F) по всем F ---
    for k, j in enumerate(f_ids):
        ax1.plot(times, d[:, k], lw=1.2, label=f"F{j + 1}")
    # огибающая минимума: ближайший F в каждый момент — толстая чёрная пунктирная линия
    ax1.plot(times, d.min(axis=1), color="black", lw=2.2, ls="--", zorder=4,
             label="min по всем F")
    # отметка глобального минимума
    ax1.scatter([t_min], [dmin], s=90, marker="*", color="black", zorder=6)
    ax1.annotate(f"min {dmin:.2f} Å\n$t^*$ = {t_min:.0f} фс, F{fmin_atom}",
                 xy=(t_min, dmin), xytext=(8, 10),
                 textcoords="offset points", fontsize=9, ha="left", va="bottom",
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.6", alpha=0.9))
    box_str = f"{box:.2f} Å" if box is not None else "?"
    ax1.set_title(f"{label}   |   N_atoms = {n_atoms}   |   box = {box_str}")
    ax1.set_ylabel("d(Li–F), Å")
    ax1.grid(True, alpha=0.3)
    ax1.legend(title="атом F", fontsize=8, ncol=ncol)

    # --- нижняя панель: d(F–ближайший тяжёлый атом), партнёр зафиксирован по кадру 0 ---
    for k, j in enumerate(f_ids):
        ax2.plot(times, dX[:, k], lw=1.2, label=f"F{j + 1}–{plabels[k]}")
    # выделить кривую того F, который БЛИЖАЙШИЙ к Li на данном шаге (= минимум верхней
    # панели): следим именно за ним. Толстый чёрный пунктир — такой же, как линия
    # минимума сверху, чтобы он был хорошо виден на фоне остальных кривых.
    k_closest = np.argmin(d, axis=1)
    dX_closest = dX[np.arange(len(times)), k_closest]
    ax2.plot(times, dX_closest, color="black", lw=2.2, ls="--", zorder=5,
             label="ближайший к Li F")
    ax2.set_ylabel("длина связи F с атомом молекулы, Å")
    ax2.set_xlabel("t, фс")
    ax2.grid(True, alpha=0.3)
    ax2.legend(title="длина связи F с атомом молекулы", fontsize=8, ncol=ncol)

    # --- вертикальная линия t* через обе панели (пунктир, тоньше линии минимума) ---
    for ax in (ax1, ax2):
        ax.axvline(t_min, color="black", lw=1.0, ls="--", zorder=3)

    fig.tight_layout()
    out = os.path.join(OUT, f"{label}_LiF.png")
    fig.savefig(out, dpi=140)
    plt.close(fig)


def _save_csv(label, times, d, dX, f_ids, plabels):
    out = os.path.join(OUT, f"{label}_LiF.csv")
    headers = (["time_fs"]
               + [f"d_Li_F{j + 1}" for j in f_ids]
               + ["d_min"]
               + [f"d_F{j + 1}_{plabels[k]}" for k, j in enumerate(f_ids)])
    nF = len(f_ids)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(headers)
        for r in range(len(times)):
            row = [f"{times[r]:.3f}"]
            row += [f"{d[r, k]:.4f}" for k in range(nF)]
            row.append(f"{d[r].min():.4f}")
            row += [f"{dX[r, k]:.4f}" for k in range(nF)]
            w.writerow(row)


def main(prefix="system", summary_name="summary_minLiF.csv", folders=None):
    os.makedirs(OUT, exist_ok=True)
    systems = folders if folders is not None else list_systems(prefix)
    if not systems:
        raise SystemExit(f"Не найдено ни одной {prefix}_<i>/ с траекторией.")
    rows = []
    for name in systems:
        info = analyze_system(name, prefix=prefix)
        rows.append(info)
        print(f"{name}: N={info['n_atoms']} box={info['box']:.2f} "
              f"n_F={info['n_F']}  Li–F: init {info['d_init']:.2f} -> min "
              f"{info['min_LiF']:.2f} Å (Δ {info['delta']:.2f}) "
              f"@ {info['t_min_fs']:.0f} фс (F{info['closest_F_atom']})")

    # сводная таблица по всем системам
    sm = os.path.join(OUT, summary_name)
    with open(sm, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "n_atoms", "box_A", "n_F",
                    "d_init_LiF_A", "min_LiF_A", "delta_LiF_A", "max_bond_closestF_A",
                    "elong_bond_closestF_A", "t_min_fs", "closest_F_atom"])
        for r in rows:
            w.writerow([r["system"], r["n_atoms"], f"{r['box']:.2f}", r["n_F"],
                        f"{r['d_init']:.3f}", f"{r['min_LiF']:.3f}", f"{r['delta']:.3f}",
                        f"{r['max_FX']:.3f}", f"{r['elong_FX']:.3f}",
                        f"{r['t_min_fs']:.1f}", r["closest_F_atom"]])
    print(f"\nГотово: {len(rows)} систем. Графики и таблицы в {OUT}/")


if __name__ == "__main__":
    main()
