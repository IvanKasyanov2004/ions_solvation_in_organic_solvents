#!/usr/bin/env python3
"""
find_shell.py — определение первой координационной оболочки Li+

Запуск: python3 find_shell.py <run_dir>
Пример: python3 find_shell.py run1/
"""

import sys
import os
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from collections import defaultdict
from scipy.optimize import curve_fit

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import distance_array
except ImportError:
    print("ERROR: pip install MDAnalysis")
    sys.exit(1)

# =====================================
# ПАРАМЕТРЫ
# =====================================

P_MIN      = 0.8   # минимальная доля кадров внутри оболочки
N_CLUSTERS = 5     # число конфигураций для сохранения
AVG_FRAC   = 0.5   # усредняем по последней AVG_FRAC траектории

# =====================================
# АРГУМЕНТЫ И ПУТИ
# =====================================

if len(sys.argv) < 2:
    print("Использование: python3 find_shell.py <run_dir>")
    sys.exit(1)

run_dir = sys.argv[1].rstrip("/")

def rp(f):
    return os.path.join(run_dir, f)

tpr     = rp("test_data_data.tpr")
trr     = rp("test_data_data_centered.trr")
gro_c   = rp("test_data_data_centered.gro")   # центрированный .gro для make_ndx

for f in [tpr, trr, gro_c]:
    if not os.path.isfile(f):
        print(f"ERROR: не найден файл {f}")
        sys.exit(1)

print("=" * 50)
print(f"find_shell.py: {run_dir}")
print("=" * 50)

# =====================================
# ШАГ 1. БЛИЖАЙШИЙ ТИП АТОМА (через MDAnalysis)
# =====================================

print("\n[1] Ищем ближайший тип атома к Li+...")

u     = mda.Universe(tpr, trr)
li    = u.select_atoms("name Li+")
atoms = u.select_atoms("not name Li+")

n_frames    = len(u.trajectory)
start_frame = int(n_frames * (1 - AVG_FRAC))

dist_sum   = defaultdict(float)
dist_count = defaultdict(int)

for ts in u.trajectory[start_frame:]:
    d = distance_array(li.positions, atoms.positions)[0]
    for atom, dist in zip(atoms, d):
        dist_sum[atom.index]   += dist   # Å
        dist_count[atom.index] += 1

avg_dist = []
for atom in atoms:
    r_mean = dist_sum[atom.index] / dist_count[atom.index]
    avg_dist.append((atom.index, atom.name, atom.resname, atom.resid, r_mean))

avg_dist.sort(key=lambda x: x[4])

idx0, name0, res0, resid0, r0 = avg_dist[0]
print(f"  Ближайший атом: name={name0}, <r>={r0/10:.3f} нм")

# предупреждение если несколько типов близко
r_threshold = r0 * 1.15
close_types = sorted(set(n for _, n, _, _, r in avg_dist if r < r_threshold))
if len(close_types) > 1:
    print(f"  ВНИМАНИЕ: несколько близких типов атомов: {close_types}")
# =====================================
# ШАГ 2–3. RDF через gmx rdf (БЕЗ NDX)
# =====================================

print(f"\n[2–3] Считаем RDF Li+–{name0} через gmx rdf (без ndx)...")

rdf_xvg = rp("rdf_Li_closest.xvg")
cn_xvg  = rp("cn_Li_closest.xvg")

# начало усреднения
b_ps = int(start_frame * 5)
print(f"  Усредняем с {b_ps} пс (кадр {start_frame} из {n_frames})")

# ⚠️ КРИТИЧЕСКАЯ ПРОВЕРКА
if name0 == "Li+":
    print("ERROR: ближайший атом оказался Li+ (что невозможно физически)")
    sys.exit(1)

li_index = li.indices[0] + 1

cmd = [
    "gmx", "rdf",
    "-f", trr,
    "-s", tpr,
    "-o", rdf_xvg,
    "-cn", cn_xvg,
    "-bin", "0.001",
    "-b", str(b_ps),
    "-ref", f"atomnr {li_index}",
    "-sel", f'name "{name0}"'
]

result = subprocess.run(cmd, capture_output=True, text=True)

if result.returncode != 0 or not os.path.isfile(rdf_xvg):
    print("  ERROR: gmx rdf failed")
    print(result.stderr)
    sys.exit(1)

print("  gmx rdf успешно выполнен")

# читаем RDF
r_rdf, g_rdf = [], []
with open(rdf_xvg) as f:
    for line in f:
        if line.startswith(("#", "@")):
            continue
        p = line.split()
        if len(p) >= 2:
            r_rdf.append(float(p[0]))
            g_rdf.append(float(p[1]))

r_rdf = np.array(r_rdf)
g_rdf = np.array(g_rdf)

# ⚠️ ДОПОЛНИТЕЛЬНАЯ ПРОВЕРКА
if np.all(g_rdf == 0):
    print("ERROR: RDF полностью нулевой — проверь траекторию или селекторы")
    print("stdout:\n", result.stdout[-500:])
    print("stderr:\n", result.stderr[-500:])
    sys.exit(1)

print(f"  RDF готов, {len(r_rdf)} точек")

# =====================================
# ШАГ 4. ОПРЕДЕЛЯЕМ ПИКИ И r_cut (БЕЗ СГЛАЖИВАНИЯ)
# =====================================

print("\n[4] Определяем пики RDF и радиус отсечки...")

# --- первый пик: глобальный максимум в диапазоне 0.1..0.7 нм ---
mask_p1 = (r_rdf > 0.1) & (r_rdf < 0.7)

if not np.any(mask_p1):
    print("  ERROR: нет данных в диапазоне 0.1–0.7 нм")
    sys.exit(1)

indices_p1 = np.where(mask_p1)[0]
i_max = indices_p1[np.argmax(g_rdf[mask_p1])]

r_peak1 = r_rdf[i_max]
g_peak1 = g_rdf[i_max]

print(f"  Первый пик:  r={r_peak1:.4f} нм, g={g_peak1:.2f}")

# --- второй пик: первый локальный максимум после 0.3 нм ---
i_start = np.searchsorted(r_rdf, 0.3)

i_peak2 = None

for i in range(i_start + 1, len(g_rdf) - 1):
    if g_rdf[i] > g_rdf[i - 1] and g_rdf[i] > g_rdf[i + 1]:
        i_peak2 = i
        break

# --- обработка случая без второго пика ---
if i_peak2 is None:
    print("  WARNING: второй пик не найден → используем r_cut = 0.3 нм")
    r_peak2 = None
    g_peak2 = None
    r_cut = 0.3
else:
    r_peak2 = r_rdf[i_peak2]
    g_peak2 = g_rdf[i_peak2]

    print(f"  Второй пик: r={r_peak2:.4f} нм, g={g_peak2:.2f}")

    # --- радиус отсечки ---
    r_cut = (r_peak1 + r_peak2) / 2.0
    print(f"  r_cut = ({r_peak1:.4f} + {r_peak2:.4f}) / 2 = {r_cut:.4f} нм")

# =====================================
# ШАГ 5. ГРАФИК
# =====================================

print("\n[5] Сохраняем график...")

plt.figure(figsize=(8, 5))

# RDF
plt.plot(r_rdf, g_rdf, color="steelblue", lw=1.5,
         label=f"RDF Li–{name0}")

# первый пик
plt.axvline(r_peak1, color="tomato", ls="--", lw=1.5,
            label=f"1-й пик: r={r_peak1:.3f} нм")
plt.plot(r_peak1, g_peak1, "o", color="tomato", ms=8, zorder=5)

# второй пик (если есть)
if r_peak2 is not None:
    plt.axvline(r_peak2, color="seagreen", ls="--", lw=1.5,
                label=f"2-й пик: r={r_peak2:.3f} нм")
    plt.plot(r_peak2, g_peak2, "o", color="seagreen", ms=8, zorder=5)
else:
    plt.text(0.6, max(g_rdf)*0.9,
             "2-й пик не найден",
             fontsize=10, color="gray")

# радиус отсечки
plt.axvline(r_cut, color="black", ls="-", lw=2,
            label=f"r_cut = {r_cut:.3f} нм")

# оформление
plt.xlabel("r (нм)", fontsize=12)
plt.ylabel("g(r)", fontsize=12)
plt.title(f"RDF Li–{name0}  ({run_dir})", fontsize=12)

plt.legend(fontsize=10)
plt.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(rp("rdf.png"), dpi=200)
plt.close()

print(f"  График сохранён: {rp('rdf.png')}")

# =====================================
# ШАГ 6. СТАБИЛЬНЫЕ МОЛЕКУЛЫ
# =====================================

print(f"\n[6] Стабильные молекулы (r_cut={r_cut:.3f} нм, p_min={P_MIN})...")

r_cut_A    = r_cut * 10   # нм → Å
all_atoms = u.select_atoms("not name Li+")
inside_cnt = defaultdict(int)

for ts in u.trajectory:
    d = distance_array(li.positions, all_atoms.positions)[0]

    # для каждого resid проверяем, есть ли ХОТЯ БЫ один атом внутри r_cut
    resid_has_inside = {}

    for atom, dist in zip(all_atoms, d):
        if dist < r_cut_A:
            resid_has_inside[atom.resid] = True

    # увеличиваем счётчик ТОЛЬКО один раз на кадр для каждой молекулы
    for resid in resid_has_inside:
        inside_cnt[resid] += 1

stable_resids = sorted([
    resid for resid, cnt in inside_cnt.items()
    if cnt / n_frames >= P_MIN
])

n_shell = len(stable_resids)
print(f"  Молекул в оболочке: {n_shell}")
print(f"  resid: {stable_resids}")

if n_shell == 0:
    print("  ERROR: оболочка пустая! Посмотри на rdf.png и проверь r_cut.")
    # сохраняем частичный лог чтобы было видно что пошло не так
    with open(rp("shell_info.log"), "w") as f:
        f.write(f"closest_atom_name     {name0}\n")
        f.write(f"rdf_peak1_nm          {r_peak1:.4f}\n")
        if r_peak2 is not None:
            f.write(f"rdf_peak2_nm          {r_peak2:.4f}\n")
        else:
            f.write(f"rdf_peak2_nm          None\n")
        f.write(f"r_cut_nm              {r_cut:.4f}\n")
        #f.write(f"fit_ok                {fit_ok}\n")
        f.write(f"n_shell_molecules     0\n")
        f.write(f"ERROR                 empty_shell\n")
    sys.exit(1)

# =====================================
# ШАГ 7. СОХРАНЯЕМ КОНФИГУРАЦИИ КОМПЛЕКСА
# =====================================

print(f"\n[7] Сохраняем {N_CLUSTERS} конфигураций...")

sel_str       = "name Li+ or (resid " + " ".join(map(str, stable_resids)) + ")"
cluster_atoms = u.select_atoms(sel_str)
frame_indices = np.linspace(start_frame, n_frames - 1, N_CLUSTERS, dtype=int)

for i, fi in enumerate(frame_indices):
    u.trajectory[fi]
    out = rp(f"cluster_{i}.gro")
    cluster_atoms.write(out)
    print(f"  cluster_{i}.gro  (кадр {fi})")

# =====================================
# ШАГ 8. F-АНАЛИЗ (НОВОЕ)
# =====================================
# Считаем RDF Li+–F только для F-атомов молекул из stable_resids
# (т.е. для тех молекул, что уже сидят в первой координационной сфере).
# Это даёт информацию о геометрии F относительно Li+ для DFT-расчёта
# отрыва атома фтора (формирование LiF-плёнки SEI).
#
# Если в молекуле нет F вообще — все F-поля записываются как None/0.
# =====================================

print("\n[8] F-анализ для молекул оболочки...")

# собираем имена настоящих F-атомов в системе.
# В LigParGen-нотации F-атомы называются "F" + 2 hex-символа (F00, F0A, F06, ...),
# поэтому вторая буква имени — цифра или заглавная буква, но НЕ строчная.
# Это отсекает Fe (железо), Fr (франций), Fl и подобные двухбуквенные элементы.
f_names = sorted({
    a.name for a in u.atoms
    if a.name.startswith("F")
    and (len(a.name) == 1 or not a.name[1].islower())
})

if not f_names:
    f_atoms = u.atoms[[]]   # пустая AtomGroup
else:
    sel_str_F = (
        "(name " + " ".join(f_names) + ") and (resid "
        + " ".join(map(str, stable_resids)) + ")"
    )
    f_atoms = u.select_atoms(sel_str_F)

n_F_atoms_in_shell_residues = len(f_atoms)

# инициализируем F-поля (на случай если F нет / RDF не получится)
F_rdf_peak1_nm        = None
min_Li_F_distance_nm  = None

if n_F_atoms_in_shell_residues == 0:
    print("  В молекулах оболочки нет F-атомов — пропускаем F-анализ")
else:
    print(f"  F-атомов в молекулах оболочки: {n_F_atoms_in_shell_residues}")
    print(f"  имена/resid: " + ", ".join(
        f"{a.name}({a.resid})" for a in f_atoms
    ))

    # ---------- 1) пишем index-файл с группой F_in_shell ----------
    ndx_path = rp("shell_F.ndx")
    f_indices_1based = sorted(int(i) + 1 for i in f_atoms.indices)
    with open(ndx_path, "w") as f:
        f.write("[ F_in_shell ]\n")
        # gmx предпочитает по 15 индексов в строке
        for i in range(0, len(f_indices_1based), 15):
            chunk = f_indices_1based[i:i + 15]
            f.write(" ".join(f"{x:5d}" for x in chunk) + "\n")

    # ---------- 2) минимальное расстояние Li+ до ближайшего F ----------
    # усредняем по последним AVG_FRAC траектории
    min_dists_per_frame = []
    for ts in u.trajectory[start_frame:]:
        d = distance_array(li.positions, f_atoms.positions)[0]  # Å
        if len(d) > 0:
            min_dists_per_frame.append(d.min())
    if min_dists_per_frame:
        min_Li_F_distance_nm = float(np.mean(min_dists_per_frame)) / 10.0
        print(f"  min Li-F (среднее по последней половине): "
              f"{min_Li_F_distance_nm:.4f} нм")

    # ---------- 3) RDF через gmx rdf, селектор — наша группа F_in_shell ----------
    rdf_F_xvg = rp("rdf_Li_F.xvg")
    cn_F_xvg  = rp("cn_Li_F.xvg")

    cmd_F = [
        "gmx", "rdf",
        "-f", trr,
        "-s", tpr,
        "-n", ndx_path,
        "-o", rdf_F_xvg,
        "-cn", cn_F_xvg,
        "-bin", "0.001",
        "-b", str(b_ps),
        "-ref", f"atomnr {li_index}",
        "-sel", "F_in_shell",
    ]

    res_F = subprocess.run(cmd_F, capture_output=True, text=True)

    if res_F.returncode != 0 or not os.path.isfile(rdf_F_xvg):
        print("  WARNING: gmx rdf для F не выполнился, F-анализ неполный")
        print(res_F.stderr[-500:])
    else:
        # читаем F-RDF
        r_F, g_F = [], []
        with open(rdf_F_xvg) as f:
            for line in f:
                if line.startswith(("#", "@")):
                    continue
                p = line.split()
                if len(p) >= 2:
                    r_F.append(float(p[0]))
                    g_F.append(float(p[1]))
        r_F = np.array(r_F)
        g_F = np.array(g_F)

        # ---------- 4) первый локальный максимум ----------
        # Идём вдоль g(r) и находим ПЕРВУЮ точку, где g(r) сначала росла,
        # а потом начала уменьшаться. Это фронтальный пик RDF — он показывает,
        # на каком расстоянии F начинают концентрироваться вокруг Li+.
        # На наших слабых F-RDF "глобальный максимум" и "второй пик" работают
        # ненадёжно, а первый локальный — устойчиво.
        i_first_max = None
        for i in range(1, len(g_F) - 1):
            if g_F[i] > g_F[i - 1] and g_F[i] > g_F[i + 1]:
                i_first_max = i
                break

        if i_first_max is None:
            print("  F-RDF: первый локальный максимум не найден")
        else:
            F_rdf_peak1_nm = float(r_F[i_first_max])
            print(f"  F-RDF первый локальный максимум: "
                  f"r={F_rdf_peak1_nm:.4f} нм, g={g_F[i_first_max]:.2f}")

        # ---------- 5) график F-RDF ----------
        plt.figure(figsize=(8, 5))
        plt.plot(r_F, g_F, color="darkviolet", lw=1.5,
                 label="RDF Li–F (молекулы оболочки)")
        if F_rdf_peak1_nm is not None:
            plt.axvline(F_rdf_peak1_nm, color="tomato", ls="--", lw=1.5,
                        label=f"1-й лок. максимум: r={F_rdf_peak1_nm:.3f} нм")
            plt.plot(F_rdf_peak1_nm, g_F[i_first_max], "o",
                     color="tomato", ms=8, zorder=5)
        plt.xlabel("r (нм)", fontsize=12)
        plt.ylabel("g(r)", fontsize=12)
        plt.title(f"RDF Li–F для молекул оболочки  ({run_dir})",
                  fontsize=12)
        plt.legend(fontsize=10)
        plt.grid(alpha=0.3)
        plt.tight_layout()
        plt.savefig(rp("rdf_F.png"), dpi=200)
        plt.close()
        print(f"  График: {rp('rdf_F.png')}")

# =====================================
# ШАГ 9. SHELL_INFO.LOG
# =====================================

with open(rp("shell_info.log"), "w") as f:
    f.write(f"closest_atom_name     {name0}\n")
    f.write(f"closest_atom_r_nm     {r0/10:.4f}\n")
    f.write(f"close_atom_types      {' '.join(close_types)}\n")
    f.write(f"rdf_peak1_nm          {r_peak1:.4f}\n")
    if r_peak2 is not None:
        f.write(f"rdf_peak2_nm          {r_peak2:.4f}\n")
    else:
        f.write(f"rdf_peak2_nm          None\n")
    f.write(f"r_cut_nm              {r_cut:.4f}\n")
    #f.write(f"fit_ok                {fit_ok}\n")
    f.write(f"n_shell_molecules     {n_shell}\n")
    f.write(f"stable_resids         {' '.join(map(str, stable_resids))}\n")
    f.write(f"p_min                 {P_MIN}\n")
    f.write(f"n_frames_total        {n_frames}\n")
    f.write(f"n_frames_used         {n_frames - start_frame}\n")
    # ---------- F-блок ----------
    f.write(f"n_F_atoms_in_shell_residues  {n_F_atoms_in_shell_residues}\n")
    f.write(f"F_rdf_peak1_nm        "
            f"{F_rdf_peak1_nm:.4f}\n" if F_rdf_peak1_nm is not None
            else "F_rdf_peak1_nm        None\n")
    f.write(f"min_Li_F_distance_nm  "
            f"{min_Li_F_distance_nm:.4f}\n" if min_Li_F_distance_nm is not None
            else "min_Li_F_distance_nm  None\n")

print(f"\nГотово: n_shell={n_shell}, r_cut={r_cut:.3f} нм")
print(f"Файлы сохранены в {run_dir}/")
