#!/usr/bin/env python3
"""
generate_complex_runs.py

Готовит CP2K-папки для пересчёта КАЖДОЙ из 31 молекулы как «Li + ВЕСЬ комплекс»,
беря геометрию из классических MD-кластеров (GROMACS) em_cluster_4.gro.

ДВА исходных прогона силового поля лежат в
results_sigma0.1400_eps1.6740_q0.780/:
    #i#/em_cluster_4.gro  — прогон 1 («с #», бэкап-версия, 18 мая)   -> суффикс _1
     i/em_cluster_4.gro   — прогон 2 («без #», 14 июн)              -> суффикс _2
(проверено: #i#/em_cluster_4.gro побайтово == xyz_files_complex_nature/<i>.gro,
из которого ранее собраны complex_4/9/11/16/23_1, поэтому _1 == «с #».)

ВЫБОР прогона для каждой молекулы (правило научрука):
  смотрим КПД на 10-м цикле (out_model_id_graph, столбец cycle_10);
  цель — чтобы у точек с ВЫСОКИМ КПД была высокая вероятность отрыва F
  (F близко к Li), а у точек с НИЗКИМ КПД — низкая (F дальше от Li):
    КПД >= 0.01 («высокий»)  -> берём прогон с МЕНЬШИМ min Li-F;
    КПД <  0.01 («низкий»)   -> берём прогон с БОЛЬШИМ  min Li-F.
  min Li-F считается прямо из em_cluster_4.gro каждого прогона (это та самая
  геометрия, что пойдёт в CP2K).

ПЕРЕИСПОЛЬЗОВАНИЕ: complex_9_1, complex_11_1, complex_23_1 уже посчитаны (прогон 1)
  и для них выбран именно прогон 1 -> НЕ трогаем, переиспользуем, помечаем в range.txt.
  Для mol 4 и 16 ранее считался прогон 1 (complex_4_1/16_1), но теперь выбран
  прогон 2 -> строим новые complex_4_2 / complex_16_2 (старые _1 не трогаем).

ГЕНЕРАЦИЯ папки complex_<i>_<run>/ — тот же пайплайн, что generate_complex_inputs.py:
  gro -> xyz всего комплекса (g2x), COM-центрирование, кубический бокс 2*R_max + 8 A,
  мультиплетность per-file (CHARGE 0), &KIND по элементам, копии 631nppp/pot,
  run_cp2k_autorestart.slurm (job cp2k_complex_<i>_<run>).

РАНЖИРОВАНИЕ (range.txt) — три равнозначные рекомендации, слитые в один балл:
  (1) меньше атомов -> раньше; (2) «подозрительные» точки текущего графика
  (низкий КПД, но есть отрыв F / малое Li-F) -> раньше; (3) уже посчитанные -> в конец.
  Балл = norm(N_atoms в [0,1]) − [подозрительная], сортировка по возрастанию;
  оба сигнала нормированы в [0,1], поэтому весят одинаково. Done — в самый конец.
"""

import math
import os
import re
import sys
import glob
import shutil
import csv

import generate_inputs as gi
import gro_to_xyz_complex as g2x

HERE = os.path.dirname(os.path.abspath(__file__))
FF_DIR = os.path.join(HERE, "results_sigma0.1400_eps1.6740_q0.780")
MARGIN_COMPLEX = 8.0          # как в generate_complex_inputs.py

# --- Перекалибровка est_time по 17 ФАКТИЧЕСКИ досчитанным расчётам (2026-06-15) ---
# Время CP2K определяется РАЗМЕРОМ БОКСА (FFT-сетка при фикс. CUTOFF 350 Ry), а НЕ
# числом атомов: Pearson r(box)=0.85 против r(N)=0.53. Модель t[ч]=EST_A*box_A^EST_B
# (лог-R2=0.77, MAPE 7.7%). Старая 16*(N/52)^2.47 завышала в 2-7 раз.
EST_A = 0.02915
EST_B = 1.779


def est_box_h(cell_A):
    """Перекалиброванная оценка времени, ч — по стороне бокса (Å)."""
    return EST_A * cell_A ** EST_B


def actual_wall_h(folder):
    """Факт. wall-time CP2K, ч (сумма по всем slurm_*.log, строка ' CP2K ');
    None — если логов нет (расчёт не запускался/не скопирован)."""
    logs = glob.glob(os.path.join(HERE, folder, "slurm_*.log"))
    total = 0.0
    for lg in logs:
        with open(lg, errors="ignore") as f:
            for line in f:
                if line.startswith(" CP2K  "):
                    total += float(line.split()[-1])
                    break
    return total / 3600.0 if total > 0 else None
KPD_THRESHOLD = 0.01          # порог «высокий/низкий» КПД на cycle_10
SMALL_LIF_A = 2.0             # «малое» текущее Li-F для признака подозрительности
N_MOL = 31

# Молекулы с уже посчитанным прогоном 1 (папки complex_<i>_1 на диске).
EXISTING_RUN1 = {4, 9, 11, 16, 23}


# ---------- чтение gro и геометрия ----------
def gro_path(idx, run):
    sub = f"#{idx}#" if run == 1 else f"{idx}"
    return os.path.join(FF_DIR, sub, "em_cluster_4.gro")


def min_lif_from_gro(path):
    atoms, _ = g2x.parse_gro(path)            # координаты в нм
    li = [(a["x"], a["y"], a["z"]) for a in atoms if a["element"] == "Li"]
    fl = [(a["x"], a["y"], a["z"]) for a in atoms if a["element"] == "F"]
    if not li or not fl:
        return float("nan")
    return min(math.dist(l, f) for l in li for f in fl) * 10.0   # нм -> A


# ---------- внешние данные графика ----------
def load_kpd_cycle10():
    kpd = {}
    with open(os.path.join(HERE, "out_model_id_graph")) as f:
        for r in csv.DictReader(f):
            kpd[int(r["id"])] = float(r["cycle_10"])
    return kpd


def load_current_graph():
    """min_LiF и bound_to_Li как на ТЕКУЩЕМ efficiency_vs_LiF (для признака
    подозрительности): system_* база, complex-override для 4/9/11/16/23."""
    cur_lif, complex_ids = {}, set()
    with open(os.path.join(HERE, "Li-F_analysis", "summary_minLiF.csv")) as f:
        for r in csv.DictReader(f):
            cur_lif[int(r["system"].split("_")[1])] = float(r["min_LiF_A"])
    with open(os.path.join(HERE, "Li-F_analysis", "summary_minLiF_complex.csv")) as f:
        for r in csv.DictReader(f):
            i = int(r["system"].split("_")[1])
            cur_lif[i] = float(r["min_LiF_A"]); complex_ids.add(i)
    bound = {}
    with open(os.path.join(HERE, "Li-F_analysis", "F_detachment_report.csv")) as f:
        for r in csv.DictReader(f):
            pre = r["system"].split("_")[0]; i = int(r["system"].split("_")[1])
            bound[(pre, i)] = bound.get((pre, i), False) or (r["bound_to_Li"] == "T")

    def bound_to_li(i):
        pre = "complex" if i in complex_ids else "system"
        return bound.get((pre, i), False)

    return cur_lif, bound_to_li


# ---------- основной расчёт выбора ----------
def decide():
    kpd = load_kpd_cycle10()
    cur_lif, bound_to_li = load_current_graph()
    out = []
    for i in range(N_MOL):
        d1 = min_lif_from_gro(gro_path(i, 1))      # прогон 1 (#)
        d2 = min_lif_from_gro(gro_path(i, 2))      # прогон 2 (non-#)
        high = kpd[i] >= KPD_THRESHOLD
        if high:
            run = 1 if d1 <= d2 else 2             # высокий КПД -> меньший Li-F
        else:
            run = 1 if d1 >= d2 else 2             # низкий КПД  -> больший Li-F
        done = (i in EXISTING_RUN1 and run == 1)   # переиспользуем готовый _1
        recomp = (i in EXISTING_RUN1 and run == 2) # был _1, теперь нужен _2
        susp = (kpd[i] < KPD_THRESHOLD) and (
            bound_to_li(i) or cur_lif.get(i, 9.9) < SMALL_LIF_A)
        out.append(dict(
            idx=i, kpd=kpd[i], high=high, d1=d1, d2=d2, run=run,
            sel_lif=(d1 if run == 1 else d2), done=done, recomp=recomp,
            susp=susp, cur_lif=cur_lif.get(i, float("nan")),
            bound_cur=bound_to_li(i)))
    return out


# ---------- генерация одной папки complex_<i>_<run> ----------
def build_folder(rec, script_tmpl, slurm_tmpl):
    idx, run = rec["idx"], rec["run"]
    coord_name = f"{idx}_complex.xyz"
    folder = os.path.join(HERE, f"complex_{idx}_{run}")
    os.makedirs(folder, exist_ok=True)

    raw = os.path.join(folder, coord_name)
    n_mol, _ = g2x.convert(gro_path(idx, run), raw)     # gro -> xyz (нм->A), не центр.
    lines, atoms = gi.read_xyz(raw)

    elems_present = sorted({a[1] for a in atoms})
    unknown = [e for e in elems_present if e not in gi.ATOMIC_NUMBER]
    if unknown:
        raise SystemExit(f"complex_{idx}_{run}: неизвестные элементы {unknown}")

    com = gi.center_of_mass(atoms)
    coords = [(x, y, z) for _, _, x, y, z in atoms]
    r_max = max(math.dist(c, com) for c in coords)
    xs = [c[0] for c in coords]; ys = [c[1] for c in coords]; zs = [c[2] for c in coords]
    rng = (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))
    cell = 2.0 * r_max + MARGIN_COMPLEX
    center = cell / 2.0
    shift = (center - com[0], center - com[1], center - com[2])
    for (x, y, z) in coords:
        for v0, sh in zip((x, y, z), shift):
            p = v0 + sh
            if p < 0.0 or p > cell:
                raise SystemExit(
                    f"complex_{idx}_{run}: атом вышел за ячейку ({p:.3f} вне [0,{cell:.3f}])")

    total_z = sum(gi.ATOMIC_NUMBER[a[1]] for a in atoms)
    mult = 1 if total_z % 2 == 0 else 2
    li = [(x, y, z) for _, e, x, y, z in atoms if e == "Li"]
    fl = [(x, y, z) for _, e, x, y, z in atoms if e == "F"]
    min_lif = min(math.dist(l, fa) for l in li for fa in fl) if (li and fl) else float("nan")
    extra_kinds = [e for e in elems_present if e not in gi.KIND_IN_TEMPLATE]

    gi.write_shifted_xyz(lines, shift, raw)             # перезапись центрированной
    with open(os.path.join(folder, "script"), "w") as f:
        f.write(gi.build_script(script_tmpl, cell, coord_name, mult, extra_kinds))
    slurm = re.sub(r"#SBATCH --job-name=\S+",
                   f"#SBATCH --job-name=cp2k_complex_{idx}_{run}", slurm_tmpl)
    slurm = re.sub(r"cd /home/\w+/cp2k", 'cd "$SLURM_SUBMIT_DIR"', slurm)
    with open(os.path.join(folder, "run_cp2k_autorestart.slurm"), "w") as f:
        f.write(slurm)
    for fn in gi.COPY_FILES:
        shutil.copy(os.path.join(HERE, fn), os.path.join(folder, fn))

    rec.update(n_mol=n_mol, n_atoms=len(atoms), n_f=len(fl), min_lif=min_lif,
               cell=cell, mult=mult, extra=extra_kinds,
               est_h=gi.est_time_h(len(atoms)), folder=f"complex_{idx}_{run}")
    return rec


def measure_done(rec):
    """Для уже посчитанных complex_<i>_1 — снять N_atoms/N_F/box из готового xyz."""
    folder = os.path.join(HERE, f"complex_{rec['idx']}_1")
    coord = os.path.join(folder, f"{rec['idx']}_complex.xyz")
    _, atoms = gi.read_xyz(coord)
    fl = [(x, y, z) for _, e, x, y, z in atoms if e == "F"]
    # бокс — из script (&CELL A ...)
    cell = float("nan")
    with open(os.path.join(folder, "script")) as f:
        m = re.search(r"A\s+([\d.]+)\s+0\.00\s+0\.00", f.read())
        if m:
            cell = float(m.group(1))
    # число молекул в комплексе — из исходного gro прогона 1 (#i#)
    gatoms, _ = g2x.parse_gro(gro_path(rec["idx"], 1))
    n_mol = len({a["resid"] for a in gatoms if a["element"] != "Li"})
    rec.update(n_mol=n_mol, n_atoms=len(atoms), n_f=len(fl),
               min_lif=rec["sel_lif"], cell=cell, mult=2, extra=[],
               est_h=gi.est_time_h(len(atoms)), folder=f"complex_{rec['idx']}_1")
    return rec


# ---------- ранжирование и range.txt ----------
def rank_and_write(recs):
    to_run = [r for r in recs if not r["done"]]
    done = [r for r in recs if r["done"]]

    nats = [r["n_atoms"] for r in to_run]
    nmin, nmax = min(nats), max(nats)
    span = (nmax - nmin) or 1
    for r in to_run:
        norm_at = (r["n_atoms"] - nmin) / span        # 0..1, меньше=раньше
        r["score"] = norm_at - (1.0 if r["susp"] else 0.0)
    to_run.sort(key=lambda r: (r["score"], not r["susp"], r["idx"]))
    ordered = to_run + sorted(done, key=lambda r: r["idx"])
    for k, r in enumerate(ordered, 1):
        r["rank"] = k

    write_range(ordered, to_run, done)
    return ordered


def write_range(ordered, to_run, done):
    L = []
    L.append("РАНЖИРОВАННЫЙ СПИСОК ПЕРЕСЧЁТА «Li + ВЕСЬ КОМПЛЕКС» (CP2K AIMD, 300 K)")
    L.append("=" * 78)
    L.append("")
    L.append("Геометрия: results_sigma0.1400_eps1.6740_q0.780/<прогон>/em_cluster_4.gro")
    L.append("  прогон _1 = папка #i# (с #);  прогон _2 = папка i (без #).")
    L.append("")
    L.append("ВЫБОР прогона по КПД(cycle_10) [порог 0.01]:")
    L.append("  высокий КПД (>=0.01) -> прогон с МЕНЬШИМ min Li-F (выше вероятность отрыва F);")
    L.append("  низкий  КПД (< 0.01) -> прогон с БОЛЬШИМ  min Li-F (ниже вероятность отрыва).")
    L.append("")
    L.append("ПОРЯДОК (3 равнозначные рекомендации, слиты в один балл):")
    L.append("  (1) меньше атомов -> раньше;  (2) подозрительные точки текущего графика")
    L.append("  (низкий КПД, но есть отрыв F / малое Li-F<2.0 A) -> раньше;")
    L.append("  (3) уже посчитанные (переиспользуем) -> в самый конец.")
    L.append("  балл = norm(N_atoms)[0..1] − [подозрительная];  меньше балл = раньше.")
    L.append("  Бокс = 2*R_max + 8 A, центр по COM. est_time = 16ч*(N/52)^2.47 (нижняя оценка).")
    L.append("")
    L.append("STATUS:  new = новый расчёт;  RECOMP = был complex_i_1, теперь нужен _2;")
    L.append("         DONE = уже посчитан (complex_i_1), переиспользуем — НЕ запускать.")
    L.append("")

    cols = ["#", "id", "папка", "прог", "КПД_c10", "В/Н", "Li-F_gro",
            "N_мол", "N_ат", "N_F", "бокс_A", "mult", "est_time", "подозр", "STATUS"]
    w = [3, 3, 13, 4, 8, 3, 8, 5, 4, 3, 7, 4, 10, 6, 7]

    def row(vals):
        return "  ".join(str(v).ljust(wi) for v, wi in zip(vals, w))

    L.append(row(cols))
    L.append("-" * 118)
    for r in ordered:
        st = "DONE" if r["done"] else ("RECOMP" if r["recomp"] else "new")
        L.append(row([
            r["rank"], r["idx"], r["folder"], r["run"],
            f"{r['kpd']:.4f}", "В" if r["high"] else "Н",
            f"{r['sel_lif']:.3f}", r["n_mol"], r["n_atoms"], r["n_f"],
            f"{r['cell']:.2f}", r["mult"], gi.fmt_hms(r["est_h"]),
            "ДА" if r["susp"] else "-", st,
        ]))

    L.append("")
    L.append("-" * 78)
    L.append(f"Итого к запуску (новые): {len(to_run)}  |  переиспользуем (DONE): {len(done)}")
    L.append("Суммарное est_time новых: " +
             gi.fmt_hms(sum(r["est_h"] for r in to_run)))
    L.append("")
    L.append("ПОМЕЧЕНО как уже посчитанное (НЕ запускать заново):")
    for r in done:
        L.append(f"  complex_{r['idx']}_1  (выбран прогон 1, готов; КПД_c10={r['kpd']:.4f})")
    L.append("")
    L.append("ВНИМАНИЕ: для mol 4 и 16 ранее считался прогон 1 (complex_4_1 / complex_16_1),")
    L.append("но теперь выбран прогон 2 -> запускаем НОВЫЕ complex_4_2 / complex_16_2.")
    L.append("Старые complex_4_1 / complex_16_1 оставлены как есть (другой прогон).")
    L.append("")
    L.append("=" * 78)
    L.append("КОПИРОВАНИЕ НА КЛАСТЕР (запускать с Мака):")
    L.append("  Хост softcluster, целевая папка ~/cp2k_nature/ (как у system_*).")
    new_folders = " ".join(r["folder"] for r in ordered if not r["done"])
    L.append("")
    L.append("  rsync -avz --progress \\")
    here = HERE
    for r in [x for x in ordered if not x["done"]]:
        L.append(f"    {here}/{r['folder']} \\")
    L.append("    softcluster:~/cp2k_nature/")
    L.append("")
    L.append("Запуск на кластере (один раз на папку, дальше авто-рестарт сам досчитывает):")
    L.append('  for d in complex_*_1 complex_*_2; do ( cd "$d" && sbatch run_cp2k_autorestart.slurm ); done')
    L.append("  (для уже посчитанных complex_9_1/11_1/23_1 повторно НЕ запускать.)")

    with open(os.path.join(HERE, "range.txt"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(f"Записан range.txt ({len(ordered)} систем; {len(to_run)} новых, {len(done)} done).")


# ---------- режим refresh: обновить ТОЛЬКО range.txt (папки не трогает) ----------
def measure_existing(rec):
    """Снять N/box/N_F/mult/min_LiF из УЖЕ созданной папки complex_<i>_<run>
    и подставить факт. время (если есть лог) либо перекалиброванный прогноз."""
    folder = f"complex_{rec['idx']}_{rec['run']}"
    _, atoms = gi.read_xyz(os.path.join(HERE, folder, f"{rec['idx']}_complex.xyz"))
    with open(os.path.join(HERE, folder, "script")) as f:
        cell = float(re.search(r"A\s+([\d.]+)\s+0\.00", f.read()).group(1))
    gatoms, _ = g2x.parse_gro(gro_path(rec["idx"], rec["run"]))
    n_mol = len({a["resid"] for a in gatoms if a["element"] != "Li"})
    total_z = sum(gi.ATOMIC_NUMBER[a[1]] for a in atoms)
    li = [(x, y, z) for _, e, x, y, z in atoms if e == "Li"]
    fl = [(x, y, z) for _, e, x, y, z in atoms if e == "F"]
    min_lif = min(math.dist(l, fa) for l in li for fa in fl) if (li and fl) else float("nan")
    act = actual_wall_h(folder)
    rec.update(folder=folder, n_atoms=len(atoms), n_f=len(fl), cell=cell, n_mol=n_mol,
               mult=1 if total_z % 2 == 0 else 2, min_lif=min_lif,
               est_h=act if act is not None else est_box_h(cell),
               is_actual=act is not None)
    return rec


def load_marks(path):
    """Прочитать пользовательские пометки (текст ПОСЛЕ STATUS) из текущего range.txt:
    folder -> '-' (запущен/досчитан) / 'упал' / ..."""
    marks = {}
    if not os.path.exists(path):
        return marks
    with open(path) as f:
        for line in f:
            m = re.search(r"(complex_\d+_[12])\b", line)
            if not m:
                continue
            toks = line.split()
            for st in ("new", "RECOMP", "DONE"):
                if st in toks:
                    rest = toks[toks.index(st) + 1:]
                    if rest:
                        marks[m.group(1)] = " ".join(rest)
                    break
    return marks


def write_range_refresh(ordered, to_run, done, marks):
    L = []
    L.append("РАНЖИРОВАННЫЙ СПИСОК ПЕРЕСЧЁТА «Li + ВЕСЬ КОМПЛЕКС» (CP2K AIMD, 300 K)")
    L.append("=" * 78)
    L.append("")
    L.append("Геометрия: results_sigma0.1400_eps1.6740_q0.780/<прогон>/em_cluster_4.gro")
    L.append("  прогон _1 = папка #i# (с #);  прогон _2 = папка i (без #).")
    L.append("ВЫБОР прогона по КПД(cycle_10) [порог 0.01]: высокий КПД -> меньший min Li-F;")
    L.append("  низкий КПД -> больший min Li-F. Бокс = 2*R_max + 8 A, центр по COM.")
    L.append("")
    L.append("est_time: 'факт' = фактическое wall-time CP2K из логов; 'прог' = ПЕРЕКАЛИБ-")
    L.append("  РОВАННЫЙ прогноз t[ч]=0.0291*box_A^1.78 (по 17 досчитанным; время задаёт")
    L.append("  РАЗМЕР БОКСА — FFT-сетка при CUTOFF 350 Ry, а не число атомов; r=0.85 vs 0.53,")
    L.append("  MAPE 7.7%). Старая 16*(N/52)^2.47 завышала в 2-7 раз. Разброс ±~10% — от")
    L.append("  числа SCF-итераций (электронная структура), геометрией не предсказуем.")
    L.append("")
    L.append("ПОРЯДОК (не менялся): подозрительные точки -> вперёд; меньше атомов -> раньше;")
    L.append("  DONE (переиспользуем) -> в конец. ПОМЕТКА = ваши отметки запуска (- / упал).")
    L.append("STATUS: new / RECOMP (был _1, теперь нужен _2) / DONE (готов, переиспользуем).")
    L.append("")

    cols = ["#", "id", "папка", "прог", "КПД_c10", "В/Н", "Li-F_gro", "N_мол", "N_ат",
            "N_F", "бокс_A", "mult", "est_time", "тип", "подозр", "STATUS", "ПОМЕТКА"]
    w = [3, 3, 13, 4, 8, 3, 8, 5, 4, 3, 7, 4, 9, 4, 6, 7, 7]

    def row(vals):
        return "  ".join(str(v).ljust(wi) for v, wi in zip(vals, w))

    L.append(row(cols))
    L.append("-" * 128)
    for r in ordered:
        st = "DONE" if r["done"] else ("RECOMP" if r["recomp"] else "new")
        L.append(row([
            r["rank"], r["idx"], r["folder"], r["run"], f"{r['kpd']:.4f}",
            "В" if r["high"] else "Н", f"{r['sel_lif']:.3f}", r["n_mol"], r["n_atoms"],
            r["n_f"], f"{r['cell']:.2f}", r["mult"], gi.fmt_hms(r["est_h"]),
            "факт" if r["is_actual"] else "прог", "ДА" if r["susp"] else "-", st,
            marks.get(r["folder"], ""),
        ]))

    fact = [r for r in ordered if r["is_actual"]]
    pred = [r for r in ordered if not r["is_actual"]]
    L.append("")
    L.append("-" * 78)
    L.append(f"Досчитано (факт. время есть): {len(fact)} | без факта (прогноз): {len(pred)}")
    L.append(f"Сумма факт. времени:    {gi.fmt_hms(sum(r['est_h'] for r in fact))}")
    L.append(f"Сумма прогноза остатка: {gi.fmt_hms(sum(r['est_h'] for r in pred))}")
    L.append("")
    L.append("ПОМЕЧЕНО как уже посчитанное / переиспользуемое (DONE, НЕ запускать):")
    for r in done:
        L.append(f"  {r['folder']}  (прогон 1, готов; КПД_c10={r['kpd']:.4f})")
    L.append("")
    L.append("ВНИМАНИЕ: mol 4 и 16 — ранее считался прогон 1 (complex_4_1/16_1), теперь")
    L.append("выбран прогон 2 -> complex_4_2/16_2. Старые _1 оставлены (другой прогон).")
    L.append("")
    L.append("=" * 78)
    L.append("ПОМЕТКИ (соглашение): '+' досчитан и скопирован; '-' считается сейчас;")
    L.append("  пусто — не запускался; 'упал' — упал.")
    L.append("КОПИРОВАНИЕ С КЛАСТЕРА — список папок правьте вручную, напр.:")
    L.append("  rsync -avz --progress \\")
    L.append("    softcluster:'~/cp2k_nature/complex_{16_2,19_2,...}' \\")
    L.append(f"    \"{HERE}/\"")

    with open(os.path.join(HERE, "range.txt"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(f"range.txt обновлён: {len(fact)} с факт. временем, {len(pred)} прогноз.")


def refresh():
    """Пересобрать range.txt с факт. временем + перекалиброванным прогнозом,
    СОХРАНИВ порядок и пользовательские пометки. Папки НЕ трогает."""
    marks = load_marks(os.path.join(HERE, "range.txt"))
    recs = decide()
    for r in recs:
        measure_existing(r)
    to_run = [r for r in recs if not r["done"]]
    done = [r for r in recs if r["done"]]
    nats = [r["n_atoms"] for r in to_run]
    nmin, span = min(nats), (max(nats) - min(nats)) or 1
    for r in to_run:
        r["score"] = (r["n_atoms"] - nmin) / span - (1.0 if r["susp"] else 0.0)
    to_run.sort(key=lambda r: (r["score"], not r["susp"], r["idx"]))
    ordered = to_run + sorted(done, key=lambda r: r["idx"])
    for k, r in enumerate(ordered, 1):
        r["rank"] = k
    write_range_refresh(ordered, to_run, done, marks)


def main():
    with open(os.path.join(HERE, "script")) as f:
        script_tmpl = f.read()
    with open(os.path.join(HERE, "run_cp2k_autorestart.slurm")) as f:
        slurm_tmpl = f.read()

    recs = decide()
    for r in recs:
        if r["done"]:
            measure_done(r)
        else:
            build_folder(r, script_tmpl, slurm_tmpl)
            print(f"complex_{r['idx']}_{r['run']}: N={r['n_atoms']} cell={r['cell']:.2f} "
                  f"mult={r['mult']} extra={r['extra'] or '-'} "
                  f"{'RECOMP' if r['recomp'] else ''}")
    rank_and_write(recs)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "refresh":
        refresh()
    else:
        main()
