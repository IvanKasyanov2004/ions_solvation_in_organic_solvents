#!/usr/bin/env python3
"""
Генератор входных файлов CP2K AIMD для каждой молекулы из
xyz_files_one_molecule_nature/ (0..30_one_molecule.xyz).

Для каждой системы создаётся папка system_<i>/ с полным набором файлов:
  - <i>_one_molecule.xyz  — геометрия, центрированная по ЦЕНТРУ МАСС (COM)
                            в кубической ячейке со стороной 2*R_max + 4 (Å);
  - script                — копия шаблона ./script, в котором изменены ТОЛЬКО:
                              * &CELL A/B/C   (размер бокса),
                              * MULTIPLICITY / LSD (честно посчитанная),
                              * COORD_FILE_NAME (на свой .xyz),
                            и при необходимости ДОБАВЛЕНЫ &KIND для элементов
                            (Si/S/B/Cl), которых нет в шаблоне, — иначе CP2K
                            не запустит систему с этими элементами. Физика
                            расчёта (метод, базис, потенциал, SCF, MD) не тронута.
  - 631nppp, pot          — копии базиса и потенциалов (как есть);
  - run_cp2k.slurm        — SLURM-скрипт с cd "$SLURM_SUBMIT_DIR" и job-name cp2k_<i>.

Дополнительно пишется summary.txt с таблицей по всем системам.

Решения зафиксированы в todo.md / памяти проекта.
"""

import math
import os
import re
import shutil

# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
XYZ_DIR = os.path.join(HERE, "xyz_files_one_molecule_nature")
N_FILES = 31  # индексы 0..30

# Файлы, которые копируются в каждую папку без изменений.
COPY_FILES = ["631nppp", "pot"]

MARGIN = 4.0  # полный добавочный отступ: сторона ячейки = 2*R_max + MARGIN

# Атомные номера (для числа электронов / мультиплетности).
ATOMIC_NUMBER = {
    "H": 1, "Li": 3, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
    "Na": 11, "Si": 14, "P": 15, "S": 16, "Cl": 17,
}

# Стандартные атомные массы (для центра масс), а.е.м.
ATOMIC_MASS = {
    "H": 1.008, "Li": 6.94, "B": 10.81, "C": 12.011, "N": 14.007,
    "O": 15.999, "F": 18.998, "Na": 22.990, "Si": 28.085,
    "P": 30.974, "S": 32.06, "Cl": 35.45,
}

# Элементы, для которых &KIND уже есть в шаблоне script (их НЕ добавляем).
KIND_IN_TEMPLATE = {"H", "C", "N", "O", "P", "Na", "F", "Li"}

# Оценка времени: t[ч] = 16 * (N/52)^2.47  (подгонка по двум точкам пользователя,
# обе бокс 13^3: 18 атомов -> ~70 мин, 52 атома -> 16 ч).
EST_T0_H = 16.0
EST_N0 = 52.0
EST_P = 2.47

# --- разбор строки атома с сохранением исходного форматирования (как center_in_box.py)
NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"
ATOM_RE = re.compile(
    r"^(\s*)(\S+)(\s+)(" + NUM + r")(\s+)(" + NUM + r")(\s+)(" + NUM + r")(\s*)$"
)


def count_decimals(s):
    s = s.lower()
    if "e" in s:
        return 6
    if "." in s:
        return len(s.split(".", 1)[1])
    return 0


def fmt_like(value, original):
    """Число с тем же числом знаков после точки и шириной поля, что в оригинале."""
    dec = count_decimals(original)
    s = f"{value:.{dec}f}"
    return s.rjust(len(original))


def read_xyz(path):
    """Возвращает (lines, atoms), где atoms = [(idx_строки, elem, x, y, z), ...]."""
    with open(path, "r") as f:
        lines = f.readlines()
    atoms = []
    for i, line in enumerate(lines):
        m = ATOM_RE.match(line.rstrip("\n"))
        if m:
            elem = m.group(2)
            x, y, z = float(m.group(4)), float(m.group(6)), float(m.group(8))
            atoms.append((i, elem, x, y, z))
    return lines, atoms


def center_of_mass(atoms):
    M = 0.0
    cx = cy = cz = 0.0
    for _, elem, x, y, z in atoms:
        m = ATOMIC_MASS[elem]
        M += m
        cx += m * x
        cy += m * y
        cz += m * z
    return cx / M, cy / M, cz / M


def write_shifted_xyz(lines, shift, out_path):
    """Переписывает .xyz со сдвигом координат, сохраняя форматирование."""
    dx, dy, dz = shift
    out = []
    for line in lines:
        stripped = line.rstrip("\n")
        m = ATOM_RE.match(stripped)
        if not m:
            out.append(line)
            continue
        lead, elem, ws1, sx, ws2, sy, ws3, sz, tail = m.groups()
        nx = float(sx) + dx
        ny = float(sy) + dy
        nz = float(sz) + dz
        new_line = (lead + elem + ws1 + fmt_like(nx, sx)
                    + ws2 + fmt_like(ny, sy)
                    + ws3 + fmt_like(nz, sz) + tail)
        if line.endswith("\n"):
            new_line += "\n"
        out.append(new_line)
    with open(out_path, "w") as f:
        f.writelines(out)


def kind_block(elem):
    return (f"&KIND {elem}\n"
            f"  BASIS_SET 6-31++G**\n"
            f"  POTENTIAL ALL\n"
            f"&END KIND\n")


def build_script(template, cell, coord_name, mult, extra_kinds):
    """Возвращает текст script с изменёнными box / mult / coord и добавленными KIND."""
    s = template

    # 1) Размер ячейки (только числа A/B/C, PERIODIC NONE не трогаем).
    c = f"{cell:.4f}"
    s = re.sub(r"A\s+14\.0\s+0\.00\s+0\.00", f"A {c} 0.00 0.00", s)
    s = re.sub(r"B\s+0\.00\s+14\.0\s+0\.00", f"B 0.00 {c} 0.00", s)
    s = re.sub(r"C\s+0\.00\s+0\.00\s+14\.0", f"C 0.00 0.00 {c}", s)

    # 2) Имя файла координат.
    s = s.replace("COORD_FILE_NAME 171_complex_shifted.xyz",
                  f"COORD_FILE_NAME {coord_name}")

    # 3) Мультиплетность (CHARGE 0 всегда; LSD только если mult > 1).
    if mult > 1:
        new_block = f"    CHARGE 0\n    LSD\n    MULTIPLICITY {mult}\n"
    else:
        new_block = f"    CHARGE 0\n    MULTIPLICITY 1\n"
    s = re.sub(r"    CHARGE 0\n    LSD\n    MULTIPLICITY 2\n", new_block, s)

    # 4) Добавить &KIND для элементов, которых нет в шаблоне (Si/S/B/Cl),
    #    прямо пер[ед секцией &CELL внутри &SUBSYS.
    if extra_kinds:
        block = "".join(kind_block(e) for e in extra_kinds)
        s = s.replace("    &CELL\n", block + "    &CELL\n", 1)

    return s


def build_slurm(template, idx):
    s = template
    s = re.sub(r"#SBATCH --job-name=\S+", f"#SBATCH --job-name=cp2k_{idx}", s)
    s = re.sub(r"cd /home/\w+/cp2k", 'cd "$SLURM_SUBMIT_DIR"', s)
    return s


def est_time_h(n):
    return EST_T0_H * (n / EST_N0) ** EST_P


def fmt_hms(hours):
    total_min = int(round(hours * 60))
    h, m = divmod(total_min, 60)
    return f"{h}h{m:02d}m"


def main():
    with open(os.path.join(HERE, "script")) as f:
        script_tmpl = f.read()
    # СТАНДАРТ проекта: во все папки кладём авто-рестарт slurm (лимит 24 ч, сам
    # досчитывает после упора в лимит). См. run_cp2k_autorestart.slurm / cluster-autorestart.
    with open(os.path.join(HERE, "run_cp2k_autorestart.slurm")) as f:
        slurm_tmpl = f.read()

    rows = []
    for idx in range(N_FILES):
        coord_name = f"{idx}_one_molecule.xyz"
        src = os.path.join(XYZ_DIR, coord_name)
        lines, atoms = read_xyz(src)
        if not atoms:
            raise SystemExit(f"Нет атомов в {src}")

        elems_present = sorted({a[1] for a in atoms})
        unknown = [e for e in elems_present if e not in ATOMIC_NUMBER]
        if unknown:
            raise SystemExit(f"{coord_name}: неизвестные элементы {unknown}")

        # --- геометрия: COM, R_max, размах, ячейка
        com = center_of_mass(atoms)
        coords = [(x, y, z) for _, _, x, y, z in atoms]
        r_max = max(math.dist((x, y, z), com) for x, y, z in coords)
        xs = [c[0] for c in coords]
        ys = [c[1] for c in coords]
        zs = [c[2] for c in coords]
        rng = (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))
        min_box = max(rng)  # сторона минимального габаритного куба
        cell = 2.0 * r_max + MARGIN

        # сдвиг: COM -> центр ячейки
        center = cell / 2.0
        shift = (center - com[0], center - com[1], center - com[2])

        # санити-чек: после сдвига все атомы внутри [0, cell]
        for (x, y, z) in coords:
            for v0, sh in zip((x, y, z), shift):
                p = v0 + sh
                if p < 0.0 or p > cell:
                    raise SystemExit(
                        f"{coord_name}: атом вышел за ячейку ({p:.3f} вне [0,{cell:.3f}])")

        # --- мультиплетность (charge=0): чёт электронов -> 1, нечёт -> 2
        total_z = sum(ATOMIC_NUMBER[a[1]] for a in atoms)
        n_el = total_z - 0
        mult = 1 if n_el % 2 == 0 else 2

        # --- min Li–F
        li = [(x, y, z) for _, e, x, y, z in atoms if e == "Li"]
        fl = [(x, y, z) for _, e, x, y, z in atoms if e == "F"]
        min_lif = min(math.dist(l, fa) for l in li for fa in fl)

        # --- доп. KIND
        extra_kinds = [e for e in elems_present if e not in KIND_IN_TEMPLATE]

        # --- создать папку и файлы
        folder = os.path.join(HERE, f"system_{idx}")
        os.makedirs(folder, exist_ok=True)
        write_shifted_xyz(lines, shift, os.path.join(folder, coord_name))
        with open(os.path.join(folder, "script"), "w") as f:
            f.write(build_script(script_tmpl, cell, coord_name, mult, extra_kinds))
        with open(os.path.join(folder, "run_cp2k_autorestart.slurm"), "w") as f:
            f.write(build_slurm(slurm_tmpl, idx))
        for fn in COPY_FILES:
            shutil.copy(os.path.join(HERE, fn), os.path.join(folder, fn))

        est_h = est_time_h(len(atoms))
        rows.append({
            "idx": idx, "nat": len(atoms), "nf": len(fl), "min_lif": min_lif,
            "rx": rng[0], "ry": rng[1], "rz": rng[2], "min_box": min_box,
            "r_max": r_max, "sim_box": cell, "mult": mult, "est_h": est_h,
            "extra": extra_kinds,
        })
        print(f"system_{idx}: Nat={len(atoms)} cell={cell:.3f} mult={mult} "
              f"extra_KIND={extra_kinds or '-'}")

    write_summary(rows)


def write_summary(rows):
    hdr_note = (
        "# CP2K AIMD — сводка по системам (бокс = 2*R_max + 4 A, центр по COM)\n"
        "# Длины в ангстремах (A). min_box = max размах габаритов; "
        "min_radius = R_max от центра масс; sim_box = реальная сторона ячейки.\n"
        "# est_time = 16ч * (N/52)^2.47 — оценка ТОЛЬКО по числу атомов N; реальный\n"
        "#   бокс 2*R_max+4 часто > 13 A (больше FFT-сетка -> дольше) и состав разный,\n"
        "#   поэтому это НИЖНЯЯ ГРАНИЦА времени, не точное значение.\n"
        "# B/Cl отсутствуют в 631nppp/pot — системы 9,12,20 не запустятся, пока их\n"
        "#   блоки не добавлены вручную в оба файла.\n"
        "#\n"
    )
    cols = ["idx", "N_atoms", "N_F", "min_LiF", "range_x", "range_y", "range_z",
            "min_box", "min_radius", "sim_box", "mult", "est_time"]
    widths = [3, 7, 3, 8, 7, 7, 7, 7, 10, 7, 4, 9]

    def fmt_row(vals):
        return "  ".join(str(v).rjust(w) for v, w in zip(vals, widths))

    out = [hdr_note, fmt_row(cols), ""]
    for r in rows:
        out.append(fmt_row([
            r["idx"], r["nat"], r["nf"], f"{r['min_lif']:.3f}",
            f"{r['rx']:.2f}", f"{r['ry']:.2f}", f"{r['rz']:.2f}",
            f"{r['min_box']:.2f}", f"{r['r_max']:.3f}", f"{r['sim_box']:.2f}",
            r["mult"], fmt_hms(r["est_h"]),
        ]))
    with open(os.path.join(HERE, "summary.txt"), "w") as f:
        f.write("\n".join(out) + "\n")
    print(f"\nЗаписан summary.txt ({len(rows)} систем).")


if __name__ == "__main__":
    main()
