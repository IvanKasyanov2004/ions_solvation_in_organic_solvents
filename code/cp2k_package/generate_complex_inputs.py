#!/usr/bin/env python3
"""
generate_complex_inputs.py

Тот же пайплайн, что generate_inputs.py, но для ПОЛНЫХ комплексов (Li + всё
сольватное окружение), а не для «Li + одна молекула». Создаёт папки
complex_<i>/ рядом с system_<i>/ и сводку summary_complex.txt.

Шаги:
  1. (если нужно) gro -> xyz всего комплекса через gro_to_xyz_complex.py
     (<i>_complex.xyz в xyz_files_complex_nature/);
  2. для каждого <i>: COM-центрирование, кубический бокс 2*R_max + 4 Å,
     мультиплетность per-file (CHARGE 0), &KIND по реально присутствующим
     элементам — ВСЯ логика заимствована из generate_inputs.py;
  3. в complex_<i>/ кладёт: <i>_complex.xyz, script (с подставленными box/mult/
     coord/KIND), копии 631nppp и pot, run_cp2k.slurm (job-name cp2k_complex_<i>).

Набор индексов определяется автоматически по <i>_complex.xyz во входной папке.
Выбраны системы с отрывом F и малым КПД (4, 9, 16, 23) + контраст 11.
"""

import math
import os
import re
import shutil

import generate_inputs as gi          # переиспользуем общую логику
import gro_to_xyz_complex as g2x

HERE = os.path.dirname(os.path.abspath(__file__))
COMPLEX_DIR = os.path.join(HERE, "xyz_files_complex_nature")

# Полный добавочный отступ: сторона ячейки = 2*R_max + MARGIN_COMPLEX.
# Для полных комплексов берём 8 (а не 4, как для system_*): запас на случай,
# если молекула отлетит от Li при NVT — иначе можно впустую сжечь ~12 ч расчёта.
MARGIN_COMPLEX = 8.0


def build_slurm_complex(template, idx):
    s = re.sub(r"#SBATCH --job-name=\S+", f"#SBATCH --job-name=cp2k_complex_{idx}", template)
    s = re.sub(r"cd /home/\w+/cp2k", 'cd "$SLURM_SUBMIT_DIR"', s)
    return s


def main():
    # Шаг 1: gro -> xyz всего комплекса (идемпотентно перезаписывает <i>_complex.xyz)
    gro_idxs = g2x.numeric_gro_stems(COMPLEX_DIR)
    n_mol_by_idx = {}
    for idx in gro_idxs:
        n_mol, _ = g2x.convert(os.path.join(COMPLEX_DIR, f"{idx}.gro"),
                               os.path.join(COMPLEX_DIR, f"{idx}_complex.xyz"))
        n_mol_by_idx[idx] = n_mol

    # индексы для генерации — по наличию <i>_complex.xyz
    idxs = sorted(int(os.path.splitext(e)[0].split("_")[0])
                  for e in os.listdir(COMPLEX_DIR)
                  if e.endswith("_complex.xyz") and e.split("_")[0].isdigit())
    if not idxs:
        raise SystemExit(f"Нет <i>_complex.xyz в {COMPLEX_DIR}")

    with open(os.path.join(HERE, "script")) as f:
        script_tmpl = f.read()
    # СТАНДАРТ проекта: авто-рестарт slurm (24 ч, сам досчитывает). См. cluster-autorestart.
    with open(os.path.join(HERE, "run_cp2k_autorestart.slurm")) as f:
        slurm_tmpl = f.read()

    rows = []
    for idx in idxs:
        coord_name = f"{idx}_complex.xyz"
        src = os.path.join(COMPLEX_DIR, coord_name)
        lines, atoms = gi.read_xyz(src)
        if not atoms:
            raise SystemExit(f"Нет атомов в {src}")

        elems_present = sorted({a[1] for a in atoms})
        unknown = [e for e in elems_present if e not in gi.ATOMIC_NUMBER]
        if unknown:
            raise SystemExit(f"{coord_name}: неизвестные элементы {unknown}")

        # геометрия: COM, R_max, размах, ячейка 2*R_max + MARGIN
        com = gi.center_of_mass(atoms)
        coords = [(x, y, z) for _, _, x, y, z in atoms]
        r_max = max(math.dist(c, com) for c in coords)
        xs = [c[0] for c in coords]; ys = [c[1] for c in coords]; zs = [c[2] for c in coords]
        rng = (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))
        min_box = max(rng)
        cell = 2.0 * r_max + MARGIN_COMPLEX

        center = cell / 2.0
        shift = (center - com[0], center - com[1], center - com[2])
        for (x, y, z) in coords:
            for v0, sh in zip((x, y, z), shift):
                p = v0 + sh
                if p < 0.0 or p > cell:
                    raise SystemExit(
                        f"{coord_name}: атом вышел за ячейку ({p:.3f} вне [0,{cell:.3f}])")

        # мультиплетность (charge=0): чёт электронов -> 1, нечёт -> 2
        total_z = sum(gi.ATOMIC_NUMBER[a[1]] for a in atoms)
        mult = 1 if total_z % 2 == 0 else 2

        # min Li–F (по всем F комплекса)
        li = [(x, y, z) for _, e, x, y, z in atoms if e == "Li"]
        fl = [(x, y, z) for _, e, x, y, z in atoms if e == "F"]
        min_lif = min(math.dist(l, fa) for l in li for fa in fl) if (li and fl) else float("nan")

        extra_kinds = [e for e in elems_present if e not in gi.KIND_IN_TEMPLATE]

        folder = os.path.join(HERE, f"complex_{idx}")
        os.makedirs(folder, exist_ok=True)
        gi.write_shifted_xyz(lines, shift, os.path.join(folder, coord_name))
        with open(os.path.join(folder, "script"), "w") as f:
            f.write(gi.build_script(script_tmpl, cell, coord_name, mult, extra_kinds))
        with open(os.path.join(folder, "run_cp2k_autorestart.slurm"), "w") as f:
            f.write(build_slurm_complex(slurm_tmpl, idx))
        for fn in gi.COPY_FILES:
            shutil.copy(os.path.join(HERE, fn), os.path.join(folder, fn))

        rows.append({
            "idx": idx, "nmol": n_mol_by_idx.get(idx), "nat": len(atoms),
            "nf": len(fl), "min_lif": min_lif,
            "rx": rng[0], "ry": rng[1], "rz": rng[2], "min_box": min_box,
            "r_max": r_max, "sim_box": cell, "mult": mult,
            "est_h": gi.est_time_h(len(atoms)), "extra": extra_kinds,
        })
        print(f"complex_{idx}: Nat={len(atoms)} cell={cell:.3f} mult={mult} "
              f"extra_KIND={extra_kinds or '-'}")

    write_summary(rows)


def write_summary(rows):
    hdr_note = (
        "# CP2K AIMD — сводка по ПОЛНЫМ комплексам (Li + всё окружение).\n"
        "# Бокс = 2*R_max + 8 A (зазор 8 вместо 4: запас на разлёт молекул),\n"
        "# центр по COM. Длины в ангстремах (A).\n"
        "# min_box = max размах габаритов; min_radius = R_max от центра масс;\n"
        "# sim_box = реальная сторона ячейки. est_time = 16ч*(N/52)^2.47 —\n"
        "# оценка ТОЛЬКО по числу атомов N (нижняя граница; реальный бокс крупнее).\n"
        "# B/S/Cl уже есть в 631nppp/pot — все системы запускаемы.\n"
        "#\n"
    )
    cols = ["idx", "N_mol", "N_atoms", "N_F", "min_LiF", "range_x", "range_y",
            "range_z", "min_box", "min_radius", "sim_box", "mult", "est_time"]
    widths = [3, 5, 7, 3, 8, 7, 7, 7, 7, 10, 7, 4, 9]

    def fmt_row(vals):
        return "  ".join(str(v).rjust(w) for v, w in zip(vals, widths))

    out = [hdr_note, fmt_row(cols), ""]
    for r in rows:
        out.append(fmt_row([
            r["idx"], r["nmol"], r["nat"], r["nf"], f"{r['min_lif']:.3f}",
            f"{r['rx']:.2f}", f"{r['ry']:.2f}", f"{r['rz']:.2f}",
            f"{r['min_box']:.2f}", f"{r['r_max']:.3f}", f"{r['sim_box']:.2f}",
            r["mult"], gi.fmt_hms(r["est_h"]),
        ]))
    with open(os.path.join(HERE, "summary_complex.txt"), "w") as f:
        f.write("\n".join(out) + "\n")
    print(f"\nЗаписан summary_complex.txt ({len(rows)} систем).")


if __name__ == "__main__":
    main()
