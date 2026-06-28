#!/usr/bin/env python3
"""
Li–F анализ ПОЛНЫХ комплексов complex_<i>_<run>/ — та же логика, что analyze_lif.py
для одиночных систем, но по выбранным ПОСЧИТАННЫМ комплексам.

Набор берётся ИЗ range.txt: строки, помеченные '+' (досчитан и скопирован) либо
со статусом DONE (переиспользуемый run 1). Для каждой такой папки complex_<i>_<run>/
в Li-F_analysis/ кладёт complex_<i>_<run>_LiF.png/.csv, copy complex_<i>_<run>.xyz,
и сводку summary_minLiF_complex.csv (строка system = полное имя папки с суффиксом run).

Запуск:  python3 analyze_lif_complex.py
"""

import os
import re

import analyze_lif

HERE = os.path.dirname(os.path.abspath(__file__))


def computed_complex_folders():
    """Из range.txt — папки complex_<i>_<run> с пометкой '+' или статусом DONE,
    у которых есть траектория. Это «посчитанные выбранные» точки для графика."""
    rng = os.path.join(HERE, "range.txt")
    if not os.path.isfile(rng):
        raise SystemExit("Нет range.txt — нечем выбрать посчитанные комплексы.")
    folders = []
    for line in open(rng):
        m = re.match(r"\s*\d+\s+\d+\s+(complex_\d+_[12])\s", line)
        if not m:
            continue
        fol = m.group(1)
        toks = line.split()
        st = next((t for t in ("new", "RECOMP", "DONE") if t in toks), "")
        rest = toks[toks.index(st) + 1:] if st in toks else []
        mark = rest[0] if rest else ""
        computed = (mark == "+") or (st == "DONE")
        if computed and os.path.isfile(os.path.join(HERE, fol, analyze_lif.POS_NAME)):
            folders.append(fol)
    # порядок по (idx, run)
    folders.sort(key=lambda f: (int(f.split("_")[1]), int(f.split("_")[2])))
    return folders


def computed_50K_folders():
    """Папки complex_<i>_<run>_50K (ветка T=50 K) с траекторией — на диске,
    не из range.txt. Имя содержит суффикс _50K → точка помечена как 50 K."""
    folders = []
    for name in os.listdir(HERE):
        if re.fullmatch(r"complex_\d+_\d+_50K", name) and \
                os.path.isfile(os.path.join(HERE, name, analyze_lif.POS_NAME)):
            folders.append(name)
    folders.sort(key=lambda f: int(f.split("_")[1]))
    return folders


if __name__ == "__main__":
    fols = computed_complex_folders()
    fols_50K = computed_50K_folders()
    print(f"Посчитанных выбранных комплексов из range.txt: {len(fols)}")
    print("  " + ", ".join(fols))
    print(f"Комплексов при T=50 K (с диска): {len(fols_50K)}")
    print("  " + ", ".join(fols_50K))
    # 300 K комплексы + 50 K ветка в ОДНУ сводку (имена с суффиксом _50K помечены)
    analyze_lif.main(prefix="complex", summary_name="summary_minLiF_complex.csv",
                     folders=fols + fols_50K)
