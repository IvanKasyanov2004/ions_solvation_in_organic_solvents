#!/usr/bin/env python3
"""
gro_to_xyz_complex.py

Переводит .gro комплекса (Li+ и НЕСКОЛЬКО молекул вокруг него) в .xyz,
сохраняя ВЕСЬ комплекс целиком (в отличие от extract_one_molecule.py, который
оставлял только ближайшую к Li молекулу).

Что делает:
  - читает каждый <idx>.gro из входной папки (по умолчанию
    xyz_files_complex_nature/), берёт ВСЕ атомы;
  - имена элементов как в extract_one_molecule.py (Li, hex-имена C0A/F0E -> C/F);
  - порядок в .xyz: атомы молекул (в порядке resid), затем Li;
  - пишет <idx>_complex.xyz рядом с исходным .gro.

PBC-разворот НЕ делается: в этих .gro бокс большой (~49-51 A), комплекс компактно
сидит в центре, ни одна молекула не разрезана границей (проверено — разворот давал
0 сдвигов). Поэтому просто переводим координаты нм -> A. Если когда-нибудь появятся
.gro с молекулой на грани ящика, разворот придётся вернуть.

Запуск:
    python3 gro_to_xyz_complex.py [входная_папка]

Логику конверсии (parse_gro, element_from_name) взяли из присланного
extract_one_molecule.py; убрали отбор одной молекулы и PBC-разворот.
"""

import os
import sys

# двухбуквенные элементы — как в extract_one_molecule.py
TWO_LETTER = {"CL", "BR", "MG", "ZN", "FE", "CA", "NA", "LI", "SI", "AL"}


def element_from_name(atom_name):
    """Имя атома из .gro -> химический элемент (Li+ -> Li, C0A -> C, F0E -> F)."""
    name = atom_name.strip()
    if not name:
        return name
    if name[:2].upper() in TWO_LETTER:
        return name[:2].capitalize()
    for ch in name:
        if ch.isalpha():
            return ch.upper()
    return name


def parse_gro(gro_path):
    """Читает .gro -> (atoms, box). Координаты в нм; box = (lx, ly, lz) нм."""
    atoms = []
    with open(gro_path) as f:
        f.readline()                       # заголовок
        n_atoms = int(f.readline().strip())
        for _ in range(n_atoms):
            line = f.readline()
            resid = int(line[0:5])
            resname = line[5:10].strip()
            name = line[10:15].strip()
            x = float(line[20:28])
            y = float(line[28:36])
            z = float(line[36:44])
            atoms.append({
                "resid": resid, "resname": resname, "name": name,
                "element": element_from_name(name), "x": x, "y": y, "z": z,
            })
        box_line = f.readline().split()
        box = (float(box_line[0]), float(box_line[1]), float(box_line[2]))
    return atoms, box


def convert(gro_path, out_path):
    """gro комплекса -> xyz (весь комплекс, координаты нм -> A как есть)."""
    atoms, _box = parse_gro(gro_path)

    li_atoms = [a for a in atoms if a["element"] == "Li"]
    if len(li_atoms) != 1:
        raise ValueError(f"ожидался ровно один Li, найдено {len(li_atoms)} в {gro_path}")
    li = li_atoms[0]

    # не-Li атомы в исходном порядке (он же порядок по resid в .gro), затем Li
    mol_atoms = [a for a in atoms if a["element"] != "Li"]
    n_mol = len({a["resid"] for a in mol_atoms})

    out_atoms = [(a["element"], a["x"] * 10.0, a["y"] * 10.0, a["z"] * 10.0)
                 for a in mol_atoms]
    out_atoms.append(("Li", li["x"] * 10.0, li["y"] * 10.0, li["z"] * 10.0))

    title = f"Li + full solvation complex ({n_mol} molecules, {len(out_atoms)} atoms)"
    with open(out_path, "w") as f:
        f.write(f"{len(out_atoms)}\n")
        f.write(f"{title}\n")
        for el, x, y, z in out_atoms:
            f.write(f"{el:<4}  {x:10.5f}  {y:10.5f}  {z:10.5f}\n")

    return n_mol, len(out_atoms)


def numeric_gro_stems(in_dir):
    stems = []
    for entry in os.listdir(in_dir):
        stem, ext = os.path.splitext(entry)
        if ext == ".gro" and stem.isdigit():
            stems.append(int(stem))
    return sorted(stems)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    in_dir = sys.argv[1].rstrip("/") if len(sys.argv) > 1 \
        else os.path.join(here, "xyz_files_complex_nature")

    idxs = numeric_gro_stems(in_dir)
    if not idxs:
        print(f"ОШИБКА: в {in_dir}/ не найдено <idx>.gro")
        sys.exit(1)

    print(f"{in_dir}/  ->  <idx>_complex.xyz")
    for idx in idxs:
        gro_path = os.path.join(in_dir, f"{idx}.gro")
        out_path = os.path.join(in_dir, f"{idx}_complex.xyz")
        n_mol, n_at = convert(gro_path, out_path)
        print(f"  [{idx}] {n_mol} молекул, {n_at} атомов -> {os.path.basename(out_path)}")


if __name__ == "__main__":
    main()
