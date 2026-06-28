#!/usr/bin/env python3
"""
extract_one_molecule.py

Для каждой числовой папки (0, 1, 2, ...) внутри указанной папки результатов
берёт файл em_cluster_4.gro (комплекс: Li+ и несколько молекул в его
окружении), находит атом F, ближайший к Li, определяет молекулу, которой
этот F принадлежит, и сохраняет ТОЛЬКО эту молекулу + атом Li в .xyz-файл
в указанной выходной папке.

Особенности:
  - папки-индексы определяются автоматически (любые числовые подпапки),
    поэтому скрипт одинаково работает и для 0..30, и для 0..692, и т.д.;
  - расстояния считаются с учётом периодических границ (PBC), как и в .gro,
    чтобы молекула на краю ящика не давала ложно большое расстояние;
  - Li в .xyz называется именно "Li" (а не "L");
  - порядок в .xyz: сначала атомы выбранной молекулы, потом Li.

Запуск:
    python3 extract_one_molecule.py <папка_результатов> [выходная_папка]

Примеры:
    # nature-набор (выходная папка по умолчанию выведется из имени):
    python3 extract_one_molecule_nature.py results_nature_sigma0.1400_eps1.6740_q0.780

    # обычный набор, 0..692, с явной выходной папкой:
    python3 extract_one_molecule_nature.py results_sigma0.1400_eps1.6740_q0.780 \\
            xyz_files_one_molecule_sigma0.1400_eps1.6740_q0.780

Если выходная папка не указана, она строится как
"xyz_files_one_molecule_<остаток_имени_после_results_>".
"""

import sys
import os
import math

# двухбуквенные элементы — на случай если в системе появятся другие атомы
TWO_LETTER = {"CL", "BR", "MG", "ZN", "FE", "CA", "NA", "LI", "SI", "AL"}


def element_from_name(atom_name):
    """Имя атома из .gro -> химический элемент.

    Li+ / Li -> Li (исправляет старый баг, когда получалось "L").
    F07, F0E -> F;  C01, C0A -> C;  O00, O0B -> O;  H0H -> H.

    ВАЖНО: имена атомов hex-индексированы (C0A, F0E, O0B), поэтому
    двухбуквенные элементы определяем по ПЕРВЫМ ДВУМ СИМВОЛАМ имени
    (как в gro_to_xyz.py), а не по «выдернутым» буквам — иначе C0A
    ошибочно станет Ca, а F0E — Fe.
    """
    name = atom_name.strip()
    if not name:
        return name
    if name[:2].upper() in TWO_LETTER:
        return name[:2].capitalize()
    # первый алфавитный символ имени
    for ch in name:
        if ch.isalpha():
            return ch.upper()
    return name


def parse_gro(gro_path):
    """Читает .gro. Возвращает (atoms, box).

    atoms — список словарей: resid (int), resname, name, element, x,y,z (нм).
    box   — (lx, ly, lz) в нм (для кубического ящика берём диагональ).
    """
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
                "resid": resid,
                "resname": resname,
                "name": name,
                "element": element_from_name(name),
                "x": x, "y": y, "z": z,
            })
        box_line = f.readline().split()
        box = (float(box_line[0]), float(box_line[1]), float(box_line[2]))
    return atoms, box


def min_image_dist(a, b, box):
    """Расстояние между атомами a и b с учётом PBC (нм)."""
    d2 = 0.0
    for k, L in zip(("x", "y", "z"), box):
        d = a[k] - b[k]
        d -= L * round(d / L)              # минимальный образ
        d2 += d * d
    return math.sqrt(d2)


def process_one(gro_path, out_path):
    """Обрабатывает один em_cluster_4.gro -> out_path (.xyz)."""
    atoms, box = parse_gro(gro_path)

    # --- атом Li ---
    li_atoms = [a for a in atoms if a["element"] == "Li"]
    if len(li_atoms) != 1:
        raise ValueError(
            f"ожидался ровно один Li, найдено {len(li_atoms)} в {gro_path}"
        )
    li = li_atoms[0]

    # --- все F-атомы (имя начинается с F, вторая буква не строчная,
    #     чтобы не спутать с Fe и т.п.) ---
    f_atoms = [
        a for a in atoms
        if a["name"].startswith("F")
        and (len(a["name"]) == 1 or not a["name"][1].islower())
        and a["element"] == "F"
    ]
    if not f_atoms:
        raise ValueError(f"в {gro_path} не найдено ни одного F-атома")

    # --- сортируем F по возрастанию расстояния до Li (с PBC) ---
    f_sorted = sorted(f_atoms, key=lambda a: min_image_dist(a, li, box))
    closest_f = f_sorted[0]
    target_resid = closest_f["resid"]
    r_closest = min_image_dist(closest_f, li, box)

    # --- атомы выбранной молекулы (по resid ближайшего F) ---
    mol_atoms = [a for a in atoms if a["resid"] == target_resid
                 and a["element"] != "Li"]

    # --- разворачиваем молекулу к тому же образу, что и Li, чтобы
    #     координаты в .xyz были связной геометрией (без разрыва по PBC) ---
    def unwrap(a):
        coords = {}
        for k, L in zip(("x", "y", "z"), box):
            d = a[k] - li[k]
            d -= L * round(d / L)
            coords[k] = li[k] + d
        return coords

    # --- запись .xyz: сначала молекула, потом Li ---
    out_atoms = []
    for a in mol_atoms:
        c = unwrap(a)
        out_atoms.append((a["element"], c["x"], c["y"], c["z"]))
    out_atoms.append(("Li", li["x"], li["y"], li["z"]))

    title = (f"Li + closest-F molecule (resid {target_resid}, "
             f"F atom {closest_f['name']}, r_LiF={r_closest*10:.3f} A)")

    with open(out_path, "w") as f:
        f.write(f"{len(out_atoms)}\n")
        f.write(f"{title}\n")
        for el, x, y, z in out_atoms:
            # нм -> Å, как в gro_to_xyz.py
            f.write(f"{el:<4}  {x*10:10.5f}  {y*10:10.5f}  {z*10:10.5f}\n")

    return target_resid, closest_f["name"], r_closest * 10, len(mol_atoms)


def default_out_dir(results_dir):
    """xyz_files_one_molecule_<остаток имени после 'results_'>."""
    base = os.path.basename(results_dir.rstrip("/"))
    suffix = base[len("results_"):] if base.startswith("results_") else base
    return f"xyz_files_one_molecule_{suffix}"


def numeric_subdirs(results_dir):
    """Список числовых подпапок (0,1,2,...), отсортированный по числу.

    Пропускает не-числовые имена и служебные папки вида #N#.
    """
    idxs = []
    for entry in os.listdir(results_dir):
        if entry.isdigit() and os.path.isdir(os.path.join(results_dir, entry)):
            idxs.append(int(entry))
    return sorted(idxs)


def main():
    if len(sys.argv) < 2:
        print("Использование: python3 extract_one_molecule_nature.py "
              "<папка_результатов> [выходная_папка]")
        sys.exit(1)

    results_dir = sys.argv[1].rstrip("/")
    out_dir = (sys.argv[2].rstrip("/") if len(sys.argv) > 2
               else default_out_dir(results_dir))

    if not os.path.isdir(results_dir):
        print(f"ОШИБКА: папка {results_dir} не найдена")
        sys.exit(1)

    indices = numeric_subdirs(results_dir)
    if not indices:
        print(f"ОШИБКА: в {results_dir}/ не найдено числовых подпапок")
        sys.exit(1)

    os.makedirs(out_dir, exist_ok=True)

    print("=" * 60)
    print(f"{results_dir}/  ->  {out_dir}/")
    print(f"найдено числовых папок: {len(indices)} "
          f"(от {indices[0]} до {indices[-1]})")
    print("=" * 60)

    success = 0
    failed = 0
    width = len(str(indices[-1]))                 # выравнивание номеров в логе

    for idx in indices:
        gro_path = os.path.join(results_dir, str(idx), "em_cluster_4.gro")
        if not os.path.isfile(gro_path):
            print(f"  [{idx:>{width}}] нет файла {gro_path} — пропуск")
            failed += 1
            continue
        out_path = os.path.join(out_dir, f"{idx}_one_molecule.xyz")
        try:
            resid, fname, r, n = process_one(gro_path, out_path)
            print(f"  [{idx:>{width}}] ближайший F={fname} (resid {resid}, "
                  f"r={r:.3f} A) -> {out_path}  ({n} атомов молекулы + Li)")
            success += 1
        except Exception as e:
            print(f"  [{idx:>{width}}] ОШИБКА: {e}")
            failed += 1

    print("-" * 60)
    print(f"Готово: {success} успешно, {failed} пропущено/с ошибкой")


if __name__ == "__main__":
    main()
