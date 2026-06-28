#!/usr/bin/env python3
"""
check_shell.py — проверка нормальности координационной оболочки Li+

Читает em_cluster_4.gro (минимизированный кластер после analyze_shell.sh),
определяет атомы первой координационной сферы методом гэпа,
строит словарь связывания и проверяет нормальность оболочки.

Запуск: python3 check_shell.py [папка_молекулы]
По умолчанию: текущая папка (.)
"""

import sys
import os
import numpy as np
from collections import defaultdict

# =====================================================
# ПАРАМЕТРЫ — МЕНЯЙ ЗДЕСЬ
# =====================================================

# Критерий гэпа — первая группа заканчивается когда выполняется
# хотя бы одно из двух условий:
GAP_ABSOLUTE_NM  = 0.05   # абсолютный скачок расстояния (нм)
GAP_RELATIVE     = 1.3    # относительный скачок: d[i+1] / d[i] > этого значения

# Критерий нормальности оболочки:
SHELL_MIN_ATOMS  = 4      # минимальное число атомов связывания
SHELL_MAX_ATOMS  = 6      # максимальное число атомов связывания

# Какой кластер анализировать (0..4):
CLUSTER_IDX      = 4

# =====================================================

# атомы которые НЕ считаются связывающими
SKIP_ELEMENTS = {"C", "H"}

def get_element(atom_name):
    """Извлекает символ элемента из имени атома GROMACS (например O04 → O)."""
    name = atom_name.strip()
    # убираем цифры с конца
    elem = ""
    for ch in name:
        if ch.isalpha():
            elem += ch
        else:
            break
    if len(elem) >= 2:
        # двухбуквенные элементы: Cl, Br, Na и т.д.
        two = elem[:2].capitalize()
        if two in ("Cl", "Br", "Na", "Mg", "Zn", "Fe", "Ca"):
            return two
    return elem[0].upper() if elem else "?"

def parse_gro(filepath):
    """
    Читает .gro файл, возвращает список:
    [(atom_name, resid, resname, x, y, z), ...]
    координаты в нм
    """
    atoms = []
    with open(filepath) as f:
        f.readline()  # заголовок
        n = int(f.readline().strip())
        for _ in range(n):
            line = f.readline()
            resid    = int(line[0:5].strip())
            resname  = line[5:10].strip()
            atom_name = line[10:15].strip()
            x = float(line[20:28])
            y = float(line[28:36])
            z = float(line[36:44])
            atoms.append((atom_name, resid, resname, x, y, z))
    return atoms

# =====================================================
# АРГУМЕНТЫ
# =====================================================

work_dir = sys.argv[1].rstrip("/") if len(sys.argv) > 1 else "."

def wp(f):
    return os.path.join(work_dir, f)

cluster_gro = wp(f"em_cluster_{CLUSTER_IDX}.gro")

if not os.path.isfile(cluster_gro):
    print(f"ERROR: не найден файл {cluster_gro}")
    print("       Сначала запусти analyze_shell.sh")
    sys.exit(1)

print("=" * 50)
print(f"check_shell.py: {work_dir}")
print("=" * 50)

# =====================================================
# ШАГ 1. ЧИТАЕМ КЛАСТЕР
# =====================================================

print(f"\n[1] Читаем {cluster_gro}...")

atoms = parse_gro(cluster_gro)

# находим Li+
li_pos = None
for atom_name, resid, resname, x, y, z in atoms:
    if atom_name == "Li+" or resname == "Li+":
        li_pos = np.array([x, y, z])
        break

if li_pos is None:
    print("ERROR: ион Li+ не найден в кластере")
    sys.exit(1)

print(f"  Li+ найден на позиции {li_pos} нм")
print(f"  Всего атомов в кластере: {len(atoms)}")

# =====================================================
# ШАГ 2. РАССТОЯНИЯ ОТ Li ДО НЕ-C/НЕ-H АТОМОВ
# =====================================================

print("\n[2] Считаем расстояния от Li до не-C/не-H атомов...")

candidates = []
for atom_name, resid, resname, x, y, z in atoms:
    if atom_name == "Li+" or resname == "Li+":
        continue
    elem = get_element(atom_name)
    if elem in SKIP_ELEMENTS:
        continue
    pos  = np.array([x, y, z])
    dist = np.linalg.norm(pos - li_pos)
    candidates.append((dist, atom_name, elem, resid, resname))

candidates.sort(key=lambda x: x[0])

print(f"  Не-C/не-H атомов: {len(candidates)}")
print(f"  Топ-10 ближайших:")
for dist, aname, elem, resid, resname in candidates[:10]:
    print(f"    {aname:6s} ({elem}) resid={resid:3d}  r={dist:.4f} нм")

# =====================================================
# ШАГ 3. МЕТОД ГЭПА — ПЕРВАЯ ГРУППА
# =====================================================

print(f"\n[3] Определяем первую группу (gap_abs={GAP_ABSOLUTE_NM} нм, gap_rel={GAP_RELATIVE})...")

if len(candidates) == 0:
    print("ERROR: нет не-C/не-H атомов в кластере")
    sys.exit(1)

first_group = [candidates[0]]

for i in range(1, len(candidates)):
    d_prev = candidates[i-1][0]
    d_curr = candidates[i][0]
    gap_abs = d_curr - d_prev
    gap_rel = d_curr / d_prev if d_prev > 0 else 999

    if gap_abs > GAP_ABSOLUTE_NM or gap_rel > GAP_RELATIVE:
        print(f"  Гэп найден между атомом {i} и {i+1}:")
        print(f"    d[{i}]={d_prev:.4f} нм, d[{i+1}]={d_curr:.4f} нм")
        print(f"    gap_abs={gap_abs:.4f} нм, gap_rel={gap_rel:.3f}")
        break
    first_group.append(candidates[i])

n_binding = len(first_group)
print(f"  Атомов в первой группе: {n_binding}")

# =====================================================
# ШАГ 4. СЛОВАРЬ И МАССИВ ТИПОВ
# =====================================================

print("\n[4] Строим словарь связывания...")

# binding_dict: {resid: [atom_name, ...]}
binding_dict = defaultdict(list)
binding_types = []

for dist, atom_name, elem, resid, resname in first_group:
    binding_dict[resid].append(atom_name)
    binding_types.append(elem)

binding_dict = dict(binding_dict)

print(f"  binding_types: {binding_types}")
print(f"  binding_dict:  {binding_dict}")

# =====================================================
# ШАГ 5. КРИТЕРИЙ НОРМАЛЬНОСТИ
# =====================================================

shell_ok = SHELL_MIN_ATOMS <= n_binding <= SHELL_MAX_ATOMS

print(f"\n[5] Проверка нормальности:")
print(f"  n_binding = {n_binding}")
print(f"  Норма: {SHELL_MIN_ATOMS} ≤ n ≤ {SHELL_MAX_ATOMS}")
print(f"  shell_ok = {shell_ok}")

if not shell_ok:
    if n_binding < SHELL_MIN_ATOMS:
        print(f"  ВНИМАНИЕ: слишком мало атомов связывания ({n_binding} < {SHELL_MIN_ATOMS})")
    else:
        print(f"  ВНИМАНИЕ: слишком много атомов связывания ({n_binding} > {SHELL_MAX_ATOMS})")

# =====================================================
# ШАГ 6. СОХРАНЯЕМ shell_check.log
# =====================================================

# форматируем словарь в читаемый вид: {2: [O01, O05], 4: [N03]}
def format_dict(d):
    parts = []
    for k in sorted(d.keys()):
        atoms_str = ", ".join(d[k])
        parts.append(f"{k}: [{atoms_str}]")
    return "{" + ", ".join(parts) + "}"

# форматируем массив типов: [O, O, N, N]
def format_list(lst):
    return "[" + ", ".join(lst) + "]"

log_path = wp("shell_check.log")
with open(log_path, "w") as f:
    f.write(f"cluster_idx           {CLUSTER_IDX}\n")
    f.write(f"shell_ok              {shell_ok}\n")
    f.write(f"n_binding_atoms       {n_binding}\n")
    f.write(f"binding_types         {format_list(binding_types)}\n")
    f.write(f"binding_dict          {format_dict(binding_dict)}\n")
    f.write(f"gap_absolute_nm       {GAP_ABSOLUTE_NM}\n")
    f.write(f"gap_relative          {GAP_RELATIVE}\n")
    f.write(f"shell_min_atoms       {SHELL_MIN_ATOMS}\n")
    f.write(f"shell_max_atoms       {SHELL_MAX_ATOMS}\n")
    # все расстояния первой группы для диагностики
    f.write(f"\n# первая группа атомов:\n")
    f.write(f"# {'atom':8s}  {'elem':4s}  {'resid':6s}  {'dist_nm':8s}\n")
    for dist, aname, elem, resid, resname in first_group:
        f.write(f"# {aname:8s}  {elem:4s}  {resid:6d}  {dist:.4f}\n")

print(f"\nРезультат сохранён: {log_path}")
print(f"shell_ok={shell_ok}, n_binding={n_binding}, types={format_list(binding_types)}")