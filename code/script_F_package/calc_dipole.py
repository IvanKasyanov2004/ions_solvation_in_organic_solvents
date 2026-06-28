#!/usr/bin/env python3
"""
calc_dipole.py — расчёт дипольного момента молекулы и минимального заряда атома

Читает data.itp (заряды) и data.gro (координаты),
считает дипольный момент и находит атом с наибольшим отрицательным зарядом.

Запуск: python3 calc_dipole.py [папка_молекулы]
По умолчанию: текущая папка (.)

Результат: dipole.log
"""

import sys
import os
import numpy as np

# =====================================================
# КОНСТАНТЫ
# =====================================================

# 1 e·нм = 48.0321 Дебай
E_NM_TO_DEBYE = 48.0321

# =====================================================
# АРГУМЕНТЫ
# =====================================================

work_dir = sys.argv[1].rstrip("/") if len(sys.argv) > 1 else "."

def wp(f):
    return os.path.join(work_dir, f)

itp_path = wp("data.itp")
gro_path = wp("data.gro")

for f in [itp_path, gro_path]:
    if not os.path.isfile(f):
        print(f"ERROR: не найден файл {f}")
        sys.exit(1)

print("=" * 50)
print(f"calc_dipole.py: {work_dir}")
print("=" * 50)

# =====================================================
# ШАГ 1. ЧИТАЕМ ЗАРЯДЫ ИЗ data.itp
# =====================================================

print("\n[1] Читаем заряды из data.itp...")

charges    = {}   # {atom_nr: charge}
atom_names = {}   # {atom_nr: atom_name}

in_atoms = False
with open(itp_path) as f:
    for line in f:
        stripped = line.strip()

        if stripped.startswith("[ atoms ]") or stripped.startswith("[atoms]"):
            in_atoms = True
            continue

        # следующая секция — выходим
        if in_atoms and stripped.startswith("[") and "atoms" not in stripped:
            in_atoms = False
            continue

        if not in_atoms:
            continue

        # пропускаем комментарии и пустые строки
        if not stripped or stripped.startswith(";"):
            continue

        parts = stripped.split()
        if len(parts) < 7:
            continue

        try:
            atom_nr   = int(parts[0])
            atom_name = parts[4]     # колонка atom
            charge    = float(parts[6])
            charges[atom_nr]    = charge
            atom_names[atom_nr] = atom_name
        except (ValueError, IndexError):
            continue

n_atoms_itp = len(charges)
print(f"  Атомов из .itp: {n_atoms_itp}")

if n_atoms_itp == 0:
    print("ERROR: не найдено ни одного атома в секции [ atoms ]")
    sys.exit(1)

# =====================================================
# ШАГ 2. ЧИТАЕМ КООРДИНАТЫ ИЗ data.gro
# =====================================================

print("[2] Читаем координаты из data.gro...")

coords = {}   # {atom_nr: np.array([x, y, z])}  в нм

with open(gro_path) as f:
    f.readline()             # заголовок
    n_gro = int(f.readline().strip())

    for i in range(1, n_gro + 1):
        line = f.readline()
        atom_name_gro = line[10:15].strip()
        x = float(line[20:28])
        y = float(line[28:36])
        z = float(line[36:44])
        coords[i] = np.array([x, y, z])

print(f"  Атомов из .gro: {len(coords)}")

# =====================================================
# ШАГ 3. ПРОВЕРЯЕМ СОВПАДЕНИЕ
# =====================================================

common = set(charges.keys()) & set(coords.keys())
if len(common) != n_atoms_itp:
    print(f"  WARNING: .itp содержит {n_atoms_itp} атомов, "
          f"совпадает с .gro только {len(common)}")

# =====================================================
# ШАГ 4. ДИПОЛЬНЫЙ МОМЕНТ
# =====================================================

print("[3] Считаем дипольный момент...")

# центр масс (приближённо — как среднее координат, т.к. масс нет в gro)
# для дипольного момента молекулы центр выбора не влияет если суммарный заряд = 0
# но на всякий случай берём центр зарядов

total_charge = sum(charges[i] for i in common)
print(f"  Суммарный заряд молекулы: {total_charge:.6f} e")

# дипольный момент: p = sum(q_i * r_i)
dipole = np.zeros(3)
for i in common:
    dipole += charges[i] * coords[i]   # e * нм

# модуль в е·нм и в Дебаях
dipole_enm    = np.linalg.norm(dipole)
dipole_debye  = dipole_enm * E_NM_TO_DEBYE

print(f"  Дипольный момент: {dipole_enm:.4f} е·нм  =  {dipole_debye:.4f} Дебай")
print(f"  Компоненты (е·нм): px={dipole[0]:.4f}, py={dipole[1]:.4f}, pz={dipole[2]:.4f}")

# =====================================================
# ШАГ 5. АТОМ С МИНИМАЛЬНЫМ ЗАРЯДОМ
# =====================================================

print("[4] Ищем атом с наибольшим отрицательным зарядом...")

min_charge_nr   = min(common, key=lambda i: charges[i])
min_charge_val  = charges[min_charge_nr]
min_charge_name = atom_names[min_charge_nr]

print(f"  Атом: {min_charge_name} (nr={min_charge_nr}), заряд={min_charge_val:.4f} e")

# =====================================================
# ШАГ 6. СОХРАНЯЕМ dipole.log
# =====================================================

log_path = wp("dipole.log")
with open(log_path, "w") as f:
    f.write(f"dipole_enm            {dipole_enm:.6f}\n")
    f.write(f"dipole_debye          {dipole_debye:.6f}\n")
    f.write(f"dipole_px_enm         {dipole[0]:.6f}\n")
    f.write(f"dipole_py_enm         {dipole[1]:.6f}\n")
    f.write(f"dipole_pz_enm         {dipole[2]:.6f}\n")
    f.write(f"total_charge          {total_charge:.6f}\n")
    f.write(f"min_charge_atom       {min_charge_name}\n")
    f.write(f"min_charge_value      {min_charge_val:.6f}\n")
    f.write(f"min_charge_atom_nr    {min_charge_nr}\n")

print(f"\nРезультат сохранён: {log_path}")
print(f"  dipole = {dipole_debye:.4f} Дебай")
print(f"  min_charge_atom = {min_charge_name} ({min_charge_val:.4f} e)")