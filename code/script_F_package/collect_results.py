#!/usr/bin/env python3
"""
collect_results.py — собирает результаты всех расчётов в таблицу.

Параметры можно переопределить через env:
    RESULTS_DIR  (default: results)
    OUT_TXT      (default: <RESULTS_DIR>/results_table.txt)
    OUT_CSV      (default: <RESULTS_DIR>/results_table.csv)

Запуск:
    python3 collect_results.py
    RESULTS_DIR=results_sigma0.140_eps1.674_q1.000 python3 collect_results.py
"""

import os
import csv
import glob

RESULTS_DIR  = os.environ.get("RESULTS_DIR", "results")
OUT_TXT      = os.environ.get("OUT_TXT", os.path.join(RESULTS_DIR, "results_table.txt"))
OUT_CSV      = os.environ.get("OUT_CSV", os.path.join(RESULTS_DIR, "results_table.csv"))

# =====================================
# СТОЛБЦЫ ТАБЛИЦЫ
# =====================================

COLUMNS = [
    ("mol_idx",          "Индекс молекулы"),
    ("n_atoms",          "Атомов в молекуле"),
    ("n1",               "Молекул в системе (n1)"),
    ("li_sigma",         "σ Li (нм)"),
    ("li_epsilon",       "ε Li (кДж/моль)"),
    ("li_charge",        "q Li (e)"),
    ("closest_atom",     "Ближайший атом"),
    ("r_cut_nm",         "r_cut (нм)"),
    ("n_shell",          "Молекул в оболочке"),
    ("best_run",         "Лучший запуск"),
    ("E_Li_vacuum",      "E_Li_vac (кДж/моль)"),
    ("E_mol_vacuum",     "E_mol_vac (кДж/моль)"),
    ("avg_E_cluster",    "E_cluster ср (кДж/моль)"),
    ("avg_E_binding",    "E_binding ср (кДж/моль)"),
    ("dipole_debye",     "Диполь (Дебай)"),
    ("min_charge_atom",  "Атом мин. заряда"),
    ("min_charge_value", "Мин. заряд (e)"),
    ("shell_ok",         "Оболочка норм."),
    ("n_binding",        "Атомов связывания"),
    ("binding_types",    "Типы атомов"),
    ("binding_dict",     "Словарь связывания"),
    # ---------- F-блок ----------
    ("n_F_atoms_in_shell_residues", "F-атомов в молек. оболочки"),
    ("F_rdf_peak1_nm",            "F: 1-й лок. макс. (нм)"),
    ("min_Li_F_distance_nm",      "min Li-F (нм)"),
    ("status",           "Статус"),
]

COL_KEYS = [c[0] for c in COLUMNS]

# =====================================
# ЧИТАЕМ ДАННЫЕ ИЗ КАЖДОЙ ПАПКИ
# =====================================

def read_value(filepath, key):
    """Читает значение по ключу из лог-файла формата 'key  value'"""
    if not os.path.isfile(filepath):
        return None
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split()
            if len(parts) >= 2 and parts[0] == key:
                return parts[1]
    return None

rows = []

mol_dirs = sorted(glob.glob(os.path.join(RESULTS_DIR, "*")),
                  key=lambda p: int(os.path.basename(p))
                  if os.path.basename(p).isdigit() else 999999)

for mol_dir in mol_dirs:
    mol_idx = os.path.basename(mol_dir)

    if mol_idx.startswith("#"):
        continue
    if not os.path.isdir(mol_dir):
        continue

    row = {k: "-" for k in COL_KEYS}
    row["mol_idx"] = mol_idx

    # --- параметры Li из li_params.txt ---
    li_params = os.path.join(mol_dir, "li_params.txt")
    row["li_sigma"]   = read_value(li_params, "LI_SIGMA")   or "-"
    row["li_epsilon"] = read_value(li_params, "LI_EPSILON") or "-"
    row["li_charge"]  = read_value(li_params, "LI_CHARGE")  or "-"

    # --- данные о молекуле ---
    gro = os.path.join(mol_dir, "data.gro")
    if os.path.isfile(gro):
        with open(gro) as f:
            f.readline()
            row["n_atoms"] = f.readline().strip()

    # --- параметры расчёта из summary.log ---
    summary = os.path.join(mol_dir, "summary.log")
    row["n1"]       = read_value(summary, "n1")       or "-"
    row["best_run"] = read_value(summary, "best_run") or "-"

    # --- данные об оболочке из shell_info.log лучшего запуска ---
    best_run = row["best_run"]
    if best_run in ("run1", "run2"):
        shell_info = os.path.join(mol_dir, best_run, "shell_info.log")
        row["closest_atom"] = read_value(shell_info, "closest_atom_name") or "-"
        row["r_cut_nm"]     = read_value(shell_info, "r_cut_nm")          or "-"
        row["n_shell"]      = read_value(shell_info, "n_shell_molecules")  or "-"
        # F-блок
        row["n_F_atoms_in_shell_residues"] = read_value(shell_info, "n_F_atoms_in_shell_residues") or "-"
        row["F_rdf_peak1_nm"]              = read_value(shell_info, "F_rdf_peak1_nm")              or "-"
        row["min_Li_F_distance_nm"]        = read_value(shell_info, "min_Li_F_distance_nm")        or "-"

    # --- энергии из energies_binding.txt ---
    binding = os.path.join(mol_dir, "energies_binding.txt")
    row["E_Li_vacuum"]   = read_value(binding, "Li_vacuum")              or "-"
    row["E_mol_vacuum"]  = read_value(binding, "Mol_vacuum")             or "-"
    row["avg_E_cluster"] = read_value(binding, "Average_cluster_energy") or "-"
    row["avg_E_binding"] = read_value(binding, "Average_binding_energy") or "-"

    # --- данные из dipole.log ---
    dipole_log = os.path.join(mol_dir, "dipole.log")
    row["dipole_debye"]     = read_value(dipole_log, "dipole_debye")     or "-"
    row["min_charge_atom"]  = read_value(dipole_log, "min_charge_atom")  or "-"
    row["min_charge_value"] = read_value(dipole_log, "min_charge_value") or "-"

    # --- данные из shell_check.log ---
    check_log = os.path.join(mol_dir, "shell_check.log")
    row["shell_ok"]  = read_value(check_log, "shell_ok")        or "-"
    row["n_binding"] = read_value(check_log, "n_binding_atoms") or "-"

    if os.path.isfile(check_log):
        with open(check_log) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                if line.startswith("binding_types"):
                    row["binding_types"] = line.split(None, 1)[1].strip()
                elif line.startswith("binding_dict"):
                    row["binding_dict"] = line.split(None, 1)[1].strip()

    # --- статус ---
    if row["avg_E_binding"] != "-":
        row["status"] = "OK"
    elif os.path.isfile(os.path.join(mol_dir, "analyze.log")):
        row["status"] = "FAILED"
    elif os.path.isfile(os.path.join(mol_dir, "calc.log")):
        row["status"] = "CALC_DONE"
    else:
        row["status"] = "NOT_STARTED"

    rows.append(row)

if not rows:
    print(f"Нет данных в {RESULTS_DIR}/")
    exit(0)

# =====================================
# ЗАПИСЫВАЕМ TXT ТАБЛИЦУ
# =====================================

widths = {}
for key, label in COLUMNS:
    w = max(len(label), max(len(str(r[key])) for r in rows))
    widths[key] = w + 2

separator = "  ".join("-" * widths[key] for key, _ in COLUMNS)

os.makedirs(os.path.dirname(OUT_TXT) or ".", exist_ok=True)

with open(OUT_TXT, "w") as f:
    f.write("# " + "  ".join(f"{key:<{widths[key]}}" for key, _ in COLUMNS) + "\n")
    f.write("# " + "  ".join(f"{label:<{widths[key]}}" for key, label in COLUMNS) + "\n")
    f.write("# " + separator + "\n")
    for row in rows:
        line = "  ".join(f"{str(row[key]):<{widths[key]}}" for key, _ in COLUMNS)
        f.write(line + "\n")

# =====================================
# ЗАПИСЫВАЕМ CSV
# =====================================

with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=COL_KEYS, quoting=csv.QUOTE_ALL)
    writer.writeheader()
    writer.writerows(rows)

# =====================================
# СТАТИСТИКА
# =====================================

n_ok       = sum(1 for r in rows if r["status"] == "OK")
n_shell_ok = sum(1 for r in rows if r["shell_ok"] == "True")
n_failed   = sum(1 for r in rows if r["status"] == "FAILED")

print(f"RESULTS_DIR:   {RESULTS_DIR}")
print(f"TXT таблица:   {OUT_TXT}")
print(f"CSV таблица:   {OUT_CSV}")
print(f"Всего молекул:       {len(rows)}")
print(f"Расчёт OK:           {n_ok}")
print(f"Нормальная оболочка: {n_shell_ok}")
print(f"FAILED:              {n_failed}")
