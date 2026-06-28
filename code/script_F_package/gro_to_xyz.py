#!/usr/bin/env python3
"""
Конвертация .gro в .xyz
Использование: python3 gro_to_xyz.py input.gro output.xyz
"""

import sys

def gro_to_xyz(gro_path, xyz_path):
    atoms = []
    with open(gro_path) as f:
        title = f.readline().strip()
        n_atoms = int(f.readline().strip())
        for _ in range(n_atoms):
            line = f.readline()
            # формат .gro: resid resname atomname atomid x y z (нм)
            atom_name = line[10:15].strip()
            x = float(line[20:28]) * 10  # нм → Å
            y = float(line[28:36]) * 10
            z = float(line[36:44]) * 10
            # берём только первый символ имени атома как элемент
            element = ''.join(filter(str.isalpha, atom_name))[0].upper()
            # исключение: двухбуквенные элементы (Cl, Br и др.)
            if len(atom_name) >= 2 and atom_name[:2].upper() in ('CL', 'BR', 'MG', 'ZN', 'FE', 'CA', 'NA'):
                element = atom_name[:2].capitalize()
            atoms.append((element, x, y, z))

    with open(xyz_path, 'w') as f:
        f.write(f"{len(atoms)}\n")
        f.write(f"{title}\n")
        for element, x, y, z in atoms:
            f.write(f"{element:<4}  {x:10.5f}  {y:10.5f}  {z:10.5f}\n")

    print(f"Конвертировано {len(atoms)} атомов: {gro_path} → {xyz_path}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Использование: python3 gro_to_xyz.py input.gro output.xyz")
        sys.exit(1)
    gro_to_xyz(sys.argv[1], sys.argv[2])
