# builds .top file
import sys

n1 = int(sys.argv[3])
n2 = int(sys.argv[4])
ids = sys.argv[1]
ids2 = sys.argv[2]

# --- читаем имя молекулы из .itp ---
def get_mol_name(itp_path):
    with open(itp_path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if '[ moleculetype ]' in line or '[moleculetype]' in line:
            for j in range(i+1, len(lines)):
                stripped = lines[j].strip()
                if stripped and not stripped.startswith(';'):
                    return stripped.split()[0]
    return 'UNK'

mol_name  = get_mol_name(ids  + '.itp')
mol_name2 = get_mol_name(ids2 + '.itp')

print(f'build {ids}_{ids2}.top file with molecules {mol_name} {mol_name2}')

# --- data_data.top ---
f1 = open(ids + '_' + ids2 + '.top', 'w')
f1.write('[ defaults ]\n')
f1.write('; nbfunc        comb-rule       gen-pairs       fudgeLJ fudgeQQ\n')
f1.write('1               3               yes             0.5     0.5\n\n')
f1.write(f'#include "{ids}_1.itp"\n')
if ids != ids2:
    f1.write(f'#include "{ids2}_1.itp"\n\n')
f1.write('#include "Li_0.itp"\n')
f1.write(f'[system]\n{mol_name} {mol_name2} Li+\n\n')
if n1 != 0 and n2 != 0:
    f1.write(f'[molecules]\n{mol_name}        {n1}\n{mol_name2}        {n2}\nLi+        1')
elif n2 == 0:
    f1.write(f'[molecules]\n{mol_name}        {n1}\nLi+        1')
else:
    f1.write(f'[molecules]\n{mol_name2}        {n2}\nLi+        1')
f1.close()

# --- data_data_pot.top ---
f1 = open(ids + '_' + ids2 + '_pot.top', 'w')
f1.write('[ defaults ]\n')
f1.write('; nbfunc        comb-rule       gen-pairs       fudgeLJ fudgeQQ\n')
f1.write('1               3               yes             0.5     0.5\n\n')
f1.write(f'#include "{ids}_1.itp"\n')
if ids != ids2:
    f1.write(f'#include "{ids2}_1.itp"\n\n')
f1.write('#include "Li_0.itp"\n')
f1.write(f'[system]\n{mol_name} {mol_name2} Li+\n\n')
if n1 != 0 and n2 != 0:
    f1.write(f'[molecules]\n{mol_name}        {n1}\n{mol_name2}        {n2}\nLi+        1')
elif n2 == 0:
    f1.write(f'[molecules]\n{mol_name}        {n1}\nLi+        1')
else:
    f1.write(f'[molecules]\n{mol_name2}        {n2}\nLi+        1')
f1.close()

# --- data_data_rest1.top ---
f1 = open(ids + '_' + ids2 + '_rest1.top', 'w')
f1.write('[ defaults ]\n')
f1.write('; nbfunc        comb-rule       gen-pairs       fudgeLJ fudgeQQ\n')
f1.write('1               3               yes             0.5     0.5\n\n')
f1.write(f'#include "{ids}_rest1.itp"\n')
if ids != ids2:
    f1.write(f'#include "{ids2}_rest1.itp"\n\n')
f1.write('#include "Li_0.itp"\n')
f1.write(f'[system]\n{mol_name} {mol_name2} Li+\n\n')
if n1 != 0 and n2 != 0:
    f1.write(f'[molecules]\n{mol_name}        {n1}\n{mol_name2}        {n2}\nLi+        1')
elif n2 == 0:
    f1.write(f'[molecules]\n{mol_name}        {n1}\nLi+        1')
else:
    f1.write(f'[molecules]\n{mol_name2}        {n2}\nLi+        1')
f1.close()
