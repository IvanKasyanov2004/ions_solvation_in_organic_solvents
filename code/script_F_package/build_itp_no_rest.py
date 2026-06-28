import sys
import os

# =====================================
# Параметры Li+ берём из переменных окружения, если они заданы.
# Иначе — fallback на старые значения (для совместимости).
# =====================================
LI_SIGMA   = os.environ.get("LI_SIGMA",   "1.39e-01")     # нм
LI_EPSILON = os.environ.get("LI_EPSILON", "0.61500e+01")  # кДж/моль
LI_CHARGE  = os.environ.get("LI_CHARGE",  "1.000")        # заряд

LI_ATOMTYPE_LINE = (
    f"Li+   Li+   6.94100     {LI_CHARGE}       A    "
    f"{LI_SIGMA}  {LI_EPSILON}"
)

file_Molid = sys.argv[1]
file = open(file_Molid, 'r')

k = 0
min_q = 10000
n_min = 0
skip_defaults = False

for line in file:
    # перед moleculetype вставляем Li+ atomtype
    if len(line.split()) > 1:
        if line.split()[1] == 'moleculetype':
            print(LI_ATOMTYPE_LINE)

    # находим атом с минимальным зарядом
    if len(line.split()) > 3:
        if len(line.split()[1]) > 1 and line.split()[1][0] == 'o' and line.split()[1][1] == 'p':
            if float(line.split()[6]) < min_q:
                min_q = float(line.split()[6])
                n_min = k
            k += 1

    # пропускаем секцию [ defaults ] — она уже есть в .top
    if '[ defaults ]' in line or line.strip().startswith('[ defaults ]'):
        skip_defaults = True

    if skip_defaults:
        if line.strip().startswith('[') and 'defaults' not in line:
            skip_defaults = False

    if not skip_defaults:
        print(line.rstrip('\n'))
