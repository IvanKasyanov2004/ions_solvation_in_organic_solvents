import sys
import os

# =====================================
# Параметры Li+ берём из переменных окружения, если они заданы.
# Иначе — fallback на старые значения (для совместимости со старым workflow).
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

skip_defaults = False

for line in file:
    # перед moleculetype вставляем Li+ atomtype
    if len(line.split()) > 1:
        if line.split()[1] == 'moleculetype':
            print(LI_ATOMTYPE_LINE)

    # пропускаем секцию [ defaults ] — она уже есть в .top
    if '[ defaults ]' in line or line.strip().startswith('[ defaults ]'):
        skip_defaults = True

    # секция [ defaults ] заканчивается когда начинается следующая секция
    if skip_defaults:
        if line.strip().startswith('[') and 'defaults' not in line:
            skip_defaults = False

    if not skip_defaults:
        print(line.rstrip('\n'))
