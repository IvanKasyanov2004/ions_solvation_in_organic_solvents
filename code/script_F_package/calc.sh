#!/bin/bash
# подключаем GROMACS и выбираем python (универсально мак/кластер)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/setup_env.sh"

# параметры Li+ — пробрасываются в Python-скрипты build_itp*.py
# через export. Если переменные не заданы извне, ставим дефолтные NPT-значения.
export LI_SIGMA="${LI_SIGMA:-1.39e-01}"
export LI_EPSILON="${LI_EPSILON:-0.61500e+01}"
export LI_CHARGE="${LI_CHARGE:-1.000}"

# =====================================
# ЛОГИРОВАНИЕ
# =====================================

LOG_FILE="calc.log"
# сдвигаем старый лог: #calc.log# удаляем, calc.log → #calc.log#
if [ -f "#${LOG_FILE}#" ]; then rm "#${LOG_FILE}#"; fi
if [ -f "${LOG_FILE}" ]; then mv "${LOG_FILE}" "#${LOG_FILE}#"; fi
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "Лог записывается в ${LOG_FILE}"
echo "Начало расчёта: $(date)"
echo "Li params:    σ=${LI_SIGMA}  ε=${LI_EPSILON}  q=${LI_CHARGE}"
echo "====================================="

# =====================================
# ПАРАМЕТРЫ
# =====================================

n2=0
item=data
item2=data

# вычисляем n1 исходя из числа атомов (~1000 атомов суммарно)
N_ATOMS=$(sed -n '2p' ${item}.gro | tr -d ' ')
n1=$(( 1000 / N_ATOMS ))
if [ ${n1} -lt 20 ]; then n1=20; fi

# размер начального бокса
size=$(${PY} -c "import math; print(f'{max(3.0, (${n1} * ${N_ATOMS} * 0.03)**(1/3)):.1f}')")

echo "Число атомов в молекуле: ${N_ATOMS}"
echo "n1 = ${n1}"
echo "Начальный размер бокса: ${size} нм"

# =====================================
# ПОДГОТОВКА ТОПОЛОГИИ (один раз — одна молекула)
# =====================================

${PY} make_TOP_auto_nr.py data data ${n1} ${n2}
${PY} build_itp_no_rest.py ${item}.itp > ${item}_rest1.itp
${PY} build_itp.py ${item}.itp > ${item}_1.itp

# =====================================
# ФУНКЦИЯ ОДНОГО ЗАПУСКА
# run_single <номер_запуска> <seed_box> <seed_li>
# =====================================

run_single() {
    local RUN=$1
    local SEED_BOX=$2
    local SEED_LI=$3
    local DIR="run${RUN}"

    echo ""
    echo "====================================="
    echo "ЗАПУСК ${RUN} (seed_box=${SEED_BOX}, seed_li=${SEED_LI})"
    echo "====================================="

    mkdir -p ${DIR}

    # --- сборка бокса ---
    gmx insert-molecules \
        -ci ${item}.gro -seed ${SEED_BOX} \
        -nmol ${n1} -box ${size} ${size} ${size} \
        -try 10000 -o ${DIR}/box_${item}.gro

    cp ${DIR}/box_${item}.gro ${DIR}/box_${item}_${item2}.gro

    gmx insert-molecules \
        -ci Li.gro -seed ${SEED_LI} -nmol 1 \
        -f ${DIR}/box_${item}.gro \
        -try 10000 -o ${DIR}/box_with_ion_${item}_${item2}.gro

    # --- минимизация ---
    local T_MIN_START=$(date +%s)

    gmx grompp \
        -f min.mdp \
        -c ${DIR}/box_with_ion_${item}_${item2}.gro \
        -maxwarn 10000 \
        -p ${item}_${item2}.top \
        -o ${DIR}/min_${item}_${item2}.tpr

    gmx mdrun -deffnm ${DIR}/min_${item}_${item2} ${GMX_MDRUN_MIN_FLAGS}

    local T_MIN_END=$(date +%s)
    local TIME_MIN=$(( T_MIN_END - T_MIN_START ))

    # --- NPT ---
    local T_NPT_START=$(date +%s)

    gmx grompp \
        -f npt_0.mdp \
        -c ${DIR}/min_${item}_${item2}.gro \
        -p ${item}_${item2}_rest1.top \
        -maxwarn 10000 \
        -o ${DIR}/test_${item}_${item2}.tpr

    gmx mdrun -deffnm ${DIR}/test_${item}_${item2} ${GMX_MDRUN_NPT_FLAGS}

    local T_NPT_END=$(date +%s)
    local TIME_NPT=$(( T_NPT_END - T_NPT_START ))

    # --- центрирование ---
    echo "Центрирование run${RUN}..."

    echo -e "Li+\nSystem" | gmx trjconv \
        -s ${DIR}/test_${item}_${item2}.tpr \
        -f ${DIR}/test_${item}_${item2}.gro \
        -o ${DIR}/test_${item}_${item2}_centered.gro \
        -center -pbc mol

    echo -e "Li+\nSystem" | gmx trjconv \
        -s ${DIR}/test_${item}_${item2}.tpr \
        -f ${DIR}/test_${item}_${item2}.trr \
        -o ${DIR}/test_${item}_${item2}_centered.trr \
        -center -pbc mol

    # --- термодинамика ---
    local EDR="${DIR}/test_${item}_${item2}.edr"
    local AVG_FROM=125  # вторая половина 250 пс

    extract_avg_std() {
        local qty=$1 edr=$2 from=$3 tmp="tmp_${qty}_${RUN}.xvg"
        printf "${qty}\n0\n" | gmx energy -f "${edr}" -o "${tmp}" -b "${from}" > /dev/null 2>&1
        ${PY} -c "
import numpy as np
data=[]
with open('${tmp}') as f:
    for line in f:
        if line.startswith(('#','@')): continue
        p=line.split()
        if len(p)>=2: data.append(float(p[1]))
arr=np.array(data) if data else np.array([0])
print(f'{np.mean(arr):.4f} {np.std(arr):.4f}')
"
        rm -f "${tmp}"
    }

    local READ_TEMP=$(extract_avg_std "Temperature" "${EDR}" "${AVG_FROM}")
    local READ_PRES=$(extract_avg_std "Pressure"    "${EDR}" "${AVG_FROM}")
    local READ_DENS=$(extract_avg_std "Density"     "${EDR}" "${AVG_FROM}")
    local READ_VOL=$(extract_avg_std  "Volume"      "${EDR}" "${AVG_FROM}")

    # --- краткий лог запуска ---
    cat > ${DIR}/summary_run${RUN}.log << EOF
# Краткий лог запуска ${RUN}
# $(date)

n_atoms_molecule    ${N_ATOMS}
n1                  ${n1}
box_size_initial    ${size}
seed_box            ${SEED_BOX}
seed_li             ${SEED_LI}

temperature_avg     $(echo ${READ_TEMP} | awk '{print $1}')   K
temperature_std     $(echo ${READ_TEMP} | awk '{print $2}')   K
pressure_avg        $(echo ${READ_PRES} | awk '{print $1}')   bar
pressure_std        $(echo ${READ_PRES} | awk '{print $2}')   bar
density_avg         $(echo ${READ_DENS} | awk '{print $1}')   kg/m³
density_std         $(echo ${READ_DENS} | awk '{print $2}')   kg/m³
volume_avg          $(echo ${READ_VOL}  | awk '{print $1}')   nm³
volume_std          $(echo ${READ_VOL}  | awk '{print $2}')   nm³

time_minimization   ${TIME_MIN}   s
time_npt            ${TIME_NPT}   s
EOF

    echo "Запуск ${RUN} завершён. Лог: ${DIR}/summary_run${RUN}.log"
}

# =====================================
# ДВА НЕЗАВИСИМЫХ ЗАПУСКА
# =====================================

TIME_TOTAL_START=$(date +%s)

run_single 1 632 1
run_single 2 917 42

TIME_TOTAL_END=$(date +%s)
TIME_TOTAL=$(( TIME_TOTAL_END - TIME_TOTAL_START ))

# =====================================
# ИТОГОВЫЙ КРАТКИЙ ЛОГ
# =====================================

cat > summary.log << EOF
# Итоговый лог расчёта
# $(date)

n_atoms_molecule    ${N_ATOMS}
n1                  ${n1}

time_total          ${TIME_TOTAL}   s
time_analysis       N/A

run1_summary        run1/summary_run1.log
run2_summary        run2/summary_run2.log
best_run            N/A  (определяется в analyze_shell.sh)
EOF

echo ""
echo "====================================="
echo "Оба запуска завершены за ${TIME_TOTAL} с"
echo "Запускай: ./analyze_shell.sh"
echo "====================================="
echo "Конец расчёта: $(date)"
