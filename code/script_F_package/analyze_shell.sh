#!/bin/bash
# подключаем GROMACS и выбираем python (универсально мак/кластер)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/setup_env.sh"

# =====================================
# ЛОГИРОВАНИЕ
# =====================================

LOG_FILE="analyze.log"
if [ -f "#${LOG_FILE}#" ]; then rm "#${LOG_FILE}#"; fi
if [ -f "${LOG_FILE}" ]; then mv "${LOG_FILE}" "#${LOG_FILE}#"; fi
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "Лог записывается в ${LOG_FILE}"
echo "Начало анализа: $(date)"
echo "====================================="

item=data
item2=data
MIN_MDP="min_complex.mdp"

# =====================================
# ШАГ 1. ОПРЕДЕЛЯЕМ ОБОЛОЧКУ
# =====================================

echo ""
echo "[1] Определяем оболочку для run1..."
${PY} find_shell.py run1
if [ $? -ne 0 ]; then echo "ERROR: find_shell.py run1 failed"; exit 1; fi

echo ""
echo "[2] Определяем оболочку для run2..."
${PY} find_shell.py run2
if [ $? -ne 0 ]; then echo "ERROR: find_shell.py run2 failed"; exit 1; fi

# =====================================
# ШАГ 2. ВЫБИРАЕМ ЛУЧШИЙ ЗАПУСК
# =====================================

echo ""
echo "[3] Сравниваем оболочки..."

N_SHELL_1=$(grep "n_shell_molecules" run1/shell_info.log | awk '{print $2}')
N_SHELL_2=$(grep "n_shell_molecules" run2/shell_info.log | awk '{print $2}')

echo "  run1: n_shell = ${N_SHELL_1}"
echo "  run2: n_shell = ${N_SHELL_2}"

if [ "${N_SHELL_1}" -gt "${N_SHELL_2}" ]; then
    BEST_RUN="run1"
    N_SHELL=${N_SHELL_1}
    echo "  Выбираем run1 (больше молекул в оболочке)"

elif [ "${N_SHELL_2}" -gt "${N_SHELL_1}" ]; then
    BEST_RUN="run2"
    N_SHELL=${N_SHELL_2}
    echo "  Выбираем run2 (больше молекул в оболочке)"

else
    echo "  Одинаковое число молекул, сравниваем по энергии кластера..."

    compare_energy() {
        local run=$1
        local n=$2
        local top_tmp="${run}_compare.top"

        cp ${item}_${item2}.top ${top_tmp}
        # sed -i ведёт себя по-разному на Linux и macOS (BSD).
        # Используем sed без -i + tmp-файл — работает везде одинаково.
        sed -E "s/^(UNK[[:space:]]+)[0-9]+/\1${n}/" ${top_tmp} > ${top_tmp}.tmp \
            && mv ${top_tmp}.tmp ${top_tmp}

        gmx editconf -f ${run}/cluster_0.gro -o ${run}/box_compare.gro \
            -c -d 2.0 -bt cubic > /dev/null 2>&1

        gmx grompp -f ${MIN_MDP} -c ${run}/box_compare.gro \
            -p ${top_tmp} -o ${run}/em_compare.tpr \
            -maxwarn 5 > /dev/null 2>&1

        gmx mdrun -deffnm ${run}/em_compare -ntomp 1 > /dev/null 2>&1

        echo "Potential" | gmx energy -f ${run}/em_compare.edr \
            -o ${run}/pot_compare.xvg > /dev/null 2>&1

        grep -v "[@#]" ${run}/pot_compare.xvg | tail -1 | awk '{print $2}'
    }

    E1=$(compare_energy "run1" ${N_SHELL_1})
    E2=$(compare_energy "run2" ${N_SHELL_2})
    echo "  E_cluster_0 run1 = ${E1} kJ/mol"
    echo "  E_cluster_0 run2 = ${E2} kJ/mol"

    BETTER=$(${PY} -c "print('run1' if float('${E1}') < float('${E2}') else 'run2')")
    BEST_RUN=${BETTER}
    N_SHELL=${N_SHELL_1}
    echo "  Выбираем ${BEST_RUN} (ниже энергия кластера)"
fi

echo ""
echo "  ЛУЧШИЙ ЗАПУСК: ${BEST_RUN} (n_shell=${N_SHELL})"

# =====================================
# ШАГ 3. ТОПОЛОГИЯ КОМПЛЕКСА
# =====================================

echo ""
echo "[4] Подготовка топологии комплекса (N=${N_SHELL})..."

cp ${item}_${item2}.top complex.top
# sed -i ведёт себя по-разному на Linux и macOS — через tmp-файл переносимо
sed -E "s/^(UNK[[:space:]]+)[0-9]+/\1${N_SHELL}/" complex.top > complex.top.tmp \
    && mv complex.top.tmp complex.top

# =====================================
# ШАГ 4. МИНИМИЗАЦИЯ КЛАСТЕРОВ
# =====================================

echo ""
echo "[5] Минимизация кластеров из ${BEST_RUN}..."

rm -f energies_cluster.txt

for i in 0 1 2 3 4; do
    GRO_IN="${BEST_RUN}/cluster_${i}.gro"

    if [ ! -f "${GRO_IN}" ]; then
        echo "  WARNING: ${GRO_IN} не найден, пропускаем"
        continue
    fi

    echo "  --- cluster_${i} ---"

    gmx editconf -f ${GRO_IN} -o box_cluster_${i}.gro -c -d 2.0 -bt cubic

    gmx grompp -f ${MIN_MDP} -c box_cluster_${i}.gro \
        -p complex.top -o em_cluster_${i}.tpr -maxwarn 5

    gmx mdrun -deffnm em_cluster_${i} -ntomp 1

    echo "Potential" | gmx energy -f em_cluster_${i}.edr \
        -o pot_cluster_${i}.xvg > /dev/null 2>&1

    E=$(grep -v "[@#]" pot_cluster_${i}.xvg | tail -1 | awk '{print $2}')
    echo "  E_cluster_${i} = ${E} kJ/mol"
    echo "cluster_${i}  ${E}" >> energies_cluster.txt
done

# =====================================
# ШАГ 5. ЭНЕРГИЯ ИОНА В ВАКУУМЕ
# =====================================

echo ""
echo "[6] Энергия Li+ в вакууме..."

cat > li_vacuum.top << EOF
[ defaults ]
; nbfunc        comb-rule       gen-pairs       fudgeLJ fudgeQQ
1               3               yes             0.5     0.5

#include "${item}_1.itp"
#include "Li_0.itp"

[ system ]
Li in vacuum

[ molecules ]
Li+   1
EOF

gmx editconf -f Li.gro -o li_box.gro -c -d 2.0 -bt cubic
gmx grompp -f ${MIN_MDP} -c li_box.gro -p li_vacuum.top \
    -o em_li.tpr -maxwarn 5
gmx mdrun -deffnm em_li -ntomp 1

echo "Potential" | gmx energy -f em_li.edr -o pot_li.xvg > /dev/null 2>&1
E_LI=$(grep -v "[@#]" pot_li.xvg | tail -1 | awk '{print $2}')
echo "  E_Li_vacuum = ${E_LI} kJ/mol"

# =====================================
# ШАГ 6. ЭНЕРГИЯ МОЛЕКУЛЫ В ВАКУУМЕ
# =====================================

echo ""
echo "[7] Энергия молекулы в вакууме..."

cat > mol_vacuum.top << EOF
[ defaults ]
; nbfunc        comb-rule       gen-pairs       fudgeLJ fudgeQQ
1               3               yes             0.5     0.5

#include "${item}_1.itp"

[ system ]
mol in vacuum

[ molecules ]
UNK   1
EOF

gmx editconf -f ${item}.gro -o mol_box.gro -c -d 2.0 -bt cubic
gmx grompp -f ${MIN_MDP} -c mol_box.gro -p mol_vacuum.top \
    -o em_mol.tpr -maxwarn 5
gmx mdrun -deffnm em_mol -ntomp 1

echo "Potential" | gmx energy -f em_mol.edr -o pot_mol.xvg > /dev/null 2>&1
E_MOL=$(grep -v "[@#]" pot_mol.xvg | tail -1 | awk '{print $2}')
echo "  E_mol_vacuum = ${E_MOL} kJ/mol"

# =====================================
# ШАГ 7. ЭНЕРГИЯ СВЯЗЫВАНИЯ
# =====================================

echo ""
echo "[8] Считаем энергию связывания..."

rm -f energies_binding.txt
echo "best_run         ${BEST_RUN}"      >> energies_binding.txt
echo "n_shell          ${N_SHELL}"       >> energies_binding.txt
echo "Li_vacuum        ${E_LI}"          >> energies_binding.txt
echo "Mol_vacuum       ${E_MOL}"         >> energies_binding.txt
echo ""                                   >> energies_binding.txt
echo "# cluster_i  E_cluster  E_binding" >> energies_binding.txt

SUM_E=0; SUM_BIND=0; COUNT=0

while read cluster e_cluster; do
    E_BIND=$(awk -v ec="${e_cluster}" -v eli="${E_LI}" \
        -v emol="${E_MOL}" -v n="${N_SHELL}" \
        'BEGIN {printf "%.6f", ec - eli - n * emol}')

    echo "${cluster}  ${e_cluster}  ${E_BIND}" >> energies_binding.txt

    SUM_E=$(awk    -v s="${SUM_E}"    -v e="${e_cluster}" 'BEGIN{printf "%.6f",s+e}')
    SUM_BIND=$(awk -v s="${SUM_BIND}" -v b="${E_BIND}"    'BEGIN{printf "%.6f",s+b}')
    COUNT=$(( COUNT + 1 ))
    echo "  ${cluster}: E=${e_cluster}  E_bind=${E_BIND} kJ/mol"
done < energies_cluster.txt

AVG_E=$(awk    -v s="${SUM_E}"    -v n="${COUNT}" 'BEGIN{printf "%.6f",s/n}')
AVG_BIND=$(awk -v s="${SUM_BIND}" -v n="${COUNT}" 'BEGIN{printf "%.6f",s/n}')

echo ""                                          >> energies_binding.txt
echo "Average_cluster_energy  ${AVG_E}"          >> energies_binding.txt
echo "Average_binding_energy  ${AVG_BIND}"       >> energies_binding.txt

# sed -i ведёт себя по-разному на Linux и macOS — через tmp-файл переносимо
if [ -f summary.log ]; then
    sed "s/best_run.*N\/A.*/best_run            ${BEST_RUN}/" summary.log > summary.log.tmp \
        && mv summary.log.tmp summary.log
fi

echo ""
echo "====================================="
echo "ИТОГ:"
echo "  best_run         = ${BEST_RUN}"
echo "  n_shell_run1     = ${N_SHELL_1}"
echo "  n_shell_run2     = ${N_SHELL_2}"
echo "  N_shell          = ${N_SHELL}"
echo "  E_Li_vacuum      = ${E_LI} kJ/mol"
echo "  E_mol_vacuum     = ${E_MOL} kJ/mol"
echo "  Avg E_cluster    = ${AVG_E} kJ/mol"
echo "  Avg E_binding    = ${AVG_BIND} kJ/mol"
echo "====================================="
echo "Результаты: energies_binding.txt"
echo "Графики RDF: run1/rdf.png, run2/rdf.png"
echo "Конец анализа: $(date)"
