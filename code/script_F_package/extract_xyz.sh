#!/bin/bash
# =====================================
# extract_xyz.sh
# Извлекает .xyz файлы кластеров и молекул из всех папок results_sigma*_eps*_q*/
# и кладёт в xyz_files_<имя_тройки>/.
#
# Запуск:
#     ./extract_xyz.sh                       — все папки results_sigma*_eps*_q*/
#     ./extract_xyz.sh results_sigma0.1400_eps1.6740_q0.780   — конкретная папка
# =====================================

CLUSTER_IDX=4      # какой кластер брать (0..4), последний (после полной минимизации)

# выбираем папки результатов
if [ $# -gt 0 ]; then
    RESULTS_DIRS=("$@")
else
    shopt -s nullglob
    RESULTS_DIRS=( results_sigma*_eps*_q* )
fi

if [ ${#RESULTS_DIRS[@]} -eq 0 ]; then
    echo "ОШИБКА: не найдено ни одной папки results_sigma*_eps*_q*"
    exit 1
fi

# ---------------- ОБХОД ПАПОК РЕЗУЛЬТАТОВ ----------------

for RESULTS_DIR in "${RESULTS_DIRS[@]}"; do

    if [ ! -d "${RESULTS_DIR}" ]; then
        echo "WARNING: ${RESULTS_DIR} — папка не существует, пропускаем"
        continue
    fi

    XYZ_DIR="xyz_files_nature_${RESULTS_DIR#results_}"
    mkdir -p "${XYZ_DIR}"

    echo "====================================="
    echo "${RESULTS_DIR}/  →  ${XYZ_DIR}/"
    echo "====================================="

    SUCCESS=0
    FAILED=0

    for MOL_DIR in ${RESULTS_DIR}/*/; do

        MOL_IDX=$(basename "${MOL_DIR}")

        # пропускаем папки вида #N# (старые запуски) и не-цифровые
        if [[ "${MOL_IDX}" == \#* ]]; then
            continue
        fi
        if ! [[ "${MOL_IDX}" =~ ^[0-9]+$ ]]; then
            continue
        fi

        # ------------ молекула в вакууме ------------
        GRO_MOL="${MOL_DIR}em_mol.gro"
        XYZ_MOL="${XYZ_DIR}/${MOL_IDX}_molecule.xyz"
        if [ -f "${GRO_MOL}" ]; then
            python3 gro_to_xyz.py "${GRO_MOL}" "${XYZ_MOL}" > /dev/null
        fi

        # ------------ кластер (полный комплекс) ------------
        GRO_CLUSTER="${MOL_DIR}em_cluster_${CLUSTER_IDX}.gro"
        XYZ_CLUSTER="${XYZ_DIR}/${MOL_IDX}_complex.xyz"
        if [ -f "${GRO_CLUSTER}" ]; then
            python3 gro_to_xyz.py "${GRO_CLUSTER}" "${XYZ_CLUSTER}" > /dev/null
            SUCCESS=$(( SUCCESS + 1 ))
        else
            FAILED=$(( FAILED + 1 ))
        fi

    done

    echo "  готово: ${SUCCESS} комплексов, ${FAILED} не найдено"
    echo ""

done

echo "Все папки обработаны."
