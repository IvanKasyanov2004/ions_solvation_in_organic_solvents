#!/bin/bash
# =====================================
# run_sweep.sh
# Перебор троек параметров (sigma, epsilon, charge) для Li+
# Для каждой тройки прогоняется указанный режим расчёта на эталонных
# молекулах и складывается в отдельную папку results_*.
#
# Режимы (передаются первым аргументом, default = all):
#   all      — полный цикл: copy + dipole + calc + analyze + check
#   copy     — только копировать файлы в папки
#   calc     — только NPT расчёты (run1 и run2)
#   analyze  — только поиск оболочки и энергий
#   check    — только проверка нормальности оболочки
#   dipole   — только расчёт дипольного момента и минимального заряда
#   update_scripts — обновить скрипты в существующих папках (без пересоздания)
#
# Результаты:
#   results_sigma<S>_eps<E>_q<Q>/                    — папка одной тройки
#       <mol_idx>/                                   — данные по одной молекуле
#       batch_<MODE>.log                             — краткий лог пакетного запуска
#       results_table_sigma<S>_eps<E>_q<Q>.{txt,csv} — таблица по этой тройке
#
# Сравнение с экспериментом делается отдельно (например, в Python-ноутбуке).
#
# Запуск:
#   bash run_sweep.sh              # полный цикл
#   bash run_sweep.sh calc         # только NPT для всех троек
#   bash run_sweep.sh analyze      # только анализ оболочки
#
# При желании запустить всего одну тройку — закомментируй остальные
# в массиве PARAM_SETS ниже.
# =====================================

export LC_NUMERIC=C

# подключаем GROMACS и выбираем python (универсально мак/кластер)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/setup_env.sh"

# =====================================
# РЕЖИМ ЗАПУСКА (первый аргумент скрипта)
# =====================================
MODE="${1:-all}"

# =====================================
# НАБОР МОЛЕКУЛ (папка с входными .gro/.itp)
#   mols_lammps_F      — фтор-молекулы (~690)
#   mols_lammps_nature — набор nature (~31)
# =====================================
SWEEP_MOL_DIR="mols_lammps_nature"

# =====================================
# СПИСОК МОЛЕКУЛ-ЭТАЛОНОВ
# =====================================
SWEEP_MOLECULES="18 20 22 24"

# =====================================
# СПИСОК ТРОЕК (sigma_nm, epsilon_kJmol, charge_e)
# Каждая строка — "sigma epsilon charge"
# Порядок: текущий baseline + топ из обзора по целесообразности
# =====================================

PARAM_SETS=(
    "1.400e-01   1.674e+00      0.780"
)

# =====================================
# ВСПОМОГАТЕЛЬНОЕ
# =====================================

# превращает "1.400e-01" → "0.140" (короткое читаемое представление)
fmt_sigma() {
    ${PY} -c "print(f'{float(\"$1\"):.4f}')"
}
fmt_eps() {
    ${PY} -c "print(f'{float(\"$1\"):.4f}')"
}
fmt_q() {
    ${PY} -c "print(f'{float(\"$1\"):.3f}')"
}

# имя папки для тройки
make_dirname() {
    local s=$(fmt_sigma "$1")
    local e=$(fmt_eps   "$2")
    local q=$(fmt_q     "$3")
    echo "results_nature_sigma${s}_eps${e}_q${q}"
}

# =====================================
# ОБЩИЙ ЛОГ ВСЕГО ЗАПУСКА SWEEP
# =====================================

SWEEP_LOG="sweep_${MODE}.log"
if [ -f "#${SWEEP_LOG}#" ]; then rm "#${SWEEP_LOG}#"; fi
if [ -f "${SWEEP_LOG}" ]; then mv "${SWEEP_LOG}" "#${SWEEP_LOG}#"; fi
exec > >(tee -a "${SWEEP_LOG}") 2>&1

echo "==========================================="
echo "RUN SWEEP — $(date)"
echo "==========================================="
echo "Режим:           ${MODE}"
echo "Молекулы:        ${SWEEP_MOLECULES}"
echo "Кол-во троек:    ${#PARAM_SETS[@]}"
echo ""

T_SWEEP_START=$(date +%s)

# =====================================
# ЦИКЛ ПО ТРОЙКАМ ПАРАМЕТРОВ
# =====================================

for i in "${!PARAM_SETS[@]}"; do

    set -- ${PARAM_SETS[$i]}
    LI_SIGMA="$1"
    LI_EPSILON="$2"
    LI_CHARGE="$3"

    DIRNAME=$(make_dirname "${LI_SIGMA}" "${LI_EPSILON}" "${LI_CHARGE}")

    echo ""
    echo "==========================================="
    echo "[$((i+1))/${#PARAM_SETS[@]}] ${DIRNAME}"
    echo "  σ = ${LI_SIGMA} нм"
    echo "  ε = ${LI_EPSILON} кДж/моль"
    echo "  q = ${LI_CHARGE}"
    echo "==========================================="

    T_START=$(date +%s)

    # пробрасываем параметры через env-переменные в run_all.sh
    LI_SIGMA="${LI_SIGMA}" \
    LI_EPSILON="${LI_EPSILON}" \
    LI_CHARGE="${LI_CHARGE}" \
    RESULTS_DIR_ENV="${DIRNAME}" \
    MOLECULES_ENV="${SWEEP_MOLECULES}" \
    MOL_DIR_ENV="${SWEEP_MOL_DIR}" \
        bash run_all.sh "${MODE}"

    T_END=$(date +%s)
    DT=$(( T_END - T_START ))
    echo ""
    echo "  Тройка готова за ${DT} с."

    # таблицу собираем только в режимах, где есть смысл смотреть на результаты
    case "${MODE}" in
        all|analyze|check)
            echo "  Собираем results_table..."
            RESULTS_DIR="${DIRNAME}" \
            OUT_TXT="${DIRNAME}/results_table_${DIRNAME#results_}.txt" \
            OUT_CSV="${DIRNAME}/results_table_${DIRNAME#results_}.csv" \
                ${PY} collect_results.py
            ;;
    esac

done

T_SWEEP_END=$(date +%s)
DT_TOTAL=$(( T_SWEEP_END - T_SWEEP_START ))

echo ""
echo "==========================================="
echo "RUN SWEEP завершён: $(date)"
echo "Все тройки готовы за ${DT_TOTAL} с."
echo "Лог: ${SWEEP_LOG}"
echo "Таблицы по каждой тройке: results_sigma*_eps*_q*/results_table_*.{txt,csv}"
echo "==========================================="
