#!/bin/bash
# подключаем GROMACS и выбираем python (универсально мак/кластер)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/setup_env.sh"

# =====================================
# ПАРАМЕТРЫ — меняй здесь, ИЛИ переопредели через env
#   MOL_DIR_ENV="mols_lammps_F"  MOLECULES_ENV="0 1 2 3"  RESULTS_DIR_ENV="results_X" bash run_all.sh all
# =====================================

# папка с входными молекулами (.gro и .itp файлы для каждого индекса)
# набор молекул переключается через env MOL_DIR_ENV (mols_lammps_F / mols_lammps_nature)
MOL_DIR="${MOL_DIR_ENV:-mols_lammps_nature}"

# дефолтный список молекул, если MOLECULES_ENV не задано
DEFAULT_MOLECULES=(1095)
# DEFAULT_MOLECULES=($(seq 0 50))
# DEFAULT_MOLECULES=($(cat indexes.txt))

if [ -n "${MOLECULES_ENV}" ]; then
    # переопределяем из env, формат "0 1 2 3 4 5 6"
    read -r -a MOLECULES <<< "${MOLECULES_ENV}"
else
    MOLECULES=("${DEFAULT_MOLECULES[@]}")
fi

RESULTS_DIR="${RESULTS_DIR_ENV:-results}"

# параметры Li+ — пробрасываются в Python-скрипты через export
# (они читают LI_SIGMA / LI_EPSILON / LI_CHARGE через os.environ)
export LI_SIGMA="${LI_SIGMA:-1.39e-01}"
export LI_EPSILON="${LI_EPSILON:-0.61500e+01}"
export LI_CHARGE="${LI_CHARGE:-1.000}"

# =====================================
# РЕЖИМ ЗАПУСКА
# Варианты:
#   all      — полный цикл: copy + calc + analyze
#   copy     — только копировать файлы в папки
#   calc     — только NPT расчёты (run1 и run2)
#   analyze  — только поиск оболочки и энергий
#   check    — только проверка нормальности оболочки
#   dipole   — только расчёт дипольного момента и минимального заряда
#   update_scripts — обновить скрипты в существующих папках (без пересоздания)
# =====================================

MODE="${1:-all}"

# =====================================
# ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
# =====================================

# rotate_log <файл> — сдвигает логи:
#   #файл# → удаляем
#   файл   → #файл#
# Новый файл создаётся скриптом сам
rotate_log() {
    local logfile=$1
    if [ -f "#${logfile}#" ]; then
        rm "#${logfile}#"
    fi
    if [ -f "${logfile}" ]; then
        mv "${logfile}" "#${logfile}#"
    fi
}

do_copy() {
    local MOL_IDX=$1
    local GRO_SRC="${MOL_DIR}/${MOL_IDX}.gro"
    local ITP_SRC="${MOL_DIR}/${MOL_IDX}.itp"
    local MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"

    if [ ! -f "${GRO_SRC}" ] || [ ! -f "${ITP_SRC}" ]; then
        echo "  SKIP: файлы не найдены"
        return 1
    fi

    # переименовываем старую папку если есть
    if [ -d "${MOL_WORK_DIR}" ]; then
        local OLD_DIR="${RESULTS_DIR}/#${MOL_IDX}#"
        if [ -d "${OLD_DIR}" ]; then
            OLD_DIR="${RESULTS_DIR}/#${MOL_IDX}_$(date +%d.%m.%Y_%H:%M:%S)#"
        fi
        mv "${MOL_WORK_DIR}" "${OLD_DIR}"
        echo "  Старая папка → $(basename ${OLD_DIR})"
    fi

    mkdir -p "${MOL_WORK_DIR}"

    cp "${GRO_SRC}"         "${MOL_WORK_DIR}/data.gro"
    cp "${ITP_SRC}"         "${MOL_WORK_DIR}/data.itp"
    cp Li.gro               "${MOL_WORK_DIR}/"
    cp Li_0.itp             "${MOL_WORK_DIR}/"
    cp min.mdp              "${MOL_WORK_DIR}/"
    cp min_complex.mdp      "${MOL_WORK_DIR}/"
    cp npt_0.mdp            "${MOL_WORK_DIR}/"
    cp make_TOP_auto_nr.py  "${MOL_WORK_DIR}/"
    cp build_itp.py         "${MOL_WORK_DIR}/"
    cp build_itp_no_rest.py "${MOL_WORK_DIR}/"
    cp find_shell.py        "${MOL_WORK_DIR}/"
    cp analyze_shell.sh     "${MOL_WORK_DIR}/"
    cp gro_to_xyz.py        "${MOL_WORK_DIR}/"
    cp calc.sh              "${MOL_WORK_DIR}/"
    cp check_shell.py       "${MOL_WORK_DIR}/"
    cp calc_dipole.py       "${MOL_WORK_DIR}/"
    cp setup_env.sh         "${MOL_WORK_DIR}/"

    # =====================================
    # Патчим заряд Li в Li_0.itp (нужно чтобы соответствовал LI_CHARGE).
    # Структура файла фиксированная: 7-я колонка в строке с "1  Li+  1  Li+  Li+  1  <заряд>" — это charge.
    # Перезаписываем файл целиком, чтобы не зависеть от форматирования.
    # =====================================
    cat > "${MOL_WORK_DIR}/Li_0.itp" << EOF
[ moleculetype ]
; molname       nrexcl
Li+             1

[ atoms ]
; id    at type res nr  residu name     at name  cg nr  charge   mass
1       Li+    1       Li+             Li+       1      ${LI_CHARGE}        6.94

EOF

    # пишем для понятности использованные параметры в папку
    cat > "${MOL_WORK_DIR}/li_params.txt" << EOF
LI_SIGMA    ${LI_SIGMA}
LI_EPSILON  ${LI_EPSILON}
LI_CHARGE   ${LI_CHARGE}
EOF

    ${PY} gro_to_xyz.py "${MOL_WORK_DIR}/data.gro" "${MOL_WORK_DIR}/data.xyz"
    echo "  Файлы скопированы в ${MOL_WORK_DIR}/"
    echo "  Li params: σ=${LI_SIGMA} ε=${LI_EPSILON} q=${LI_CHARGE}"
    return 0
}

do_calc() {
    local MOL_IDX=$1
    local MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"

    if [ ! -d "${MOL_WORK_DIR}" ]; then
        echo "  SKIP: папка ${MOL_WORK_DIR} не существует (сначала запусти copy)"
        return 1
    fi

    (
        cd "${MOL_WORK_DIR}"
        rotate_log "calc.log"
        bash calc.sh
    )
    return $?
}

do_dipole() {
    local MOL_IDX=$1
    local MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"

    if [ ! -d "${MOL_WORK_DIR}" ]; then
        echo "  SKIP: папка ${MOL_WORK_DIR} не существует"
        return 1
    fi

    (
        cd "${MOL_WORK_DIR}"
        if [ -f "#dipole.log#" ]; then rm "#dipole.log#"; fi
        if [ -f "dipole.log" ]; then mv "dipole.log" "#dipole.log#"; fi
        ${PY} calc_dipole.py .
    )
    return $?
}

do_check() {
    local MOL_IDX=$1
    local MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"

    if [ ! -d "${MOL_WORK_DIR}" ]; then
        echo "  SKIP: папка ${MOL_WORK_DIR} не существует"
        return 1
    fi

    (
        cd "${MOL_WORK_DIR}"
        if [ -f "#shell_check.log#" ]; then rm "#shell_check.log#"; fi
        if [ -f "shell_check.log" ]; then mv "shell_check.log" "#shell_check.log#"; fi
        ${PY} check_shell.py .
    )
    return $?
}

# копирует только скрипты в существующие папки без пересоздания
do_update_scripts() {
    local MOL_IDX=$1
    local MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"

    if [ ! -d "${MOL_WORK_DIR}" ]; then
        echo "  SKIP: папка ${MOL_WORK_DIR} не существует"
        return 1
    fi

    cp find_shell.py        "${MOL_WORK_DIR}/"
    cp analyze_shell.sh     "${MOL_WORK_DIR}/"
    cp check_shell.py       "${MOL_WORK_DIR}/"
    cp calc_dipole.py       "${MOL_WORK_DIR}/"
    cp calc.sh              "${MOL_WORK_DIR}/"
    cp build_itp.py         "${MOL_WORK_DIR}/"
    cp build_itp_no_rest.py "${MOL_WORK_DIR}/"
    cp setup_env.sh         "${MOL_WORK_DIR}/"
    echo "  Скрипты обновлены в ${MOL_WORK_DIR}/"
    return 0
}

do_analyze() {
    local MOL_IDX=$1
    local MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"

    if [ ! -d "${MOL_WORK_DIR}" ]; then
        echo "  SKIP: папка ${MOL_WORK_DIR} не существует"
        return 1
    fi

    (
        cd "${MOL_WORK_DIR}"
        rotate_log "analyze.log"
        chmod +x analyze_shell.sh
        bash analyze_shell.sh
    )
    return $?
}

# =====================================
# КРАТКИЙ ЛОГ ПАКЕТНОГО ЗАПУСКА — теперь кладём его в RESULTS_DIR/, а не в текущую папку,
# чтобы при разных RESULTS_DIR логи не затирали друг друга.
# =====================================

mkdir -p "${RESULTS_DIR}"
BATCH_LOG="${RESULTS_DIR}/batch_${MODE}.log"
rotate_log "${BATCH_LOG}"

echo "# Пакетный запуск [${MODE}]: $(date)" > ${BATCH_LOG}
echo "# RESULTS_DIR=${RESULTS_DIR}"          >> ${BATCH_LOG}
echo "# LI_SIGMA=${LI_SIGMA} LI_EPSILON=${LI_EPSILON} LI_CHARGE=${LI_CHARGE}" >> ${BATCH_LOG}
echo "# mol_idx  status  time_s  n_shell  E_binding" >> ${BATCH_LOG}
echo "# ========================================" >> ${BATCH_LOG}

echo "Режим:        ${MODE}"
echo "Молекул:      ${#MOLECULES[@]}"
echo "Результаты:   ${RESULTS_DIR}/"
echo "Li params:    σ=${LI_SIGMA}  ε=${LI_EPSILON}  q=${LI_CHARGE}"
echo ""

# =====================================
# ЦИКЛ ПО МОЛЕКУЛАМ
# =====================================

for MOL_IDX in "${MOLECULES[@]}"; do

    echo "====================================="
    echo "МОЛЕКУЛА ${MOL_IDX} — $(date)"
    echo "====================================="

    T_START=$(date +%s)
    EXIT_CODE=0

    case "${MODE}" in

        copy)
            do_copy ${MOL_IDX}
            EXIT_CODE=$?
            ;;

        calc)
            do_calc ${MOL_IDX}
            EXIT_CODE=$?
            ;;

        analyze)
            do_analyze ${MOL_IDX}
            EXIT_CODE=$?
            ;;

        dipole)
            do_dipole ${MOL_IDX}
            EXIT_CODE=$?
            ;;

        check)
            do_check ${MOL_IDX}
            EXIT_CODE=$?
            ;;

        update_scripts)
            do_update_scripts ${MOL_IDX}
            EXIT_CODE=$?
            ;;

        all)
            do_copy ${MOL_IDX}
            if [ $? -eq 0 ]; then
                do_dipole ${MOL_IDX}
                do_calc ${MOL_IDX}
                if [ $? -eq 0 ]; then
                    do_analyze ${MOL_IDX}
                    if [ $? -eq 0 ]; then
                        do_check ${MOL_IDX}
                        EXIT_CODE=$?
                    else
                        EXIT_CODE=1
                    fi
                else
                    EXIT_CODE=1
                fi
            else
                EXIT_CODE=1
            fi
            ;;

        *)
            echo "ERROR: неизвестный режим '${MODE}'"
            echo "Варианты: all | copy | calc | analyze | check | dipole | update_scripts"
            exit 1
            ;;
    esac

    T_END=$(date +%s)
    TIME_TOTAL=$(( T_END - T_START ))

    # читаем результаты для краткого лога
    MOL_WORK_DIR="${RESULTS_DIR}/${MOL_IDX}"
    if [ ${EXIT_CODE} -eq 0 ] && [ -f "${MOL_WORK_DIR}/energies_binding.txt" ]; then
        N_SHELL=$(grep "^n_shell" "${MOL_WORK_DIR}/energies_binding.txt" | awk '{print $2}')
        E_BIND=$(grep "^Average_binding_energy" "${MOL_WORK_DIR}/energies_binding.txt" | awk '{print $2}')
        STATUS="OK"
    elif [ ${EXIT_CODE} -eq 0 ]; then
        N_SHELL="-"
        E_BIND="-"
        STATUS="OK_NO_ENERGY"
    else
        N_SHELL="-"
        E_BIND="-"
        STATUS="FAILED"
    fi

    echo "${MOL_IDX}  ${STATUS}  ${TIME_TOTAL}  ${N_SHELL}  ${E_BIND}" >> ${BATCH_LOG}
    echo "  → ${STATUS} за ${TIME_TOTAL} с, n_shell=${N_SHELL}, E_bind=${E_BIND}"

done

echo ""
echo "====================================="
echo "Завершено [${MODE}]: $(date)"
echo "Краткий лог: ${BATCH_LOG}"
echo "====================================="
