#!/bin/bash
# =====================================
# setup_env.sh — подключение GROMACS и выбор python.
# Подключается через `source setup_env.sh` в начале других скриптов.
#
# На маке: source /usr/local/gromacs/bin/GMXRC, python3.12
# На кластере: module load gromacs/2022.4 + module load conda/2024.10, python3
#
# Различие определяется автоматически: есть ли команда `module`.
# =====================================

if command -v module &> /dev/null; then
    # =========== кластер ===========
    module load conda/2024.10  2>/dev/null || true
    module load gromacs/2022.4 2>/dev/null || true
    # На кластере GROMACS собран БЕЗ thread-MPI, флаг -ntmpi не работает.
    # Используем только OpenMP-параллелизацию.
    export GMX_MDRUN_MIN_FLAGS="-ntomp 8"
    export GMX_MDRUN_NPT_FLAGS="-ntomp 8"
else
    # =========== локально на маке ===========
    if [ -f /usr/local/gromacs/bin/GMXRC ]; then
        source /usr/local/gromacs/bin/GMXRC
    fi
    # На маке GROMACS с thread-MPI, как и было раньше.
    export GMX_MDRUN_MIN_FLAGS="-ntomp 1 -ntmpi 10"
    export GMX_MDRUN_NPT_FLAGS="-ntomp 1 -ntmpi 1"
fi

# =========== выбор python ===========
# на маке у пользователя стоит python3.12, на кластере обычный python3
if command -v python3.12 &> /dev/null; then
    export PY=python3.12
else
    export PY=python3
fi

# общие настройки GROMACS
export GMX_MAXBACKUP=-1
export LC_NUMERIC=C
