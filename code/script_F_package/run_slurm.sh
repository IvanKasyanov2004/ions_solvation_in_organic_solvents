#!/bin/bash
#SBATCH --job-name=script_F        # название задачи в очереди
#SBATCH --partition=normal         # раздел кластера
#SBATCH --nodes=1                  # один узел (как просил научник)
#SBATCH --ntasks=1                 # один MPI процесс
#SBATCH --cpus-per-task=10         # 10 ядер (под -ntmpi 10 на минимизации)
#SBATCH --time=24:00:00            # максимальное время задачи
#SBATCH --output=slurm_%j.log      # лог SLURM (%j = номер задачи)
#SBATCH --error=slurm_%j.err       # ошибки SLURM

# =====================================
# Использование:
#   sbatch run_slurm.sh                       # полный all
#   sbatch run_slurm.sh calc                  # только NPT
#   sbatch run_slurm.sh analyze               # только анализ оболочки
#   sbatch run_slurm.sh update_scripts        # обновить скрипты в папках
#
# Список молекул и параметры берутся из run_sweep.sh —
# редактируй SWEEP_MOLECULES и PARAM_SETS прямо там.
# =====================================

MODE="${1:-all}"

# рабочая папка проекта на кластере
WORK_DIR=~/script_F
cd "${WORK_DIR}"

echo "====================================="
echo "SLURM job:  ${SLURM_JOB_ID}"
echo "Узел:       $(hostname)"
echo "Ядер:       ${SLURM_CPUS_PER_TASK}"
echo "Папка:      ${WORK_DIR}"
echo "Режим:      ${MODE}"
echo "Начало:     $(date)"
echo "====================================="

bash run_sweep.sh ${MODE}

echo ""
echo "====================================="
echo "Задача завершена: $(date)"
echo "====================================="
