#!/bin/bash
#SBATCH --job-name=CP2K_test
#SBATCH --nodes=1
#SBATCH --ntasks=1                # один MPI процесс
#SBATCH --cpus-per-task=8         # сколько ядер дать CP2K (OpenMP)
#SBATCH --time=23:30:00           # запас времени (200 шагов MD)
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err

# Перейти в папку с расчётом (папка, из которой запущен sbatch)
cd "$SLURM_SUBMIT_DIR"

# Загрузить conda и активировать окружение с CP2K
source ~/.bashrc
conda activate ~/my_env

# Убедиться, что библиотеки видны (если не прописаны в .bashrc)
export LD_LIBRARY_PATH=$HOME/my_env/lib:$LD_LIBRARY_PATH

# Количество потоков OpenMP = выделенным CPU
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Запуск! Входной файл – "script"
cp2k script

echo "Расчёт закончен $(date)"
