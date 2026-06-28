#!/bin/bash
#SBATCH --job-name=cp2k_auto
#SBATCH --nodes=1
#SBATCH --ntasks=1                # один MPI процесс
#SBATCH --cpus-per-task=8         # сколько ядер дать CP2K (OpenMP)
#SBATCH --time=24:00:00           # лимит одного куска (стандарт проекта); тест — меньше
#SBATCH --signal=B:USR1@300       # за 300 с до конца прислать USR1 батч-скрипту
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err

# АВТО-ПРОДОЛЖАЮЩИЙСЯ запуск CP2K. Кладётся в папку расчёта ВМЕСТО run_cp2k.slurm,
# когда расчёт может не уложиться в лимит. script НЕ меняем — он задаёт ПОЛНОЕ число
# шагов (STEPS = TARGET) и геометрию; этот скрипт сам считает остаток.
#
# КЛЮЧЕВОЙ момент: в CP2K STEPS = число шагов ЗА ОДИН ЗАПУСК (а НЕ абсолютная цель!).
# При рестарте CP2K сделал бы ещё STEPS шагов -> перелёт. Поэтому перед каждым куском
# считаем REMAIN = TARGET - сделано и пишем в инпут STEPS REMAIN -> суммарно ровно
# TARGET, последний кусок CP2K завершает сам точно на TARGET.
#
# Как работает цепочка:
#   - CP2K пишет 171_complex-1.restart каждый MD-шаг (PROJECT=171_complex);
#   - продолжаем через копию script (script.cont) с STEPS=REMAIN + &EXT_RESTART
#     (восстанавливает координаты/скорости/счётчик шага); первый раз restart нет ->
#     старт с нуля, STEPS=TARGET;
#   - за 300 с до лимита SLURM шлёт USR1 -> ставим СЛЕДУЮЩИЙ кусок в очередь
#     (--dependency=afterany, без наложения) -> текущий добивают по лимиту, следующий
#     продолжает;
#   - когда сделано >= TARGET, стартовая проверка завершает цепочку.
#
# ОТМЕНИТЬ досрочно: scancel -u $USER  (снимает и текущий, и стоящий в очереди кусок!).
# Между запусками НЕ удалять *.restart и *.wfn.

SELF="run_cp2k_autorestart.slurm"     # имя ЭТОГО файла (для самоповтора)
RST="171_complex-1.restart"

cd "$SLURM_SUBMIT_DIR"
source ~/.bashrc
conda activate ~/my_env
export LD_LIBRARY_PATH=$HOME/my_env/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# полное число шагов из НЕИЗМЕНЁННОГО script и сколько уже сделано (последний шаг .ener)
TARGET=$(awk '/^[[:space:]]*STEPS[[:space:]]/{print $2; exit}' script)
last_step() { [ -f 171_complex-1.ener ] && awk 'END{print int($1)}' 171_complex-1.ener || echo 0; }
DONE=$(last_step)
REMAIN=$(( TARGET - DONE ))

if [ "$REMAIN" -le 0 ]; then
  echo "Уже досчитано ($DONE/$TARGET) — выходим, цепочка завершена."
  exit 0
fi

# вход на ЭТОТ кусок: STEPS = остаток; при наличии restart — продолжаем через EXT_RESTART
CONT=script.cont
cp script "$CONT"
sed -i "s/^[[:space:]]*STEPS[[:space:]].*/    STEPS $REMAIN/" "$CONT"
if [ -f "$RST" ]; then
  echo ">>> ПРОДОЛЖАЮ: сделано $DONE/$TARGET, осталось $REMAIN (EXT_RESTART)"
  cat >> "$CONT" <<EOF

&EXT_RESTART
  RESTART_FILE_NAME $RST
&END EXT_RESTART
EOF
else
  echo ">>> СТАРТ С НУЛЯ: $REMAIN шагов (всего $TARGET)"
fi

# по сигналу за 300 с до лимита: поставить продолжение в очередь (один раз)
RESUBMITTED=0
on_limit() {
  if [ "$RESUBMITTED" = 0 ]; then
    RESUBMITTED=1
    echo ">>> Подходит лимит — ставлю продолжение в очередь (afterany:$SLURM_JOB_ID)"
    sbatch --dependency=afterany:$SLURM_JOB_ID "$SELF"
  fi
}
trap on_limit USR1

cp2k "$CONT" &
CPID=$!
# wait прерывается приходом USR1 -> ждём CP2K в ЦИКЛЕ, пока он реально жив, иначе
# скрипт вышел бы на сигнале и убил CP2K раньше лимита (restart не успел бы записаться).
while kill -0 "$CPID" 2>/dev/null; do
  wait "$CPID"
done

echo "CP2K завершился, шаг $(last_step)/$TARGET, $(date)"
