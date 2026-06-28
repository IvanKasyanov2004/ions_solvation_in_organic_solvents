# README — скрипты расчёта CP2K AIMD (Li⁺ + F-окружение)

Этот файл описывает **все скрипты, шаблоны и данные для расчёта**, которые лежат
прямо в этой папке проекта (`cp2k_nature_300K/`), и объясняет, **как запускать
расчёты** — локально (подготовка входов) и на кластере (сам счёт). Скрипты НЕ
требуют отдельного пакета: они рассчитаны на запуск из корня этой папки, где уже
есть и шаблон `script`, и базис/потенциалы, и исходные данные `xyz_files_*`.

---

## 0. Пайплайн за 30 секунд

```
GROMACS .gro (кластер Li⁺ + молекулы)
        │   extract_one_molecule.py   ИЛИ   gro_to_xyz_complex.py
        ▼
   .xyz геометрия
        │   generate_inputs.py / generate_complex_inputs.py / generate_complex_runs.py
        ▼
   папка system_<i>/ или complex_<i>(_<run>)/   (script + xyz + 631nppp + pot + *.slurm)
        │   sbatch run_cp2k_autorestart.slurm     (на кластере)
        ▼
   траектория CP2K (171_complex-pos-1.xyz, -vel, -frc, .ener)
        │   analyze_lif.py / analyze_lif_complex.py → detect_F_detachment.py
        ▼
   Li-F_analysis/*.csv,*.png  +  графики КПД (efficiency_vs_LiF.ipynb)
```

Каждая система — **самодостаточная папка**: её копируют на кластер и запускают
одной командой `sbatch`. Один расчёт = 201 кадр (200 шагов × 1 фс = 200 фс)
NVT-динамики при 300 K.

---

## 1. Физика расчёта (зашита в шаблоне `script`)

| Параметр | Значение | Где |
|---|---|---|
| Метод | Quickstep DFT, **GAPW** (all-electron, не псевдопотенциалы) | `&QS METHOD GAPW` |
| Функционал | **PBE** | `&XC` |
| Базис | **6-31++G\*\*** (файл `631nppp`) | `&KIND ... BASIS_SET` |
| Потенциал | **ALL** (all-electron, файл `pot`) | `&KIND ... POTENTIAL ALL` |
| Сетка | CUTOFF **350 Ry**, REL_CUTOFF 60, NGRIDS 6 | `&MGRID` |
| Заряд | **CHARGE 0** у всех систем | `&DFT CHARGE` |
| Спин | **мультиплетность per-file** (чётность Σ Z): чёт → 1, нечёт → 2; LSD при mult>1 | подставляет генератор |
| Ячейка | кубическая, **PERIODIC NONE**, сторона = `2·R_max + отступ`, центр по COM | `&CELL`, генератор |
| Отступ | **4 Å** для «одной молекулы», **8 Å** для полного комплекса | генераторы |
| Ансамбль | **NVT**, термостат **CSVR** (TIMECON 16), T = **300 K**, шаг 1 фс, 200 шагов | `&MOTION/&MD` |
| Рестарт | `171_complex-1.restart` пишется КАЖДЫЙ шаг (для автодосчёта) | `&MOTION/&PRINT/&RESTART` |

> **Бокс `2·R_max + отступ`** (а не «габарит + 2»): R_max инвариантен к вращению
> молекулы в NVT, поэтому размер бокса стабилен. «Габарит + 2 Å» давал разлёт.

> **Время счёта определяет РАЗМЕР БОКСА**, не число атомов (FFT-сетка при фикс.
> CUTOFF): `t[ч] ≈ 0.029·box_Å^1.78`. Боксы >27 Å могут упасть с OOM — лечится
> `#SBATCH --mem=48G` (см. §5.5).

> **Имена проекта в CP2K — всегда `171_complex`** (`&GLOBAL PROJECT`), поэтому
> выходные файлы зовутся `171_complex-pos-1.xyz`, `171_complex-1.ener`,
> `171_complex-1.restart` — независимо от номера системы.

> **Имена папок — без ведущего нуля:** `system_0 … system_30`, `complex_<i>`,
> `complex_<i>_<run>`. Генераторы и анализ матчат именно такой паттерн.

---

## 2. Что делает каждый файл

### 2.1. Подготовка входов (gro → xyz)

| Файл | Назначение | Запуск |
|---|---|---|
| **`extract_one_molecule.py`** | Из `em_cluster_4.gro` вырезает **одну** молекулу — ту, чей F ближе всего к Li, — плюс Li (с учётом PBC). | `python3 extract_one_molecule.py <папка_результатов> [выходная_папка]` |
| **`gro_to_xyz_complex.py`** | То же, но сохраняет **ВЕСЬ** сольватный комплекс (все молекулы вокруг Li). нм→Å, без PBC-разворота. | `python3 gro_to_xyz_complex.py [входная_папка]` |
| **`calc_multiplicity.py`** | Вспомогательная: мультиплетность из `.xyz` по сумме Z. Та же логика уже встроена в генераторы — вручную обычно не нужна. | импортируется/вызывается отдельно |

### 2.2. Генераторы папок CP2K (главное)

| Файл | Что строит | Вход → выход |
|---|---|---|
| **`generate_inputs.py`** | Модель **«Li + одна молекула»**: COM-центр, бокс `2·R_max+4`, per-file mult, `&KIND` для недостающих элементов. | `xyz_files_one_molecule_nature/` → `system_0/ … system_30/` + `summary.txt` |
| **`generate_complex_inputs.py`** | Модель **«Li + весь комплекс»** (бокс `2·R_max+8`). Сначала сам гонит `gro_to_xyz_complex`. Папки **без** суффикса прогона. | `xyz_files_complex_nature/` → `complex_<i>/` + `summary_complex.txt` |
| **`generate_complex_runs.py`** | Все 31 как «Li+комплекс» с **выбором одного из двух прогонов силового поля** (по КПД на 10-м цикле). Папки **с** суффиксом `_1`/`_2`. Строит и `range.txt`. Режим `refresh` обновляет только `range.txt`. Берёт геометрию из `results_sigma0.1400_eps1.6740_q0.780/` и `out_model_id_graph`. | FF-папка → `complex_<i>_<run>/` + `range.txt` |

> **Про имена `complex_<i>` vs `complex_<i>_<run>`:** `generate_complex_inputs.py`
> делает `complex_<i>` (без суффикса), `generate_complex_runs.py` — `complex_<i>_1`
> / `complex_<i>_2` (с суффиксом прогона). Это основной рабочий путь набора.
> Низкоуровневый `analyze_lif.py` принимает обе формы; обёртка
> `analyze_lif_complex.py` берёт из `range.txt` **только** `_1`/`_2`;
> `detect_F_detachment.py` понимает обе + копии `_50K`.

### 2.3. Запуск на кластере (SLURM)

| Файл | Назначение |
|---|---|
| **`run_cp2k_autorestart.slurm`** | **СТАНДАРТ проекта.** Самопродолжающийся запуск: лимит 24 ч, за 300 с до конца ставит следующий кусок в очередь (`--dependency=afterany`), при рестарте досчитывает остаток шагов через `&EXT_RESTART`. Запускается **один раз** — цепочка сама добивает 200 шагов. Генераторы кладут именно его. |
| **`run_cp2k.slurm`** | Простой («legacy») запуск без автодосчёта: один `cp2k script`, лимит 23:30. Для расчётов, заведомо влезающих в лимит. |

### 2.4. Шаблон и данные CP2K

| Файл | Назначение |
|---|---|
| **`script`** | Шаблон входа CP2K (§1). Генераторы меняют только бокс, мультиплетность, имя файла координат и при нужде добавляют `&KIND`. Физику не трогают. |
| **`631nppp`** | Базисный набор **6-31++G\*\*** (формат CP2K). |
| **`pot`** | Потенциалы **ALLELECTRON ALL** (формат CP2K). |

> В `631nppp`/`pot` есть H, C, N, O, F, Li, B, S, Cl, Si, Na, P. Новый элемент —
> добавить его блок в **оба** файла, иначе CP2K не стартует.

### 2.5. Анализ результатов (после счёта)

| Файл | Назначение | Запуск |
|---|---|---|
| **`analyze_lif.py`** | По `system_<i>/171_complex-pos-1.xyz`: d(Li–F) и d(F–сосед) на каждом шаге, 2-панельный график, CSV → `Li-F_analysis/` + `summary_minLiF.csv`. | `python3 analyze_lif.py` |
| **`analyze_lif_complex.py`** | То же для `complex_<i>_<run>/` (набор из `range.txt`: пометка `+` или DONE) + копии `_50K` с диска → `summary_minLiF_complex.csv`. | `python3 analyze_lif_complex.py` |
| **`detect_F_detachment.py`** | Детектор: оторвался ли F от молекулы и сел ли на Li (LiF, d<2 Å). Читает `Li-F_analysis/*_LiF.csv` → `F_detachment_report.csv`, `binding_LiF.txt`. Правила детектора описаны в самом скрипте. | `python3 detect_F_detachment.py` |

### 2.6. Ноутбуки и вспомогательные входы

| Файл | Назначение |
|---|---|
| **`efficiency_vs_LiF.ipynb`** | Графики **КПД (норм. ёмкость по циклам) vs метрики Li–F**. Ячейка 1 — 300 K (`efficiency_vs_LiF.png`), ячейка 2 — смесь 300/50 K (`efficiency_vs_LiF_mix.png`). |
| **`show_structure.ipynb`** | Визуализация структур/траекторий. |
| **`out_model_F_id`** | Внешний вход (норм. ёмкость по циклам = «КПД»): `id SMILES cas pid mid <значения>`. |
| **`out_model_id_graph`** | Промежуточный CSV `id, smiles, cycle_1…cycle_23` из `out_model_F_id`. Читают генератор комплексов и ноутбук. |
| **`range.txt`** | Ранжированный список запуска комплексов + ручные пометки (`+`/`-`/`упал`). Генерирует/обновляет `generate_complex_runs.py`. |

### 2.7. Исходные данные (в пакет не входят)

Геометрии-входы для генераторов в этот пакет не включены — их получают на этапе
классической молекулярной динамики (см. `script_F_package`) и кладут рядом со
скриптами:

| Папка | Содержимое |
|---|---|
| `xyz_files_one_molecule_nature/` | 31 файл `<i>_one_molecule.xyz` (0…30) — вход для `generate_inputs.py`. |
| `xyz_files_complex_nature/` | `<i>.gro` + `<i>_complex.xyz` (4, 9, 11, 16, 23) — вход для `generate_complex_inputs.py`. |
| `results_sigma0.1400_eps1.6740_q0.780/` | FF-кластеры GROMACS (`<i>/` и `#<i>#/` em_cluster_4.gro) — вход для `generate_complex_runs.py`. |

---

## 3. Зависимости

- **Python 3** (стандартная библиотека) — для генераторов;
- **matplotlib** — для `analyze_lif*.py` и ноутбуков;
- **Jupyter** — для `.ipynb` (на машине автора нет; PNG рендерятся исполнением ячеек кодом, matplotlib Agg);
- **CP2K** с GAPW/all-electron (бинарь `cp2k` в PATH) — **только на кластере**.

---

## 4. КАК ЗАПУСКАТЬ — подготовка входов (локально)

Все команды — из этой папки.

```bash
# (А) «Li + одна молекула», 31 система:
python3 generate_inputs.py
#   → system_0/ … system_30/ + summary.txt

# (Б) «Li + весь комплекс» по подмножеству-примеру:
python3 generate_complex_inputs.py
#   → complex_4/ complex_9/ complex_11/ complex_16/ complex_23/ + summary_complex.txt

# (В) все 31 как комплекс с выбором FF-прогона + range.txt
#     (нужна папка results_sigma0.1400_eps1.6740_q0.780/):
python3 generate_complex_runs.py            # построить папки complex_<i>_<run>/ + range.txt
python3 generate_complex_runs.py refresh    # обновить ТОЛЬКО range.txt (папки не трогает)
```

Каждая готовая папка содержит: `script`, `<i>_*.xyz`, `631nppp`, `pot`,
`run_cp2k_autorestart.slurm` — всё для старта.

> Запускать CP2K **локально** можно (`cd system_0 && cp2k script`), но all-electron
> GAPW считается часами–десятками часов на систему → локально только для отладки
> самой мелкой системы.

---

## 5. КАК ЗАПУСКАТЬ — расчёт на кластере (SLURM)

### 5.1. Поправить окружение под свой кластер
В `run_cp2k_autorestart.slurm` (и/или `run_cp2k.slurm`) — строки активации:
```bash
source ~/.bashrc
conda activate ~/my_env                       # ваш env с CP2K
export LD_LIBRARY_PATH=$HOME/my_env/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
```
и ресурсы (`--cpus-per-task`, `--time`). `cd "$SLURM_SUBMIT_DIR"` менять не нужно.

### 5.2. Скопировать папки на кластер
```bash
rsync -avz --progress system_*  user@softcluster:'~/cp2k_nature/'
rsync -avz --progress complex_* user@softcluster:'~/cp2k_nature_complex/'
```

### 5.3. В каждой папке — один раз запустить цепочку
```bash
cd ~/cp2k_nature/system_0
sbatch run_cp2k_autorestart.slurm
```
Дальше скрипт сам досчитает до 200 шагов серией 24-часовых кусков. Папка перед
стартом должна быть чистой от старых `171_complex-*.restart`.

### 5.4. Контроль и отмена
```bash
squeue -u $USER          # очередь
scancel -u $USER         # отменить ВСЁ (и текущий, и поставленный в очередь кусок!)
seff <jobid>             # факт. время и пик памяти после завершения
```

### 5.5. Большие боксы (>~27 Å) и OOM
Если падает с `oom_kill` (резкий обрыв лога на шаге 0, без ошибки CP2K) — добавьте
в slurm строку памяти после `--cpus-per-task`:
```bash
#SBATCH --mem=48G
```
Память ∝ бокс³ (FFT-сетка), от температуры не зависит.

### 5.6. Несходимость SCF (редко, одна система набора)
Если CP2K «не может сойтись» на диагонализаторе ELPA — в `&GLOBAL` файла `script`
этой папки добавьте:
```
PREFERRED_DIAG_LIBRARY SCALAPACK
```

### 5.7. Скачать результаты и запустить анализ
```bash
rsync -avz --progress user@softcluster:'~/cp2k_nature/system_*' .
python3 analyze_lif.py
python3 analyze_lif_complex.py
python3 detect_F_detachment.py
jupyter notebook efficiency_vs_LiF.ipynb
```

---

## 6. Выходные файлы CP2K (появятся в папке расчёта)

| Файл | Что это |
|---|---|
| `171_complex-pos-1.xyz` | траектория координат (201 кадр) — **главный вход анализа** |
| `171_complex-vel-1.xyz` | скорости |
| `171_complex-frc-1.xyz` | силы |
| `171_complex-1.ener` | энергии по шагам (последний шаг = прогресс для автодосчёта) |
| `171_complex-1.restart` | полный restart-инпут (пишется каждый шаг) |
| `171_complex-RESTART.wfn` | волновая функция |
| `slurm_<jobid>.log/.err` | логи SLURM (факт. время CP2K — в строке ` CP2K ` тайминг-отчёта) |
