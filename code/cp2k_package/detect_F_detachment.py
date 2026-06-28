#!/usr/bin/env python3
"""
detect_F_detachment.py

Программная детекция по траектории AIMD: (1) оторвался ли F от своей молекулы и
(2) связался ли он именно с Li (образование LiF). Подробный вывод правил с
формулами — в объяснение.ipynb.

Вход: Li-F_analysis/<prefix>_<i>_LiF.csv (пишет analyze_lif*.py); столбцы
  d_Li_F<n>     — расстояние Li–F для каждого F,
  d_F<n>_<парт> — длина связи F с «родным» тяжёлым атомом-партнёром.

ПРАВИЛО 1 — отрыв F от молекулы (на каждый F):
  b0   = b(t0)                       равновесная связь из старта;
  bfin = median(b, последние M)      устойчивая конечная длина;
  Δ    = bfin − b0   (elong)         R1: Δ > ELONG_THRESH;
  ρ    = bfin / b0   (ratio)         R2: ρ > R_THRESH;
  detached = R1 ∧ R2.
  sib_z — робастная z-оценка bfin среди F того же класса партнёра (уверенность).

ПРАВИЛО 2 — F сел на Li (образование LiF), поверх detached:
  dLiF_fin = median(d_Li_F, последние M)      устойчивое расстояние до Li;
  A (абсолют):  dLiF_fin < TAU_LIF            (длина связи Li–F ~1.56 + запас);
  B (относит.): dLiF_fin < bfin               (F ближе к Li, чем к бывшему партнёру);
  bound_to_Li = detached ∧ A ∧ B.

Класс каждого F: bonded (не оторвался) / transferred (сел на Li) / free (ушёл, но не к Li).

Выход:
  Li-F_analysis/F_detachment_report.csv — строка на каждый F (все величины);
  Li-F_analysis/binding_LiF.txt         — сводка по системам (system+complex):
      на систему — F, ближайший к Li в конце; по правилам value + (T/F), итог FINAL.

Запуск:  python3 detect_F_detachment.py
"""

import csv
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "Li-F_analysis")

M_WIN = 20          # кадров для устойчивых конечных величин (медиана последних M)
R_THRESH = 1.45     # порог относительного удлинения связи F–молекула (ρ = bfin/b0)
ELONG_THRESH = 0.6  # порог абсолютного удлинения, Å (Δ = bfin − b0)
TAU_LIF = 2.0       # порог «F сел на Li», Å (равновесие Li–F ~1.56 + запас ~0.45)

BOND_RE = re.compile(r"d_(F\d+)_([A-Za-z]+)\d+")   # d_F5_C3 -> ('F5','C')


def _t_sustained(series, times, thr, below):
    """Время начала непрерывного интервала до конца траектории, где series
    устойчиво below=False: >thr (для отрыва) / below=True: <thr (для посадки)."""
    cond = (series < thr) if below else (series > thr)
    idx = len(cond)
    for i in range(len(cond) - 1, -1, -1):
        if not cond[i]:
            idx = i + 1
            break
        idx = i
    return float(times[idx]) if idx < len(times) else float("nan")


def analyze_csv(path):
    with open(path) as f:
        r = csv.reader(f)
        header = next(r)
        data = np.array([row for row in r], dtype=float)
    col = {h: i for i, h in enumerate(header)}
    times = data[:, col["time_fs"]]
    mwin = min(M_WIN, len(times))
    bond_cols = [h for h in header if BOND_RE.fullmatch(h)]

    recs = []
    for h in bond_cols:
        f_label, partner_el = BOND_RE.fullmatch(h).groups()
        b = data[:, col[h]]                              # связь F–партнёр
        dlif = data[:, col[f"d_Li_{f_label}"]]          # расстояние Li–F того же F
        b0 = float(b[0])
        b_fin = float(np.median(b[-mwin:]))
        dlif_fin = float(np.median(dlif[-mwin:]))
        rec = {
            "f": f_label, "partner": partner_el,
            "b0": b0, "b_fin": b_fin, "b_max": float(b.max()),
            "elong": b_fin - b0, "ratio": b_fin / b0,
            "dlif_fin": dlif_fin, "dlif_min": float(dlif.min()),
            "_b": b, "_dlif": dlif,
        }
        recs.append(rec)

    # ПРАВИЛО 1: сиблинг-эталон (медиана+MAD конечных длин внутри класса партнёра)
    by_el = {}
    for rec in recs:
        by_el.setdefault(rec["partner"], []).append(rec["b_fin"])
    for rec in recs:
        sibs = np.array(by_el[rec["partner"]])
        med = float(np.median(sibs))
        s_rob = 1.4826 * float(np.median(np.abs(sibs - med)))
        rec["sib_z"] = (rec["b_fin"] - med) / s_rob if s_rob > 1e-9 else 0.0

        rec["R1"] = rec["elong"] > ELONG_THRESH          # Δ > порог
        rec["R2"] = rec["ratio"] > R_THRESH              # ρ > порог
        rec["detached"] = rec["R1"] and rec["R2"]

        # ПРАВИЛО 2: посадка на Li
        rec["A"] = rec["dlif_fin"] < TAU_LIF             # абсолют
        rec["B"] = rec["dlif_fin"] < rec["b_fin"]        # относит. (смена партнёра)
        rec["bound_to_Li"] = rec["detached"] and rec["A"] and rec["B"]

        rec["t_detach"] = (_t_sustained(rec["_b"], times, rec["b0"] * R_THRESH, below=False)
                           if rec["detached"] else float("nan"))
        rec["t_lif"] = (_t_sustained(rec["_dlif"], times, TAU_LIF, below=True)
                        if rec["bound_to_Li"] else float("nan"))

        if not rec["detached"]:
            rec["cls"] = "bonded"
        elif rec["bound_to_Li"]:
            rec["cls"] = "transferred"
        else:
            rec["cls"] = "free"
        del rec["_b"], rec["_dlif"]
    return recs


def _tf(x):
    return "T" if x else "F"


def main():
    csvs = []
    for name in os.listdir(OUT):
        m = re.fullmatch(r"((?:system|complex)_\d+(?:_\d+)?(?:_50K)?)_LiF\.csv", name)
        if m:
            csvs.append((m.group(1), os.path.join(OUT, name)))
    csvs.sort(key=lambda t: (t[0].split("_")[0], int(t[0].split("_")[1])))
    if not csvs:
        raise SystemExit(f"Нет *_LiF.csv в {OUT}/ — сначала запусти analyze_lif*.py")

    all_rows = []          # подробно, на каждый F
    per_system = []        # (sysname, представитель-rec)
    for sysname, path in csvs:
        recs = analyze_csv(path)
        for r in recs:
            all_rows.append((sysname, r))
        # представитель системы = F, ближайший к Li в конце (он образует LiF, если образует)
        rep = min(recs, key=lambda r: r["dlif_fin"])
        per_system.append((sysname, rep))

    # --- подробный CSV ---
    rep_csv = os.path.join(OUT, "F_detachment_report.csv")
    with open(rep_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "F_atom", "partner", "class",
                    "b0_A", "bfin_A", "bmax_A", "elong_A", "ratio", "sib_z",
                    "R1_elong", "R2_ratio", "detached",
                    "dLiF_fin_A", "A_abs", "B_rel", "bound_to_Li",
                    "t_detach_fs", "t_LiF_fs"])
        for sysname, r in all_rows:
            w.writerow([sysname, r["f"], r["partner"], r["cls"],
                        f"{r['b0']:.3f}", f"{r['b_fin']:.3f}", f"{r['b_max']:.3f}",
                        f"{r['elong']:.3f}", f"{r['ratio']:.3f}", f"{r['sib_z']:.1f}",
                        _tf(r["R1"]), _tf(r["R2"]), _tf(r["detached"]),
                        f"{r['dlif_fin']:.3f}", _tf(r["A"]), _tf(r["B"]), _tf(r["bound_to_Li"]),
                        f"{r['t_detach']:.1f}" if r["detached"] else "",
                        f"{r['t_lif']:.1f}" if r["bound_to_Li"] else ""])

    # --- сводная txt по системам ---
    write_binding_txt(per_system)

    print(f"Подробно: {rep_csv}")
    print(f"Сводка:   {os.path.join(OUT, 'binding_LiF.txt')}")
    n_tr = sum(rep["bound_to_Li"] for _, rep in per_system)
    print(f"\nСистем всего: {len(per_system)} | с образованием Li–F (FINAL=T): {n_tr}")
    for sysname, rep in per_system:
        if rep["bound_to_Li"]:
            print(f"  {sysname}: F{rep['f'][1:]} -> Li  "
                  f"(Δ={rep['elong']:.2f}, ρ={rep['ratio']:.2f}, "
                  f"dLiF={rep['dlif_fin']:.2f}, t_LiF={rep['t_lif']:.0f} фс)")


def write_binding_txt(per_system):
    """Сводка: строка на систему, по правилам value + (T/F), итог FINAL."""
    path = os.path.join(OUT, "binding_LiF.txt")
    head = (
        "# ============================================================================\n"
        "#  ОБРАЗОВАНИЕ Li-F ПО ТРАЕКТОРИИ AIMD\n"
        "#  Вопрос на каждую систему: оторвался ли атом F от своей молекулы И сел ли\n"
        "#  он именно на литий (т.е. образовалась связь Li-F).\n"
        "# ============================================================================\n"
        "#\n"
        "#  Для каждого F есть два ряда по времени:\n"
        "#    b(t)    — длина связи F с его 'родным' тяжёлым атомом-партнёром (C, у\n"
        "#              сульфонилфторидов S); партнёр зафиксирован по кадру 0;\n"
        "#    dLiF(t) — расстояние Li-F.\n"
        "#  'Конечные' величины берутся УСТОЙЧИВО — как медиана по последним M кадрам\n"
        "#  (медиана глушит тепловые всплески: разрыв/посадка должны ДЕРЖАТЬСЯ).\n"
        "#\n"
        "#  ----------------------------- ПАРАМЕТРЫ ----------------------------------\n"
        f"#    M           = {M_WIN:<4g} кадров — окно усреднения 'конца' (медиана последних M).\n"
        f"#    ELONG_THRESH= {ELONG_THRESH:<4g} A    — порог абсолютного удлинения связи (правило R1).\n"
        f"#    R_THRESH    = {R_THRESH:<4g}      — порог относительного удлинения bfin/b0 (R2)\n"
        "#                          и порога 'связь выше нормы' при расчёте t_detach.\n"
        f"#    TAU_LIF     = {TAU_LIF:<4g} A    — порог 'F сел на Li' (равновесие Li-F ~1.56 A +\n"
        "#                          запас на тепловые колебания/координацию) — правило A.\n"
        "#\n"
        "#  ----------------------------- СТОЛБЦЫ ------------------------------------\n"
        "#    system  — папка расчёта (system_<i> = Li+одна молекула; complex_<i> = Li+весь\n"
        "#              комплекс). В одной таблице обе серии.\n"
        "#    F       — номер атома фтора (1-based, как в .xyz) — ПРЕДСТАВИТЕЛЬ системы:\n"
        "#              F, ближайший к Li в конце траектории (именно он образует LiF,\n"
        "#              если образует). Полная картина по всем F — в F_detachment_report.csv.\n"
        "#\n"
        "#    -- Правило 1: оторвался ли F от молекулы (нужны ОБА: R1 и R2) --\n"
        "#    elong   — удлинение связи: bfin - b0, A (b0 = связь на старте).\n"
        "#    R1      — выполнено ли elong > ELONG_THRESH (T/F).\n"
        "#    ratio   — относительное удлинение: bfin / b0 (безразмерно).\n"
        "#    R2      — выполнено ли ratio > R_THRESH (T/F).\n"
        "#              detached (отрыв) = R1 И R2.\n"
        "#\n"
        "#    -- Правило 2: сел ли F на Li, поверх отрыва (нужны ОБА: A и B) --\n"
        "#    dLiF    — устойчивое конечное расстояние Li-F (медиана последних M), A.\n"
        "#    A       — выполнено ли dLiF < TAU_LIF (T/F)  [абсолютный: длина связи Li-F].\n"
        "#    margin  — bfin - dLiF, A. Знак '+' => F ближе к Li, чем к бывшему партнёру\n"
        "#              (F сменил партнёра на Li).\n"
        "#    B       — выполнено ли margin > 0, т.е. dLiF < bfin (T/F)  [относительный].\n"
        "#\n"
        "#    t_LiF   — время образования Li-F, фс: начало непрерывного интервала\n"
        "#              dLiF < TAU_LIF до конца траектории ('-' если связи нет).\n"
        "#              t_LiF=0 => Li был сближен с этим F уже на старте (контактная пара).\n"
        "#    FINAL   — ИТОГ: T  <=>  R1 и R2 и A и B  (F оторвался от молекулы И сел на Li).\n"
        "# ============================================================================\n"
        "#\n"
    )
    cols = ["system", "F", "elong", "R1", "ratio", "R2",
            "dLiF", "A", "margin", "B", "t_LiF", "FINAL"]
    widths = [11, 4, 7, 3, 6, 3, 6, 3, 7, 3, 6, 6]

    def row(vals):
        return "  ".join(str(v).rjust(w) for v, w in zip(vals, widths))

    lines = [head, row(cols), ""]
    for sysname, r in per_system:
        margin = r["b_fin"] - r["dlif_fin"]
        lines.append(row([
            sysname, r["f"],
            f"{r['elong']:.2f}", _tf(r["R1"]),
            f"{r['ratio']:.2f}", _tf(r["R2"]),
            f"{r['dlif_fin']:.2f}", _tf(r["A"]),
            f"{margin:+.2f}", _tf(r["B"]),
            f"{r['t_lif']:.0f}" if r["bound_to_Li"] else "-",
            _tf(r["bound_to_Li"]),
        ]))
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
