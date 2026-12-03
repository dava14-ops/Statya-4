#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
export_calendar_operations.py
Выгрузка детализированного распределения механизированных операций календарной модели
(операция x месяц x тип трактора) в results/calendar_operations_by_month.csv и
results/calendar_operations_pivot.csv. Использует biogas_tractor_model_v7_1.py без изменений;
расчёт тот же, что в режиме `calendar` (базовые параметры, парк 4 дизельных + 7 газовых + 1 электрический).

Запуск:  python export_calendar_operations.py [--out results]
Единицы: кВт·ч работы на валу.
"""
import argparse
import os
import numpy as np
import pandas as pd
import biogas_tractor_model_v7_1 as m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    # monthly_lp использует решение второго вызова LP.solve (лексикографический этап с c_override);
    # перехватываем его, не меняя код модели, чтобы таблица в точности совпадала с p3_by_operation.csv.
    calls = []
    orig_solve = m.LP.solve

    def rec_solve(self, c_override=None):
        r_ = orig_solve(self, c_override=c_override)
        calls.append((self, r_))
        return r_

    m.LP.solve = rec_solve
    p = m.make_params()
    fleet = m.Fleet()
    r = m.monthly_lp(p, fleet, calc_split_ranges=True)
    m.LP.solve = orig_solve
    lp, res = calls[1]                     # второй этап (тот же, что даёт summary и by_op)
    op_names = list(r["by_op"].index)

    rows = []
    for key, i in lp.idx.items():
        if key[0] == "w":
            rows.append(dict(operation=op_names[key[1]], month=m.MONTHS[key[2]], month_no=key[2] + 1,
                             tractor_type=key[3], work_kwh=float(res.x[i])))
    for key, i in lp.idx.items():
        if key[0] == "unmet":
            rows.append(dict(operation=op_names[key[1]], month="", month_no=0,
                             tractor_type="unmet", work_kwh=float(res.x[i])))
    df = pd.DataFrame(rows)
    df["work_kwh"] = df["work_kwh"].where(df["work_kwh"].abs() > 1e-6, 0.0)
    df = df.sort_values(["operation", "month_no", "tractor_type"]).reset_index(drop=True)
    df.round(1).to_csv(f"{a.out}/calendar_operations_by_month.csv", index=False, encoding="utf-8-sig")

    piv = (df[df.month_no > 0].pivot_table(index=["operation", "tractor_type"], columns="month_no",
                                           values="work_kwh", aggfunc="sum", fill_value=0.0)
           .reindex(columns=range(1, 13), fill_value=0.0))
    piv.columns = [m.MONTHS[c - 1] for c in piv.columns]
    piv["Год"] = piv.sum(axis=1)
    piv = piv.loc[(piv != 0).any(axis=1)]
    piv.round(0).to_csv(f"{a.out}/calendar_operations_pivot.csv", encoding="utf-8-sig")

    # контроль: суммы по типам и операциям совпадают с p3_by_operation.csv / p3_monthly.csv
    chk_op = df[df.month_no > 0].pivot_table(index="operation", columns="tractor_type", values="work_kwh", aggfunc="sum", fill_value=0.0)
    d_op = float(np.abs(chk_op.reindex(r["by_op"].index)[["diesel", "gas", "el"]].values - r["by_op"][["diesel", "gas", "el"]].values).max())
    chk_m = df[df.month_no > 0].pivot_table(index="month_no", columns="tractor_type", values="work_kwh", aggfunc="sum", fill_value=0.0).reindex(range(1, 13), fill_value=0.0)
    d_m = float(np.abs(chk_m[["diesel", "gas", "el"]].values - r["work"][["diesel", "gas", "el"]].values).max())
    print(f"Контроль: макс. расхождение с by_op = {d_op:.3g} кВт·ч, с помесячной работой = {d_m:.3g} кВт·ч")
    print(f"Записаны {a.out}/calendar_operations_by_month.csv и {a.out}/calendar_operations_pivot.csv")


if __name__ == "__main__":
    main()
