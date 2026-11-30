#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
biogas_tractor_model.py  (v7.1)
=============================
Расширение сценарной балансовой модели «биогаз -> тракторный парк»:

  1. ЧУВСТВИТЕЛЬНОСТЬ: Монте-Карло, индексы Соболя с bootstrap-ДИ, OAT (P10/P90),
     порог самодостаточности (голов КРС на 1000 га и необходимая доля ресурса),
     проверка устойчивости знака сравнения «биометан против CHP».
  2. ЧИСТЫЙ ЭНЕРГОБАЛАНС: тепло дигестора, эл. на дигестор/апгрейд/компримирование,
     проскок и утечки CH4 (энергия и масса), дизель на силос и дигестат, избыток тепла.
  3. КАЛЕНДАРНАЯ МОДЕЛЬ (ЛП, помесячно): операции с агросроками, парк с раздельными
     характеристиками типов тракторов, склад газа/электричества, экспорт, невыполненные работы.

СОГЛАШЕНИЯ
  * x (годовая модель) - ЭФФЕКТИВНАЯ доля метана ПОСЛЕ котла, идущая в когенерацию.
    В статье (разд. 4.2) x тоже эффективная доля после котла; для сопоставления выводится x_gross=(C+B)/G.
  * Годовая модель: доли тяги s_эл, s_газ ЭКЗОГЕННЫ (сценарий). Календарный ЛП: доли ЭНДОГЕННЫ
    (ограничены парком, батареей, допустимостью операций). Числа двух слоёв нельзя смешивать.
  * Автономность: собственные нужды установки покрываются из CHP (island=True), импорт из сети
    в годовой модели не допускается (см. sign_robustness для альтернативы).
  * Метка F в ЛП - нераспределённый метан; дальнейший маршрут не задан; GHG от F не оценивается.
  * Граница базового сценария («без дигестора»): полевые операции по полной норме л/га +
    вывоз сырого навоза. Система: полевые операции (с поправкой на замещение удобрений
    fert_offset) + заготовка силоса + вывоз дигестата.

ВАЖНО. Все диапазоны (RANGES), климат (T_AMB), доли пригодных дней (WORKABLE), состав
операций и характеристики парка (Fleet) - ПЛЕЙСХОЛДЕРЫ (правдоподобные порядки величин).
Перед статьёй каждый нужно заменить данными хозяйства или ссылкой. Шаг сетки x - 0,005
(годовая модель) / 0,01 (порог): не указывать x точнее этого разрешения.

ИЗМЕНЕНИЯ v3 относительно v2:
  * исправлена индексация месяцев в monthly_lp (метки окон операций 1..12 -> индексы 0..11);
  * регуляризатор на маршрутах C/U/B убран; нераспределённый метан F штрафуется явно (f_penalty);
  * добавлен необязательный сток тепла (heat_sink_kwh), без него тепловая граница односторонняя;
  * климат T_AMB - нормы 1991-2020 по станции Москва (ВДНХ); весенние окна перенесены на апрель-май;
  * спрос в чувствительности задан удельной работой на валу shaft_kwh_ha (вместо независимых л/га и КПД);
  * новый режим `v3`: пороги (поголовье x силос), парк как результат, аналитика eta_gas*, границы F.

ИЗМЕНЕНИЯ v4 относительно v3 (по результатам внешней проверки рукописи):
  1. Декомпозиция «биометан - CHP»: вклад факторов (тепло дигестора, собственная электроэнергия, проскок и
     утечки) считается усреднением по всем порядкам включения (значения Шепли) и в двух крайних порядках;
     последовательная таблица v3 зависит от порядка шагов. Добавлен множитель тепловой нагрузки heat_scale.
  2. F (нераспределённый метан) - НЕ единственная величина: при минимуме дизеля это ИНТЕРВАЛ [F_lo; F_hi].
     F_hi = максимум избытка (лексикографика v3), F_lo = минимум при замкнутой границе (без экспорта,
     вся нетто-электроэнергия используется, тепло <= H + сток). Функция f_bounds().
  3. Свипы календарного результата по параметрам ёмкости (WORKABLE, смена, derate_gas, мощность, дата начала
     весенних работ) и малый ансамбль QMC (RANGES_CAL); monthly_lp принимает workable=.
  4. Диапазон КПД газового двигателя расширен до 0,42 (значение, принятое в von Rüden et al., Energy 2026);
     добавлена доля сценариев ансамбля, где биометан лучше CHP. База (0,30) не менялась.
  5. Реальный (diesel_l) и приведённый (diesel_adj_l: невыполненное условно доделывает дизель) расход
     дизеля разведены в свипах; добавлены загрузка парка по месяцам и поиск состава парка с минимумом
     недовыполнения (fleet_search). v3 и all теперь воспроизводят 16,3% и 5,8% для 8 и 9 тракторов.
  6. gas_share_optimal_min/max считаются на множестве с тем же ограничением второго этапа (stage2_lock).

ИЗМЕНЕНИЯ v5 относительно v4 (по результатам повторной проверки v4):
  1. ИСПРАВЛЕНА ошибка в RANGES: ключи "hrt" и "u_value" попали в комментарий строки eta_gas и выпали из
     словаря (было 20 параметров вместо 22). Восстановлены; в selftest добавлены проверки len(RANGES)==22 и
     RANGES + RANGES_THRESHOLD == LABELS. Последовательность Соболя теперь 44-мерная: табл. 4, ансамбль МК
     и порог по ансамблю ПЕРЕСЧИТАНЫ.
  2. Вклад факторов в разность «биометан - CHP» считается по 4 факторам (24 порядка): апгрейд+компримирование,
     тепло дигестора, проскок+утечки, электроэнергия на дигестор (последний улучшает положение газовой ветви).
  3. rdapk_reproduction(): ступенчатое воспроизведение нормы РД-АПК «70% биогаза на обогрев» (подача по
     температуре воздуха, только навоз, U, HRT); параметр t_feed_min в BASE.
  4. Ряд «дни с осадками >1 мм» остаётся ПОМЕЧЕННЫМ КАК НЕПРОВЕРЕННЫЙ (первоисточник не подтверждён) и не
     используется в рукописи; workable_by_precip_unverified обнуляет ноябрь-март (раньше docstring и код расходились).
  5. Доля ноября-марта в F: симплекс HiGHS даёт 91,4%, но на множестве оптимальных решений ЛП она
     НЕ единственна (см. v7: f_share_range) - в рукописи v7 приводится интервал.
  6. Добавлен регрессионный тест на сочетание lexicographic=False, calc_split_ranges=True, stage2_lock=True.

ИЗМЕНЕНИЯ v6 относительно v5 (по результатам проверки рукописи v5; расчётная часть НЕ менялась):
  1. Рис. 2 (календарь): подписи легенды левой панели переведены на русский (были diesel / gas / el).
  2. Числовые результаты всех режимов идентичны v5 (проверено сравнением выходных таблиц).

ИЗМЕНЕНИЯ v7 относительно v6 (по результатам проверки листа замечаний v5->v5.1 против v6; базовые числа НЕ менялись):
  1. f_share_range(): диапазон доли ноября-марта в F на множестве оптимальных решений ЛП (при фиксированных
     дизеле и итоговом F). Показано: 86,7-92,0% (F_max, сток не ограничен / 0,6), HiGHS-IPM даёт 86,7%, симплекс 91,4%.
  2. rdapk_reproduction(): таблица 10 пересчитана - убраны шаги U=2/U=3 (противоречат п. 10.14 нормы); добавлено
     разбавление сырья до влажности 92% и 96% (п. 10.2 нормы допускает 90-96%) и колонки с КПД котла (H/(eta_k*G)).
  3. stage2_lock применяется при calc_split_ranges независимо от lexicographic; в summary добавлен диапазон
     C+U+B на множестве решений (cub_range_GWh) - тест v7 проверяет именно сужение.
  4. Удалён мёртвый код NOV_MAR; докстринги исправлены (РД-АПК -17, табл. 3; определение x).
  5. Тест РД-АПК сравнивает с независимым расчётом и с округлением, напечатанным в статье (12,1 / 10,6).
  6. Тест-инвариант diesel_hi == diesel_lo == diesel_open в f_bounds.
  7. Рис. «порог»: extend="max" (область индекса > 3,2 была не закрашена).
  8. Новый режим v7: числа правок рукописи v7 (интервалы F, ансамбль тепла, загрузка CHP, экспорт, fert_offset, граница базы).

ИЗМЕНЕНИЯ v7.1 относительно v7 (по результатам проверки рукописи v7; базовые числа НЕ менялись):
  1. evaluate()/cover_det(): необязательный аргумент d_fixed - порог самодостаточности при ФИКСИРОВАННОЙ нагрузке D
     (в статье внутренние операции масштабируются с массой загрузки; d_fixed показывает, как сильно это допущение
     влияет на порог). Режим v7 печатает оба варианта.
  2. Режим v7: календарная модель при малом силосе (1500 и 1000 т) - порог по годовому ресурсу не гарантирует
     календарной выполнимости; непрерывный x_floor (разность «биометан - CHP» без дискретизации сетки 0,005);
     эквивалент коэффициента технической готовности 0,9; CHP 100 кВт(эл); состав эталонных баз дизельного эквивалента.
  3. Режим v7 пишет таблицы приложения статьи: v7_appendix_operations.csv, v7_appendix_ranges.csv,
     v7_appendix_ranges_cal.csv, v7_silage_calendar.csv, v7_threshold_fixed_load.csv.
  4. Рисунки статьи (рис. 1-3) сохраняются с dpi = 300 (было 150).

Запуск:
    python biogas_tractor_model.py selftest
    python biogas_tractor_model.py all --out results
    python biogas_tractor_model.py sensitivity --n-base 4096 --mc 8192
    python biogas_tractor_model.py calendar --out results
    python biogas_tractor_model.py v3 --out results_v3
    python biogas_tractor_model.py v4 --out results_v4
    python biogas_tractor_model.py v7 --out results_v7
"""
from __future__ import annotations

import argparse
import os
from dataclasses import dataclass

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.stats import qmc, spearmanr, triang

# ----------------------------------------------------------------------------
# 0. Константы, базовые значения и диапазоны
# ----------------------------------------------------------------------------
MONTHS = ["Янв", "Фев", "Мар", "Апр", "Май", "Июн", "Июл", "Авг", "Сен", "Окт", "Ноя", "Дек"]
DAYS = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], float)
W = DAYS / DAYS.sum()

# Среднемесячная температура воздуха, °C: станция Москва (ВДНХ), WMO 27612, нормы 1991-2020
# (сводная таблица pogodaiklimat.ru / Thermograph.ru; при публикации сослаться на первичный источник).
T_AMB = np.array([-6.2, -5.9, -0.7, 6.9, 13.6, 17.3, 19.7, 17.6, 11.9, 5.8, -0.5, -4.4])
# ПЛЕЙСХОЛДЕР: доля календарных дней, пригодных для полевых работ
WORKABLE = np.array([0.0, 0.0, 0.10, 0.55, 0.70, 0.80, 0.80, 0.80, 0.70, 0.50, 0.10, 0.0])

CP_SUBSTRATE = 1.16   # кВт·ч/(т·К) = 4,19 кДж/(кг·К) / 3,6
T_FEED_MIN = 10.0     # °C, температура подачи субстрата не ниже

# Числа исходного сценария статьи (для контроля; НЕ зависят от BASE)
LEGACY = dict(n_cattle=1000.0, m_manure=20.0, y_manure=30.0, silage_t=5000.0, y_silage=190.0,
              phi=0.55, ncv_ch4=9.97, ncv_diesel=10.0, area_ha=4500.0, diesel_l_ha=90.0,
              eta_diesel=0.35, eta_chp_e=0.38, own=0.08, eta_charge=0.90, eta_drive=0.88,
              upg=0.93, eta_gas=0.30)

BASE = dict(
    # --- из статьи ---
    n_cattle=1000.0, area_ha=4500.0, silage_t=5000.0, m_manure=20.0,
    y_manure=30.0, y_silage=190.0, phi_manure=0.55, phi_silage=0.55,
    ncv_ch4=9.97, ncv_diesel=10.0, diesel_l_ha=90.0, eta_diesel=0.35,
    eta_charge=0.90, eta_drive=0.88, eta_gas=0.30,
    # --- новое (плейсхолдеры) ---
    collect=1.0,
    chp_total=0.83,              # eta_e + eta_th
    chp_e_share=0.38 / 0.83,     # доля электрической части: eta_e = 0,38; eta_th = 0,45
    eta_boiler=0.90,
    e_dig=0.15,                  # кВт·ч(эл)/м³ биогаза: перемешивание, насосы, подготовка
    e_upg=0.046,                 # кВт·ч(эл)/кВт·ч(CH4) на входе в апгрейд (~0,25 кВт·ч/м³ сырого газа)
    e_comp=0.025,                # кВт·ч(эл)/кВт·ч(CH4) биометана на компримирование (~0,25 кВт·ч/м³ CH4)
    slip=0.01, leak=0.01,
    t_dig=38.0, hrt=40.0, u_value=0.5,
    l_silage=2.5, l_digestate=1.2,
    rho_biogas=1.2,              # кг/м³, для массового баланса дигестата
    ch4_density=0.717,           # кг/м³ (0 °C, 1 атм), для массы потерь CH4
    fert_offset=0.0,             # доля нормы внесения удобрений, замещаемая дигестатом
    silage_per_head=5.0,         # т силоса на голову (только для порога самодостаточности)
    heat_scale=1.0,              # множитель тепловой потребности дигестора (1 = база; для анализа границы учёта тепла)
    t_feed_min=10.0,             # °C: температура подачи не ниже этого значения (-99 = подача при температуре воздуха)
)

# (минимум, мода, максимум) для треугольных распределений. ПЛЕЙСХОЛДЕРЫ.
RANGES = {
    "m_manure": (12.0, 20.0, 25.0), "collect": (0.6, 0.85, 1.0),
    "y_manure": (15.0, 30.0, 45.0), "y_silage": (150.0, 190.0, 230.0),
    "phi_manure": (0.50, 0.55, 0.62), "phi_silage": (0.50, 0.55, 0.58),
    "shaft_kwh_ha": (210.0, 315.0, 385.0),  # = (60; 90; 110) л/га x 10 кВт·ч/л x 0,35 - те же крайние точки, но одна величина
    "chp_total": (0.78, 0.83, 0.88), "chp_e_share": (0.40, 0.38 / 0.83, 0.52),
    "eta_boiler": (0.85, 0.90, 0.95), "e_dig": (0.08, 0.15, 0.25),
    "e_upg": (0.025, 0.046, 0.080), "e_comp": (0.015, 0.025, 0.045),
    "slip": (0.002, 0.01, 0.03), "leak": (0.0, 0.01, 0.04),
    "eta_charge": (0.85, 0.90, 0.95), "eta_drive": (0.82, 0.88, 0.92),
    # v4: верх 0,42 - значение von Rüden et al. 2026; стенд [4] даёт ~0,31 при ~0,32 у дизеля
    "eta_gas": (0.24, 0.30, 0.42),
    "hrt": (30.0, 40.0, 60.0), "u_value": (0.3, 0.5, 1.0),
    "l_silage": (1.5, 2.5, 4.0), "l_digestate": (0.6, 1.2, 2.5),
}
# параметры, влияющие только на порог самодостаточности (в Соболь не входят)
RANGES_THRESHOLD = {"silage_per_head": (3.0, 5.0, 7.0)}

LABELS = {
    "m_manure": "Навоз, т/гол·год", "collect": "Доля собираемого навоза",
    "y_manure": "Выход биогаза, навоз, м³/т", "y_silage": "Выход биогаза, силос, м³/т",
    "phi_manure": "Доля CH₄, навоз", "phi_silage": "Доля CH₄, силос",
    "shaft_kwh_ha": "Работа на валу, кВт·ч/га",
    "chp_total": "Суммарный КПД CHP (эл.+тепло)", "chp_e_share": "Доля эл. в КПД CHP",
    "eta_boiler": "КПД котла", "e_dig": "Эл. на дигестор, кВт·ч/м³",
    "e_upg": "Эл. на апгрейд, кВт·ч/кВт·ч", "e_comp": "Эл. на компримирование, кВт·ч/кВт·ч",
    "slip": "Проскок CH₄ при апгрейде", "leak": "Утечки биогаза",
    "eta_charge": "КПД зарядки", "eta_drive": "КПД эл. привода",
    "eta_gas": "КПД газового двигателя", "hrt": "Время сбраживания, сут",
    "u_value": "U реактора, Вт/(м²·К)", "l_silage": "Дизель на силос, л/т",
    "l_digestate": "Дизель на дигестат, л/т", "silage_per_head": "Силос, т/гол",
}


def make_params(samples: dict | None = None) -> dict:
    """Базовые значения, где часть параметров заменена массивами (n,) -> (n,1)."""
    p = dict(BASE)
    if samples:
        for k, v in samples.items():
            p[k] = np.asarray(v, float).reshape(-1, 1)
        if "shaft_kwh_ha" in samples:
            p["diesel_l_ha"] = p["shaft_kwh_ha"] / (p["ncv_diesel"] * p["eta_diesel"])
    return p


def set_param(p: dict, name: str, value: float) -> None:
    """Задать скалярный параметр; shaft_kwh_ha пересчитывается в л/га при базовом КПД дизеля."""
    p[name] = value
    if name == "shaft_kwh_ha":
        p["diesel_l_ha"] = value / (p["ncv_diesel"] * p["eta_diesel"])


def chp_eff(p: dict):
    """(eta_e, eta_th) из суммарного КПД и доли электрической части (физически связаны)."""
    e = p["chp_total"] * p["chp_e_share"]
    return e, p["chp_total"] - e


def digestate_t(p: dict, feed_t, biogas_m3):
    """Массовый баланс: дигестат = загрузка - масса биогаза."""
    return feed_t - biogas_m3 * p["rho_biogas"] / 1000.0


# ----------------------------------------------------------------------------
# 0a. «Старая» модель из статьи (контрольный пересчёт, полностью на LEGACY)
# ----------------------------------------------------------------------------
def legacy_article(s_el: float = 0.30, s_gas: float = 0.40) -> dict:
    b = LEGACY
    v = b["n_cattle"] * b["m_manure"] * b["y_manure"] + b["silage_t"] * b["y_silage"]
    e_ch4 = v * b["phi"] * b["ncv_ch4"]
    e_dies = b["area_ha"] * b["diesel_l_ha"] * b["ncv_diesel"] * b["eta_diesel"]
    eta_el = b["eta_chp_e"] * (1 - b["own"]) * b["eta_charge"] * b["eta_drive"]
    eta_gas = b["upg"] * b["eta_gas"]
    return dict(
        biogas_m3=v, E_CH4_GWh=e_ch4 / 1e6, E_diesel_shaft_GWh=e_dies / 1e6,
        eta_el_chain=eta_el, eta_gas_chain=eta_gas,
        shaft_el_GWh=e_ch4 * eta_el / 1e6, shaft_gas_GWh=e_ch4 * eta_gas / 1e6,
        x_min=s_el * e_dies / (e_ch4 * eta_el),
        x_max=1 - s_gas * e_dies / (e_ch4 * eta_gas),
        resource_share_needed=(s_el * e_dies / eta_el + s_gas * e_dies / eta_gas) / e_ch4,
    )


# ----------------------------------------------------------------------------
# 2. Чистый годовой энергобаланс (векторизован по выборке и по сетке x)
# ----------------------------------------------------------------------------
def heat_demand_annual(p: dict, feed_t):
    t_feed = np.maximum(T_AMB, p.get("t_feed_min", T_FEED_MIN))
    sub = feed_t * CP_SUBSTRATE * (p["t_dig"] - (W * t_feed).sum())
    vol = p["hrt"] * feed_t / 365.0
    dia = (4.0 * vol / np.pi) ** (1.0 / 3.0)
    surf = 1.5 * np.pi * dia ** 2
    # упрощение: потери через пол считаются по T воздуха (завышение зимой)
    loss = p["u_value"] * surf * (p["t_dig"] - (W * T_AMB).sum()) * 8760.0 / 1000.0
    return (sub + loss) * p["heat_scale"]


def heat_demand_monthly(p: dict, feed_t: float) -> np.ndarray:
    t_feed = np.maximum(T_AMB, p.get("t_feed_min", T_FEED_MIN))
    sub = feed_t * W * CP_SUBSTRATE * (p["t_dig"] - t_feed)
    vol = p["hrt"] * feed_t / 365.0
    dia = (4.0 * vol / np.pi) ** (1.0 / 3.0)
    surf = 1.5 * np.pi * dia ** 2
    loss = p["u_value"] * surf * (p["t_dig"] - T_AMB) * 24.0 * DAYS / 1000.0
    return (sub + loss) * p["heat_scale"]


def annual_model(p: dict, x) -> dict:
    """x - эффективная доля метана после котла, направляемая в CHP (см. docstring модуля)."""
    eta_e, eta_th = chp_eff(p)
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    sil = p["silage_t"]
    v_man, v_sil = man * p["y_manure"], sil * p["y_silage"]
    biogas = v_man + v_sil
    g_gross = (v_man * p["phi_manure"] + v_sil * p["phi_silage"]) * p["ncv_ch4"]
    g = g_gross * (1.0 - p["leak"])
    h = heat_demand_annual(p, man + sil)

    k = eta_th * x
    b = np.clip((h - k * g) / (p["eta_boiler"] - k), 0.0, g)
    avail = g - b
    c, u = x * avail, (1.0 - x) * avail
    par = p["e_dig"] * biogas + (p["e_upg"] + p["e_comp"] * (1.0 - p["slip"])) * u
    el_net = c * eta_e - par
    shaft_el = np.maximum(el_net, 0.0) * p["eta_charge"] * p["eta_drive"]
    shaft_gas = u * (1.0 - p["slip"]) * p["eta_gas"]

    kdz = p["ncv_diesel"] * p["eta_diesel"]
    dig = digestate_t(p, man + sil, biogas)
    d_field_full = p["area_ha"] * p["diesel_l_ha"] * kdz
    d_field = d_field_full * (1.0 - p["fert_offset"] * 10.0 / 90.0)
    d_int = (sil * p["l_silage"] + dig * p["l_digestate"]) * kdz
    d_base = d_field_full + man * p["l_digestate"] * kdz        # «без дигестора»
    return dict(
        G_gross=g_gross, G=g, H=h, B=b, C=c, U=u, par=par, el_net=el_net,
        island=el_net >= 0.0, shaft_el=shaft_el, shaft_gas=shaft_gas,
        heat_surplus=np.maximum(c * eta_th + b * p["eta_boiler"] - h, 0.0),
        x_gross=(c + b) / g,
        ch4_loss_t=(g_gross * p["leak"] + p["slip"] * u) / p["ncv_ch4"] * p["ch4_density"] / 1000.0,
        D_field=d_field, D_int=d_int, D=d_field + d_int, D_base=d_base, biogas=biogas,
    )


def evaluate(p: dict, s_el: float, s_gas: float, n_grid: int = 201, d_fixed: float | None = None) -> dict:
    """Индекс покрытия, допустимый интервал x (эффективный и валовой), сравнение цепочек."""
    if s_el < 0 or s_gas < 0 or s_el + s_gas <= 0:
        raise ValueError("s_el, s_gas >= 0 и s_el + s_gas > 0")
    grid = np.linspace(0.0, 1.0, n_grid)
    m = annual_model(p, grid[None, :])
    shp = m["shaft_el"].shape
    d = np.broadcast_to(m["D"], shp)
    if d_fixed is not None:      # v7.1: нагрузка D задана извне (не масштабируется с сырьём)
        d = np.full(shp, float(d_fixed))
    with np.errstate(divide="ignore", invalid="ignore"):
        cov_el = np.where(s_el > 0, m["shaft_el"] / (max(s_el, 1e-12) * d), np.inf)
        cov_gas = np.where(s_gas > 0, m["shaft_gas"] / (max(s_gas, 1e-12) * d), np.inf)
    cov = np.where(m["island"], np.minimum(cov_el, cov_gas), 0.0)
    rows = np.arange(shp[0])
    cover_idx = cov.max(axis=1)
    ok = cov >= 1.0
    any_ok = ok.any(1)
    i_lo, i_hi = ok.argmax(1), n_grid - 1 - ok[:, ::-1].argmax(1)
    xg = np.broadcast_to(m["x_gross"], shp)
    nan = np.nan
    isl = m["island"]
    any_isl = isl.any(1)
    i_fl = isl.argmax(1)
    gas0 = np.where(any_isl, m["shaft_gas"][rows, i_fl], nan)   # минимум CHP для автономности
    el1 = m["shaft_el"][:, -1]                                  # «только CHP»
    with np.errstate(divide="ignore", invalid="ignore"):
        gas_vs_chp = np.where(el1 > 0, gas0 / el1 - 1.0, nan)
    return dict(
        cover_idx=cover_idx,
        x_lo=np.where(any_ok, grid[i_lo], nan), x_hi=np.where(any_ok, grid[i_hi], nan),
        x_gross_lo=np.where(any_ok, xg[rows, i_lo], nan), x_gross_hi=np.where(any_ok, xg[rows, i_hi], nan),
        x_floor=np.where(any_isl, grid[i_fl], nan), x_best=grid[cov.argmax(axis=1)],
        gas_vs_chp=gas_vs_chp, D=d[:, 0],
    )


def energy_flows(p: dict, x: float) -> pd.Series:
    m = annual_model(p, np.array([[x]]))
    f = lambda k: float(np.asarray(m[k]).ravel()[0]) / 1e6
    eta_e, eta_th = chp_eff(p)
    return pd.Series({
        "CH4 валовой, ГВт·ч": f("G_gross"), "- утечки": f("G_gross") - f("G"),
        "- в котёл (тепло дигестора)": f("B"), "= в CHP": f("C"), "= в апгрейд": f("U"),
        "Эл. выработка CHP": f("C") * eta_e,
        "- собств. нужды (дигестор+апгрейд+компр.)": f("par"),
        "= эл. на зарядку (нетто; <0 - неавтономно)": f("el_net"),
        "Вал, электрическая цепочка": f("shaft_el"), "Вал, газовая цепочка": f("shaft_gas"),
        "Избыток тепла, ГВт·ч(тепл.)": f("heat_surplus"),
        "Потери CH4 (утечки+проскок), т/год": f("ch4_loss_t") * 1e6,
        "x_gross = (C+B)/G": float(np.asarray(m["x_gross"]).ravel()[0]),
        "Нагрузка системы (поле+силос+дигестат)": f("D"),
        "в т.ч. внутренние операции": f("D_int"),
        "База «без дигестора» (поле+навоз)": f("D_base"),
    })


def _routes(p: dict, autonomous: bool = True) -> dict:
    grid = np.linspace(0.0, 1.0, 201)[None, :]
    m = annual_model(p, grid)
    isl = m["island"][0]
    i0 = int(isl.argmax()) if autonomous and isl.any() else 0
    gas, el = float(m["shaft_gas"][0, i0]), float(m["shaft_el"][0, -1])
    return dict(x_gas_route=float(grid[0, i0]), shaft_gas_GWh=gas / 1e6, shaft_all_chp_GWh=el / 1e6,
                gas_vs_chp_pct=100 * (gas / el - 1), heat_surplus_gas_GWh=float(m["heat_surplus"][0, i0]) / 1e6,
                heat_surplus_chp_GWh=float(m["heat_surplus"][0, -1]) / 1e6)


def sign_robustness() -> pd.DataFrame:
    """Устойчивость знака «биометан - CHP» к допущениям (знак НЕ универсален)."""
    p0 = make_params()
    p_noel = make_params()
    p_noel["e_upg"] = p_noel["e_comp"] = 0.0
    rows = {
        "база, автономно": _routes(p0),
        "без эл. на апгрейд/компр., автономно": _routes(p_noel),
        "импорт эл. из сети (собств. нужды не считаются)": _routes(p0, autonomous=False),
        "импорт из сети и без эл. на апгрейд": _routes(p_noel, autonomous=False),
    }
    return pd.DataFrame(rows).T


# ----------------------------------------------------------------------------
# 1. Чувствительность
# ----------------------------------------------------------------------------
def _rng(nm):
    return RANGES.get(nm) or RANGES_THRESHOLD[nm]


def sample_from_unit(u: np.ndarray, names: list[str]) -> dict:
    out = {}
    for i, nm in enumerate(names):
        lo, mode, hi = _rng(nm)
        out[nm] = triang.ppf(u[:, i], (mode - lo) / (hi - lo), loc=lo, scale=hi - lo)
    return out


def eval_chunked(samples: dict, fn, chunk: int = 2048) -> dict:
    n = len(next(iter(samples.values())))
    parts = [fn(make_params({k: v[i:i + chunk] for k, v in samples.items()})) for i in range(0, n, chunk)]
    return {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}


def min_heads_per_1000ha(samples: dict, s_total: float, el_share: float,
                         h_hi: float = 800.0, iters: int = 30) -> np.ndarray:
    """Минимум голов на 1000 га (бисекция; силос = silage_per_head на голову)."""
    n = len(next(iter(samples.values())))
    s_el, s_gas = s_total * el_share, s_total * (1 - el_share)

    def cover(h):
        p = make_params(samples)
        p["n_cattle"] = (h * p["area_ha"] / 1000.0).reshape(-1, 1)
        p["silage_t"] = p["silage_per_head"] * p["n_cattle"]
        return evaluate(p, s_el, s_gas, n_grid=101)["cover_idx"]

    lo, hi = np.zeros(n), np.full(n, h_hi)
    feasible = cover(hi) >= 1.0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        ok = cover(mid) >= 1.0
        hi, lo = np.where(ok, mid, hi), np.where(ok, lo, mid)
    return np.where(feasible, hi, np.nan)


def sobol_indices(names: list[str], f, n_base: int = 2048, seed: int = 1, n_boot: int = 200) -> dict:
    """Saltelli-2010 (S1) и Jansen (ST) с bootstrap-ДИ 95%. f(U[n,d]) -> {имя: массив(n)}."""
    if n_base & (n_base - 1):
        raise ValueError("n_base должен быть степенью двойки")
    d = len(names)
    ab = qmc.Sobol(d=2 * d, scramble=True, seed=seed).random(n_base)
    a, b = ab[:, :d], ab[:, d:]
    fa, fb = f(a), f(b)
    fabs = []
    for i in range(d):
        ab_i = a.copy()
        ab_i[:, i] = b[:, i]
        fabs.append(f(ab_i))
    rng = np.random.default_rng(seed)
    res = {}
    for k in fa:
        FA, FB = fa[k], fb[k]
        FAB = np.stack([q[k] for q in fabs])

        def est(idx):
            A_, B_, AB_ = FA[idx], FB[idx], FAB[:, idx]
            var = np.nanvar(np.concatenate([A_, B_]))
            return (np.nanmean(B_ * (AB_ - A_), axis=1) / var,
                    0.5 * np.nanmean((A_ - AB_) ** 2, axis=1) / var)

        s1, st = est(np.arange(n_base))
        bs = [est(rng.integers(0, n_base, n_base)) for _ in range(n_boot)]
        s1b, stb = np.array([q[0] for q in bs]), np.array([q[1] for q in bs])
        res[k] = pd.DataFrame({
            "S1": s1, "S1_lo": np.percentile(s1b, 2.5, 0), "S1_hi": np.percentile(s1b, 97.5, 0),
            "ST": st, "ST_lo": np.percentile(stb, 2.5, 0), "ST_hi": np.percentile(stb, 97.5, 0)}, index=names)
    return res


def oat_tornado(s_el: float, s_gas: float):
    """OAT вокруг базы при P10/P90 треугольного распределения (не по краям носителя)."""
    base = float(evaluate(make_params(), s_el, s_gas)["cover_idx"][0])
    rows = []
    for nm, (lo, mode, hi) in RANGES.items():
        c = (mode - lo) / (hi - lo)
        v = []
        for q in (0.1, 0.9):
            p = make_params()
            set_param(p, nm, float(triang.ppf(q, c, loc=lo, scale=hi - lo)))
            v.append(float(evaluate(p, s_el, s_gas)["cover_idx"][0]))
        rows.append((nm, v[0], v[1]))
    df = pd.DataFrame(rows, columns=["param", "at_P10", "at_P90"]).set_index("param")
    df["swing"] = (df.at_P90 - df.at_P10).abs()
    return df.sort_values("swing", ascending=False), base


def run_sensitivity(out: str, n_base: int, n_mc: int, s_el: float, s_gas: float, seed: int = 1):
    names = list(RANGES)
    print(f"\n=== ПУНКТ 1-2. Чувствительность (N_Соболь={n_base}, N_МК={n_mc}) ===")
    leg = legacy_article(s_el, s_gas)
    print("Контроль (формулы статьи):", {k: round(v, 4) for k, v in leg.items()})
    base = evaluate(make_params(), s_el, s_gas)
    print("Расширенная модель, база: индекс покрытия=%.3f; x_эфф∈[%.3f, %.3f] (x_gross∈[%.3f, %.3f]); "
          "x_floor=%.3f; биометан/CHP-1=%+.1f%%" % (
              base["cover_idx"][0], base["x_lo"][0], base["x_hi"][0], base["x_gross_lo"][0],
              base["x_gross_hi"][0], base["x_floor"][0], 100 * base["gas_vs_chp"][0]))
    flows = pd.DataFrame({f"x={x:.2f}": energy_flows(make_params(), x) for x in (0.25, 0.50, 0.75, 1.0)})
    flows.round(3).to_csv(f"{out}/p2_energy_flows.csv", encoding="utf-8-sig")
    print(flows.round(3).to_string())

    sr = sign_robustness()
    sr.round(3).to_csv(f"{out}/p2_sign_robustness.csv", encoding="utf-8-sig")
    print("\nУстойчивость знака «биометан - CHP» (избыток тепла - вне метрики вала):")
    print(sr.round(3).to_string())

    f_u = lambda U: eval_chunked(sample_from_unit(U, names), lambda p: {
        k: v for k, v in evaluate(p, s_el, s_gas).items() if k in ("cover_idx", "gas_vs_chp")})
    sob = sobol_indices(names, f_u, n_base=n_base, seed=seed)
    for k, df in sob.items():
        df.round(4).to_csv(f"{out}/p1_sobol_{k}.csv", encoding="utf-8-sig")
        print(f"\nТоп-8 по ST для «{k}» (95% ДИ bootstrap):")
        print(df.sort_values("ST", ascending=False).head(8).round(3).to_string())

    names_mc = names + list(RANGES_THRESHOLD)
    u = qmc.Sobol(d=len(names_mc), scramble=True, seed=seed + 1).random(n_mc)
    smp = sample_from_unit(u, names_mc)
    mc = eval_chunked(smp, lambda p: evaluate(p, s_el, s_gas))
    mc_df = pd.DataFrame({k: mc[k] for k in ("cover_idx", "x_lo", "x_hi", "x_floor", "gas_vs_chp")})
    el_share = s_el / (s_el + s_gas)
    heads_now = BASE["n_cattle"] / BASE["area_ha"] * 1000.0
    thr_rows = []
    for s_tot in (0.3, 0.5, 0.7, 1.0):
        thr = min_heads_per_1000ha(smp, s_tot, el_share)
        thr_rows.append(dict(
            s_total=s_tot, P05=np.nanpercentile(thr, 5), P50=np.nanpercentile(thr, 50),
            P95=np.nanpercentile(thr, 95), threshold_to_current_density_P50=np.nanpercentile(thr, 50) / heads_now,
            share_unreachable=np.mean(np.isnan(thr))))
        if abs(s_tot - (s_el + s_gas)) < 1e-9:
            mc_df["heads_per_1000ha"] = thr
    thr_df = pd.DataFrame(thr_rows)
    thr_df.round(3).to_csv(f"{out}/p1_threshold_heads_per_1000ha.csv", index=False, encoding="utf-8-sig")
    print(f"\nПорог самодостаточности, голов на 1000 га (сейчас {heads_now:.0f}); "
          "threshold_to_current_density - отношение медианного порога к базовой плотности поголовья:")
    print(thr_df.round(3).to_string(index=False))
    mc_df.to_csv(f"{out}/p1_montecarlo.csv", index=False, encoding="utf-8-sig")

    print(f"\nДоля прогонов МК, где сценарий {s_el:.0%}/{s_gas:.0%} выполним: {np.mean(mc['cover_idx'] >= 1):.1%} "
          "(доля прогонов QMC, не вероятность)")
    print("Квантили индекса покрытия P5/P50/P95:", np.round(np.percentile(mc["cover_idx"], [5, 50, 95]), 2))
    gv = mc["gas_vs_chp"][~np.isnan(mc["gas_vs_chp"])]
    print("v4: доля сценариев МК, где биометан лучше CHP (разность > 0): %.1f%%; квантили разности P5/P50/P95, %%: %s" % (
        100 * np.mean(gv > 0), np.round(100 * np.percentile(gv, [5, 50, 95]), 1)))
    if "heads_per_1000ha" in mc_df:
        rho = pd.Series({nm: spearmanr(smp[nm], mc_df["heads_per_1000ha"], nan_policy="omit")[0]
                         for nm in names_mc}).sort_values(key=np.abs, ascending=False)
        rho.round(3).to_csv(f"{out}/p1_spearman_threshold.csv", header=["spearman_rho"], encoding="utf-8-sig")
        print("\nСпирмен (порог голов/1000 га), топ-6:\n", rho.head(6).round(3).to_string())

    tor, b0 = oat_tornado(s_el, s_gas)
    tor.round(4).to_csv(f"{out}/p1_oat_tornado.csv", encoding="utf-8-sig")

    fig, axs = plt.subplots(1, 2, figsize=(13, 6.5))
    for ax, (k, ttl) in zip(axs, [("cover_idx", "Индекс покрытия сценария"),
                                  ("gas_vs_chp", "Биометан против CHP (разность цепочек)")]):
        df = sob[k].sort_values("ST").tail(12)
        yy = np.arange(len(df))
        ax.barh(yy + 0.2, df["ST"], 0.4, label="ST (полный)",
                xerr=[(df.ST - df.ST_lo).clip(lower=0), (df.ST_hi - df.ST).clip(lower=0)], ecolor="k")
        ax.barh(yy - 0.2, df["S1"], 0.4, label="S1 (первого порядка)")
        ax.set_yticks(yy)
        ax.set_yticklabels([LABELS[i] for i in df.index], fontsize=8)
        ax.set_title(ttl)
        ax.legend()
    fig.suptitle("Индексы Соболя (95% bootstrap-ДИ для ST)")
    fig.tight_layout()
    fig.savefig(f"{out}/p1_sobol.png", dpi=150)
    plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
    axs[0].hist(mc["cover_idx"], bins=50, color="#4c72b0")
    axs[0].axvline(1, color="r", ls="--")
    axs[0].set_title("Индекс покрытия (≥1 - выполнимо)")
    axs[1].hist(mc["gas_vs_chp"][~np.isnan(mc["gas_vs_chp"])] * 100, bins=50, color="#55a868")
    axs[1].axvline(0, color="r", ls="--")
    axs[1].set_title("Биометан − CHP, % (статья: +0,8%)")
    if "heads_per_1000ha" in mc_df:
        axs[2].hist(mc_df["heads_per_1000ha"].dropna(), bins=50, color="#c44e52")
    axs[2].set_title("Порог: голов КРС на 1000 га")
    fig.tight_layout()
    fig.savefig(f"{out}/p1_montecarlo.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 7))
    t = tor.head(14).iloc[::-1]
    for i, (nm, r) in enumerate(t.iterrows()):
        ax.barh(i, r.at_P90 - b0, left=b0, color="#4c72b0", alpha=0.8)
        ax.barh(i, r.at_P10 - b0, left=b0, color="#dd8452", alpha=0.8)
    ax.axvline(b0, color="k")
    ax.axvline(1, color="r", ls="--")
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels([LABELS[i] for i in t.index], fontsize=8)
    ax.set_title("OAT-торнадо: индекс покрытия (синее - P90, оранжевое - P10 параметра)")
    fig.tight_layout()
    fig.savefig(f"{out}/p1_tornado.png", dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------
# 3. Календарная модель (ЛП, помесячно)
# ----------------------------------------------------------------------------
@dataclass
class Operation:
    name: str
    kwh_shaft: float
    months: tuple            # КАЛЕНДАРНЫЕ номера месяцев 1..12 (1 = январь); в LP переводятся в индексы 0..11
    el_ok: bool = True
    gas_ok: bool = True
    internal: bool = False   # операция внутри системы (силос, дигестат)


def months0(op: "Operation") -> tuple:
    """Индексы месяцев 0..11 для окна операции (метки 1..12 -> 0..11) с проверкой диапазона."""
    bad = [m for m in op.months if not (1 <= int(m) <= 12)]
    if bad:
        raise ValueError(f"операция «{op.name}»: номера месяцев должны быть в 1..12, получено {bad}")
    return tuple(int(m) - 1 for m in op.months)


@dataclass
class Fleet:
    n_diesel: int = 4
    n_gas: int = 7
    n_el: int = 1
    p_shaft_kw: float = 110.0     # дизельный трактор, средняя мощность на валу, кВт
    derate_gas: float = 0.90      # ПЛЕЙСХОЛДЕР: относительная мощность газового трактора
    derate_el: float = 1.00       # ПЛЕЙСХОЛДЕР: относительная мощность электротрактора
    shift_h: float = 10.0
    gas_autonomy_h: float = 5.0
    gas_fills_per_day: float = 2.0
    battery_kwh: float = 300.0
    battery_usable: float = 0.80
    charges_per_day: float = 2.0

    def daily_shaft_cap(self, p: dict) -> dict:
        gas_h = min(self.shift_h, self.gas_autonomy_h * self.gas_fills_per_day)
        el_batt = self.battery_kwh * self.battery_usable * self.charges_per_day * p["eta_drive"]
        return {"diesel": self.p_shaft_kw * self.shift_h,
                "gas": self.p_shaft_kw * self.derate_gas * gas_h,
                "el": min(self.p_shaft_kw * self.derate_el * self.shift_h, el_batt)}


def default_operations(p: dict) -> list[Operation]:
    """ПЛЕЙСХОЛДЕР: разбивка 90 л/га по операциям + внутренние операции системы."""
    k = p["ncv_diesel"] * p["eta_diesel"]
    scale = p["diesel_l_ha"] / 90.0
    a = p["area_ha"]
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    biogas = man * p["y_manure"] + p["silage_t"] * p["y_silage"]
    dig = digestate_t(p, man + p["silage_t"], biogas)
    f = lambda l_ha: l_ha * scale * a * k
    return [
        Operation("Основная обработка почвы", f(28), (7, 8, 9, 10), el_ok=False),
        Operation("Предпосевная обработка", f(8), (4, 5), el_ok=False),
        Operation("Посев", f(6), (4, 5)),
        Operation("Уход за посевами", f(5), (4, 5, 6)),
        Operation("Уборка и сопутствующие", f(22), (6, 7, 8), el_ok=False),
        Operation("Транспортные работы", f(11), (6, 7, 8, 9)),
        Operation("Внесение удобрений", f(10) * (1.0 - p["fert_offset"]), (4, 5, 8, 9)),
        Operation("Заготовка силоса", p["silage_t"] * p["l_silage"] * k, (7, 8), el_ok=False, internal=True),
        Operation("Вывоз и внесение дигестата", dig * p["l_digestate"] * k, (4, 5, 8, 9), internal=True),
    ]


LP_METHOD = "highs"   # для проверки чувствительности к варианту HiGHS (highs-ds / highs-ipm)


class LP:
    def __init__(self):
        self.idx, self.c, self.ub = {}, [], []
        self.eq, self.eq_rhs, self.le, self.le_rhs = [], [], [], []

    def var(self, key, cost=0.0, ub=np.inf):
        self.idx[key] = len(self.c)
        self.c.append(cost)
        self.ub.append(None if np.isinf(ub) else ub)

    def add_eq(self, terms, rhs=0.0):
        self.eq.append(terms)
        self.eq_rhs.append(rhs)

    def add_le(self, terms, rhs=0.0):
        self.le.append(terms)
        self.le_rhs.append(rhs)

    def solve(self, c_override=None):
        n = len(self.c)

        def dense(rows):
            m = np.zeros((len(rows), n))
            for r, terms in enumerate(rows):
                for key, coef in terms:
                    m[r, self.idx[key]] += coef
            return m

        res = linprog(self.c if c_override is None else c_override, A_ub=dense(self.le) if self.le else None, b_ub=self.le_rhs if self.le else None,
                      A_eq=dense(self.eq) if self.eq else None, b_eq=self.eq_rhs if self.eq else None,
                      bounds=[(0, u) for u in self.ub], method=LP_METHOD)
        if not res.success:
            raise RuntimeError(f"ЛП не решена: {res.message}")
        return res


def monthly_lp(p: dict, fleet: Fleet, ops: list[Operation] | None = None,
               cap_gas_kwh: float = 150e3, cap_el_kwh: float = 0.0, eta_rt: float = 0.85,
               chp_kw_el: float = 400.0, upg_m3h: float = 200.0, chp_avail: float = 0.92,
               upg_avail: float = 0.95, w_el: float = 0.0, w_gas: float = 0.0,
               price_gas: float = 0.0, price_el: float = 0.0, unmet_penalty: float = 1e3,
               calc_split_ranges: bool = False, f_penalty: float = 0.0, route_reg: float = 0.0,
               heat_sink_kwh=None, lexicographic: bool = True, closed_boundary: bool = False,
               stage2_sign: float = 1.0, stage2_lock: bool = True, workable=None,
               return_lp: bool = False) -> dict:
    """
    Минимизируем дизель (стоимость 1 за кВт·ч вала) при выполнении всех операций в сроки.
    w_el, w_gas - доп. стоимость 1 кВт·ч вала на электро/газе (износ, капзатраты); при w_el==w_gas
    разбивка эл./газ определяется практически «ничьей» (расход CH4 на кВт·ч вала почти одинаков).
    price_gas, price_el - ценность экспорта биометана/электричества в тех же единицах (по умолчанию 0).
    f_penalty - штраф на нераспределённый метан F (факел/вентиляция); route_reg - прежний «регуляризатор»
    на маршрутах C/U/B (в v2 был 1e-4, из-за чего F=3,445 ГВт·ч был артефактом целевой функции; в v3 = 0).
    lexicographic - двухэтапная постановка: (1) минимум дизеля; (2) при том же дизеле минимум метана,
    направленного в C+U+B. Тогда F = метан, который не нужен для работ, собственных нужд и тепла при
    минимуме дизеля (однозначная величина, а не артефакт весов целевой функции).
    heat_sink_kwh - сток тепла (скаляр или 12 значений, кВт·ч(тепл.)/мес): тепло CHP и котла не может
    превышать H+сток. None - сток неограничен (как в v2).
    v4: F НЕ единственна. При открытой границе (по умолчанию) у метана есть три бесплатных пути сброса
    (экспорт биометана Xg, экспорт электроэнергии Xe, неиспользованная нетто-электроэнергия Enet), поэтому
    второй этап (min C+U+B) выбирает МАКСИМУМ F (верхнюю границу F_hi). closed_boundary=True запрещает оба
    экспорта и требует Enet = Ein+Edir; stage2_sign=+1 даёт F_hi, -1 (макс. C+U+B) даёт F_lo - см. f_bounds().
    stage2_lock - при calc_split_ranges ограничивать множество решений и вторым этапом.
    workable - вектор 12 долей пригодных дней вместо глобального WORKABLE.
    """
    ops = ops or default_operations(p)
    T = 12
    eta_e, eta_th = chp_eff(p)
    eta_b = p["eta_boiler"]
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    feed = man + p["silage_t"]
    biogas = man * p["y_manure"] + p["silage_t"] * p["y_silage"]
    ch4_m3 = man * p["y_manure"] * p["phi_manure"] + p["silage_t"] * p["y_silage"] * p["phi_silage"]
    g_gross = ch4_m3 * p["ncv_ch4"]
    m_t = g_gross * (1 - p["leak"]) * W
    h_t = heat_demand_monthly(p, feed)
    bg_t = biogas * W
    phi_mean = ch4_m3 / biogas
    kdz = p["ncv_diesel"] * p["eta_diesel"]
    e_u = p["e_upg"] + p["e_comp"] * (1 - p["slip"])
    sink_t = None
    if heat_sink_kwh is not None:
        sink_t = np.broadcast_to(np.asarray(heat_sink_kwh, float), (T,)).copy()
        if (sink_t < 0).any():
            raise ValueError("сток тепла не может быть отрицательным")
    cap_day = fleet.daily_shaft_cap(p)
    n_k = {"diesel": fleet.n_diesel, "gas": fleet.n_gas, "el": fleet.n_el}
    wk = WORKABLE if workable is None else np.asarray(workable, float)
    cap = {k: n_k[k] * cap_day[k] * DAYS * wk for k in n_k}
    cost_w = {"diesel": 1.0, "gas": w_gas, "el": w_el}

    lp = LP()
    for j, op in enumerate(ops):
        lp.var(("unmet", j), cost=unmet_penalty)
        for t in months0(op):
            for k in ("diesel", "gas", "el"):
                if (k == "el" and not op.el_ok) or (k == "gas" and not op.gas_ok) or n_k[k] == 0:
                    continue
                lp.var(("w", j, t, k), cost=cost_w[k])
    for t in range(T):
        for nm in ("C", "U", "B"):
            lp.var((nm, t), cost=route_reg)
        lp.var(("F", t), cost=f_penalty)
        for nm in ("Gf", "Enet", "Edir"):
            lp.var((nm, t))
        lp.var(("Xg", t), cost=-price_gas, ub=0.0 if closed_boundary else np.inf)
        lp.var(("Xe", t), cost=-price_el, ub=0.0 if closed_boundary else np.inf)
        ub_e = np.inf if cap_el_kwh > 0 else 0.0      # без стационарного накопителя буфера нет
        lp.var(("Ein", t), ub=ub_e)
        lp.var(("Eout", t), ub=ub_e)
        lp.var(("Sg", t), ub=cap_gas_kwh)
        lp.var(("Se", t), ub=cap_el_kwh)

    for j, op in enumerate(ops):
        terms = [(("unmet", j), 1.0)] + [(("w", j, t, k), 1.0) for t in months0(op)
                                         for k in ("diesel", "gas", "el") if ("w", j, t, k) in lp.idx]
        lp.add_eq(terms, op.kwh_shaft)

    for t in range(T):
        prev = (t - 1) % T
        for k in ("diesel", "gas", "el"):
            terms = [(key, 1.0) for key in lp.idx if key[0] == "w" and key[2] == t and key[3] == k]
            if terms:
                lp.add_le(terms, cap[k][t])
        lp.add_eq([(("C", t), 1), (("U", t), 1), (("B", t), 1), (("F", t), 1)], m_t[t])
        lp.add_le([(("C", t), -eta_th), (("B", t), -eta_b)], -h_t[t])
        if sink_t is not None:
            lp.add_le([(("C", t), eta_th), (("B", t), eta_b)], h_t[t] + sink_t[t])
        lp.add_eq([(("Enet", t), 1), (("C", t), -eta_e), (("U", t), e_u)], -p["e_dig"] * bg_t[t])
        lp.add_le([(("C", t), eta_e)], chp_kw_el * 24 * DAYS[t] * chp_avail)
        lp.add_le([(("U", t), 1)], upg_m3h * 24 * DAYS[t] * upg_avail * phi_mean * p["ncv_ch4"])
        (lp.add_eq if closed_boundary else lp.add_le)(
            [(("Ein", t), 1), (("Edir", t), 1), (("Xe", t), 1), (("Enet", t), -1)], 0.0)
        lp.add_eq([(("Se", t), 1), (("Se", prev), -1), (("Ein", t), -eta_rt), (("Eout", t), 1)], 0.0)
        g_terms = [(key, 1.0) for key in lp.idx if key[0] == "w" and key[2] == t and key[3] == "gas"]
        lp.add_eq(g_terms + [(("Gf", t), -p["eta_gas"])], 0.0)
        lp.add_eq([(("Sg", t), 1), (("Sg", prev), -1), (("U", t), -(1 - p["slip"])), (("Gf", t), 1),
                   (("Xg", t), 1)], 0.0)
        e_terms = [(key, 1.0) for key in lp.idx if key[0] == "w" and key[2] == t and key[3] == "el"]
        if e_terms:
            lp.add_le(e_terms + [(("Edir", t), -p["eta_charge"] * p["eta_drive"]),
                                 (("Eout", t), -p["eta_charge"] * p["eta_drive"])], 0.0)

    res = lp.solve()
    objective_opt = float(res.fun)
    obj_vec = np.asarray(lp.c, dtype=float)
    tie_tol = max(1e-5, abs(objective_opt) * 1e-7)
    if lexicographic or calc_split_ranges:
        lp.add_le([(key, float(obj_vec[i])) for i, key in enumerate(lp.idx)], objective_opt + tie_tol)
    c2 = np.zeros(len(lp.c), dtype=float)
    for key, i in lp.idx.items():
        if key[0] in ("C", "U", "B"):
            c2[i] = stage2_sign
    stage2_fun = None
    if lexicographic:
        res = lp.solve(c_override=c2)
        stage2_fun = float(res.fun)
    if calc_split_ranges and stage2_lock:      # v7: ограничение вторым этапом не зависит от lexicographic
        if stage2_fun is None:
            stage2_fun = float(lp.solve(c_override=c2).fun)
        lp.add_le([(key, float(c2[i])) for key, i in lp.idx.items() if c2[i] != 0.0],
                  stage2_fun + max(1e-5, abs(stage2_fun) * 1e-7))

    # Опциональная проверка неоднозначности распределения на множестве
    # решений с практически тем же оптимальным значением целевой функции.
    gas_min = gas_max = el_min = el_max = np.nan
    cub_range = (np.nan, np.nan)
    if calc_split_ranges:

        def extremum_share(kind, sign):
            cvec = np.zeros(len(lp.c), dtype=float)
            for key, i in lp.idx.items():
                if key[0] == "w" and key[3] == kind:
                    cvec[i] = sign
            rr = lp.solve(c_override=cvec)
            return sum(rr.x[i] for key, i in lp.idx.items() if key[0] == "w" and key[3] == kind)

        cub = np.zeros(len(lp.c), dtype=float)
        for key, i in lp.idx.items():
            if key[0] in ("C", "U", "B"):
                cub[i] = 1.0
        cub_range = (float(lp.solve(c_override=cub).fun) / 1e6, -float(lp.solve(c_override=-cub).fun) / 1e6)
        gas_min = extremum_share("gas", 1.0)
        gas_max = extremum_share("gas", -1.0)
        el_min = extremum_share("el", 1.0)
        el_max = extremum_share("el", -1.0)
    v = lambda key: float(res.x[lp.idx[key]]) if key in lp.idx else 0.0

    work = pd.DataFrame(0.0, index=MONTHS, columns=["diesel", "gas", "el"])
    by_op = pd.DataFrame(0.0, index=[o.name for o in ops], columns=["diesel", "gas", "el", "unmet"])
    for key in lp.idx:
        if key[0] == "w":
            work.iloc[key[2], ["diesel", "gas", "el"].index(key[3])] += v(key)
            by_op.loc[ops[key[1]].name, key[3]] += v(key)
    for j, op in enumerate(ops):
        by_op.loc[op.name, "unmet"] = v(("unmet", j))
    cols = ("C", "U", "B", "F", "Gf", "Sg", "Enet", "Ein", "Edir", "Xg", "Xe")
    mon = pd.DataFrame({nm: [v((nm, t)) for t in range(T)] for nm in cols}, index=MONTHS)
    mon["H_dig"], mon["CH4"] = h_t, m_t
    for k in ("diesel", "gas", "el"):
        mon[f"cap_{k}"] = cap[k]
        mon[f"work_{k}"] = work[k].values
        mon[f"util_{k}"] = np.where(cap[k] > 0, work[k].values / np.where(cap[k] > 0, cap[k], 1.0), np.nan)
    total = sum(o.kwh_shaft for o in ops)
    internal_names = [o.name for o in ops if o.internal]
    diesel_l = work["diesel"].sum() / kdz
    unmet_kwh = float(by_op["unmet"].sum())
    diesel_adj_l = diesel_l + unmet_kwh / kdz     # невыполненное доделывает дизель (иначе экономия завышена)
    diesel_int_l = by_op.loc[internal_names, "diesel"].sum() / kdz if internal_names else 0.0
    base_l = (p["area_ha"] * p["diesel_l_ha"] + man * p["l_digestate"])      # «без дигестора»
    heat_surplus = float((eta_th * mon.C + eta_b * mon.B - mon.H_dig).clip(lower=0).sum())
    el_surplus = float((mon.Enet - mon.Ein - mon.Edir - mon.Xe).clip(lower=0).sum())
    summ = dict(
        diesel_l=diesel_l, diesel_adj_l=diesel_adj_l, diesel_internal_l=diesel_int_l,
        diesel_reference_no_digester_l=base_l,  # справочная величина; граница операций отличается от календарной системы
        diesel_equivalent_displacement_share=1 - diesel_adj_l / (total / kdz),  # при невыполнении - эквивалентное допущение о дизельном завершении
        unmet_share=by_op["unmet"].sum() / total, el_share=work["el"].sum() / total,
        gas_share=work["gas"].sum() / total, split_is_tiebreak=bool(abs(w_el - w_gas) < 1e-12),
        gas_share_optimal_min=gas_min / total, gas_share_optimal_max=gas_max / total,
        el_share_optimal_min=el_min / total, el_share_optimal_max=el_max / total,
        ch4_net_GWh=m_t.sum() / 1e6, to_chp_GWh=mon.C.sum() / 1e6, to_upgrade_GWh=mon.U.sum() / 1e6,
        boiler_GWh=mon.B.sum() / 1e6, unallocated_CH4_GWh=mon.F.sum() / 1e6, unallocated_CH4_share=mon.F.sum() / m_t.sum(),
        export_gas_GWh=mon.Xg.sum() / 1e6, export_el_GWh=mon.Xe.sum() / 1e6,
        heat_surplus_GWh=heat_surplus / 1e6, el_unused_GWh=el_surplus / 1e6,
        ch4_loss_t=(g_gross * p["leak"] + p["slip"] * mon.U.sum()) / p["ncv_ch4"] * p["ch4_density"] / 1000.0,
        peak_gas_storage_MWh=mon.Sg.max() / 1e3,
        unmet_kwh=unmet_kwh, cub_min_GWh=cub_range[0], cub_max_GWh=cub_range[1],
        unallocated_CH4_nov_mar_share=(float(mon.F.iloc[[10, 11, 0, 1, 2]].sum() / mon.F.sum()) if mon.F.sum() > 1e-9 else float("nan")),
        diesel_util_AprOct_min=float(np.nanmin(mon["util_diesel"].values[3:10])) if np.isfinite(mon["util_diesel"].values[3:10]).any() else float("nan"),
    )
    out = dict(summary=summ, monthly=mon, by_op=by_op, work=work, total_load_kwh=total)
    if return_lp:
        out.update(lp=lp, stage2=(c2, stage2_fun))
    return out


def run_calendar(out: str, p: dict | None = None):
    p = p or make_params()
    print("\n=== ПУНКТ 3. Календарная модель (помесячный ЛП) ===")
    print("Доли эл./газ здесь ЭНДОГЕННЫ; не сравнивать с экзогенными 30/40% годовой модели.")
    fleet = Fleet()
    r = monthly_lp(p, fleet, calc_split_ranges=True)
    s = r["summary"]
    print(f"Парк: дизель {fleet.n_diesel}, газ {fleet.n_gas}, электро {fleet.n_el}; ёмкость буфера газа 150 МВт·ч CH4")
    print({k: (round(float(v), 3) if not isinstance(v, bool) else v) for k, v in s.items()})
    r["monthly"].round(1).to_csv(f"{out}/p3_monthly.csv", encoding="utf-8-sig")
    r["by_op"].round(0).to_csv(f"{out}/p3_by_operation.csv", encoding="utf-8-sig")
    print(r["by_op"].round(0).to_string())

    mon = r["monthly"]
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.8))
    bottom = np.zeros(12)
    type_ru = {"diesel": "дизельные", "gas": "газовые", "el": "электрические"}
    for k, col in (("diesel", "#7f7f7f"), ("gas", "#2ca02c"), ("el", "#1f77b4")):
        axs[0].bar(MONTHS, mon[f"work_{k}"] / 1e3, bottom=bottom, label=type_ru[k], color=col)
        bottom += mon[f"work_{k}"].values / 1e3
    axs[0].set_title("Работа по типам тракторов, МВт·ч вала")
    axs[0].legend()
    axs[1].bar(MONTHS, mon["CH4"] / 1e3, color="#dddddd", label="CH₄ произведено")
    lab = {"C": "в CHP", "U": "в апгрейд", "B": "в котёл", "F": "не распределено"}
    for nm, col in (("C", "#1f77b4"), ("U", "#2ca02c"), ("B", "#ff7f0e"), ("F", "#d62728")):
        axs[1].plot(MONTHS, mon[nm] / 1e3, marker="o", label=lab[nm], color=col)
    axs[1].set_title("Распределение метана по месяцам, МВт·ч")
    axs[1].legend(fontsize=8)
    axs[2].plot(MONTHS, mon["Sg"] / 1e3, marker="o", color="#2ca02c")
    axs[2].set_title("Запас биометана на складе, МВт·ч CH₄")
    fig.tight_layout()
    fig.savefig(f"{out}/p3_monthly.png", dpi=300)
    plt.close(fig)

    def sweep(label, values, fn, fname, cols):
        rows = []
        for val in values:
            s2 = fn(val)["summary"]
            rows.append({label: val, **{c: s2[c] for c in cols}})
        df = pd.DataFrame(rows)
        df.round(3).to_csv(f"{out}/{fname}", index=False, encoding="utf-8-sig")
        return df

    cols = ["diesel_l", "diesel_adj_l", "diesel_equivalent_displacement_share", "unmet_share", "unallocated_CH4_share",
            "diesel_util_AprOct_min"]   # v4: diesel_l - реальный расход, diesel_adj_l - приведённый (с доделкой unmet дизелем)
    st = sweep("cap_gas_MWh", [0, 25, 50, 100, 200, 400, 800, 1600, 3200],
               lambda c: monthly_lp(p, fleet, cap_gas_kwh=c * 1e3), "p3_storage_sweep.csv", cols)
    print("\nСклад газа (значения >800 МВт·ч CH₄ ≈ >80 тыс. м³ - гипотетические):\n", st.round(3).to_string(index=False))
    cp = sweep("chp_kw_el", [100, 200, 300, 400, 600],
               lambda c: monthly_lp(p, fleet, chp_kw_el=c), "p3_chp_sweep.csv", cols)
    print("\nМощность CHP, кВт(эл):\n", cp.round(3).to_string(index=False))
    up = sweep("upg_m3h", [25, 50, 100, 150, 200, 300],
               lambda c: monthly_lp(p, fleet, upg_m3h=c), "p3_upgrader_sweep.csv", cols)
    print("\nПроизводительность апгрейда, м³/ч:\n", up.round(3).to_string(index=False))
    we = sweep("w_el", [0.0, 0.02, 0.05, 0.1, 0.2],
               lambda c: monthly_lp(p, fleet, w_el=c), "p3_w_el_sweep.csv",
               cols + ["el_share", "gas_share"])
    print("\nДоп. стоимость электро-вала (устраняет «ничью» эл./газ):\n", we.round(3).to_string(index=False))

    n_tot = fleet.n_diesel + fleet.n_gas + fleet.n_el
    grid_d = np.full((n_tot + 1, n_tot + 1), np.nan)
    grid_u = np.full_like(grid_d, np.nan)
    for n_el in range(n_tot + 1):
        for n_gas in range(n_tot + 1 - n_el):
            fl = Fleet(n_diesel=n_tot - n_el - n_gas, n_gas=n_gas, n_el=n_el)
            s3 = monthly_lp(p, fl)["summary"]
            grid_d[n_el, n_gas], grid_u[n_el, n_gas] = s3["diesel_l"] / 1e3, s3["unmet_share"] * 100
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))
    for ax, g, ttl in ((axs[0], grid_d, "Дизель, тыс. л/год"), (axs[1], grid_u, "Невыполненные работы, %")):
        im = ax.imshow(g.T, origin="lower", cmap="viridis_r")
        ax.set_xlabel("число электротракторов")
        ax.set_ylabel("число газовых тракторов")
        ax.set_title(ttl + f" (всего {n_tot} тракторов)")
        fig.colorbar(im, ax=ax)
    fig.tight_layout()
    fig.savefig(f"{out}/p3_fleet_sweep.png", dpi=150)
    plt.close(fig)
    pd.DataFrame(grid_d).round(1).to_csv(f"{out}/p3_fleet_diesel_kL.csv", encoding="utf-8-sig")
    pd.DataFrame(grid_u).round(2).to_csv(f"{out}/p3_fleet_unmet_pct.csv", encoding="utf-8-sig")


# ----------------------------------------------------------------------------
# Самотесты
# ----------------------------------------------------------------------------
def selftest():
    print("=== SELFTEST ===")
    leg = legacy_article()
    exp = dict(E_CH4_GWh=8.4994, E_diesel_shaft_GWh=1.4175, shaft_el_GWh=2.3533, shaft_gas_GWh=2.3713,
               x_min=0.1807, x_max=0.7609, resource_share_needed=0.4198)
    for k, e in exp.items():
        assert abs(leg[k] - e) < 5e-4, (k, leg[k], e)
    print("OK  пересчёт статьи (в т.ч. 42,0% ресурса)")

    p = make_params()
    grid = np.linspace(0, 1, 101)[None, :]
    m = annual_model(p, grid)
    assert np.allclose(m["C"] + m["U"] + m["B"], m["G"], rtol=1e-9)
    eta_e, eta_th = chp_eff(p)
    assert (eta_th * m["C"] + p["eta_boiler"] * m["B"] - m["H"] > -1e-3).all()
    print("OK  баланс CH4 (C+U+B=G) и тепловой баланс на сетке x")

    feed = p["n_cattle"] * p["m_manure"] * p["collect"] + p["silage_t"]
    assert abs(heat_demand_monthly(p, feed).sum() - float(heat_demand_annual(p, feed))) < 1e-6 * float(
        heat_demand_annual(p, feed))
    print("OK  сумма месячного тепла = годовое")

    lp = monthly_lp(p, Fleet())
    mon, byo = lp["monthly"], lp["by_op"]
    assert np.allclose(mon.C + mon.U + mon.B + mon.F, mon.CH4, rtol=1e-6, atol=1e-3)
    assert ((eta_th * mon.C + p["eta_boiler"] * mon.B) - mon.H_dig > -1e-3).all()
    ops = default_operations(p)
    for o in ops:
        assert abs(byo.loc[o.name].sum() - o.kwh_shaft) < 1e-3 * max(1.0, o.kwh_shaft)
    d_annual = float(np.asarray(annual_model(p, np.array([[0.5]]))["D"]).ravel()[0])
    assert abs(lp["total_load_kwh"] - d_annual) < 1e-6 * d_annual
    print("OK  ЛП: баланс CH4, тепло, выполнение операций; нагрузка ЛП = нагрузка годовой модели")

    # --- v3: регрессионные тесты индексации месяцев ---------------------------------------------
    fl = Fleet()
    capd = fl.daily_shaft_cap(p)
    n_k = {"diesel": fl.n_diesel, "gas": fl.n_gas, "el": fl.n_el}
    for k in ("diesel", "gas", "el"):
        cap_k = n_k[k] * capd[k] * DAYS * WORKABLE
        assert (mon[f"work_{k}"].values <= cap_k + 1e-3).all(), f"работа {k} превышает ёмкость того же месяца"
    one = [Operation("тест-март", 1000.0, (3,), el_ok=False, gas_ok=False)]
    r1 = monthly_lp(p, Fleet(n_diesel=4, n_gas=0, n_el=0), ops=one)
    w1 = r1["work"]["diesel"]
    assert w1["Мар"] > 0 and w1.drop("Мар").abs().sum() < 1e-9, "окно «3» должно давать работу ровно в марте"
    assert w1["Мар"] <= 4 * capd["diesel"] * DAYS[2] * WORKABLE[2] + 1e-6
    dec = [Operation("тест-декабрь", 1000.0, (12,), el_ok=False, gas_ok=False)]
    r12 = monthly_lp(p, Fleet(n_diesel=4, n_gas=0, n_el=0), ops=dec)
    assert r12["summary"]["unmet_share"] > 0.999, "декабрь: WORKABLE=0 -> работа невыполнима, ограничение должно действовать"
    jan = [Operation("тест-январь", 1000.0, (1,), el_ok=False, gas_ok=False)]
    assert monthly_lp(p, Fleet(n_diesel=4, n_gas=0, n_el=0), ops=jan)["summary"]["unmet_share"] > 0.999
    for bad in ((0,), (13,)):
        try:
            monthly_lp(p, Fleet(), ops=[Operation("bad", 1.0, bad)])
            raise AssertionError("нет ошибки для месяца вне 1..12")
        except ValueError:
            pass
    print("OK  v3: работа месяца <= ёмкость того же месяца; окна 1 и 12 корректны; месяцы вне 1..12 отклоняются")
    # сток тепла: при нулевом стоке тепловой баланс замыкается точно
    r0 = monthly_lp(p, Fleet(), heat_sink_kwh=0.0)["monthly"]
    assert (abs(eta_th * r0.C + p["eta_boiler"] * r0.B - r0.H_dig) < 1e-3).all()
    print("OK  v3: нулевой сток тепла -> тепло CHP+котла равно потребности дигестора")

    ish = lambda U: {"y": (lambda X: np.sin(X[:, 0]) + 7 * np.sin(X[:, 1]) ** 2
                           + 0.1 * X[:, 2] ** 4 * np.sin(X[:, 0]))(-np.pi + 2 * np.pi * U)}
    r = sobol_indices(["x1", "x2", "x3"], ish, n_base=8192, seed=3, n_boot=50)["y"]
    s1_true, st_true = np.array([0.3139, 0.4424, 0.0]), np.array([0.5576, 0.4424, 0.2437])
    assert np.abs(r.S1.values - s1_true).max() < 0.04 and np.abs(r.ST.values - st_true).max() < 0.04, r
    print("OK  Соболь на функции Ишигами:", r[["S1", "ST"]].round(3).values.tolist())
    for bad in (dict(s_el=0.0, s_gas=0.0),):
        try:
            evaluate(p, **bad)
            raise AssertionError("нет ошибки для нулевых долей")
        except ValueError:
            pass
    assert np.isfinite(evaluate(p, 0.0, 0.5)["cover_idx"]).all()
    print("OK  охранные проверки долей тяги")

    # --- v4 ----------------------------------------------------------------------------------------
    b = f_bounds(p, Fleet(), heat_sink_kwh=600e3 / 12)
    assert b["F_lo_GWh"] < b["F_hi_GWh"] - 0.1 and abs(b["diesel_hi_kL"] - b["diesel_lo_kL"]) < 1e-3
    assert abs(f_bounds(p, Fleet())["F_hi_GWh"] - monthly_lp(p, Fleet())["summary"]["unallocated_CH4_GWh"]) < 1e-6
    for sk in (None, 0.0, 600e3 / 12):      # v7: дизель одинаков на всех границах (F - степень свободы, не дизель)
        bb = f_bounds(p, Fleet(), heat_sink_kwh=sk)
        d_open = monthly_lp(p, Fleet(), heat_sink_kwh=sk)["summary"]["diesel_adj_l"] / 1e3
        assert abs(bb["diesel_hi_kL"] - bb["diesel_lo_kL"]) < 1e-3 and abs(bb["diesel_hi_kL"] - d_open) < 1e-3, (sk, bb, d_open)
    fr = f_share_range(p, Fleet())
    assert fr["share_min"] <= fr["share_default"] + 1e-9 <= fr["share_max"] + 2e-9 and fr["share_max"] - fr["share_min"] > 0.01
    print("OK  v7: diesel_hi == diesel_lo == diesel_open; доля ноября-марта в F неоднозначна (интервал %.3f-%.3f, решатель %.3f)" % (
        fr["share_min"], fr["share_max"], fr["share_default"]))
    print("OK  v4: F - интервал (F_lo < F_hi при том же дизеле); F_hi совпадает с лексикографикой v3")
    fc = factor_contributions()
    assert abs(sum(fc["shapley"].values()) - fc["total_pp"]) < 1e-9
    chains = 100 * (BASE["eta_gas"] / (BASE["chp_total"] * BASE["chp_e_share"] * BASE["eta_charge"] * BASE["eta_drive"]) - 1)
    assert abs(gas_vs_chp_factors(False, False, False, False) - chains) < 1e-9
    assert abs(fc["base_level"] - chains) < 1e-9 and len(fc["shapley"]) == 4
    print("OK  v4: значения Шепли (4 фактора) суммируются в полное изменение; «только цепочки» совпадает с аналитикой (%.2f%%)" % chains)
    # --- v5: регрессии ---------------------------------------------------------------------------
    assert len(RANGES) == 22, len(RANGES)
    assert set(RANGES) | set(RANGES_THRESHOLD) == set(LABELS), set(LABELS) ^ (set(RANGES) | set(RANGES_THRESHOLD))
    assert {"hrt", "u_value"} <= set(RANGES)
    r_lock = monthly_lp(p, Fleet(), lexicographic=False, calc_split_ranges=True, stage2_lock=True)["summary"]
    r_free = monthly_lp(p, Fleet(), lexicographic=False, calc_split_ranges=True, stage2_lock=False)["summary"]
    r_lex = monthly_lp(p, Fleet(), lexicographic=True, calc_split_ranges=True)["summary"]
    assert np.isfinite(r_lock["gas_share_optimal_min"]) and r_lock["gas_share_optimal_min"] <= r_lock["gas_share_optimal_max"] + 1e-9
    # v7: блокировка вторым этапом реально сужает множество (C+U+B сводится к лексикографическому оптимуму)
    assert r_lock["cub_max_GWh"] - r_lock["cub_min_GWh"] < 1e-4 < r_free["cub_max_GWh"] - r_free["cub_min_GWh"]
    assert abs(r_lock["cub_min_GWh"] - r_lex["cub_min_GWh"]) < 1e-4
    assert r_lock["gas_share_optimal_min"] >= r_free["gas_share_optimal_min"] - 1e-9 and r_lock["gas_share_optimal_max"] <= r_free["gas_share_optimal_max"] + 1e-9
    print("OK  v5: 22 параметра в RANGES, RANGES+THRESHOLD == LABELS; режим lexicographic=False + calc_split_ranges работает")
    wp = workable_by_precip_unverified()
    assert (wp[[10, 11, 0, 1, 2]] == 0).all() and (wp[3:10] > 0.6).all()
    hh = rdapk_reproduction()
    j0, y0 = heat_share(make_params())          # независимый расчёт, без округлённых констант
    assert abs(hh.loc[0, "Январь, %"] - j0) < 1e-9 and abs(hh.loc[0, "Год, %"] - y0) < 1e-9
    assert round(j0, 1) == 12.1 and round(y0, 1) == 10.6      # ровно то, что напечатано в статье
    assert hh["Январь, %"].is_monotonic_increasing and abs(hh.loc[0, "Январь, % (с КПД котла)"] * 0.9 - j0) < 1e-9
    print("OK  v5/v7: осадки: ноябрь-март обнулены; воспроизведение нормы РД-АПК: база %.2f%% / %.2f%% (в статье 12,1 / 10,6)" % (j0, y0))
    r_base = monthly_lp(p, Fleet())["summary"]
    assert abs(monthly_lp(p, Fleet(), workable=WORKABLE)["summary"]["diesel_l"] - r_base["diesel_l"]) < 1e-6
    assert monthly_lp(p, Fleet(), workable=WORKABLE * 0.8)["summary"]["diesel_adj_l"] > r_base["diesel_adj_l"]
    r_u = monthly_lp(p, Fleet(), upg_m3h=25)["summary"]
    assert r_u["diesel_l"] < r_u["diesel_adj_l"] and r_u["diesel_util_AprOct_min"] > 0.999
    print("OK  v4: workable=; реальный дизель < приведённого, дизельный парк загружен на 100% при unmet > 0")
    fu, su = fleet_search(p, 8, "unmet")
    assert 0.162 < su["unmet_share"] < 0.163 and fu.n_gas == 0
    print("OK  v4: минимум недовыполнения для 8 тракторов 16,3% (полностью дизельный парк)")
    print("ВСЕ ТЕСТЫ ПРОЙДЕНЫ")


# ----------------------------------------------------------------------------
# 4. v3: пороги, парк как результат, аналитика сравнения цепочек, границы F, проверка субстрата
# ----------------------------------------------------------------------------
GWP100_CH4_BIOGENIC = 27.0      # IPCC AR6 WG1, табл. 7.15 (CH4 не ископаемый); сверить при подготовке рукописи
CO2_PER_L_DIESEL = 0.84 * 0.86 * 44.0 / 12.0   # кг CO2/л: ДОПУЩЕНИЯ плотность 0,84 кг/л, доля C 0,86 (типовые, без источника)


def _p_density(h_per_1000ha: float, silage_t_per_ha: float, **over) -> dict:
    p = make_params()
    p.update(over)
    p["n_cattle"] = h_per_1000ha * p["area_ha"] / 1000.0
    p["silage_t"] = silage_t_per_ha * p["area_ha"]
    return p


def cover_det(h: float, s_t_ha: float, s_el: float = 0.30, s_gas: float = 0.40, d_fixed: float | None = None,
              **over) -> float:
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(evaluate(_p_density(h, s_t_ha, **over), s_el, s_gas, d_fixed=d_fixed)["cover_idx"][0])


def min_silage_t_ha(h: float, s_el: float = 0.30, s_gas: float = 0.40, s_hi: float = 10.0, **over) -> float:
    """Минимум силоса, т/га пашни, при котором индекс покрытия >= 1 (бисекция по монотонному cover)."""
    if cover_det(h, 0.0, s_el, s_gas, **over) >= 1.0:
        return 0.0
    if cover_det(h, s_hi, s_el, s_gas, **over) < 1.0:
        return float("nan")
    lo, hi = 0.0, s_hi
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if cover_det(h, mid, s_el, s_gas, **over) >= 1.0 else (mid, hi)
    return hi


def min_heads(s_t_ha: float = None, silage_per_head: float = None, s_el: float = 0.30, s_gas: float = 0.40,
              h_hi: float = 1500.0, **over) -> float:
    """Минимум голов на 1000 га: либо при фиксированном силосе т/га, либо при силосе = silage_per_head на голову."""
    def f(h):
        sl = s_t_ha if s_t_ha is not None else silage_per_head * h * make_params()["area_ha"] / 1000.0 / make_params()["area_ha"]
        return cover_det(h, sl, s_el, s_gas, **over)
    if f(h_hi) < 1.0:
        return float("nan")
    lo, hi = 0.0, h_hi
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if f(mid) >= 1.0 else (mid, hi)
    return hi


def gas_vs_chp_at(**over) -> float:
    p = make_params()
    p.update(over)
    return float(evaluate(p, 0.30, 0.40)["gas_vs_chp"][0])


def eta_gas_breakeven_analytic(p: dict) -> float:
    """Маргинальный порог: перевод 1 кВт·ч CH4 из CHP на апгрейд. Газовая ветвь лучше, если
    (1-slip)*eta_gas > eta_charge*eta_drive*(eta_e + e_u),  e_u = e_upg + e_comp*(1-slip)."""
    eta_e, _ = chp_eff(p)
    e_u = p["e_upg"] + p["e_comp"] * (1 - p["slip"])
    return p["eta_charge"] * p["eta_drive"] * (eta_e + e_u) / (1 - p["slip"])


def eta_gas_breakeven_numeric(**over) -> float:
    lo, hi = 0.15, 0.60
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if gas_vs_chp_at(eta_gas=mid, **over) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def substrate_check(p: dict | None = None, ts_man=0.116, vs_ts_man=0.84, ts_sil=0.313, vs_ts_sil=0.954) -> dict:
    """Проверка субстрата (TS, OLR, BMP). ts_man и vs_ts_man: РД-АПК 1.10.15.02-17, табл. 3 и прим. 1 (влажность экскрементов коров 88,4%,
    зольность сухого вещества 16%). ts_sil и vs_ts_sil: силос кукурузы, измерения на одной установке
    (Naegele et al., Energies 2012, 5, 5198, табл. 4: DM 31,3% FM; oDM 95,4% DM). Для конкретного хозяйства заменить анализами."""
    p = p or make_params()
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    sil = p["silage_t"]
    feed = man + sil
    ts = man * ts_man + sil * ts_sil
    vs = man * ts_man * vs_ts_man + sil * ts_sil * vs_ts_sil
    vol = p["hrt"] * feed / 365.0                      # м3, плотность субстрата 1 т/м3 (допущение)
    olr = vs / 365.0 / vol * 1000.0                    # кг VS/(м3*сут)
    bmp_man = p["y_manure"] * p["phi_manure"] / (ts_man * vs_ts_man * 1000.0)
    bmp_sil = p["y_silage"] * p["phi_silage"] / (ts_sil * vs_ts_sil * 1000.0)
    return dict(TS_mix_pct=100 * ts / feed, VS_t_per_yr=vs, reactor_volume_m3=vol, OLR_kgVS_m3_d=olr,
                silage_share_VS_pct=100 * sil * ts_sil * vs_ts_sil / vs,
                BMP_manure_m3CH4_per_kgVS=bmp_man, BMP_silage_m3CH4_per_kgVS=bmp_sil)


# ----------------------------------------------------------------------------
# 5. v4: границы F, вклад факторов (Шепли), ёмкость парка, поиск состава парка
# ----------------------------------------------------------------------------
def f_bounds(p: dict, fleet: Fleet, heat_sink_kwh=None, **kw) -> dict:
    """Границы нераспределённого метана F при минимуме дизеля и ЗАМКНУТОЙ границе системы
    (без экспорта биометана и электроэнергии, вся нетто-электроэнергия используется, тепло <= H + сток).
    F_hi - максимум избытка (min C+U+B), F_lo - минимум (max C+U+B). F не единственна: это интервал."""
    out = {}
    for tag, sgn in (("hi", 1.0), ("lo", -1.0)):
        r = monthly_lp(p, fleet, closed_boundary=True, stage2_sign=sgn, heat_sink_kwh=heat_sink_kwh, **kw)
        sm = r["summary"]
        out[f"F_{tag}_GWh"] = sm["unallocated_CH4_GWh"]
        out[f"F_{tag}_nov_mar"] = sm["unallocated_CH4_nov_mar_share"]
        out[f"diesel_{tag}_kL"] = sm["diesel_adj_l"] / 1e3
    return out


def f_climate_bounds(F_gwh: float, p: dict | None = None) -> dict:
    """Порядок величины для вентиляции/факела (не LCA): т CH4, т CO2-экв (GWP100), т биогенного CO2 при факеле."""
    p = p or make_params()
    t_ch4 = F_gwh * 1e6 / p["ncv_ch4"] * p["ch4_density"] / 1000.0
    return dict(F_GWh=F_gwh, m3_CH4=F_gwh * 1e6 / p["ncv_ch4"], t_CH4=t_ch4,
                t_CO2eq_vent=t_ch4 * GWP100_CH4_BIOGENIC, t_CO2_flare=t_ch4 * 44.0 / 16.0)


# --- вклад факторов в разность «биометан - CHP»: усреднение по порядкам (Шепли) -------------------
FACTORS = ("апгрейд и компримирование", "тепло дигестора", "проскок и утечки", "электроэнергия на дигестор")


def gas_vs_chp_factors(upg: bool, heat: bool, loss: bool, dig: bool) -> float:
    """Разность «биометан - CHP», %: апгрейд и компримирование (e_upg, e_comp), тепло дигестора (heat_scale),
    проскок и утечки (slip, leak), электроэнергия на дигестор (e_dig) включены (True) или выключены (False).
    Всё выключено = только цепочки."""
    over = {}
    if not upg:
        over.update(e_upg=0.0, e_comp=0.0)
    if not heat:
        over["heat_scale"] = 0.0
    if not loss:
        over.update(slip=0.0, leak=0.0)
    if not dig:
        over["e_dig"] = 0.0
    return 100.0 * gas_vs_chp_at(**over)


def factor_contributions() -> dict:
    """Значения Шепли (п.п.) для 4 факторов (2^4 комбинаций, 24 порядка включения) + вклад тепла при включении
    первым и последним (для иллюстрации зависимости последовательного разложения от порядка)."""
    import itertools
    from math import factorial
    n = len(FACTORS)
    vals = {c: gas_vs_chp_factors(*map(bool, c)) for c in itertools.product((0, 1), repeat=n)}
    sh = {}
    for i, nm in enumerate(FACTORS):
        tot = 0.0
        for c in itertools.product((0, 1), repeat=n):
            if c[i] == 1:
                continue
            k = sum(c)
            w = factorial(k) * factorial(n - 1 - k) / factorial(n)
            c2 = list(c)
            c2[i] = 1
            tot += w * (vals[tuple(c2)] - vals[c])
        sh[nm] = tot
    zero, full = (0,) * n, (1,) * n
    hi = FACTORS.index("тепло дигестора")
    only_heat = tuple(1 if j == hi else 0 for j in range(n))
    no_heat = tuple(0 if j == hi else 1 for j in range(n))
    return dict(levels=vals, shapley=sh, base_level=vals[zero], total_pp=vals[full] - vals[zero],
                heat_first_pp=vals[only_heat] - vals[zero], heat_last_pp=vals[full] - vals[no_heat])


def heat_share(p: dict, feed_t=None) -> tuple:
    """Доля нетто-энергии метана (после утечек), идущая на тепло дигестора: (январь, год), %. Без учёта КПД котла
    (с ним доля сжигаемого топлива = значение / eta_boiler). feed_t - масса сбраживаемой смеси, т/год (по умолчанию
    навоз + силос); при разбавлении сырья водой метан не меняется, растёт только масса нагреваемой смеси."""
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    feed = man + p["silage_t"] if feed_t is None else feed_t
    g_gross = (man * p["y_manure"] * p["phi_manure"] + p["silage_t"] * p["y_silage"] * p["phi_silage"]) * p["ncv_ch4"]
    m_t = g_gross * (1 - p["leak"]) * W
    h_t = heat_demand_monthly(p, feed)
    return 100.0 * float(h_t[0] / m_t[0]), 100.0 * float(h_t.sum() / m_t.sum())


TS_MANURE_COW = 0.116   # РД-АПК 1.10.15.02-17, табл. 3: влажность экскрементов коров 88,4%


def rdapk_reproduction() -> pd.DataFrame:
    """Ступенчатое воспроизведение нормы РД-АПК 1.10.15.02-17 (п. 10.18): «на отопление метантенка и подогрев
    поступающей массы до мезофильной температуры зимой в условиях средней полосы России затрачивается 70% получаемого
    биогаза». Допущения вводятся накопительно. Норма допускает для сбраживания влажность массы 90-96% (п. 10.2),
    тогда как чистые экскременты коров имеют 88,4% (табл. 3): разбавление водой (табл. 11 - вода на удаление навоза)
    увеличивает нагреваемую массу при неизменном выходе метана. Подача при температуре воздуха = t_feed_min -99
    (без учёта скрытой теплоты оттаивания). Колонки «с КПД котла» = доля / eta_boiler (расход топлива на тепло)."""
    p = make_params()
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    steps = [("База: смесь с силосом, подача не ниже 10 °C, U = 0,5, HRT 40", {}, None),
             ("Только навоз (влажность 88,4%)", dict(silage_t=0.0), man),
             ("+ разбавление до влажности 92% (СВ 8%)", {}, man * TS_MANURE_COW / 0.08),
             ("+ разбавление до влажности 96% (СВ 4%)", {}, man * TS_MANURE_COW / 0.04),
             ("+ подача при температуре воздуха", dict(t_feed_min=-99.0), man * TS_MANURE_COW / 0.04)]
    rows = []
    for lab, ov, feed in steps:
        p.update(ov)
        jan, yr = heat_share(p, feed)
        rows.append({"Допущения": lab, "Январь, %": jan, "Год, %": yr,
                     "Январь, % (с КПД котла)": jan / p["eta_boiler"], "Год, % (с КПД котла)": yr / p["eta_boiler"]})
    return pd.DataFrame(rows)


def f_share_range(p: dict, fleet: Fleet, heat_sink_kwh=None, sign: float = 1.0, closed: bool = True) -> dict:
    """Диапазон доли ноября-марта в нераспределённом метане F на МНОЖЕСТВЕ оптимальных решений ЛП (дизель и итоговый F
    зафиксированы вторым этапом). share_default - значение, которое вернул решатель; доля не единственна."""
    r = monthly_lp(p, fleet, closed_boundary=closed, stage2_sign=sign, heat_sink_kwh=heat_sink_kwh, return_lp=True)
    lp = r["lp"]
    c2, f2 = r["stage2"]
    lp.add_le([(k, float(c2[i])) for k, i in lp.idx.items() if c2[i] != 0.0], f2 + max(1e-5, abs(f2) * 1e-7))
    cF = np.zeros(len(lp.c))
    for t in (10, 11, 0, 1, 2):
        cF[lp.idx[("F", t)]] = 1.0
    out = {"F_GWh": r["summary"]["unallocated_CH4_GWh"], "share_default": r["summary"]["unallocated_CH4_nov_mar_share"]}
    vals = []
    for sg in (1.0, -1.0):
        rr = lp.solve(c_override=sg * cF)
        ft = sum(rr.x[lp.idx[("F", t)]] for t in range(12))
        vals.append(sg * rr.fun / ft if ft > 1e-9 else float("nan"))
    out["share_min"], out["share_max"] = vals
    return out


def heat_scale_sweep(scales=(0.5, 1.0, 2.0, 3.0, 5.0)) -> pd.DataFrame:
    """Чувствительность вывода о границе учёта тепла к величине тепловой нагрузки (расхождение с РД-АПК)."""
    rows = []
    for k in scales:
        p = make_params()
        p["heat_scale"] = k
        ev = evaluate(p, 0.30, 0.40)
        xf = float(ev["x_floor"][0])
        m = annual_model(p, np.array([[xf]]))
        rows.append(dict(heat_scale=k, H_GWh=float(np.asarray(m["H"]).ravel()[0]) / 1e6,
                         gas_vs_chp_pct=100 * float(ev["gas_vs_chp"][0]), cover_idx=float(ev["cover_idx"][0]),
                         x_floor=xf, boiler_at_floor_GWh=float(np.asarray(m["B"]).ravel()[0]) / 1e6))
    return pd.DataFrame(rows)


# --- ёмкость парка: свипы и малый ансамбль -----------------------------------------------------------
APRIL_START_BASE_DAY = 14   # допущение: WORKABLE[апрель]=0,55 соответствует началу работ ~14 апреля (17/30 ~ 0,57)
# ВНЕШНИЕ ДАННЫЕ, НЕ ПРОВЕРЕНЫ по первоисточнику (получены из внешней проверки рукописи): число дней с осадками
# >1 мм по месяцам, Москва (ВДНХ), 1991-2020. Независимо подтвердить не удалось (разные открытые источники дают
# разные пороги и ряды). Использовать только после сверки с Гидрометцентром; в рукопись не включены.
PRECIP_DAYS_GT1MM_UNVERIFIED = np.array([13, 11, 9, 7, 10, 10, 10, 9, 9, 11, 10, 12], float)


def workable_with_april_start(day: float) -> np.ndarray:
    """WORKABLE при начале весенних работ с `day`-го числа апреля (база: APRIL_START_BASE_DAY -> 0,55)."""
    w = WORKABLE.copy()
    w[3] = WORKABLE[3] * (31.0 - day) / (31.0 - APRIL_START_BASE_DAY)
    return w


def workable_by_precip_unverified() -> np.ndarray:
    """(дни - дни с осадками >1 мм)/дни для апреля-октября; ноябрь-март обнулены (индексы 10, 11, 0, 1, 2).
    НЕ ПРОВЕРЕНО (см. PRECIP_DAYS_GT1MM_UNVERIFIED). Учитывает только осадки, не влажность почвы и спелость."""
    w = (DAYS - PRECIP_DAYS_GT1MM_UNVERIFIED) / DAYS
    w[[10, 11, 0, 1, 2]] = 0.0
    return w


def _cal_row(label: str, p: dict, fleet: Fleet, workable=None, **kw) -> dict:
    s = monthly_lp(p, fleet, lexicographic=False, workable=workable, **kw)["summary"]
    return dict(вариант=label, diesel_l_kL=s["diesel_l"] / 1e3, diesel_adj_kL=s["diesel_adj_l"] / 1e3,
                unmet_pct=100 * s["unmet_share"], замещение_adj_pct=100 * s["diesel_equivalent_displacement_share"],
                gas_pct=100 * s["gas_share"], diesel_util_AprOct_min=s["diesel_util_AprOct_min"])


def capacity_sweeps(p: dict) -> pd.DataFrame:
    """Одно-за-раз (OAT) вариации параметров ёмкости парка вокруг базы; параметры статуса В."""
    rows = [_cal_row("база", p, Fleet())]
    for sc in (0.8, 0.9, 1.1):
        rows.append(_cal_row(f"WORKABLE x{sc}", p, Fleet(), workable=np.minimum(WORKABLE * sc, 1.0)))
    for d in (22, 27):
        rows.append(_cal_row(f"начало весенних работ {d} апр.", p, Fleet(), workable=workable_with_april_start(d)))
    for h in (8.0, 9.0, 12.0):
        rows.append(_cal_row(f"смена {h:g} ч", p, Fleet(shift_h=h)))
    for dg in (0.80, 0.85, 1.00):
        rows.append(_cal_row(f"derate_gas {dg:.2f}", p, Fleet(derate_gas=dg)))
    for kw_ in (90.0, 130.0):
        rows.append(_cal_row(f"мощность на валу {kw_:g} кВт", p, Fleet(p_shaft_kw=kw_)))
    return pd.DataFrame(rows)


# (минимум, мода, максимум) - СЦЕНАРНЫЕ диапазоны (статус В), не статистические оценки
RANGES_CAL = {"workable_scale": (0.8, 1.0, 1.15), "shift_h": (8.0, 10.0, 12.0), "derate_gas": (0.80, 0.90, 1.00),
              "p_shaft_kw": (90.0, 110.0, 130.0), "april_start_day": (14.0, 20.0, 27.0)}


def capacity_ensemble(p: dict, n: int = 256, seed: int = 1) -> pd.DataFrame:
    """Малый QMC-ансамбль по параметрам ёмкости: распределение замещения (приведённого) и недовыполнения."""
    names = list(RANGES_CAL)
    u = qmc.Sobol(d=len(names), scramble=True, seed=seed).random(n)
    smp = {}
    for i, nm in enumerate(names):
        lo, mode, hi = RANGES_CAL[nm]
        smp[nm] = triang.ppf(u[:, i], (mode - lo) / (hi - lo), loc=lo, scale=hi - lo)
    rows = []
    for j in range(n):
        wk = np.minimum(workable_with_april_start(smp["april_start_day"][j]) * smp["workable_scale"][j], 1.0)
        fl = Fleet(shift_h=smp["shift_h"][j], derate_gas=smp["derate_gas"][j], p_shaft_kw=smp["p_shaft_kw"][j])
        s = monthly_lp(p, fl, lexicographic=False, workable=wk)["summary"]
        rows.append(dict(**{nm: smp[nm][j] for nm in names}, diesel_adj_kL=s["diesel_adj_l"] / 1e3,
                         замещение_adj_pct=100 * s["diesel_equivalent_displacement_share"], unmet_pct=100 * s["unmet_share"]))
    return pd.DataFrame(rows)


# --- состав парка: лучший по дизелю и по минимуму недовыполнения -------------------------------------
def fleet_search(p: dict, n_tot: int, criterion: str = "diesel", max_el: int = 2):
    """Перебор составов (Д+Г+Э) при n_tot тракторах. criterion='diesel': сначала выполнимые (unmet=0), затем минимум
    приведённого дизеля; 'unmet': минимум недовыполнения, затем минимум приведённого дизеля."""
    best = None
    for n_el in range(0, max_el + 1):
        for n_gas in range(0, n_tot - n_el + 1):
            fl = Fleet(n_diesel=n_tot - n_el - n_gas, n_gas=n_gas, n_el=n_el)
            sm = monthly_lp(p, fl, lexicographic=False)["summary"]
            key = ((sm["unmet_share"] > 1e-9, sm["diesel_adj_l"]) if criterion == "diesel"
                   else (round(sm["unmet_share"], 9), sm["diesel_adj_l"]))
            if best is None or key < best[0]:
                best = (key, fl, sm)
    return best[1], best[2]


def run_v3(out: str):
    os.makedirs(out, exist_ok=True)
    plt.rcParams["font.family"] = "DejaVu Sans"
    p = make_params()
    fleet = Fleet()
    print("\n=== v3. БАЗА: годовой баланс и календарь после исправлений ===")
    ev = evaluate(p, 0.30, 0.40)
    print({k: round(float(v[0]), 4) for k, v in ev.items()})
    flows = pd.DataFrame({f"x={x:.2f}": energy_flows(make_params(), x) for x in (0.25, 0.50, 0.75, 1.0)})
    flows.round(3).to_csv(f"{out}/v3_energy_flows.csv", encoding="utf-8-sig")
    print(flows.round(3).to_string())
    r = monthly_lp(p, fleet, calc_split_ranges=True)
    s = r["summary"]
    r["monthly"].round(1).to_csv(f"{out}/v3_monthly.csv", encoding="utf-8-sig")
    r["by_op"].round(0).to_csv(f"{out}/v3_by_operation.csv", encoding="utf-8-sig")
    print({k: (round(float(v), 4) if not isinstance(v, (bool, tuple)) else v) for k, v in s.items()})
    print(r["by_op"].round(0).to_string())
    base_total = r["total_load_kwh"]
    kdz = p["ncv_diesel"] * p["eta_diesel"]
    print("нагрузка, кВт·ч:", base_total, " дизельный эквивалент, л:", round(base_total / kdz))

    # --- сток тепла ---------------------------------------------------------------------------
    print("\n--- Сток тепла (СЦЕНАРНЫЕ значения стока, не данные хозяйства) ---")
    aug_sep = np.zeros(12)
    aug_sep[7] = aug_sep[8] = 900e3
    sinks = [("не ограничен", None), ("0 (сброс запрещён)", 0.0), ("0,6 ГВт·ч/год равномерно", 600e3 / 12),
             ("1,8 ГВт·ч только авг-сен", aug_sep)]
    rows = []
    for nm, sk in sinks:
        s2 = monthly_lp(p, fleet, heat_sink_kwh=sk)["summary"]
        rows.append(dict(сток=nm, diesel_kL=s2["diesel_adj_l"] / 1e3, замещение_pct=100 * s2["diesel_equivalent_displacement_share"],
                         unmet_pct=100 * s2["unmet_share"], F_GWh=s2["unallocated_CH4_GWh"], heat_surplus_GWh=s2["heat_surplus_GWh"]))
    sk_df = pd.DataFrame(rows)
    sk_df.round(3).to_csv(f"{out}/v3_heat_sink.csv", index=False, encoding="utf-8-sig")
    print(sk_df.round(3).to_string(index=False))

    # --- парк как результат -------------------------------------------------------------------
    print("\n--- Парк как результат: минимум размера при unmet = 0 и фронт 'размер парка - дизель' ---")
    rows = []
    for n_tot in range(8, 15):
        fl, s3 = fleet_search(p, n_tot, "diesel")
        fu, su = fleet_search(p, n_tot, "unmet")
        rows.append(dict(n_tot=n_tot, diesel=fl.n_diesel, gas=fl.n_gas, el=fl.n_el, unmet_pct=100 * s3["unmet_share"],
                         diesel_kL=s3["diesel_adj_l"] / 1e3, diesel_real_kL=s3["diesel_l"] / 1e3,
                         замещение_pct=100 * s3["diesel_equivalent_displacement_share"],
                         min_unmet_pct=100 * su["unmet_share"], min_unmet_sostav=f"{fu.n_diesel}+{fu.n_gas}+{fu.n_el}"))
    fr = pd.DataFrame(rows)
    fr.round(2).to_csv(f"{out}/v3_fleet_front.csv", index=False, encoding="utf-8-sig")
    print(fr.round(2).to_string(index=False))
    fig, ax = plt.subplots(figsize=(6.4, 4))
    ok = fr.unmet_pct < 1e-6
    ax.plot(fr.n_tot[ok], fr.diesel_kL[ok], "o-", color="#2ca02c", label="работы выполнены в срок")
    ylo, yhi = fr.diesel_kL[ok].min(), fr.diesel_kL[ok].max()
    ax.set_xlim(fr.n_tot.min() - 0.6, fr.n_tot.max() + 0.6)
    ax.set_ylim(ylo - 0.18 * (yhi - ylo), yhi + 0.08 * (yhi - ylo))
    for n_, u_ in zip(fr.n_tot[~ok], fr.min_unmet_pct[~ok]):      # v4: невыполнимые размеры - минимум недовыполнения, не расход дизеля
        ax.axvspan(n_ - 0.4, n_ + 0.4, color="#d62728", alpha=0.10)
        ax.text(n_, ylo + 0.45 * (yhi - ylo), f"не менее {u_:.1f}%\nработ не выполнено".replace(".", ","), fontsize=7.5,
                color="#d62728", rotation=90, va="center", ha="center")
    ax.set_xlabel("Всего тракторов")
    ax.set_ylabel("Дизель, тыс. л/год")
    ax.set_title("Фронт «размер парка - дизель»")
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{out}/v3_fleet_front.png", dpi=300)
    plt.close(fig)

    # --- порог 2D -------------------------------------------------------------------------------
    print("\n--- Порог самодостаточности: поголовье x силос (доли работ 30%/40%) ---")
    h0 = p["n_cattle"] / p["area_ha"] * 1000.0
    s0 = p["silage_t"] / p["area_ha"]
    print(f"база: {h0:.1f} гол/1000 га, силос {s0:.3f} т/га пашни ({p['silage_t']:.0f} т, {p['silage_t']/p['n_cattle']:.1f} т/гол)")
    rows = []
    for h in (0.0, 50.0, 110.0, 150.0, h0, 300.0):
        ms = min_silage_t_ha(h)
        rows.append(dict(голов_на_1000га=round(h, 1), мин_силос_т_га=ms, мин_силос_т_год=ms * p["area_ha"] if np.isfinite(ms) else np.nan,
                         т_на_голову=(ms * p["area_ha"] / (h * p["area_ha"] / 1000.0)) if h > 0 and np.isfinite(ms) else np.nan,
                         доля_пашни_при_40т_га_pct=100 * ms / 40.0 if np.isfinite(ms) else np.nan))
    th = pd.DataFrame(rows)
    th.round(3).to_csv(f"{out}/v3_threshold_2d.csv", index=False, encoding="utf-8-sig")
    print(th.round(3).to_string(index=False))
    print("мин. голов/1000 га без силоса:", round(min_heads(s_t_ha=0.0), 1),
          "; при силосе 5 т/гол (как в v2):", round(min_heads(silage_per_head=5.0), 1))
    hs = np.linspace(0, 400, 81)
    ss = np.linspace(0, 3.0, 61)
    Z = np.array([[cover_det(h, sv) for h in hs] for sv in ss])
    fig, ax = plt.subplots(figsize=(7, 4.6))
    cs = ax.contourf(hs, ss, Z, levels=np.linspace(0, 3.2, 17), cmap="viridis", extend="max")
    ax.contour(hs, ss, Z, levels=[1.0], colors="r", linewidths=2)
    ax.plot([h0], [s0], "wo", mfc="none")
    ax.annotate("база", (h0, s0), color="w", xytext=(6, 6), textcoords="offset points")
    fig.colorbar(cs, label="индекс покрытия (красная линия = 1)")
    ax.set_xlabel("Голов КРС на 1000 га")
    ax.set_ylabel("Силос, т на га пашни")
    ax.set_title("Индекс покрытия при долях работ 30%/40%")
    fig.tight_layout()
    fig.savefig(f"{out}/v3_threshold_map.png", dpi=300)
    plt.close(fig)

    # --- eta_gas*, декомпозиция -----------------------------------------------------------------
    print("\n--- Сравнение цепочек: порог eta_gas* и декомпозиция ---")
    pa = make_params()
    print("eta_gas* аналитически (маргинальный):", round(eta_gas_breakeven_analytic(pa), 4),
          "; численно по метрике «биометан/CHP» (x_floor vs все в CHP):", round(eta_gas_breakeven_numeric(), 4))
    rows = [dict(eta_gas=e, gas_vs_chp_pct=100 * gas_vs_chp_at(eta_gas=e)) for e in (0.24, 0.25, 0.28, 0.30, 0.32, 0.34, 0.35, 0.36, 0.37, 0.40, 0.42)]
    eg = pd.DataFrame(rows)
    eg.round(3).to_csv(f"{out}/v3_eta_gas_sweep.csv", index=False, encoding="utf-8-sig")
    print(eg.round(2).to_string(index=False))
    joint = dict(chp_e_share=0.40, e_upg=0.025, e_comp=0.015, eta_drive=0.82, eta_charge=0.85)
    pj = make_params()
    pj.update(joint)
    print("совместно неблагоприятные для электро-ветви допущения", joint, "-> eta_gas* аналитически:",
          round(eta_gas_breakeven_analytic(pj), 4), "; численно:", round(eta_gas_breakeven_numeric(**joint), 4))
    leg = legacy_article()
    steps = [("исходная модель (v1)", 100 * (leg["shaft_gas_GWh"] / leg["shaft_el_GWh"] - 1))]
    z = dict(e_dig=0.0, e_upg=0.0, e_comp=0.0, slip=0.0, leak=0.0)
    steps.append(("без собственных нужд, без проскока и утечек", 100 * gas_vs_chp_at(**z)))
    z2 = dict(z, slip=0.01, leak=0.01)
    steps.append(("+ проскок и утечки 1%", 100 * gas_vs_chp_at(**z2)))
    z3 = dict(z2, e_dig=BASE["e_dig"])
    steps.append(("+ эл. на дигестор", 100 * gas_vs_chp_at(**z3)))
    steps.append(("+ апгрейд и компримирование (база)", 100 * gas_vs_chp_at()))
    dec = pd.DataFrame(steps, columns=["шаг", "биометан/CHP-1, %"])
    dec.round(2).to_csv(f"{out}/v3_decomposition.csv", index=False, encoding="utf-8-sig")
    print(dec.round(2).to_string(index=False))

    # --- электрическая ветвь --------------------------------------------------------------------
    print("\n--- Электрическая ветвь: два ограничителя ---")
    capd = fleet.daily_shaft_cap(p)
    wd_days = float((DAYS * WORKABLE).sum())
    cap_el_year = fleet.n_el * capd["el"] * wd_days
    ops = default_operations(p)
    tot = sum(o.kwh_shaft for o in ops)
    forb = sum(o.kwh_shaft for o in ops if not o.el_ok)
    print(f"суточная ёмкость электротрактора (батарея): {capd['el']:.1f} кВт·ч/сут; рабочих сут-экв: {wd_days:.1f};"
          f" годовая ёмкость: {cap_el_year/1e3:.1f} МВт·ч = {100*cap_el_year/tot:.2f}% нагрузки")
    print(f"операции с el_ok=False: {forb/1e3:.1f} МВт·ч = {100*forb/tot:.1f}% нагрузки")
    ops_all = default_operations(p)
    for o in ops_all:
        o.el_ok = True
    rows = []
    for ne in (1, 2, 3):
        fl = Fleet(n_diesel=4, n_gas=12 - 4 - ne, n_el=ne)
        s_a = monthly_lp(p, fl)["summary"]
        s_b = monthly_lp(p, fl, ops=ops_all)["summary"]
        rows.append(dict(n_el=ne, diesel_kL_базовые_el_ok=s_a["diesel_adj_l"] / 1e3, el_share_pct_базовые=100 * s_a["el_share"],
                         diesel_kL_все_el_ok=s_b["diesel_adj_l"] / 1e3, el_share_pct_все_el_ok=100 * s_b["el_share"]))
    ee = pd.DataFrame(rows)
    ee.round(2).to_csv(f"{out}/v3_electric_branch.csv", index=False, encoding="utf-8-sig")
    print(ee.round(2).to_string(index=False))

    # --- граница риска по F ---------------------------------------------------------------------
    print("\n--- Нераспределённый метан F: порядок величины (не LCA) ---")
    F = s["unallocated_CH4_GWh"] * 1e6
    m3_ch4 = F / p["ncv_ch4"]
    t_ch4 = m3_ch4 * p["ch4_density"] / 1000.0
    d_saved = base_total / kdz - s["diesel_adj_l"]
    print(f"F = {F/1e6:.3f} ГВт·ч = {m3_ch4:,.0f} м3 CH4 = {t_ch4:.1f} т CH4;"
          f" вентиляция: {t_ch4*GWP100_CH4_BIOGENIC:,.0f} т CO2-экв (GWP100={GWP100_CH4_BIOGENIC});"
          f" факел: {t_ch4*44/16:,.0f} т биогенного CO2")
    print(f"замещено дизеля {d_saved/1e3:.1f} тыс. л -> выхлоп {d_saved*CO2_PER_L_DIESEL/1e3:,.0f} т CO2"
          f" (при {CO2_PER_L_DIESEL:.2f} кг/л, допущение); потери CH4 учтённые в модели {s['ch4_loss_t']:.1f} т")

    # --- субстрат -------------------------------------------------------------------------------
    print("\n--- Проверка субстрата ---")
    sc = substrate_check(p)
    print({k: round(v, 3) for k, v in sc.items()})
    pn = make_params()
    pn["silage_t"] = 0.0
    feed = pn["n_cattle"] * pn["m_manure"] * pn["collect"]
    g_n = (feed * pn["y_manure"] * pn["phi_manure"]) * pn["ncv_ch4"] * (1 - pn["leak"])
    hn = heat_demand_monthly(pn, feed)
    print("без силоса: январская потребность тепла / метан января =", round(100 * hn[0] / (g_n * W[0]), 1), "%;",
          "годовая =", round(100 * hn.sum() / g_n, 1), "%")
    hb = heat_demand_monthly(p, p["n_cattle"] * p["m_manure"] + p["silage_t"])
    g_b = ev_g = (p["n_cattle"] * p["m_manure"] * p["y_manure"] * p["phi_manure"] + p["silage_t"] * p["y_silage"] * p["phi_silage"]) * p["ncv_ch4"] * (1 - p["leak"])
    print("база: январь =", round(100 * hb[0] / (g_b * W[0]), 1), "%; год =", round(100 * hb.sum() / g_b, 1), "%")

    # --- связанность спроса ---------------------------------------------------------------------
    print("\n--- Спрос на валу: независимые л/га и КПД против одной величины ---")
    rng = np.random.default_rng(7)
    n = 300_000
    tri = lambda lo, mo, hi: triang.rvs((mo - lo) / (hi - lo), loc=lo, scale=hi - lo, size=n, random_state=rng)
    ind = tri(60, 90, 110) * 10.0 * tri(0.25, 0.35, 0.38)
    dirx = tri(210, 315, 385)
    rows = []
    for nm, v in (("независимые л/га и КПД (v2)", ind), ("одна величина кВт·ч/га (v3)", dirx)):
        q5, q50, q95 = np.percentile(v, [5, 50, 95])
        rows.append(dict(схема=nm, P5=q5, P50=q50, P95=q95, P95_к_P5=q95 / q5))
    dd = pd.DataFrame(rows)
    dd.round(3).to_csv(f"{out}/v3_demand_parameterization.csv", index=False, encoding="utf-8-sig")
    print(dd.round(3).to_string(index=False))


def run_v4(out: str):
    """Числа правок v4: F как интервал, вклад факторов, ёмкость парка, реальный и приведённый дизель."""
    os.makedirs(out, exist_ok=True)
    plt.rcParams["font.family"] = "DejaVu Sans"
    p = make_params()
    fleet = Fleet()
    kdz = p["ncv_diesel"] * p["eta_diesel"]

    # --- 2. F как интервал ---------------------------------------------------------------------
    print("\n=== v4. F как интервал [F_lo; F_hi] при минимуме дизеля ===")
    aug_sep = np.zeros(12)
    aug_sep[7] = aug_sep[8] = 900e3
    sinks = [("не ограничен", None), ("0 (сброс запрещён)", 0.0), ("0,6 ГВт·ч/год равномерно", 600e3 / 12),
             ("1,8 ГВт·ч только авг-сен", aug_sep)]
    rows = []
    for nm, sk in sinks:
        b = f_bounds(p, fleet, heat_sink_kwh=sk)
        s2 = monthly_lp(p, fleet, heat_sink_kwh=sk)["summary"]
        rows.append(dict(сток=nm, diesel_kL=s2["diesel_adj_l"] / 1e3, замещение_pct=100 * s2["diesel_equivalent_displacement_share"],
                         unmet_pct=100 * s2["unmet_share"], F_open_GWh=s2["unallocated_CH4_GWh"], **b))
    fb = pd.DataFrame(rows)
    fb.round(3).to_csv(f"{out}/v4_F_bounds.csv", index=False, encoding="utf-8-sig")
    print(fb.round(3).to_string(index=False))
    for lab, val in (("F_hi (сток 0,6)", fb.loc[2, "F_hi_GWh"]), ("F_lo (сток 0,6)", fb.loc[2, "F_lo_GWh"]),
                     ("F_hi (сток 0)", fb.loc[1, "F_hi_GWh"]), ("F_lo (сток 0)", fb.loc[1, "F_lo_GWh"])):
        c = f_climate_bounds(val, p)
        print(f"{lab}: {c['F_GWh']:.3f} ГВт·ч = {c['m3_CH4']:,.0f} м3 = {c['t_CH4']:.0f} т CH4; вентиляция {c['t_CO2eq_vent']:,.0f} т CO2-экв; "
              f"факел {c['t_CO2_flare']:,.0f} т CO2")

    # --- 1. вклад факторов -----------------------------------------------------------------------
    print("\n=== v4. Разность «биометан - CHP»: последовательная таблица и вклад факторов ===")
    leg = legacy_article()
    z = dict(e_dig=0.0, e_upg=0.0, e_comp=0.0, slip=0.0, leak=0.0)
    seq = [("исходная модель (v1)", 100 * (leg["shaft_gas_GWh"] / leg["shaft_el_GWh"] - 1)),
           ("только цепочки: без тепла, собственных нужд, проскока и утечек", gas_vs_chp_factors(False, False, False, False)),
           ("+ тепло дигестора", 100 * gas_vs_chp_at(**z)),
           ("+ проскок и утечки 1%", 100 * gas_vs_chp_at(**dict(z, slip=0.01, leak=0.01))),
           ("+ эл. на дигестор", 100 * gas_vs_chp_at(**dict(z, slip=0.01, leak=0.01, e_dig=BASE["e_dig"]))),
           ("+ апгрейд и компримирование (база)", 100 * gas_vs_chp_at())]
    dec = pd.DataFrame(seq, columns=["шаг", "уровень, %"])
    dec["приращение, п.п."] = dec["уровень, %"].diff()
    dec.round(2).to_csv(f"{out}/v4_decomposition_sequential.csv", index=False, encoding="utf-8-sig")
    print(dec.round(2).to_string(index=False))
    fc = factor_contributions()
    for k, v in fc["levels"].items():
        print(f"  апгрейд={k[0]} тепло={k[1]} проскок/утечки={k[2]} эл.дигестор={k[3]}: {v:+.2f}%")
    print("Значения Шепли (4 фактора), п.п.:", {k: round(v, 2) for k, v in fc["shapley"].items()},
          "; уровень «только цепочки»", round(fc["base_level"], 2), "; всего вклад", round(fc["total_pp"], 2),
          "; итоговая разность", round(fc["base_level"] + fc["total_pp"], 2))
    print(f"Тепло включается ПЕРВЫМ: {fc['heat_first_pp']:+.2f} п.п.; ПОСЛЕДНИМ: {fc['heat_last_pp']:+.2f} п.п.")
    hs = heat_scale_sweep()
    hs.round(3).to_csv(f"{out}/v4_heat_scale.csv", index=False, encoding="utf-8-sig")
    print(hs.round(3).to_string(index=False))

    # --- 3. ёмкость парка ------------------------------------------------------------------------
    print("\n=== v4. Ёмкость парка: OAT-свипы календарного результата (diesel_adj - приведённый) ===")
    cs = capacity_sweeps(p)
    cs.round(2).to_csv(f"{out}/v4_capacity_oat.csv", index=False, encoding="utf-8-sig")
    print(cs.round(2).to_string(index=False))
    ens = capacity_ensemble(p, n=256)
    ens.round(3).to_csv(f"{out}/v4_capacity_ensemble.csv", index=False, encoding="utf-8-sig")
    q = ens["замещение_adj_pct"].quantile([0.05, 0.5, 0.95])
    print("Ансамбль (N=256, сценарные диапазоны RANGES_CAL): замещение P5/P50/P95 = %.1f / %.1f / %.1f%%; "
          "доля сценариев с невыполненными работами %.0f%%; unmet P50/P95 = %.1f / %.1f%%" % (
              q[0.05], q[0.5], q[0.95], 100 * (ens.unmet_pct > 1e-9).mean(),
              ens.unmet_pct.quantile(0.5), ens.unmet_pct.quantile(0.95)))
    sp = pd.Series({nm: spearmanr(ens[nm], ens["замещение_adj_pct"])[0] for nm in RANGES_CAL}).sort_values(key=np.abs, ascending=False)
    print("Спирмен (замещение):", sp.round(2).to_dict())

    print("\n=== v5. Воспроизведение нормы РД-АПК (доля нетто-энергии метана на тепло дигестора) ===")
    rd = rdapk_reproduction()
    rd.round(1).to_csv(f"{out}/v5_rdapk_reproduction.csv", index=False, encoding="utf-8-sig")
    print(rd.round(1).to_string(index=False))

    print("\nДОПОЛНИТЕЛЬНО (данные осадков НЕ ПРОВЕРЕНЫ, для рукописи не использовать до сверки):")
    wc = workable_by_precip_unverified()
    for lab, wk in (("критерий по осадкам", wc),
                    ("критерий + начало 14 апр.", np.where(np.arange(12) == 3, wc * (31 - 14) / 30, wc)),
                    ("критерий + начало 27 апр.", np.where(np.arange(12) == 3, wc * (31 - 27) / 30, wc))):
        print(_cal_row(lab, p, fleet, workable=wk))

    print("\n=== v5. Доля ноября-марта в F: открытая и замкнутая граница, разные стоки тепла ===")
    rr = []
    for nm, sk in (("не ограничен", None), ("0", 0.0), ("0,6 ГВт·ч/год", 600e3 / 12)):
        o = monthly_lp(p, fleet, heat_sink_kwh=sk)["summary"]
        row = dict(сток=nm, F_open=o["unallocated_CH4_GWh"], nov_mar_open=o["unallocated_CH4_nov_mar_share"])
        for tag, sgn in (("hi", 1.0), ("lo", -1.0)):
            c = monthly_lp(p, fleet, closed_boundary=True, stage2_sign=sgn, heat_sink_kwh=sk)["summary"]
            row[f"F_closed_{tag}"] = c["unallocated_CH4_GWh"]
            row[f"nov_mar_closed_{tag}"] = c["unallocated_CH4_nov_mar_share"]
        rr.append(row)
    nm_df = pd.DataFrame(rr)
    nm_df.round(4).to_csv(f"{out}/v5_nov_mar_share.csv", index=False, encoding="utf-8-sig")
    print(nm_df.round(4).to_string(index=False))

    # --- 5. склад, CHP, апгрейдер: реальный и приведённый дизель -----------------------------------
    print("\n=== v4. Склад, CHP, апгрейдер: diesel_l (реальный) и diesel_adj_l (приведённый) ===")
    cols = ["diesel_l", "diesel_adj_l", "unmet_share", "diesel_util_AprOct_min"]
    for lab, vals, fn in (("cap_gas_MWh", [0, 50, 100, 150, 200], lambda c: monthly_lp(p, fleet, cap_gas_kwh=c * 1e3)),
                          ("chp_kw_el", [100, 200, 400], lambda c: monthly_lp(p, fleet, chp_kw_el=c)),
                          ("upg_m3h", [25, 50, 100, 150, 200], lambda c: monthly_lp(p, fleet, upg_m3h=c))):
        rr = []
        for v_ in vals:
            s2 = fn(v_)["summary"]
            rr.append({lab: v_, **{c: s2[c] for c in cols}})
        d_ = pd.DataFrame(rr)
        d_["diesel_l"] /= 1e3
        d_["diesel_adj_l"] /= 1e3
        d_["unmet_share"] *= 100
        d_.round(2).to_csv(f"{out}/v4_sweep_{lab}.csv", index=False, encoding="utf-8-sig")
        print(d_.round(2).to_string(index=False))
    print("Минимум недовыполнения при невозможных размерах парка (fleet_search, критерий 'unmet'):")
    for n_tot in (8, 9, 10):
        fu, su = fleet_search(p, n_tot, "unmet")
        print(f"  {n_tot}: {fu.n_diesel}+{fu.n_gas}+{fu.n_el}, не выполнено {100 * su['unmet_share']:.2f}%")


def run_v7(out: str):
    """Числа правок рукописи v7 (все новые значения статьи печатаются здесь)."""
    os.makedirs(out, exist_ok=True)
    p = make_params()
    fleet = Fleet()
    print("\n=== v7. Доля ноября-марта в F на множестве оптимальных решений ЛП ===")
    aug_sep = np.zeros(12)
    aug_sep[7] = aug_sep[8] = 900e3
    cases = [("не ограничен, F_max", None, 1.0), ("сток 0, F_max", 0.0, 1.0), ("сток 0, F_min", 0.0, -1.0),
             ("сток 0,6, F_max", 600e3 / 12, 1.0), ("сток 0,6, F_min", 600e3 / 12, -1.0),
             ("авг-сен 1,8, F_max", aug_sep, 1.0), ("авг-сен 1,8, F_min", aug_sep, -1.0)]
    rows = []
    for lab, sk, sg in cases:
        r = f_share_range(p, fleet, heat_sink_kwh=sk, sign=sg)
        rows.append(dict(случай=lab, F_GWh=r["F_GWh"], доля_решателя_pct=100 * r["share_default"],
                         мин_pct=100 * r["share_min"], макс_pct=100 * r["share_max"]))
    fs = pd.DataFrame(rows)
    fs.round(3).to_csv(f"{out}/v7_F_share_range.csv", index=False, encoding="utf-8-sig")
    print(fs.round(2).to_string(index=False))
    global LP_METHOD
    print("Доля ноября-марта, возвращаемая решателем, по варианту HiGHS (открытая граница, сток не ограничен / 0 / 0,6):")
    for meth in ("highs", "highs-ds", "highs-ipm"):
        LP_METHOD = meth
        vals = [monthly_lp(p, fleet, heat_sink_kwh=sk)["summary"]["unallocated_CH4_nov_mar_share"] for sk in (None, 0.0, 600e3 / 12)]
        print(f"  {meth:10s}", [f"{100 * v:.1f}%" for v in vals])
    LP_METHOD = "highs"

    print("\n=== v7. Покрытие полной нагрузки (A4) ===")
    mm = annual_model(p, np.array([[0.52]]))
    D = float(np.asarray(mm["D"]).ravel()[0])
    tot = (float(mm["shaft_el"].ravel()[0]) + float(mm["shaft_gas"].ravel()[0])) / D
    print(f"x = 0,52: суммарная работа на валу / нагрузка = {tot:.3f}; индекс покрытия {evaluate(p, 0.3, 0.4)['cover_idx'][0]:.3f}")

    print("\n=== v7. Электроэнергия на дигестор в долях выработки CHP (A3) ===")
    eta_e, _ = chp_eff(p)
    par = p["e_dig"] * (p["n_cattle"] * p["m_manure"] * p["collect"] * p["y_manure"] + p["silage_t"] * p["y_silage"])
    g = float(np.asarray(annual_model(p, np.array([[1.0]]))["G"]).ravel()[0])
    r = monthly_lp(p, fleet)
    print(f"x = 1: {100 * par / (g * eta_e):.2f}% выработки CHP; календарное решение: {100 * par / (r['monthly'].C.sum() * eta_e):.1f}%;"
          f" доля метана в CHP {100 * r['summary']['to_chp_GWh'] / r['summary']['ch4_net_GWh']:.1f}%")

    print("\n=== v7. Загрузка CHP по месяцам, кВт(эл) и доля номинала 400 кВт (B2) ===")
    kw = r["monthly"].C * eta_e / (24 * DAYS)
    print("кВт:", kw.round(1).tolist(), "\nдоля:", (kw / 400).round(3).tolist(), f"\nмин {kw.min() / 400:.3f} макс {kw.max() / 400:.3f}")

    print("\n=== v7. Ансамбль (RANGES+порог, N=4096, seed=2): январская доля тепла (B1) ===")
    names_mc = list(RANGES) + list(RANGES_THRESHOLD)
    smp = sample_from_unit(qmc.Sobol(d=len(names_mc), scramble=True, seed=2).random(4096), names_mc)
    J = []
    for i in range(4096):
        pp = make_params({k: v[i:i + 1] for k, v in smp.items()})
        pp = {k: (float(np.asarray(v).ravel()[0]) if isinstance(v, np.ndarray) else v) for k, v in pp.items()}
        J.append(heat_share(pp)[0])
    J = np.array(J)
    print(f"январская доля тепла (без КПД котла): max {J.max():.1f}%, P99 {np.percentile(J, 99):.1f}%, медиана {np.median(J):.1f}%")

    print("\n=== v7. Таблица 10 (воспроизведение нормы РД-АПК), с КПД котла (A2) ===")
    rd = rdapk_reproduction()
    rd.round(1).to_csv(f"{out}/v7_rdapk_table10.csv", index=False, encoding="utf-8-sig")
    print(rd.round(1).to_string(index=False))
    pm = make_params()
    s_ = substrate_check(pm)
    print(f"База: СВ смеси {s_['TS_mix_pct']:.1f}% (влажность {100 - s_['TS_mix_pct']:.1f}%) - вне диапазона 90-96% п. 10.2 нормы")
    print(f"База с КПД котла: {heat_share(pm)[0] / pm['eta_boiler']:.1f}% / {heat_share(pm)[1] / pm['eta_boiler']:.1f}% (январь / год)")

    print("\n=== v7. Экспорт и F (B3), граница базы (B4), fert_offset (B5) ===")
    for lab, kw_ in (("цена биометана 1e-4", dict(price_gas=1e-4)), ("цена биометана 1e-2", dict(price_gas=1e-2)),
                     ("цена электроэнергии 1e-4", dict(price_el=1e-4)), ("цена электроэнергии 1e-2", dict(price_el=1e-2))):
        sm = monthly_lp(p, fleet, **kw_)["summary"]
        print(f"  {lab}: F = {sm['unallocated_CH4_GWh']:.6f} ГВт·ч; экспорт газа {sm['export_gas_GWh']:.2f}, эл. {sm['export_el_GWh']:.2f} ГВт·ч;"
              f" дизель {sm['diesel_l'] / 1e3:.3f} тыс. л")
    kdz = p["ncv_diesel"] * p["eta_diesel"]
    base_l = r["summary"]["diesel_reference_no_digester_l"]
    sil_l = p["silage_t"] * p["l_silage"]
    d = r["summary"]["diesel_l"]
    print(f"  база без дигестора {base_l / 1e3:.1f} тыс. л (без силоса); силос {sil_l / 1e3:.1f} тыс. л; база с силосом {(base_l + sil_l) / 1e3:.1f}:"
          f" замещение {100 * (1 - d / (base_l + sil_l)):.1f}% (против {100 * (1 - d / base_l):.1f}%)")
    p2 = make_params()
    p2["fert_offset"] = 0.15
    s2 = monthly_lp(p2, fleet)["summary"]
    print(f"  fert_offset 0,15: дизель {s2['diesel_l'] / 1e3:.1f} тыс. л, замещение {100 * s2['diesel_equivalent_displacement_share']:.1f}%")


    run_v7_1(out, p, fleet, r)


def run_v7_1(out: str, p: dict, fleet: "Fleet", r: dict) -> None:
    """v7.1: числа и таблицы для правок рукописи (порог при фиксированной нагрузке, малый силос в календарной модели,
    непрерывный x_floor, эквивалент Kтг = 0,9, CHP 100 кВт, состав баз дизельного эквивалента, таблицы приложения)."""
    print("\n=== v7.1. Порог самодостаточности: нагрузка масштабируется с сырьём (статья) и фиксирована ===")
    d0 = float(np.asarray(annual_model(p, np.array([[0.5]]))["D"]).ravel()[0])
    h0 = BASE["n_cattle"] / BASE["area_ha"] * 1000.0
    rows = []
    for lab, dfx in (("нагрузка масштабируется (как в статье)", None), (f"нагрузка фиксирована D = {d0 / 1e6:.4f} ГВт·ч", d0)):
        s_min = min_silage_t_ha(h0, d_fixed=dfx)
        h_nos = min_heads(s_t_ha=0.0, d_fixed=dfx)
        rows.append(dict(вариант=lab, силос_т_га=s_min, силос_т_год=s_min * BASE["area_ha"], голов_без_силоса=h_nos))
        print(f"  {lab}: силос {s_min:.4f} т/га = {s_min * BASE['area_ha']:.1f} т/год при {h0:.1f} гол./1000 га; без силоса {h_nos:.1f} гол./1000 га")
    pd.DataFrame(rows).round(4).to_csv(f"{out}/v7_threshold_fixed_load.csv", index=False, encoding="utf-8-sig")

    print("\n=== v7.1. Календарная модель при малом силосе (парк 4/7/1; склад газа 150 МВт·ч и больше) ===")
    rows = []
    for sil in (5000.0, 1500.0, 1000.0):
        for cap in (150e3, 600e3, 3000e3):
            pp = make_params()
            pp["silage_t"] = sil
            sm = monthly_lp(pp, fleet, default_operations(pp), cap_gas_kwh=cap)["summary"]
            rows.append(dict(силос_т=sil, склад_МВтч=cap / 1e3, CH4_нетто_ГВтч=sm["ch4_net_GWh"],
                             дизель_реальный_тыс_л=sm["diesel_l"] / 1e3, дизель_приведённый_тыс_л=sm["diesel_adj_l"] / 1e3,
                             невыполнено_pct=100 * sm["unmet_share"],
                             замещение_pct=100 * sm["diesel_equivalent_displacement_share"]))
    sc = pd.DataFrame(rows)
    sc.round(3).to_csv(f"{out}/v7_silage_calendar.csv", index=False, encoding="utf-8-sig")
    print(sc.round(2).to_string(index=False))

    print("\n=== v7.1. Непрерывный x_floor и разность «биометан - CHP» ===")
    xs = np.linspace(0.0, 1.0, 200001)[None, :]
    mm = annual_model(p, xs)
    i = int(mm["island"][0].argmax())
    gv = float(mm["shaft_gas"][0, i] / mm["shaft_el"][0, -1] - 1.0)
    print(f"  x_floor (непрерывно) = {xs[0, i]:.4f}; разность {100 * gv:+.2f}% (на сетке 0,005: x_floor = 0,22; {100 * gas_vs_chp_at():+.2f}%)")

    print("\n=== v7.1. Эквивалент коэффициента технической готовности 0,9 (все тракторы), CHP 100 кВт ===")
    sm = monthly_lp(p, fleet, workable=np.minimum(WORKABLE * 0.9, 1.0))["summary"]
    print(f"  Kтг = 0,9: дизель {sm['diesel_l'] / 1e3:.1f} тыс. л, замещение {100 * sm['diesel_equivalent_displacement_share']:.1f}%, невыполнено {100 * sm['unmet_share']:.1f}%")
    sm = monthly_lp(p, fleet, chp_kw_el=100.0)["summary"]
    print(f"  CHP 100 кВт(эл): дизель {sm['diesel_l'] / 1e3:.1f} тыс. л, замещение {100 * sm['diesel_equivalent_displacement_share']:.1f}% (база 400 кВт: 135,6 тыс. л; 69,5%)")

    print("\n=== v7.1. Электротрактор: годовая ёмкость и число машин для заданной доли 30% ===")
    cap_day = fleet.daily_shaft_cap(p)["el"]
    days_eq = float((DAYS * WORKABLE).sum() - (DAYS * WORKABLE)[[0, 1, 11]].sum())
    load = r["total_load_kwh"]
    print(f"  суточная ёмкость {cap_day:.1f} кВт·ч; сезонная {cap_day * days_eq / 1e3:.1f} МВт·ч ({days_eq:.1f} сут-экв.); "
          f"30% нагрузки = {0.30 * load / 1e3:.1f} МВт·ч -> {0.30 * load / (cap_day * days_eq):.2f} машины")

    print("\n=== v7.1. Эталонные базы дизельного эквивалента ===")
    kdz = p["ncv_diesel"] * p["eta_diesel"]
    man = p["n_cattle"] * p["m_manure"] * p["collect"]
    biogas = man * p["y_manure"] + p["silage_t"] * p["y_silage"]
    dig = digestate_t(p, man + p["silage_t"], biogas)
    f_l = p["area_ha"] * p["diesel_l_ha"]
    print(f"  поле {f_l / 1e3:.1f} + сырой навоз {man * p['l_digestate'] / 1e3:.1f} = {(f_l + man * p['l_digestate']) / 1e3:.1f} тыс. л (без силоса);"
          f" + силос {p['silage_t'] * p['l_silage'] / 1e3:.1f} = {(f_l + man * p['l_digestate'] + p['silage_t'] * p['l_silage']) / 1e3:.1f};"
          f" система: поле + силос + дигестат {dig:.0f} т x {p['l_digestate']} = {(f_l + p['silage_t'] * p['l_silage'] + dig * p['l_digestate']) / 1e3:.1f} тыс. л;"
          f" масса биогаза {biogas * p['rho_biogas'] / 1e3:.0f} т")

    print("\n=== v7.1. Таблицы приложения статьи (CSV) ===")
    ops = default_operations(p)
    mon = ["янв", "фев", "мар", "апр", "май", "июн", "июл", "авг", "сен", "окт", "ноя", "дек"]
    lha = {"Основная обработка почвы": 28, "Предпосевная обработка": 8, "Посев": 6, "Уход за посевами": 5,
           "Уборка и сопутствующие": 22, "Транспортные работы": 11, "Внесение удобрений": 10}
    rows = []
    for op in ops:
        rows.append({"операция": op.name, "л/га из 90": lha.get(op.name, np.nan), "работа_на_валу_МВтч": op.kwh_shaft / 1e3,
                     "окно_месяцы": ",".join(mon[m - 1] for m in op.months), "электротяга_допустима": op.el_ok,
                     "газовая_тяга_допустима": op.gas_ok, "внутренняя": op.internal})
    pd.DataFrame(rows).round(3).to_csv(f"{out}/v7_appendix_operations.csv", index=False, encoding="utf-8-sig")
    rg = pd.DataFrame([dict(параметр=LABELS[k], ключ=k, min=v[0], мода=v[1], max=v[2]) for k, v in {**RANGES, **RANGES_THRESHOLD}.items()])
    rg.round(4).to_csv(f"{out}/v7_appendix_ranges.csv", index=False, encoding="utf-8-sig")
    rc = pd.DataFrame([dict(ключ=k, min=v[0], мода=v[1], max=v[2]) for k, v in RANGES_CAL.items()])
    rc.round(4).to_csv(f"{out}/v7_appendix_ranges_cal.csv", index=False, encoding="utf-8-sig")
    print("  записаны v7_appendix_operations.csv, v7_appendix_ranges.csv, v7_appendix_ranges_cal.csv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["all", "sensitivity", "calendar", "check", "selftest", "v3", "v4", "v7"])
    ap.add_argument("--out", default="results")
    ap.add_argument("--n-base", type=int, default=2048, help="база Соболя (степень 2)")
    ap.add_argument("--mc", type=int, default=4096)
    ap.add_argument("--s-el", type=float, default=0.30)
    ap.add_argument("--s-gas", type=float, default=0.40)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    plt.rcParams["font.family"] = "DejaVu Sans"
    if a.mode == "selftest":
        selftest()
    if a.mode in ("check", "all"):
        print("Контрольный пересчёт по статье:", {k: round(v, 4) for k, v in legacy_article(a.s_el, a.s_gas).items()})
    if a.mode in ("sensitivity", "all"):
        run_sensitivity(a.out, a.n_base, a.mc, a.s_el, a.s_gas, a.seed)
    if a.mode in ("calendar", "all"):
        run_calendar(a.out)
    if a.mode in ("v3", "all"):
        run_v3(a.out)
    if a.mode in ("v4", "all"):
        run_v4(a.out)
    if a.mode in ("v7", "all"):
        run_v7(a.out)


if __name__ == "__main__":
    main()
