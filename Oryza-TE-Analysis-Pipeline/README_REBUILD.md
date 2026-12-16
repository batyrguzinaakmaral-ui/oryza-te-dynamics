# Полный пересчёт с актуальных данных HPC и построение рисунков

Идея: HPC пересчитывает ВСЁ в НОВУЮ папку `rebuild_<дата>` (ничего старого не трогает и не удаляет), собирает один маленький архив таблиц; на ноутбуке из архива строятся база и все рисунки.

## A. На HPC (около 1–3 часов, в основном step5/6)
1. Войти, перейти в оболочку: в gatekeeper набрать `shell` (появится приглашение с (puma)).
2. Скопировать в одну папку скрипты шагов и новые файлы. Скрипты step5–step16 уже лежат в `Oryza-TE-Analysis-Pipeline/scripts` или рядом с данными. Добавить туда файлы из `hpc/`:
   `step18_te_distribution.py`, `step18_gene_vicinity.py`, `run_all_hpc.sh`.
3. Проверить, что делается (ничего не запускает):
   `cd /xdisk/dcopetti/mdalam/rte`
   `DRY=1 bash /путь/к/run_all_hpc.sh`
   В блоке preflight должно быть: EDTA GFF3 ncomms2024 = 9, orthologs = 8, BUSCO в cm/ > 0. Если нули — отправь мне вывод целиком.
4. Самотест step18 (быстро):
   `python3 step18_te_distribution.py --selftest`
   `python3 step18_gene_vicinity.py --selftest`
5. Запуск:
   `nohup bash /путь/к/run_all_hpc.sh > run_all.out 2>&1 &`
   Смотреть: `tail -f run_all.out`. Один упавший шаг не останавливает остальные; в конце SUMMARY: OK / FAILED / SKIPPED.
6. Скачать ОДИН файл: `dual_students_te_oryza_nku/data/rebuild_<дата>/results_bundle_<дата>.tar.gz` (только таблицы, RiTE-данных там нет).

Если какой-то шаг упал: пришли мне `rebuild_<дата>/logs/<имя шага>.log`.
Шаги 1–4 (инвентаризация, ортологи BUSCO, genome_seq_lengths.tsv) здесь НЕ пересчитываются: берётся готовая `te_atlas_step4_nc`. Это нужно проверить отдельно (см. preflight).

## B. На ноутбуке (1–2 минуты)
1. Нужен Python 3 с numpy, pandas, scipy, matplotlib: `pip install numpy pandas scipy matplotlib`
2. Все файлы из `laptop/` в одну папку. Запуск:
   `python3 make_all_figures.py results_bundle_<дата>.tar.gz figures_out`
3. Результат: `figures_out/figures/` — F1, F2, F3, F4, F5, F6, F7, F8 (по виду), F9, F11 (PNG + PDF), таблицы значений `*_values.tsv`, `power_breakpoints_nc.tsv`; `figures_out/build_log.tsv` — что построилось; база `figures_out/_results/atlas_snapshot.sqlite` — та же, что для проекта Sofia.

## Что именно строится
F1 разность надсемейств D−C и B−C · F2 кластерная карта 12×15 · F3 состав субгеномов с p · F4 и F4b обмены по хромосомам (две шкалы) · F5 forest plot + мощность · F6 записи против событий · F7 размер против TE · F8 плотность вдоль хромосом (9 файлов) · F9 синтения chr1 · F11 кластеры/автокорреляция.
Не строится (нужны решения): рисунки по «intact» (определение не выбрано), step18 q4/q5.

## Проверено / не проверено
Проверено на данных снимка 26 ноября: `make_all_figures.py` целиком (12/12 шагов), `step18_te_distribution.py` (самотест + реальные таблицы), `step18_gene_vicinity.py` (самотест на синтетике), `run_all_hpc.sh` (синтаксис и DRY-режим).
НЕ проверено на HPC: реальный запуск `run_all_hpc.sh`, формат имён типов в GFF3 для q3 (скрипт печатает доли генома, сверь их с genome_te_totals.tsv).
