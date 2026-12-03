# Задание: обновить графики проекта Oryza TE с 6 видов на 9

Скопируй весь этот текст в свой чат с Claude (или читай сама). Все пути и команды ниже проверены, вопросы Daniil задавать не нужно. Если что-то не сходится, смотри раздел «Если что-то пошло не так».

## 0. Контекст (коротко)
Проект: аннотация транспозонов (TE) у видов CC-клады рода *Oryza*. Нужны 9 видов: 3 CC (officinalis, rhizomatis, eichingeri), 3 BBCC (minuta, malampuzhaensis, тетраплоидная punctata) и 3 CCDD (alta, latifolia, grandiglumis). Все графики сейчас построены на 6 видах: officinalis, minuta, malampuzhaensis, alta, latifolia, grandiglumis. Три добавленных генома (подтверждено на HPC): `ncomms2024_Oryza_rhizomatis_CC`, `ncomms2024_Oryza_eichingeri_CC`, `ncomms2024_Oryza_punctata_BBCC`. Их имена начинаются с `ncomms2024_`, а не с `GCA_`.

Твоя задача: пересчитать таблицы и перерисовать графики на 9 видах. Дерево и подгеномные анализы (step8–step12, plot9) НЕ трогай, это отдельная задача.

## 1. Где что лежит
- HPC UArizona: вход через `gatekeeper`, команда `shell`, затем:
  ```
  cd /xdisk/dcopetti/mdalam/rte
  D=dual_students_te_oryza_nku/data
  ```
- Скрипты и результаты: `$D` (`dual_students_te_oryza_nku/data`).
- Данные: `edta/<genome>/<genome>.fa.mod.EDTA.TEanno.gff3` (аннотация TE), `edta/testats/genome_annot.tsv` и `per_genome_class.tsv` (готовые агрегаты), `cm/*.poales_odb12.tsv.gz` (таблицы BUSCO), `gfai/` и `gfa/` (длины хромосом).
- Имя генома везде вида `GCA_<номер>_Oryza_<вид>_<тип>`, например `GCA_048166525.1_Oryza_minuta_BBCC`.
- GitHub: `mainoryza-te-dynamics / Oryza-TE-Analysis-Pipeline / daniil-11-ger` (папки `R`, `results`, `scripts`). Копии с `(1)`, `(2)` в названии дубликаты. Бери версии из `$D` на HPC или переименуй без скобок.

## 2. Правила и ограничения сервера
- Нет pip, conda, module, pandas, matplotlib. Скрипты чистый Python 3 (stdlib).
- Редактировать файлы: `nano` или вставка через `cat > файл <<'EOF'`. После правки всегда `python3 -m py_compile файл.py`.
- Вставляй команды по одной строке (при вставке нескольких они склеиваются).
- R-скрипты запускай на своём компьютере в RStudio, не на HPC. Файлы с HPC скачай через Open OnDemand (как раньше).
- Не перезаписывай старые результаты: новые папки с суффиксом `_9sp`.
- Старая копия `step6` лежит в `rte/`: не используй её (тебе она и не нужна).

## 3. Шаг за шагом

### 3.1. Проверить, что файлы новых геномов на месте
```
ls edta/ncomms2024_Oryza_rhizomatis_CC/*.TEanno.gff3
ls edta/ncomms2024_Oryza_eichingeri_CC/*.TEanno.gff3
ls edta/ncomms2024_Oryza_punctata_BBCC/*.TEanno.gff3
ls cm/ncomms2024_Oryza_rhizomatis_CC.poales_odb12.tsv.gz cm/ncomms2024_Oryza_eichingeri_CC.poales_odb12.tsv.gz cm/ncomms2024_Oryza_punctata_BBCC.poales_odb12.tsv.gz
```
Если какого-то файла нет, EDTA для этого генома ещё не закончился: напиши Michael (он запускал EDTA).

ВАЖНО:
- В `edta/` лежат ещё папки `ncomms2024_Oryza_<вид>` для ДРУГИХ видов, в том числе для шести старых (minuta, alta и т.д.). Для шести старых видов продолжай использовать прежние `GCA_...` геномы, ничего не заменяй.
- Не добавляй в списки диплоидную punctata BB (`GCA_000573905.2_Oryza_punctata_BB`). Это якорь для другого анализа. Тетраплоидная punctata это отдельный геном `ncomms2024_Oryza_punctata_BBCC`.
- Команда `ls edta/*/*.TEanno.gff3 | wc -l` даёт около 200: это весь набор видов *Oryza* на сервере, а не 9. Не используй её как проверку.

### 3.2. Добавить геномы в списки внутри скриптов
Нужно править три файла (копируй старый, правь копию в `$D`):

1. `step2_cc_clade_te_composition.py` и `step3_full_genome_te_composition.py`: словарь `CC_CLADE_GENOMES`. Добавь три строки:
   ```
   "ncomms2024_Oryza_rhizomatis_CC":   ("CC",   "Oryza_rhizomatis"),
   "ncomms2024_Oryza_eichingeri_CC":   ("CC",   "Oryza_eichingeri"),
   "ncomms2024_Oryza_punctata_BBCC":   ("BBCC", "Oryza_punctata"),
   ```
2. `step4_busco_orthologs.py`: список `QUERIES`. Добавь туда те же три имени генома (в кавычках, через запятую).

### 3.3. Пересчитать таблицы (из `/xdisk/dcopetti/mdalam/rte`)
```
python3 step2_cc_clade_te_composition.py --base /xdisk/dcopetti/mdalam/rte --outdir $D/te_atlas_step2_9sp
python3 step3_full_genome_te_composition.py --edta-dir edta --genome-annot edta/testats/genome_annot.tsv --outdir $D/te_atlas_step3_9sp
python3 step4_busco_orthologs.py --outdir $D/te_atlas_step4_9sp
python3 step11_te_density_tracks.py --lens $D/te_atlas_step4_9sp/genome_seq_lengths.tsv --edta-dir edta --outdir $D/te_atlas_step11_9sp
```
Если какая-то команда выходит с ошибкой, скопируй последние 20 строк вывода и разберись по разделу 5. Каждый скрипт печатает «найдено N / 9 геномов»: должно быть 9.

### 3.4. Скачать на свой компьютер
Создай папку, например `D:\oryza_9sp\`, и положи туда:
- из `te_atlas_step2_9sp`: `cc_clade_genome_annot.tsv`, `cc_clade_per_genome_class.tsv`, `cc_clade_class_wide_pct.tsv`;
- из `te_atlas_step3_9sp`: `full_genome_class_wide_pct.tsv`;
- из `te_atlas_step4_9sp`: все `busco_orthologs_*_vs_officinalis.tsv` и `genome_seq_lengths.tsv`;
- из `te_atlas_step11_9sp`: `te_density_windows.tsv`, `genome_te_totals.tsv`;
- из старых папок (без изменений, нужны только для штрихов субгеномов): `te_atlas_step9/subgenome_segments.tsv` и `te_atlas_step10/breakpoints_subgenome.tsv`.

Важно: для plot8 скрипт ищет файлы по имени и берёт ПЕРВЫЙ найденный. В папке `D:\oryza_9sp\` не должно быть старых копий `te_density_windows.tsv` или `genome_te_totals.tsv`.

### 3.5. Перерисовать в RStudio
Для plot1–plot6 сделай `setwd("D:/oryza_9sp")` (они читают файлы из рабочей папки). В plot7 и plot8 первой строкой настроено `data_dir` / `data_root`: поставь `D:/oryza_9sp`.

| Скрипт | Что рисует | Входные файлы |
| --- | --- | --- |
| `plot1_cc_clade_heatmap.R` | тепловая карта состава intact TE | cc_clade_per_genome_class.tsv |
| `plot2_te_burden_vs_ploidy.R` | TE vs плоидность | cc_clade_genome_annot.tsv |
| `plot3_cc_clade_vs_genus_enrichment.R` | обогащение классов TE | cc_clade_per_genome_class.tsv, cc_clade_class_wide_pct.tsv |
| `plot4_te_length_distributions.R` | длины TE | cc_clade_per_genome_class.tsv |
| `plot5_intact_vs_full_genome_gap.R` | разрыв intact и всего генома (запусти ДО plot6) | cc_clade_class_wide_pct.tsv, full_genome_class_wide_pct.tsv |
| `plot6_pct_still_intact_ranked.R` | рейтинг «% ещё intact» | результат plot5 |
| `plot7_busco_synteny_dotplot.R` | дот-плоты синтении | busco_orthologs_*.tsv, genome_seq_lengths.tsv |
| `plot8_karyotype_and_totals.R` | общий % TE и кариотипы | te_density_windows.tsv, genome_te_totals.tsv, subgenome_segments.tsv, breakpoints_subgenome.tsv |

Если R пишет про отсутствующий пакет: `install.packages("tidyverse")`.

## 4. Правила оформления
- Цвета субгеномов везде: B красный `#C44E52`, C синий `#4C72B0`, D зелёный `#55A868`.
- Порядок видов на всех графиках: CC (officinalis, rhizomatis, eichingeri), BBCC (minuta, malampuzhaensis, punctata), CCDD (alta, latifolia, grandiglumis).
- PNG, 300 dpi, имена с суффиксом `_9sp`, всё в папке `figures_9sp`.
- Для новых видов штрихов субгеномов на кариотипах пока не будет (они считаются в отдельной задаче). Это нормально, напиши это в README.

## 5. Если что-то пошло не так (решай сама, не спрашивай)
- «найдено 6 / 9»: имя генома в словаре не совпадает с именем папки в `edta/`. Скопируй имя из `ls edta/` точно.
- `genome_seq_lengths.tsv` без новых геномов: проверь, что в `QUERIES` step4 добавлены полные имена и что `gfai/<genome>.fa.gz.fai` или `gfa/<genome>.fa.fai` существует.
- R не находит файл: проверь `setwd(...)` и что имя файла совпадает; plot8 ищет по всему `data_root`.
- Скрипт долго работает или процесс убит на login-узле: отправь как batch-задание (`sbatch`), в `#SBATCH --account=` укажи группу из команды `va`.
- Цифры у старых 6 видов изменились: этого быть не должно. Сравни с папками `te_atlas_step2/3/11` (старые версии) и найди причину; не публикуй графики, пока не совпало.

## 6. Что сдать
1. Новые PNG (`*_9sp.png`) со всеми 9 видами на каждом графике.
2. Исправленные скрипты (step2, step3, step4) в GitHub: положи в отдельную папку `scripts_9sp`, не перезаписывая старые.
3. `README_9sp.md`: какие команды запускала, какие имена геномов добавила, что изменилось по сравнению с 6 видами (например, диапазон % TE) и какие графики остались без новых видов и почему.

## 7. Проверка перед сдачей
- [ ] На каждом графике 9 видов и подписи типа генома.
- [ ] Числа для старых 6 видов совпадают со старыми таблицами.
- [ ] Цвета и порядок видов одинаковые на всех графиках.
- [ ] Нет пустых мест или `NA` для новых видов (если есть, объясни в README).
