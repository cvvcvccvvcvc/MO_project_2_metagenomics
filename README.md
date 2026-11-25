# Лариоцидиноподобные кластеры в метагеномах Microflora Danica

Мы проверяем, в каких почвенных пробах находятся четыре кандидатных биосинтетических кластера (BGC). Для коротких чтений считаем картирование и покрытие. Для длинночтенных сборок проверяем, восстановился ли локус на одном контиге. [Дизайн и ограничения](docs/research.md).

## Воспроизвести анализ атласа

Из корня клонированного репозитория создайте окружение с указанными версиями инструментов.

```bash
micromamba create --strict-channel-priority -f environment.yml
micromamba run -n mo-metagenomics python scripts/run.py --help
```

| Этапы | Входы и где их взять | Результат |
|---|---|---|
| 1–3. Отбор MAG и проб | Снимок каталога в `data/00_project1_snapshot/` и решения в `decisions/` входят в Git. Скрипты сами получают недостающие источники из [реестра](config/sources.tsv) по закреплённым URL и проверяют SHA-256. | `data/01_candidates/`–`data/03_cohort_selection/`, включая 353 полевые пробы |
| 4–6. Картирование коротких чтений | Эталоны, координаты генов и [манифест FASTQ](data/04_bgc_profiling/fastq_manifest.tsv) входят в Git. Этап 4 проверяет снимок. Этап 5 сам скачивает пары FASTQ из ENA, проверяет размер и MD5 и освобождает место по мере обработки. Полный объём загрузки 771 ГБ. | `results/bgc_profiling/` |
| 7. Нуклеотидный поиск в сборках | Те же эталоны и [15 записей ENA](data/07_contig_search/ena_assemblies.tsv) входят в Git. Скрипт связывает записи с полевыми пробами и скачивает исходные FASTA из ENA по одной, проверяя размер и MD5. Полный объём загрузки 12,13 ГБ. | `results/contig_search/` |
| 8. HMM-поиск по сборкам | Те же FASTA и [снимок моделей и прекурсоров](data/08_hmm_search/manifest.json) из проекта 1. Скрипт проверяет контрольные суммы и при необходимости скачивает сборки из ENA. | `results/hmm_search/` |
| 9. Сравнение сообществ | Завершённые результаты картирования и опубликованные счётчики родов, которые скрипт читает из закреплённого архива атласа. | `results/community_comparison/` |

Для полного запуска используйте:

```bash
micromamba run -n mo-metagenomics python scripts/run.py --through 9 \
  --scratch-budget-gib 48 --min-free-gib 15
```

Обычный `python scripts/run.py` выполняет этапы 1–3. Чтобы запустить только картирование и отчёт, укажите `--from-stage 5 --through 6`. Поиск в сборках можно запускать независимо:

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 7
```

Добавьте `--sample MFD04434` для проверки одной сборки. Сводка неполного запуска будет в `results/contig_search/partial/`. Повтор той же команды продолжает работу по кешу в `.local/`. Для большого запуска используйте параметры `--work-dir` и `--output-dir`. На Slurm выполните команды из [инструкции запуска](docs/workflow.md#поиск-в-сборках-на-slurm).

Для каждого анализа `measurements.tsv` содержит результаты по парам «проба × эталон», `matrix.tsv` — сводную таблицу, `summary.tsv` — данные для рисунка, `methods.json` — версии, параметры и сведения о входах. Рисунки лежат рядом с таблицами.

При картировании и построении итогового отчёта применяются [технические исключения](decisions/04_profiling_exclusions.tsv). Знаменатель каждой среды учитывает обработанные пробы.

Чтобы выполнить только поиск HMM по 15 сборкам, используйте:

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 8 --jobs 4
```

Опциональный параметр `--nucleotide-measurements` принимает `measurements.tsv` из этапа 7 для сравнения по координатам. Сводки этапа 8 — `cyclases.tsv`, `samples.tsv`, `habitats.tsv` и `methods.json`. [Запуск HMM на Slurm](docs/workflow.md#hmm-поиск-по-сборкам).

Финальное сравнение сообществ можно воспроизвести по сохранённому картированию без FASTQ:

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 9
```

Результаты — `comparison.tsv`, `salt_pairs.tsv` и `community_pcoa.pdf`. [Методы и форматы](docs/workflow.md#сравнение-сообществ).

## Поиск в своих сборках

Подготовьте по одному FASTA с контигами на пробу. Поддерживаются обычные и gzip-сжатые файлы с уникальными ID контигов внутри файла. Создайте TSV с четырьмя колонками. Относительные пути отсчитываются от самого TSV.

```tsv
field_sample	habitat	assembly	path
sample01	Meadow	local01	fasta/sample01.fna.gz
sample02	Meadow	local02	fasta/sample02.fna
```

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 7 \
  --assemblies /path/to/assemblies.tsv --work-dir .local/custom --output-dir .local/custom-results
```

Команда проверит четыре эталона атласа в ваших сборках. С тем же манифестом можно указать `--from-stage 8` для поиска HMM. Для собственных эталонов добавьте `--references /path/to/references`. В этом каталоге нужны:

- `references.fna` с уникальными ID нуклеотидных последовательностей BGC. Первое слово в заголовке — ID без символа `|`.
- `reference_genes.tsv` с колонками `reference`, `role`, `start`, `end`. Координаты относительно последовательности BGC, с нуля и без включения конца. Для каждого эталона укажите роли `A` и `C` и остальные гены, входящие в проверяемую архитектуру. Каждой роли соответствует одна строка на эталон.
- По желанию `reference_sources.tsv` с колонками `reference`, `field_sample`, `habitat` для отметки исходной находки.

[Форматы и воспроизводимость по этапам](docs/workflow.md) · [Ограничения интерпретации](docs/research.md)
