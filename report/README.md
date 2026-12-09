# Отчёт по ВПВ «Диск Эйлера»

`report.pdf` — готовый отчёт, `report.tex` — его исходник в формате лабораторного практикума: теория, методика, численное моделирование,
пустые таблицы для экспериментальных серий A–E и обработки.

## Сборка PDF

- **Overleaf:** загрузить папку `report/` целиком (с `figures/` и `data/`), компилятор — pdfLaTeX.
- **Локально (MiKTeX / TeX Live):** из папки `report/` выполнить дважды
  ```
  pdflatex report.tex
  pdflatex report.tex
  ```
  (второй проход нужен для ссылок на формулы).

## Данные для графиков

`data/disk30.dat`, `data/cut30.dat` — результаты интегрирования уравнений качения
(`sim/rolling_body.mjs`). Пересчитать: `node report/data/make_data.mjs` (Node ≥ 18).
Проверка модели: `node --test sim/rolling_body.test.mjs`.

`figures/model-*.png` — кадры из интерактивной модели (сайт «Диск Эйлера»).
