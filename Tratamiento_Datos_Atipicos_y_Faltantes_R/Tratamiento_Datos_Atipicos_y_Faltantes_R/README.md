# Tratamiento de datos atípicos y faltantes en R

Práctica de Ciencia de Datos — Universidad Indoamérica. Estudiante: Leyna Pérez.

## Contenido
- [Informe final (PDF)](docs/informe.pdf) y [fuente LaTeX](docs/informe.tex).
- `docs/evidencias/`: ocho capturas de ejecución en RStudio.
- `docs/figuras/`: nueve gráficos de R.
- `practica.R`: ejercicios dirigidos, trabajo autónomo y reto complementario.
- `datos/sensores.csv`: dataset sintético original de 100 000 registros (no son mediciones reales).
- `resultados/`: tablas estadísticas principales y versiones del entorno de ejecución.

## Ejecución
Abrir `practica.R` en RStudio y establecer el directorio de trabajo en la raíz del repositorio. Ejecutar `source("practica.R")` o `Rscript practica.R`. El script instala los paquetes faltantes (requiere conexión a CRAN) y genera resultados y gráficos en la raíz. El CSV incluido permite reproducir el caso ambiental original. Las figuras y capturas dentro de `docs/` conservan la evidencia de la ejecución entregada.

## Informe
Para recompilar, entrar a `docs/` y ejecutar `pdflatex informe.tex` dos veces. Los gráficos y el fragmento de resultados incluidos allí corresponden a la ejecución original.
