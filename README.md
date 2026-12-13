# Instrumentacion-n-clear

Repositorio de tareas de la materia Instrumentación Nuclear de la Universidad Nacional de Colombia.

## Simulación Monte Carlo del detector NaI(Tl)

Este repositorio contiene una simulación para un cristal NaI(Tl) de 3 x 3 pulgadas expuesto a fotones de 662 keV provenientes de una fuente de 137Cs.

El programa implementa:

- el proceso fotoeléctrico y el efecto Compton;
- el cálculo de la interacción fotón-cristal;
- el ensanchamiento por resolución energética;
- la comparación con espectros experimentales de fuente y fondo;
- la generación de tablas y figuras.

## Archivos principales

- `simulacion_NaI_previa2.py`: simulación Monte Carlo.
- `NaI_137Cs_600s.dat`: espectro experimental de la fuente durante 600 s.
- `NaI_Fondo_600s.dat`: espectro experimental del fondo durante 600 s.
- `salida_previa2/`: tablas, espectros y figuras generadas.

## Requisitos

- Python 3.8 o superior.
- NumPy.
- Matplotlib.

Instalación de las dependencias:

```bash
python -m pip install numpy matplotlib
```

## Ejecución

Desde la raíz del repositorio:

```bash
python simulacion_NaI_previa2.py
```

La ejecución predeterminada usa 1 millón de fotones, una semilla de 2026 y guarda los resultados en `salida_previa2/`.

### Opciones

```bash
python simulacion_NaI_previa2.py \
  --n 1000000 \
  --semilla 2026 \
  --datos . \
  --salida salida_previa2
```

- `--n`: número de fotones simulados.
- `--semilla`: semilla del generador aleatorio.
- `--datos`: carpeta donde se encuentran los archivos experimentales.
- `--salida`: carpeta de salida de los resultados.
- `--mu-foto`: coeficiente másico fotoeléctrico de XCOM, en cm2/g.
- `--mu-compton`: coeficiente másico Compton de XCOM, en cm2/g.
- `--sin-graficas`: genera únicamente las tablas y el archivo NumPy, sin figuras.

## Salidas

La carpeta `salida_previa2/` contiene:

- `tablas_previa2.txt`: resultados numéricos de las tablas y simulación.
- `espectros_simulados.npz`: histogramas de los tres espectros simulados.
- `fig_punto5_compton.png`: comparación con la distribución Compton teórica.
- `fig_punto6_keV.png`: espectros simulados y experimentales en función de la energía.
- `fig_punto7_canales.png`: espectros simulados y experimentales en canales.
