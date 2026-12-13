# Simulación NaI(Tl): guía rápida

## ¿Qué hace el programa?

El programa [`simulacion_NaI_previa2.py`](simulacion_NaI_previa2.py) simula fotones de 662 keV provenientes de \(^{137}\)Cs que llegan a un detector NaI(Tl) de 3 pulgadas × 3 pulgadas.

El programa:

1. decide si el fotón interactúa en el cristal;
2. decide si la interacción es fotoeléctrica o Compton;
3. asigna 662 keV al efecto fotoeléctrico;
4. muestrea la distribución de energía del electrón Compton;
5. aplica el ensanchamiento por resolución energética;
6. compara los resultados con los datos experimentales.

## Modelo seleccionado

Se implementó el **Modelo A**.

Para este modelo, la probabilidad de interacción es:

\[
P_{\mathrm{int}}=1-e^{-\mu t}
\]

Si ocurre una interacción, la probabilidad de fotoeléctrico o Compton es:

\[
P_f=\frac{\mu_f}{\mu},
\qquad
P_C=\frac{\mu_C}{\mu},
\qquad
\mu=\mu_f+\mu_C
\]

Este modelo se usa porque describe correctamente la decisión de interacción y la separación entre los dos procesos sin producir probabilidades negativas.

## Cómo ejecutar

Desde la carpeta del proyecto:

```bash
python simulacion_NaI_previa2.py
```

El programa utiliza por defecto:

- 1,000,000 fotones;
- semilla 2026;
- datos experimentales en la carpeta actual;
- resultados en `salida_previa2/`.

Para reproducir exactamente la ejecución principal:

```bash
python simulacion_NaI_previa2.py \
  --n 1000000 \
  --semilla 2026 \
  --datos . \
  --salida salida_previa2
```

Otras opciones:

| Comando o opción | Significado |
|---|---|
| `--n 500000` | Simula 500,000 fotones |
| `--semilla 100` | Cambia la realización Monte Carlo |
| `--datos carpeta` | Indica dónde están los archivos experimentales |
| `--salida carpeta` | Indica dónde guardar las figuras y tablas |
| `--sin-graficas` | Ejecuta sin crear imágenes PNG |
| `--help` | Muestra todas las opciones |

## Archivos necesarios

Los datos experimentales deben estar en la raíz del proyecto:

- [`NaI_137Cs_600s.dat`](NaI_137Cs_600s.dat): espectro de la fuente;
- [`NaI_Fondo_600s.dat`](NaI_Fondo_600s.dat): espectro del fondo.

Ambos deben tener dos columnas:

```text
canal cuentas
```

Si no se encuentran, el programa continúa, pero omite las comparaciones experimentales de los puntos 6 y 7.

## Resultados generados

Después de ejecutar el programa se crea [`salida_previa2/`](salida_previa2):

| Archivo | Contenido |
|---|---|
| [`tablas_previa2.txt`](salida_previa2/tablas_previa2.txt) | Valores numéricos, conteos y resultados |
| [`fig_punto5_compton.png`](salida_previa2/fig_punto5_compton.png) | Región Compton simulada frente a la ecuación teórica |
| [`fig_punto6_keV.png`](salida_previa2/fig_punto6_keV.png) | Comparación experimental y simulada en keV |
| [`fig_punto7_canales.png`](salida_previa2/fig_punto7_canales.png) | Comparación experimental y simulada en canales |
| [`espectros_simulados.npz`](salida_previa2/espectros_simulados.npz) | Histogramas NumPy ideales y con resolución |

## Resultado de la ejecución principal

Con 1 millón de fotones se obtuvo:

- probabilidad de interacción: 0.8735;
- probabilidad de atravesar el cristal sin interacción: 0.1265;
- fotones que interactúan: 873,837;
- eventos fotoeléctricos: 101,671;
- eventos Compton: 772,166;
- borde teórico Compton: 477.65 keV;
- \(\chi^2/\nu\) del punto 5: 0.96;
- fotopico experimental: canal 228;
- fotopico simulado: canal 226;
- canal teórico esperado por calibración: 225.1.

El valor cercano a 1 del \(\chi^2/\nu\) indica que el histograma Compton simulado concuerda con la distribución teórica de la ecuación (7) para esta realización.

## Relación con los puntos del trabajo

| Punto | Qué hace el programa | Resultado |
|---|---|---|
| Tablas 1 y 2 | Calcula coeficientes, probabilidades y longitud de atenuación | `tablas_previa2.txt` |
| Punto 5 | Compara el espectro Compton ideal con la ecuación teórica | `fig_punto5_compton.png` |
| Punto 6 | Aplica la resolución FWHM y muestra el espectro en keV | `fig_punto6_keV.png` |
| Punto 7 | Usa la calibración experimental y normaliza al fondo Compton | `fig_punto7_canales.png` |

## Requisitos

- Python 3.10 o superior;
- NumPy;
- Matplotlib.

Instalación:

```bash
python -m pip install numpy matplotlib
```

## Documentación técnica

Para consultar el manual completo, parámetros físicos, funciones internas y tabla detallada de trazabilidad, consulte [`README.md`](README.md).
