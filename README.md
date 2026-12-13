# Simulación Monte Carlo de un detector NaI(Tl) para \(^{137}\)Cs

Este proyecto reproduce el espectro de un cristal de ioduro de sodio activado con talio (NaI(Tl)), de 3 pulgadas × 3 pulgadas, irradiado por fotones de 662 keV de una fuente de \(^{137}\)Cs.

El programa principal es [`simulacion_NaI_previa2.py`](simulacion_NaI_previa2.py). Genera:

- tablas de coeficientes y probabilidades;
- un histograma ideal sin ensanchamiento;
- un espectro con resolución detectora;
- una comparación con el espectro experimental;
- figuras PNG y un archivo NumPy con los histogramas.

## 1. Elección del modelo

Se implementó el **Modelo A**, que representa el trayecto de un fotón con las siguientes etapas:

1. decidir si el fotón interactúa una vez;
2. decidir si la interacción es fotoeléctrica o Compton;
3. asignar 662 keV en el caso fotoeléctrico;
4. muestrear la distribución continua de energía del electrón Compton;
5. aplicar el ensanchamiento gaussiano de la resolución del detector.

El coeficiente lineal total es:

\[
\mu=\mu_f+\mu_C
\]

La probabilidad de al menos una interacción en el cristal de espesor \(t\) es:

\[
P_{\mathrm{int}}=1-\exp(-\mu t)
\]

Condicionando sobre una interacción, las probabilidades de los procesos son:

\[
P_f=\frac{\mu_f}{\mu},\qquad P_C=\frac{\mu_C}{\mu}
\]

El Modelo A fue seleccionado porque mantiene probabilidades físicas normalizadas y no produce valores negativos para los coeficientes empleados. La ejecución reproducible obtuvo:

| Resultado | Valor |
|---|---:|
| \(\mu_f/\rho\) | 0.008623 cm²/g |
| \(\mu_C/\rho\) | 0.065315 cm²/g |
| Probabilidad de interacción | 0.8735 |
| Probabilidad de atravesar el cristal | 0.1265 |
| Eventos fotoeléctricos | 101671 |
| Eventos Compton | 772166 |
| \(\chi^2/\nu\) punto 5 | 0.96 |

El \(\chi^2/\nu\) cercano a 1 indica acuerdo entre el histograma Compton ideal generado por la simulación y la distribución teórica de la ecuación (7), dentro del muestreo del modelo.

> El Modelo B no se implementó porque no se dispone en este repositorio de una definición completa y verificable de sus fórmulas. Una expresión previa usada para el Modelo B producía probabilidades negativas y fue retirada. No se debe sustituir una expresión por otra sin comprobar su ecuación original del examen.

## 2. Requisitos

- Python 3.10 o superior.
- NumPy.
- Matplotlib.

El entorno usado para validar el programa fue Python 3.14 con NumPy 2.5.5 y Matplotlib 3.11.2.

Desde la raíz del repositorio se puede instalar:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install numpy matplotlib
```

En Windows PowerShell:

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install numpy matplotlib
```

## 3. Archivos necesarios

| Archivo | Uso |
|---|---|
| `simulacion_NaI_previa2.py` | Programa principal |
| `NaI_137Cs_600s.dat` | Espectro experimental de fuente |
| `NaI_Fondo_600s.dat` | Espectro experimental de fondo |
| `README.md` | Manual y explicación |
| `salida_previa2/` | Figuras y resultados generados |

Los datos experimentales deben tener dos columnas por línea:

```text
canal cuentas
```

El programa exige que fuente y fondo tengan exactamente los mismos canales. Las cuentas deben ser mayores o iguales a cero.

## 4. Ejecución

Ejemplo completo desde Linux/macOS:

```bash
python simulacion_NaI_previa2.py \
  --n 1000000 \
  --semilla 2026 \
  --datos . \
  --salida salida_previa2
```

Ejemplo mínimo, usando todos los valores predeterminados:

```bash
python simulacion_NaI_previa2.py
```

Ejemplo sin generar figuras:

```bash
python simulacion_NaI_previa2.py --n 250000 --sin-graficas
```

Ejemplo con coeficientes suministrados manualmente:

```bash
python simulacion_NaI_previa2.py \
  --mu-foto 0.008623 \
  --mu-compton 0.065315
```

## 5. Manual de opciones

| Opción | Predeterminado | Descripción |
|---|---:|---|
| `--n N` | 1000000 | Número de fotones primarios. Debe ser un entero mayor que cero. |
| `--semilla S` | 2026 | Semilla del generador aleatorio. Cambiarla modifica la realización Monte Carlo. |
| `--datos DIR` | `.` | Carpeta que contiene los dos archivos experimentales. |
| `--salida DIR` | `salida_previa2` | Carpeta donde se escriben tablas, histogramas y figuras. |
| `--mu-foto X` | Valor XCOM definido en el programa | Coeficiente másico fotoeléctrico en cm²/g. |
| `--mu-compton X` | Valor XCOM definido en el programa | Coeficiente másico Compton en cm²/g. |
| `--sin-graficas` | desactivado | Omite PNG y conserva tablas e histograma NPZ. |

Para ver la ayuda integrada:

```bash
python simulacion_NaI_previa2.py --help
```

## 6. Parámetros físicos configurables

La sección “CONFIGURACIÓN” permite revisar o modificar:

- `E_GAMMA = 662.0 keV`;
- `T_CM = 3.0 * 2.54 cm`;
- `RHO_NAI = 3.67 g/cm³`;
- coeficientes másicos XCOM;
- resolución: `FWHM(E) = c0 + c1 sqrt(E)`;
- calibración experimental: `E = a0 + a1*c`;
- número de canales ideal y experimental;
- ventana Compton usada para la normalización.

La resolución efectiva implementada es:

\[
\sigma(E)=\frac{\mathrm{FWHM}(E)}{2.35}
\]

Los valores simulados se transforman posteriormente mediante:

\[
E_{\mathrm{sim}}=E_{\mathrm{calibrada}}+\sigma\mathcal{N}(0,1)
\]

Las energías negativas se eliminan del histograma.

## 7. Flujo interno del programa

1. `main()` interpreta las opciones.
2. `coeficientes()` calcula los coeficientes lineales y valida que sean positivos y finitos.
3. `mu_rho_total_nist()` calcula el coeficiente total a 662 keV por aditividad e interpolación.
4. `simular()` decide interacción, proceso y energía depositada.
5. `construir_cdf_compton()` integra numéricamente la distribución Compton.
6. `aplicar_fwhm()` aplica la resolución gaussiana.
7. `histograma()` convierte energía o canal a cuentas por canal.
8. `cargar_experimental()` resta fuente menos fondo.
9. `main()` crea las tablas, el \(\chi^2/\nu\), las normalizaciones y las figuras.

### Procedimiento Monte Carlo

Dentro de `simular()`:

- el primer número aleatorio decide si ocurre una interacción;
- el segundo decide fotoeléctrico o Compton;
- los eventos fotoeléctricos reciben 662 keV;
- los eventos Compton reciben una energía muestreada con la CDF de la ecuación (7);
- `aplicar_fwhm()` ensancha las energías simuladas.

La energía del borde Compton implementada es:

\[
E_C=\frac{2E_\gamma^2}{m_ec^2+2E_\gamma}
\]

Para 662 keV, el valor calculado es 477.65 keV.

## 8. Trazabilidad entre enunciado, código y salida

| Punto | Implementación en el código | Evidencia generada |
|---|---|---|
| Tablas 1 y 2 | [`mu_rho_total_nist()`](simulacion_NaI_previa2.py#L110), [`coeficientes()`](simulacion_NaI_previa2.py#L138) y [`main()`](simulacion_NaI_previa2.py#L280) | `tablas_previa2.txt` |
| Modelo A: pasos I a III | [`simular()`](simulacion_NaI_previa2.py#L198) | contadores impresos de N, interacción, fotoeléctrico y Compton |
| Energía Compton, punto 5 | [`borde_compton()`](simulacion_NaI_previa2.py#L163), [`dsigma_dEe()`](simulacion_NaI_previa2.py#L167), [`construir_cdf_compton()`](simulacion_NaI_previa2.py#L181) | histograma ideal y comparación teórica |
| \(\chi^2/\nu\) | bloque “Punto 5” de [`main()`](simulacion_NaI_previa2.py#L340) | línea de `Punto 5` en `tablas_previa2.txt` |
| FWHM, punto 6 | [`fwhm_keV()`](simulacion_NaI_previa2.py#L216) y [`aplicar_fwhm()`](simulacion_NaI_previa2.py#L220) | `fig_punto6_keV.png` |
| Conversión canal–keV | `CAL_NAI` e [`histograma()`](simulacion_NaI_previa2.py#L228) | `fig_punto7_canales.png` |
| Fuente menos fondo | [`leer_espectro()`](simulacion_NaI_previa2.py#L238) y [`cargar_experimental()`](simulacion_NaI_previa2.py#L250) | línea de punto 7a y espectro experimental restado |
| Normalización del punto 7a | ventana 100–400 keV en [`main()`](simulacion_NaI_previa2.py#L280) | factor de normalización en la tabla |
| Posición del fotopico | ventana cercana a 662 keV en [`main()`](simulacion_NaI_previa2.py#L280) | canales experimental y simulados |

## 9. Archivos de salida

Después de una ejecución exitosa, `salida_previa2/` contiene:

| Archivo | Contenido |
|---|---|
| `tablas_previa2.txt` | Tablas, probabilidades, conteos, \(\chi^2/\nu\) y fotopicos |
| `espectros_simulados.npz` | Claves `ideal`, `fwhm_1keV` y `fwhm_calexp` |
| `fig_punto5_compton.png` | Simulación ideal frente a ecuación (7) |
| `fig_punto6_keV.png` | Experimental y simulación con FWHM en keV |
| `fig_punto7_canales.png` | Comparación en canales, normalizada al fondo Compton |

Para inspeccionar los histogramas de NumPy desde Python:

```python
import numpy as np

datos = np.load("salida_previa2/espectros_simulados.npz")
print(datos.files)
print(datos["ideal"].shape)
print(datos["fwhm_1keV"].shape)
print(datos["fwhm_calexp"].shape)
```

## 10. Validación reproducible

Comando utilizado para validar el programa completo:

```bash
python simulacion_NaI_previa2.py \
  --n 1000000 \
  --semilla 2026 \
  --datos . \
  --salida salida_previa2
```

Resultado principal obtenido:

- fotones: 1,000,000;
- interactuaron: 873,837;
- atravesaron sin interacción: 126,163;
- fotoeléctricos: 101,671;
- Compton: 772,166;
- \(\chi^2/\nu\) en el punto 5: 0.96;
- fotopico experimental: canal 228;
- fotopico simulado: canal 226;
- fotopico calibrado esperado: canal 225.1.

Una ejecución con otra semilla conserva las mismas relaciones físicas dentro de las fluctuaciones estadísticas, pero cambia ligeramente los histogramas.

## 11. Diagnóstico de errores

### No aparecen los puntos 6 y 7

La carpeta indicada con `--datos` debe contener ambos archivos:

- `NaI_137Cs_600s.dat`
- `NaI_Fondo_600s.dat`

Si no existen, el programa informa que omitirá esas comparaciones.

### Fuente y fondo tienen canales distintos

La carga experimental exige canales idénticos. Verifique que ambos archivos tengan el mismo número de filas y las mismas posiciones de canal.

### Aparece una cuenta negativa

El lector rechaza valores negativos en los datos fuente o fondo.

### Error al generar puntos 6 o 7

Compruebe que los máximos de normalización sean positivos y que existan datos dentro de las ventanas configuradas.

### NumPy o Matplotlib no están instalados

Instale las dependencias dentro del entorno activo:

```bash
python -m pip install numpy matplotlib
```

## 12. Interpretación

El programa demuestra la selección del Modelo A y produce la comparación solicitada. Para reproducir el informe:

1. ejecutar el programa con 1 millón de fotones;
2. revisar `tablas_previa2.txt`;
3. verificar el \(\chi^2/\nu\) del punto 5;
4. revisar `fig_punto5_compton.png`;
5. revisar `fig_punto6_keV.png`;
6. revisar `fig_punto7_canales.png`;
7. comparar el canal del fotopico experimental con el canal simulado.
