#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Simulación Monte Carlo de la interacción gamma-detector (Previa 2)
Instrumentación Nuclear - NaI(Tl) 3"x3", fotones de 662 keV (137Cs sin su rayo X)

==========================  MANUAL DE OPERACIÓN  ==========================
Requisitos: Python 3.8+, numpy, matplotlib.

Uso básico (desde la carpeta donde están los espectros experimentales):
    python simulacion_NaI_previa2.py

Archivos experimentales esperados (los mismos de la Práctica 2), en --datos:
    NaI_137Cs_600s.dat    espectro de la fuente   (2 columnas: canal, cuentas)
    NaI_Fondo_600s.dat    espectro de fondo       (mismo tiempo, 600 s)
Si no se encuentran, el programa corre igual pero omite las comparaciones de los
puntos 6 y 7 del enunciado.

Opciones:
    --n N              número de fotones (por defecto 1_000_000)
    --semilla S        semilla del generador aleatorio (por defecto 2026)
    --datos DIR        carpeta con los espectros experimentales (por defecto ".")
    --salida DIR       carpeta para las figuras y tablas (por defecto "salida_previa2")
    --mu-foto X        mu_f/rho en cm^2/g (valor de XCOM; ver NOTA más abajo)
    --mu-compton X     mu_C/rho en cm^2/g (valor de XCOM; ver NOTA más abajo)
    --sin-graficas     no genera figuras

Qué hace (Modelo A del enunciado):
    Paso I   decide si el fotón interactúa: P_int = 1 - exp(-mu t)  (mu = mu_f + mu_C)
    Paso II  si interactúa, decide el proceso: P_f = mu_f/mu, P_C = mu_C/mu
    Paso III fotoeléctrico -> cuenta en E = 662 keV
    Paso IV  Compton simple -> energía del electrón con la distribución (7), usando una
             función acumulativa discreta (canales de 1 keV, 0 ... E_C) y un número aleatorio
    Paso V   FWHM: E -> gaussiana(mu = E, sigma = FWHM(E)/2.35) con la FWHM(E) del NaI
             determinada en la Práctica 2.
    Se generan tres espectros: (a) sin FWHM, canales de 1 keV (punto 5);
    (b) con FWHM, eje en keV (punto 6); (c) con FWHM y la calibración canal-keV
    experimental (punto 7).

Salidas (en --salida): tablas_previa2.txt, fig_punto5_compton.png, fig_punto6_keV.png,
    fig_punto7_canales.png y espectros_simulados.npz.

NOTA sobre los coeficientes (Tabla 1): el coeficiente total mu/rho se calcula aquí con las
tablas de NIST (Hubbell y Seltzer, NIST SRD 126) para Na y I y la regla de aditividad.
La separación en fotoeléctrico y Compton la da la base de datos NIST XCOM
(https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html, NaI, E = 0.662 MeV).
Mientras no se entreguen esos dos valores (opciones --mu-foto y --mu-compton, o las
constantes MU_RHO_FOTO_XCOM y MU_RHO_COMPTON_XCOM más abajo), el programa usa una
ESTIMACIÓN PROVISIONAL (Compton por Klein-Nishina sobre electrones libres y fotoeléctrico
como el resto hasta el total de NIST) y lo advierte en pantalla.
===========================================================================
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# CONFIGURACIÓN (todo lo que el usuario puede querer cambiar está aquí)
# ----------------------------------------------------------------------------
E_GAMMA = 662.0            # keV, energía del fotón (enunciado)
T_CM = 3.0 * 2.54          # cm, longitud del cristal t = 3" (enunciado)
RHO_NAI = 3.67             # g/cm^3, densidad del NaI(Tl) (hojas técnicas de fabricantes,
                           #   p. ej. Berkeley Nucleonics ScintIQ: 3.67 g/cm^3)
ME_C2 = 510.999            # keV

# Valores de XCOM para NaI a 0.662 MeV (cm^2/g). None -> estimación provisional.
MU_RHO_FOTO_XCOM = 0.008623  # cm^2/g, interpolado log-log a 0.662 MeV desde XCOM
MU_RHO_COMPTON_XCOM = 0.065315  # cm^2/g, dispersión incoherente, interpolado log-log

# Canales de la simulación "ideal" (punto 5): 800 canales de 1 keV, a0 = 0, a1 = 1 keV/canal
N_CANALES_IDEAL = 800
A0_IDEAL, A1_IDEAL = 0.0, 1.0

# FWHM(E) del NaI de la Práctica 2:  FWHM(keV) = c0 + c1 sqrt(E)
FWHM_C0 = -2.9             # keV
FWHM_C1 = 2.09             # keV^(1/2)
FWHM_MIN = 2.0             # keV, piso para evitar FWHM <= 0 a energías muy bajas
                           #   (c0 < 0 hace que la fórmula sea negativa por debajo de ~2 keV)

# Calibración canal->keV experimental del NaI (a0, a1) de la Práctica 2 (ajuste de 8 puntos).
CAL_NAI = (-60.27, 3.2084)
N_CANALES_EXP = 1024

# Ventana (keV) del "fondo Compton" usada para normalizar en el punto 7a
VENTANA_COMPTON_KEV = (100.0, 400.0)

# ----------------------------------------------------------------------------
# Datos NIST (tablas de coeficientes de atenuación másicos, SRD 126)
# Hubbell, J. H. y Seltzer, S. M., Tables of X-Ray Mass Attenuation Coefficients and Mass
# Energy-Absorption Coefficients, NIST Standard Reference Database 126 (NISTIR 5632).
# https://physics.nist.gov/PhysRefData/XrayMassCoef/tab3.html
# ----------------------------------------------------------------------------
NIST = {
    #        Z/A       A (u)       mu/rho(0.6 MeV)  mu/rho(0.8 MeV)   [cm^2/g]
    "Na": dict(Z_A=0.47847, A=22.98977, mu600=7.736e-2, mu800=6.788e-2),
    "I":  dict(Z_A=0.41764, A=126.90447, mu600=8.313e-2, mu800=6.749e-2),
}
N_AVOGADRO = 6.02214076e23
R_E_CM = 2.8179403262e-13   # radio clásico del electrón (cm)


# ----------------------------------------------------------------------------
# Coeficientes de atenuación
# ----------------------------------------------------------------------------
def mu_rho_total_nist(E_keV):
    """mu/rho total (cm^2/g) del NaI: aditividad por fracciones en peso y
    interpolación log-log entre 0.6 y 0.8 MeV."""
    M = NIST["Na"]["A"] + NIST["I"]["A"]
    w = {k: NIST[k]["A"] / M for k in NIST}
    x = np.log(E_keV / 600.0) / np.log(800.0 / 600.0)
    total = 0.0
    for k in NIST:
        m6, m8 = NIST[k]["mu600"], NIST[k]["mu800"]
        total += w[k] * np.exp(np.log(m6) + x * (np.log(m8) - np.log(m6)))
    return total


def electrones_por_gramo():
    M = NIST["Na"]["A"] + NIST["I"]["A"]
    z_a = sum(NIST[k]["A"] / M * NIST[k]["Z_A"] for k in NIST)
    return N_AVOGADRO * z_a


def sigma_klein_nishina(E_keV):
    """Sección eficaz total de Klein-Nishina por electrón (cm^2)."""
    g = E_keV / ME_C2
    a = (1 + g) / g**2 * (2 * (1 + g) / (1 + 2 * g) - np.log(1 + 2 * g) / g)
    b = np.log(1 + 2 * g) / (2 * g)
    c = (1 + 3 * g) / (1 + 2 * g) ** 2
    return 2 * np.pi * R_E_CM**2 * (a + b - c)


def coeficientes(mu_foto_rho=None, mu_compton_rho=None):
    """Devuelve dict con mu/rho y mu (cm^-1) de cada proceso y un indicador de si son provisionales."""
    mu_tot_rho = mu_rho_total_nist(E_GAMMA)
    provisional = False
    if mu_compton_rho is None:
        mu_compton_rho = MU_RHO_COMPTON_XCOM
    if mu_foto_rho is None:
        mu_foto_rho = MU_RHO_FOTO_XCOM
    if mu_compton_rho is None or mu_foto_rho is None:
        provisional = True
        mu_compton_rho = sigma_klein_nishina(E_GAMMA) * electrones_por_gramo()
        mu_foto_rho = max(mu_tot_rho - mu_compton_rho, 1e-4)
    if not np.isfinite(mu_foto_rho) or not np.isfinite(mu_compton_rho):
        raise ValueError("Los coeficientes másicos deben ser números finitos.")
    if mu_foto_rho <= 0 or mu_compton_rho <= 0:
        raise ValueError("Los coeficientes másicos fotoeléctrico y Compton deben ser positivos.")
    return dict(
        mu_f_rho=mu_foto_rho, mu_C_rho=mu_compton_rho, mu_tot_rho_nist=mu_tot_rho,
        mu_f=mu_foto_rho * RHO_NAI, mu_C=mu_compton_rho * RHO_NAI, provisional=provisional,
    )


# ----------------------------------------------------------------------------
# Física: distribución de la energía del electrón Compton, ec. (7)
# ----------------------------------------------------------------------------
def borde_compton(E=E_GAMMA):
    return 2 * E**2 / (ME_C2 + 2 * E)


def dsigma_dEe(Ee, E=E_GAMMA):
    """Forma funcional (sin normalizar) de la ec. (7). Ee en keV (array)."""
    e = np.asarray(Ee, float) / E
    g = E / ME_C2
    return 2 + e**2 / (g**2 * (1 - e) ** 2) + e / (1 - e) * (e - 2 / g)


def integrar_trapecios(y, x):
    """Integra con la API disponible en cada versión compatible de NumPy."""
    if hasattr(np, "trapezoid"):
        return np.trapezoid(y, x)
    return np.trapz(y, x)


def construir_cdf_compton(paso=0.02):
    """CDF de la ec. (7), integrada numéricamente en una malla fina de energía."""
    EC = borde_compton()
    n = int(np.ceil(EC / paso))
    energias = np.linspace(0.0, EC, n + 1)
    densidad = np.maximum(dsigma_dEe(energias), 0.0)
    areas = 0.5 * (densidad[:-1] + densidad[1:]) * np.diff(energias)
    cdf = np.concatenate(([0.0], np.cumsum(areas)))
    if not np.isfinite(cdf[-1]) or cdf[-1] <= 0:
        raise ValueError("No se pudo construir la CDF Compton: integral no positiva.")
    cdf /= cdf[-1]
    return energias, cdf


# ----------------------------------------------------------------------------
# Simulación (Modelo A)
# ----------------------------------------------------------------------------
def simular(N, mu_f, mu_C, rng):
    """Devuelve energías depositadas SIN FWHM (keV) y los contadores del Modelo A."""
    mu = mu_f + mu_C
    P_int = 1.0 - np.exp(-mu * T_CM)                       # Paso I
    interactua = rng.random(N) < P_int
    n_int = int(interactua.sum())
    P_f = mu_f / mu                                        # Paso II
    es_foto = rng.random(n_int) < P_f
    n_f = int(es_foto.sum())
    n_C = n_int - n_f

    E = np.empty(n_int)
    E[es_foto] = E_GAMMA                                   # Paso III
    energias_k, cdf = construir_cdf_compton()              # Paso IV
    E[~es_foto] = np.interp(rng.random(n_C), cdf, energias_k)
    return E, es_foto, dict(N=N, P_int=P_int, P_f=P_f, n_int=n_int, n_f=n_f, n_C=n_C, n_paso=N - n_int)


def fwhm_keV(E):
    return np.maximum(FWHM_C0 + FWHM_C1 * np.sqrt(E), FWHM_MIN)


def aplicar_fwhm(E, es_foto, rng):
    """Paso V: aplica la resolución gaussiana a energías ya muestreadas continuamente."""
    E1 = np.maximum(E.copy(), 0.0)
    sigma = fwhm_keV(E1) / 2.35
    E2 = rng.normal(E1, sigma)
    return E2[E2 >= 0.0]                                   # no hay energías negativas


def histograma(E, a0, a1, n_canales):
    """Canal k cubre E en [a0 + a1(k-0.5), a0 + a1(k+0.5)); el canal k está centrado en a0 + a1 k."""
    c = (E - a0) / a1
    h, _ = np.histogram(c, bins=n_canales, range=(-0.5, n_canales - 0.5))
    return h


# ----------------------------------------------------------------------------
# Espectro experimental
# ----------------------------------------------------------------------------
def leer_espectro(ruta):
    canales, cuentas = [], []
    for linea in Path(ruta).read_text(errors="ignore").splitlines():
        partes = linea.split()
        if len(partes) == 2:
            try:
                canales.append(float(partes[0])); cuentas.append(float(partes[1]))
            except ValueError:
                pass
    return np.array(canales), np.array(cuentas)


def cargar_experimental(carpeta):
    f_src, f_bkg = Path(carpeta) / "NaI_137Cs_600s.dat", Path(carpeta) / "NaI_Fondo_600s.dat"
    if not f_src.exists() or not f_bkg.exists():
        return None
    c, s = leer_espectro(f_src)
    c2, b = leer_espectro(f_bkg)
    if len(c) == 0 or len(c2) == 0:
        raise ValueError("Uno de los espectros experimentales está vacío o no pudo leerse.")
    if len(c) != len(c2) or not np.array_equal(c, c2):
        raise ValueError("Los espectros de fuente y fondo no tienen exactamente los mismos canales.")
    if np.any(s < 0) or np.any(b < 0):
        raise ValueError("Se encontraron cuentas negativas en los espectros de entrada.")
    return c, s - b, np.sqrt(s + b)   # neto, incertidumbre


def suavizar(y, m=5):
    return np.convolve(y, np.ones(m) / m, mode="same")


# ----------------------------------------------------------------------------
# Nota sobre el Modelo B
# ----------------------------------------------------------------------------
# La expresión que se usaba anteriormente para el Modelo B podía producir
# probabilidades negativas. No se sustituye por otra fórmula sin la definición
# exacta del Modelo B del enunciado: la simulación principal implementa Modelo A.


# ----------------------------------------------------------------------------
# Programa principal
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Simulación Monte Carlo NaI 3x3, 662 keV (Modelo A)")
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--semilla", type=int, default=2026)
    ap.add_argument("--datos", default=".")
    ap.add_argument("--salida", default="salida_previa2")
    ap.add_argument("--mu-foto", type=float, default=None)
    ap.add_argument("--mu-compton", type=float, default=None)
    ap.add_argument("--sin-graficas", action="store_true")
    a = ap.parse_args()
    if a.n <= 0:
        ap.error("--n debe ser un entero positivo.")

    out = Path(a.salida); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.semilla)
    log = []
    def pr(*x):
        s = " ".join(str(i) for i in x); print(s); log.append(s)

    # ---- Tablas 1 y 2 ----
    co = coeficientes(a.mu_foto, a.mu_compton)
    mu_f, mu_C = co["mu_f"], co["mu_C"]
    mu = mu_f + mu_C
    pr("=" * 74)
    pr("TABLA 1: coeficientes de atenuación del NaI a %.0f keV (rho = %.2f g/cm^3)" % (E_GAMMA, RHO_NAI))
    pr("%-10s %14s %14s %12s" % ("proceso", "mu/rho (cm2/g)", "mu (1/cm)", "P (en 1 paso)"))
    pr("%-10s %14.5f %14.5f %12.4f" % ("f", co["mu_f_rho"], mu_f, mu_f / mu))
    pr("%-10s %14.5f %14.5f %12.4f" % ("C", co["mu_C_rho"], mu_C, mu_C / mu))
    pr("%-10s %14.5f %14.5f %12s" % ("f + C", co["mu_f_rho"] + co["mu_C_rho"], mu, "1"))
    pr("mu/rho total de NIST (Na + I, aditividad, interpolado a %.0f keV): %.5f cm2/g" % (E_GAMMA, co["mu_tot_rho_nist"]))
    if co["provisional"]:
        pr("*** ADVERTENCIA: la separación f / C es PROVISIONAL (Klein-Nishina + resto hasta el total).")
        pr("    Reemplácela con los valores de NIST XCOM (--mu-foto, --mu-compton, en cm2/g). ***")
    pr("-" * 74)
    lam = 1.0 / mu
    pr("TABLA 2: longitud de atenuación")
    pr("%-8s %14s %14s %12s" % ("", "mu (1/cm)", "lambda (cm)", "t/lambda"))
    for nombre, m in (("f", mu_f), ("C", mu_C), ("total", mu)):
        pr("%-8s %14.5f %14.4f %12.4f" % (nombre, m, 1 / m, T_CM * m))
    pr("t = %.2f cm;  P_int = 1 - exp(-mu t) = %.4f;  P_paso = %.4f" % (T_CM, 1 - np.exp(-mu * T_CM), np.exp(-mu * T_CM)))
    pr("Modelo B: diagnóstico omitido; la expresión anterior producía probabilidades negativas.")
    pr("           Para implementarlo correctamente se necesita la definición exacta del enunciado.")
    pr("=" * 74)

    # ---- Simulación ----
    E, es_foto, c = simular(a.n, mu_f, mu_C, rng)
    pr("Simulación: N = %d fotones" % c["N"])
    pr("  pasan derecho: %d (%.2f %%)   interactúan: %d (%.2f %%)" % (c["n_paso"], 100 * c["n_paso"] / c["N"], c["n_int"], 100 * c["n_int"] / c["N"]))
    pr("  fotoeléctrico: %d (%.2f %% de las interacciones)   Compton: %d (%.2f %%)" % (c["n_f"], 100 * c["n_f"] / c["n_int"], c["n_C"], 100 * c["n_C"] / c["n_int"]))
    pr("  borde Compton teórico: %.2f keV" % borde_compton())

    # (a) sin FWHM
    h_ideal = histograma(E, A0_IDEAL, A1_IDEAL, N_CANALES_IDEAL)
    # (b) con FWHM, canales de 1 keV
    E_fwhm = aplicar_fwhm(E, es_foto, rng)
    h_fwhm = histograma(E_fwhm, A0_IDEAL, A1_IDEAL, N_CANALES_IDEAL)
    # (c) con FWHM y calibración experimental
    h_cal = histograma(E_fwhm, CAL_NAI[0], CAL_NAI[1], N_CANALES_EXP)
    np.savez(out / "espectros_simulados.npz", ideal=h_ideal, fwhm_1keV=h_fwhm, fwhm_calexp=h_cal)

    # ---- Punto 5: región Compton vs ec. (7) ----
    # El último canal parcial también debe incluirse (p. ej., canal 478 para E_C=477.65 keV).
    k = np.arange(0, int(np.ceil(borde_compton())) + 1)
    # Integración numérica compatible con NumPy 1.x y 2.x.
    energia_total = np.linspace(0.0, borde_compton(), 200001)
    integral_total = integrar_trapecios(dsigma_dEe(energia_total), energia_total)
    # Cuentas esperadas por canal: integral de la distribución teórica en cada bin.
    esp = np.array([
        integrar_trapecios(
            dsigma_dEe(np.linspace(max(kk - 0.5, 0.0), min(kk + 0.5, borde_compton()), 201)),
            np.linspace(max(kk - 0.5, 0.0), min(kk + 0.5, borde_compton()), 201)
        )
        for kk in k
    ])
    esp *= c["n_C"] / integral_total
    obs = h_ideal[: len(k)].astype(float)
    sel = esp > 20
    chi2 = np.sum((obs[sel] - esp[sel]) ** 2 / esp[sel]) / (sel.sum() - 1)
    pr("Punto 5: chi2/nu entre el histograma Compton simulado y la ec. (7) = %.2f (%d canales)" % (chi2, sel.sum()))
    pr("         cuentas en el fotopico (canal %d): %d" % (int(E_GAMMA), h_ideal[int(E_GAMMA)]))

    # ---- Experimental ----
    exp = cargar_experimental(a.datos)
    norm_txt = ""
    if exp is None:
        pr("AVISO: no se encontraron NaI_137Cs_600s.dat / NaI_Fondo_600s.dat en '%s'; se omiten los puntos 6 y 7." % a.datos)
    else:
        ch, neto, err = exp
        E_exp = CAL_NAI[0] + CAL_NAI[1] * ch
        # punto 7a: normalizar a la altura máxima del fondo Compton experimental
        ventana_c = (ch >= (VENTANA_COMPTON_KEV[0] - CAL_NAI[0]) / CAL_NAI[1]) & (ch <= (VENTANA_COMPTON_KEV[1] - CAL_NAI[0]) / CAL_NAI[1])
        if not np.any(ventana_c):
            raise ValueError("El espectro experimental no contiene canales dentro de la ventana Compton definida.")
        max_exp = suavizar(neto)[ventana_c].max()
        canales_sim = np.arange(N_CANALES_EXP)
        ventana_s = (canales_sim >= (VENTANA_COMPTON_KEV[0] - CAL_NAI[0]) / CAL_NAI[1]) & (canales_sim <= (VENTANA_COMPTON_KEV[1] - CAL_NAI[0]) / CAL_NAI[1])
        max_sim = suavizar(h_cal.astype(float))[ventana_s].max()
        if max_sim <= 0 or max_exp <= 0:
            raise ValueError("No se puede normalizar: la altura máxima Compton experimental o simulada no es positiva.")
        factor = max_exp / max_sim
        pr("Punto 7a: altura máxima del fondo Compton experimental (suavizada, %.0f-%.0f keV) = %.1f cuentas/canal" % (VENTANA_COMPTON_KEV[0], VENTANA_COMPTON_KEV[1], max_exp))
        pr("          factor de normalización de la simulación = %.4g" % factor)
        # Buscar el fotopico en una ventana alrededor de la posición calibrada
        # de 662 keV, evitando confundirlo con el máximo del continuo Compton.
        canal_gamma = (E_GAMMA - CAL_NAI[0]) / CAL_NAI[1]
        sigma_gamma_canales = (fwhm_keV(E_GAMMA) / 2.355) / CAL_NAI[1]
        semiancho = int(np.ceil(3.0 * sigma_gamma_canales))
        ventana_pico_exp = np.abs(ch - canal_gamma) <= semiancho
        ventana_pico_sim = np.abs(canales_sim - canal_gamma) <= semiancho
        if not np.any(ventana_pico_exp) or not np.any(ventana_pico_sim):
            raise ValueError("No hay canales suficientes alrededor del fotopico esperado de 662 keV.")
        c_exp_pico = ch[ventana_pico_exp][np.argmax(neto[ventana_pico_exp])]
        c_sim_pico = canales_sim[ventana_pico_sim][np.argmax(h_cal[ventana_pico_sim])]
        pr("          fotopico: canal experimental %d, canal simulado %d (662 keV -> canal %.1f; ventana +/- %d canales)" % (c_exp_pico, c_sim_pico, canal_gamma, semiancho))

    # ---- Figuras ----
    if not a.sin_graficas:
        # Punto 5
        fig, ax = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
        ax[0].step(k, obs, where="mid", color="C3", lw=0.8, label="simulación (sin FWHM)")
        ax[0].plot(k, esp, "b-", lw=1.2, label="ec. (7) normalizada")
        ax[0].axvline(borde_compton(), color="gray", ls=":", lw=0.8)
        ax[0].set_ylabel("cuentas por canal (1 keV)"); ax[0].legend(); ax[0].set_ylim(0)
        ax[0].set_title("Región Compton: %d fotones" % a.n)
        ax[1].axhline(0, color="k", lw=0.6)
        ax[1].plot(k[sel], (obs[sel] - esp[sel]) / np.sqrt(esp[sel]), ".", ms=3, color="C3")
        ax[1].set_ylabel("(sim - teo) / $\\sqrt{teo}$"); ax[1].set_xlabel("$E_e$ (keV)")
        fig.tight_layout(); fig.savefig(out / "fig_punto5_compton.png", dpi=200); plt.close(fig)

        if exp is not None:
            ch, neto, err = exp
            # Punto 6: eje en keV, ambos como cuentas por keV, normalizados al máximo del fotopico
            fig, ax = plt.subplots(figsize=(9, 5))
            dens_exp = neto / CAL_NAI[1]; dens_sim = h_fwhm.astype(float)
            reg_e = (E_exp > 500); reg_s = (np.arange(N_CANALES_IDEAL) > 500)
            max_e = np.max(dens_exp[reg_e]) if np.any(reg_e) else 0.0
            max_s = np.max(dens_sim[reg_s]) if np.any(reg_s) else 0.0
            if not np.isfinite(max_e) or not np.isfinite(max_s) or max_e <= 0 or max_s <= 0:
                raise ValueError("No se puede normalizar el punto 6: máximo de fotopico no positivo o no finito.")
            ax.step(E_exp, dens_exp / max_e, where="mid", color="C0", lw=1.0, label="experimental (fuente - fondo)")
            ax.step(np.arange(N_CANALES_IDEAL), dens_sim / max_s, where="mid", color="C3", lw=1.0, label="simulado con FWHM")
            ax.set_xlabel("$E_\\gamma$ (keV)"); ax.set_ylabel("cuentas por keV (normalizado al fotopico)")
            ax.set_xlim(0, 800); ax.legend(); ax.set_title("Espectro del $^{137}$Cs en NaI(Tl): simulación y experimento")
            fig.tight_layout(); fig.savefig(out / "fig_punto6_keV.png", dpi=200); plt.close(fig)
            # Punto 7: abscisa en canales
            fig, ax = plt.subplots(figsize=(9, 5))
            ax.step(ch, neto, where="mid", color="C0", lw=1.0, label="experimental (fuente - fondo)")
            ax.step(np.arange(N_CANALES_EXP), h_cal * factor, where="mid", color="C3", lw=1.0,
                    label="simulado (calibración experimental, normalizado al fondo Compton)")
            ax.set_xlim(0, 300); ax.set_xlabel("canal"); ax.set_ylabel("cuentas por canal"); ax.legend()
            ax.set_title("Punto 7: misma calibración canal-keV que el espectro experimental")
            fig.tight_layout(); fig.savefig(out / "fig_punto7_canales.png", dpi=200); plt.close(fig)

    (out / "tablas_previa2.txt").write_text("\n".join(log) + "\n", encoding="utf-8")
    pr("Resultados guardados en: %s" % out.resolve())


if __name__ == "__main__":
    main()