#!/usr/bin/env python3
r"""
generar_graficos_superfluidez.py
================================
Generador de Figuras Científicas de Análisis y Verificación de la
Fracción Superfluida (\rho_s / \rho) en el Algoritmo Worm (PIMC 2D).

Estudio puramente bosónico (sin partículas distinguibles/clásicas en los
gráficos de superfluidez) diseñado para la memoria y defensa del TFG:
  1. Dependencia térmica \rho_s/\rho(T) con un único número de beads fijo
     (P = 60, sesgo de Trotter < 2-4%), comparando N = 4 y N = 16 bosones
     para evidenciar el desplazamiento de T_c \propto \sqrt{N} y el acuerdo
     exacto con la teoría canónica de Bose (con panel de residuos pull).
  2. Origen microscópico bosónico (N = 16, P = 60): correlación entre
     \rho_s/\rho, ciclos de intercambio P(L >= 2) y ciclos largos/macroscópicos
     P(L >= N/2), acompañada de la distribución completa P(L) en régimen
     superfluido (T < T_c) frente a régimen normal (T ~ T_c).
  3. Convergencia de Trotter con el número de beads P (N = 16, T = 1.0)
     frente al límite discreto exacto O(1/P) y al límite continuo P -> inf,
     justificando la elección de P = 60.
  4. Emergencia colectiva con el número de partículas N = 1..32 (T = 1.5,
     P = 60, solo bosones), mostrando cómo nace la superfluidez al superar
     N_c(T) = (\pi^2 / 6) T^2.
  5. Panel resumen 2x2 tipo publicación y diagnóstico técnico MCMC opcional.

Organización de salida en Resultados/Verificacion_Superfluidez/:
  - 00_panel_completo_superfluidez.{png,pdf}
  - 01_Dependencia_Temperatura/
      - 01_rhos_vs_T_bosones.{png,pdf}
      - 02_rhos_vs_T_verificacion_residuos.{png,pdf}
  - 02_Ciclos_Permutacion/
      - 03_rhos_vs_ciclos_largos.{png,pdf}
  - 03_Convergencia_y_Escalado/
      - 04_convergencia_beads_P.{png,pdf}
      - 05_dependencia_N_particulas.{png,pdf}
  - 04_Diagnostico_MCMC/ (solo con --diagnostics)
      - 06_convergencia_mcmc_y_simetria.{png,pdf}
  - datos/ (salidas PIMC y resumen_superfluidez.json)

Uso:
  python3 generar_graficos_superfluidez.py [--no-run] [-j 8] [--copy-overleaf] [--diagnostics]
"""

import os
import sys
import json
import time
import shutil
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# Asegurar que se pueden importar módulos locales de scripts/ independientemente del cwd
_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from pimc_common import blocked_ratio_stats, compile_mc_binary, replace_cfg_value

SCRIPT_DIR = _THIS_DIR.parent
BASE_OUT = SCRIPT_DIR / "Resultados" / "Verificacion_Superfluidez"
DIR_TEMP = BASE_OUT / "01_Dependencia_Temperatura"
DIR_PERM = BASE_OUT / "02_Ciclos_Permutacion"
DIR_CONV = BASE_OUT / "03_Convergencia_y_Escalado"
DIR_DIAG = BASE_OUT / "04_Diagnostico_MCMC"
DIR_DATA = BASE_OUT / "datos"
OVERLEAF_DIR = SCRIPT_DIR.parent / "overleaf" / "imágenes"

# Parámetros globales de la campaña bosónica (unidades hbar = m = omega = k_B = 1)
OMEGA = 1.0
DEFAULT_BURN_IN = 0.20
FIXED_BEADS = 60

N_MAIN = 16
N_SMALL = 4
TEMPS_N16 = [0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0]
TEMPS_N4 = [0.25, 0.5, 0.75, 1.0, 1.4, 2.0, 3.0]

BEADS_N = 16
BEADS_T = 1.0
BEADS_LIST = [10, 20, 30, 40, 60, 80, 100]

N_SWEEP_T = 1.5
N_SWEEP_P = FIXED_BEADS
N_SWEEP_LIST = [1, 2, 4, 8, 12, 16, 24, 32]

# Estilo tipográfico científico limpio para memoria y exposición
plt.rcParams.update({
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "legend.fontsize": 9.3,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})

# Paleta de alto contraste (amigable para daltonismo e impresión)
COLOR_N16_EXACT = "#c1121f"    # Rojo carmesí (Teoría exacta Bose N=16)
COLOR_N16_PIMC = "#0077b6"     # Azul profundo (Worm PIMC N=16)
COLOR_N4_EXACT = "#e07a5f"     # Terracota suave (Teoría exacta Bose N=4)
COLOR_N4_PIMC = "#457b9d"      # Azul acero (Worm PIMC N=4)
COLOR_CYC_ALL = "#2a9d8f"      # Verde azulado (Ciclos L >= 2)
COLOR_CYC_LONG = "#7209b7"     # Púrpura intenso (Ciclos largos L >= N/2)
COLOR_DISC = "#2b2d42"         # Gris pizarra oscuro (Límite discreto exacto)
COLOR_CONT = "#d90429"         # Rojo vivo (Límite continuo P -> inf)


# ==============================================================================
# 1. SOLUCIONES ANALÍTICAS EXACTAS (COLECTIVO CANÓNICO BOSÓNICO 2D)
# ==============================================================================
def critical_temp_2d(n_particles, omega=OMEGA):
    """Temperatura característica de condensación en trampa armónica 2D: T_c = omega * sqrt(6N) / pi."""
    return omega * np.sqrt(6.0 * float(n_particles)) / np.pi


def _cycle_properties_discrete(k, n_beads, temp, omega=OMEGA):
    """
    Calcula las propiedades exactas en trampa armónica 2D de un ciclo cerrado
    de longitud k con P = n_beads rodajas por partícula (M = k * P beads totales).
    Devuelve (log_z1_2d, <I_cl>_k, <A_z^2>_k) mediante diagonalización en modos normales.
    """
    beta = 1.0 / temp
    tau = beta / n_beads
    m_total = k * n_beads
    modes = np.arange(m_total)
    step = 2.0 * np.pi * modes / m_total
    lam = 4.0 * np.sin(0.5 * step) ** 2 / tau + tau * omega ** 2

    # Función de partición de un ciclo en 2D (factor común tau^(-M) omitido por cancelación en cocientes)
    dimless = 4.0 * np.sin(0.5 * step) ** 2 + (tau * omega) ** 2
    log_z1_2d = -np.sum(np.log(dimless))

    # Momento de inercia clásico discreto y área cuadrática media del polígono de M vértices
    icl_k = np.sum(2.0 / lam) / n_beads
    az2_k = np.sum(np.sin(step[1:]) ** 2 / lam[1:] ** 2)
    return log_z1_2d, icl_k, az2_k


def _cycle_properties_continuum(k, temp, omega=OMEGA):
    """Propiedades exactas en el límite continuo (P -> inf) de un ciclo de longitud k en 2D."""
    u = k * omega / temp
    # z_1(k*beta) = 1 / (2 sinh(u/2))^2 = exp(-u) / (1 - exp(-u))^2
    log_z1_2d = -u - 2.0 * np.log1p(-np.exp(-u))
    icl_k = (k / omega) / np.tanh(0.5 * u)
    beta_k = k / temp
    az2_k = (beta_k / (4.0 * omega)) / np.tanh(0.5 * u) - (beta_k ** 2) / (8.0 * np.sinh(0.5 * u) ** 2)
    return log_z1_2d, icl_k, az2_k


def exact_bose_observables(n_particles, temp, n_beads=None, omega=OMEGA):
    """
    Resuelve la recurrencia canónica exacta (Landsberg/Krauth) para N bosones
    no interactuantes en una trampa armónica 2D, tanto en tiempo continuo
    (n_beads=None) como en tiempo imaginario discreto con P = n_beads beads.

    Devuelve un diccionario con:
      - rho_s: fracción superfluida exacta 4 * T * <A_z^2> / <I_cl>
      - az2, icl: numerador y denominador del estimador de área
      - cycle_fractions: array P(L) para L = 1..N (fracción de partículas en ciclos de longitud L)
    """
    z_can = np.zeros(n_particles + 1, dtype=float)
    z_can[0] = 1.0
    icl_num = np.zeros(n_particles + 1, dtype=float)
    az2_num = np.zeros(n_particles + 1, dtype=float)

    props = {}
    log_scales = []
    for k in range(1, n_particles + 1):
        if n_beads is None:
            lz, icl_k, az2_k = _cycle_properties_continuum(k, temp, omega)
        else:
            lz, icl_k, az2_k = _cycle_properties_discrete(k, n_beads, temp, omega)
        props[k] = (lz, icl_k, az2_k)
        log_scales.append(lz / k)

    # Reescalado exponencial común para evitar desbordamiento numérico al crecer N
    c_shift = max(log_scales)
    z1 = {k: np.exp(props[k][0] - k * c_shift) for k in range(1, n_particles + 1)}

    for count in range(1, n_particles + 1):
        for k in range(1, count + 1):
            _, icl_k, az2_k = props[k]
            weight = z1[k] / count
            z_can[count] += weight * z_can[count - k]
            icl_num[count] += weight * (icl_k * z_can[count - k] + icl_num[count - k])
            az2_num[count] += weight * (az2_k * z_can[count - k] + az2_num[count - k])

    icl_mean = icl_num[n_particles] / z_can[n_particles]
    az2_mean = az2_num[n_particles] / z_can[n_particles]
    rho_s = (4.0 * temp / icl_mean) * az2_mean

    # Fracción exacta de partículas pertenecientes a ciclos de longitud L = 1..N
    cycle_fractions = np.array([
        (z1[k] * z_can[n_particles - k]) / (n_particles * z_can[n_particles])
        for k in range(1, n_particles + 1)
    ], dtype=float)

    return {
        "rho_s": float(rho_s),
        "az2": float(az2_mean),
        "icl": float(icl_mean),
        "cycle_fractions": cycle_fractions,
    }


def exact_bose_superfluid(n_particles, temp, n_beads=None, omega=OMEGA):
    """Atajo que devuelve (rho_s/rho, <A_z^2>, <I_cl>) para N bosones en 2D."""
    obs = exact_bose_observables(n_particles, temp, n_beads=n_beads, omega=omega)
    return obs["rho_s"], obs["az2"], obs["icl"]


# ==============================================================================
# 2. COMPILACIÓN, CALIBRACIÓN DE WORM_C Y LECTURA DE BLOQUES PIMC
# ==============================================================================
def get_or_compile_mc():
    """Compila el binario 2D con algoritmo Worm y modos normales si está desactualizado."""
    return compile_mc_binary(
        SCRIPT_DIR,
        SCRIPT_DIR / "MC",
        only_if_stale=True,
        compiler="gcc",
        dim="2D",
        worm=True,
        normal_modes=True,
    )


def compute_optimal_worm_c(n_particles, temp, n_beads):
    """
    Calcula una fugacidad worm_C adaptada a (N, T, P) para mantener una fracción
    saludable de visitas al Sector Z (~15-40%), donde se miden la fracción superfluida
    y los ciclos de permutación, sin perder ergonomía en el Sector G.

    El volumen relativo del Sector G frente al Sector Z crece con N, P y beta = 1/T;
    la ley empírica 0.04 / (N^1.2 * P^1.45 * (0.25 + 0.35 / T)) mantiene f_Z equilibrada
    desde N = 1 hasta N = 32 y desde P = 10 hasta P = 100.
    """
    denom = max(1.0, (float(n_particles) ** 1.2) * (float(n_beads) ** 1.45) * (0.25 + 0.35 / float(temp)))
    return 0.04 / denom


def compute_superfluid_block_stats(sf_blocks_file, temp, burn_in_frac=DEFAULT_BURN_IN, sf_fallback=None):
    """Calcula rho_s/rho y su error estándar mediante estimador de razón ponderado por bloques."""
    sf_blocks = np.loadtxt(sf_blocks_file, comments="#", ndmin=2)
    if sf_blocks.size == 0:
        raise ValueError(f"Archivo de bloques vacío: {sf_blocks_file}")

    start_idx = int(len(sf_blocks) * burn_in_frac)
    if len(sf_blocks) - start_idx < 2:
        start_idx = 0
    useful = sf_blocks[start_idx:]
    useful = useful[useful[:, 1] > 0]

    if len(useful) >= 2 and useful.shape[1] >= 6:
        counts = useful[:, 1].astype(float)
        a2_vals = useful[:, 3].astype(float)
        a_vals = useful[:, 4].astype(float)
        icl_vals = useful[:, 5].astype(float)

        a2_mean = float(np.average(a2_vals, weights=counts))
        a_mean = float(np.average(a_vals, weights=counts))
        icl_mean = float(np.average(icl_vals, weights=counts))
        if icl_mean <= 0.0:
            raise ValueError(f"Icl_mean no positivo en {sf_blocks_file}")

        # Estimador de razón: rho_s/rho = 4 T <A_z^2> / <I_cl> con error estándar por linealización
        num_vals = 4.0 * temp * a2_vals
        rho_s_ratio = float(np.sum(counts * num_vals) / np.sum(counts * icl_vals))
        residuals = counts * (num_vals - rho_s_ratio * icl_vals)
        rho_s_err = float(
            np.std(residuals, ddof=1) / (np.sqrt(len(residuals)) * counts.mean() * icl_mean)
        )
        return {
            "rho_s": rho_s_ratio,
            "rho_s_err": rho_s_err,
            "A2_mean": a2_mean,
            "A_mean": a_mean,
            "Icl_mean": icl_mean,
            "z_samples_used": int(np.sum(counts)),
            "blocks_used": int(len(useful)),
        }

    if len(useful) >= 2:
        counts = useful[:, 1].astype(float)
        rho_s_mean, rho_s_err = blocked_ratio_stats(useful[:, 2], counts)
        return {
            "rho_s": float(rho_s_mean),
            "rho_s_err": float(rho_s_err),
            "A2_mean": float(sf_fallback[3]) if sf_fallback is not None and len(sf_fallback) > 3 else 0.0,
            "A_mean": float(sf_fallback[4]) if sf_fallback is not None and len(sf_fallback) > 4 else 0.0,
            "Icl_mean": float(sf_fallback[5]) if sf_fallback is not None and len(sf_fallback) > 5 else 0.0,
            "z_samples_used": int(np.sum(counts)),
            "blocks_used": int(len(useful)),
        }

    if sf_fallback is None:
        raise ValueError(f"No hay suficientes bloques válidos en {sf_blocks_file}")
    return {
        "rho_s": float(sf_fallback[0]),
        "rho_s_err": float(sf_fallback[2]),
        "A2_mean": float(sf_fallback[3]),
        "A_mean": float(sf_fallback[4]),
        "Icl_mean": float(sf_fallback[5]),
        "z_samples_used": 0,
        "blocks_used": 0,
    }


def compute_cycle_block_stats(cycle_blocks_file, perm_file, n_particles, burn_in_frac=DEFAULT_BURN_IN):
    """
    Extrae la distribución completa de longitudes de ciclo P(L) y las fracciones
    acumuladas P(L >= 2), P(L >= N/2) y longitud media normalizada <L>/N con
    barras de error ponderadas por bloques desde outworm_cycle_blocks.dat.
    """
    long_threshold = max(2, n_particles // 2)

    if Path(cycle_blocks_file).is_file():
        data_c = np.loadtxt(cycle_blocks_file, comments="#", ndmin=2)
        if data_c.size > 0 and data_c.shape[1] >= 2 + n_particles:
            start_idx = int(len(data_c) * burn_in_frac)
            if len(data_c) - start_idx < 2:
                start_idx = 0
            useful = data_c[start_idx:]
            useful = useful[useful[:, 1] > 0]
            if len(useful) >= 2:
                counts = useful[:, 1].astype(float)
                p_mat = useful[:, 2:2 + n_particles].astype(float)

                # Fracciones por longitud individual L = 1..N con incertidumbre por bloques
                p_l_means = []
                p_l_errs = []
                for idx in range(n_particles):
                    m_val, e_val = blocked_ratio_stats(p_mat[:, idx], counts)
                    p_l_means.append(float(m_val))
                    p_l_errs.append(float(e_val))

                # Fracción en ciclos de intercambio (L >= 2) y en ciclos largos (L >= N/2)
                if n_particles >= 2:
                    p_ge2_blk = np.sum(p_mat[:, 1:], axis=1)
                    p_ge2, p_ge2_err = blocked_ratio_stats(p_ge2_blk, counts)
                    p_long_blk = np.sum(p_mat[:, long_threshold - 1:], axis=1)
                    p_long, p_long_err = blocked_ratio_stats(p_long_blk, counts)
                else:
                    p_ge2, p_ge2_err = 0.0, 0.0
                    p_long, p_long_err = 0.0, 0.0

                # Longitud media de ciclo por partícula normalizada <L>/N
                lengths = np.arange(1, n_particles + 1, dtype=float)
                l_mean_blk = (p_mat @ lengths) / float(n_particles)
                l_mean_norm, l_mean_norm_err = blocked_ratio_stats(l_mean_blk, counts)

                return {
                    "P_L": p_l_means,
                    "P_L_err": p_l_errs,
                    "P1": p_l_means[0],
                    "P_nontrivial": float(p_ge2),
                    "P_nontrivial_err": float(p_ge2_err),
                    "P_long_threshold": int(long_threshold),
                    "P_long": float(p_long),
                    "P_long_err": float(p_long_err),
                    "L_mean_norm": float(l_mean_norm),
                    "L_mean_norm_err": float(l_mean_norm_err),
                }

    # Respaldo con outworm_perm.dat si no existe archivo por bloques
    perm_vals = np.loadtxt(perm_file, comments="#", ndmin=2)
    p_l = np.zeros(n_particles, dtype=float)
    for row in perm_vals:
        l_idx = int(row[0]) - 1
        if 0 <= l_idx < n_particles:
            p_l[l_idx] = float(row[2])
    lengths = np.arange(1, n_particles + 1, dtype=float)
    return {
        "P_L": p_l.tolist(),
        "P_L_err": [0.0] * n_particles,
        "P1": float(p_l[0]),
        "P_nontrivial": float(np.sum(p_l[1:])) if n_particles >= 2 else 0.0,
        "P_nontrivial_err": 0.0,
        "P_long_threshold": int(long_threshold),
        "P_long": float(np.sum(p_l[long_threshold - 1:])) if n_particles >= 2 else 0.0,
        "P_long_err": 0.0,
        "L_mean_norm": float(np.dot(p_l, lengths) / float(n_particles)),
        "L_mean_norm_err": 0.0,
    }


def load_run_summary(run_dir, n_particles, temp, n_beads, burn_in_frac=DEFAULT_BURN_IN):
    """Carga las salidas de una simulación bosónica PIMC y calcula estadísticas por bloques."""
    run_path = Path(run_dir)
    sf_file = run_path / "outworm_superfluid.dat"
    sf_blocks_file = run_path / "outworm_superfluid_blocks.dat"
    cycle_blocks_file = run_path / "outworm_cycle_blocks.dat"
    perm_file = run_path / "outworm_perm.dat"

    sf_vals = np.loadtxt(sf_file, comments="#") if sf_file.is_file() else None
    sf_stats = compute_superfluid_block_stats(
        sf_blocks_file, temp, burn_in_frac=burn_in_frac, sf_fallback=sf_vals
    )
    cyc_stats = compute_cycle_block_stats(
        cycle_blocks_file, perm_file, n_particles, burn_in_frac=burn_in_frac
    )

    return {
        "N": int(n_particles),
        "T": float(temp),
        "P": int(n_beads),
        **sf_stats,
        **cyc_stats,
        "blocks_file": str(sf_blocks_file),
    }


def refresh_dataset_stats(dataset, burn_in_frac=DEFAULT_BURN_IN):
    """Recalcula estadísticas ponderadas desde los archivos de bloques si están disponibles."""
    def _refresh_list(items):
        refreshed = []
        for item in items:
            blk_path = Path(item.get("blocks_file", ""))
            if not blk_path.is_file():
                refreshed.append(item)
                continue
            refreshed.append(
                load_run_summary(
                    blk_path.parent,
                    item["N"],
                    item["T"],
                    item["P"],
                    burn_in_frac=burn_in_frac,
                )
            )
        return refreshed

    dataset["temp_n16"]["runs"] = sorted(_refresh_list(dataset["temp_n16"]["runs"]), key=lambda d: d["T"])
    dataset["temp_n4"]["runs"] = sorted(_refresh_list(dataset["temp_n4"]["runs"]), key=lambda d: d["T"])
    dataset["beads_sweep"]["runs"] = sorted(_refresh_list(dataset["beads_sweep"]["runs"]), key=lambda d: d["P"])
    dataset["n_sweep"]["runs"] = sorted(_refresh_list(dataset["n_sweep"]["runs"]), key=lambda d: d["N"])
    return dataset


def run_pimc_bosonic_case(exe, base_cfg_text, run_dir, n_particles, temp, n_beads,
                          blck_heating=30, blck=120, n_iter=2000, single_thread=False):
    """Ejecuta una simulación PIMC Worm bosónica (Swap activo) aislada en run_dir."""
    run_dir.mkdir(parents=True, exist_ok=True)
    worm_c = compute_optimal_worm_c(n_particles, temp, n_beads)

    cfg = base_cfg_text
    cfg = replace_cfg_value(cfg, "MC", 3)
    cfg = replace_cfg_value(cfg, "N", n_particles)
    cfg = replace_cfg_value(cfg, "T", f"{temp:g}")
    cfg = replace_cfg_value(cfg, "Npop", n_beads)
    cfg = replace_cfg_value(cfg, "NwalkersMax", max(120, n_beads * 2))
    cfg = replace_cfg_value(cfg, "worm_C", f"{worm_c:.8f}")
    cfg = replace_cfg_value(cfg, "blck_heating", blck_heating)
    cfg = replace_cfg_value(cfg, "blck", blck)
    cfg = replace_cfg_value(cfg, "Niter", n_iter)
    cfg = replace_cfg_value(cfg, "Nmeasure", 1)

    cfg_file = run_dir / "MC.cfg"
    cfg_file.write_text(cfg, encoding="utf-8")

    env = os.environ.copy()
    env["WORM_DISABLE_SWAP"] = "0"
    if single_thread:
        env["OMP_NUM_THREADS"] = "1"

    proc = subprocess.run([str(exe), "MC.cfg"], cwd=run_dir, env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Error en simulación {run_dir}:\n{proc.stderr[-600:]}")

    return load_run_summary(run_dir, n_particles, temp, n_beads)


def save_figure(fig, path_without_ext, copy_overleaf=False):
    """Guarda la figura en PNG (300 DPI) y PDF vectorial; solo copia a Overleaf si se solicita."""
    png_path = Path(f"{path_without_ext}.png")
    pdf_path = Path(f"{path_without_ext}.pdf")
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, bbox_inches="tight", dpi=300)
    fig.savefig(pdf_path, bbox_inches="tight")

    if copy_overleaf:
        try:
            OVERLEAF_DIR.mkdir(parents=True, exist_ok=True)
            shutil.copy2(png_path, OVERLEAF_DIR / png_path.name)
            shutil.copy2(pdf_path, OVERLEAF_DIR / pdf_path.name)
        except OSError as exc:
            print(f"  [Aviso] No se pudo copiar a {OVERLEAF_DIR}: {exc}")

    plt.close(fig)
    rel = png_path.relative_to(SCRIPT_DIR) if png_path.is_relative_to(SCRIPT_DIR) else png_path
    print(f"  [Figura] {rel}")


# Estilo común para los recuadros con fórmulas analíticas y estimadores
FORMULA_BOX = dict(
    boxstyle="round,pad=0.35",
    facecolor="#fafafa",
    edgecolor="#bbbbbb",
    alpha=0.93,
)

# Fórmulas base en formato LaTeX/mathtext para coherencia entre todas las figuras
FORMULA_AREA_MAIN = (
    r"$\frac{\rho_s}{\rho} = \frac{4 m k_B T}{\hbar^2 \langle I_{\mathrm{cl}} \rangle}\,\langle A_z^2 \rangle$"
    r"$\quad\left(A_z = \frac{1}{2}\sum_{i,j}(x_{i,j}y_{i,j+1}-y_{i,j}x_{i,j+1}),\;"
    r"I_{\mathrm{cl}} = \frac{m}{P}\sum_{i,j}(x_{i,j}^2+y_{i,j}^2)\right)$"
)


# ==============================================================================
# 3. GENERACIÓN DE GRÁFICOS CIENTÍFICOS (SOLO BOSONES, SIN RUIDO VISUAL)
# ==============================================================================
def _draw_temperature_panel(ax, data_n16, data_n4, compact=False):
    """Dibuja el barrido térmico bosónico (N=16 y N=4 con P=60 único) en el eje dado."""
    n16, p16 = data_n16["N"], data_n16["P"]
    n4, p4 = data_n4["N"], data_n4["P"]
    runs_16 = sorted(data_n16["runs"], key=lambda d: d["T"])
    runs_4 = sorted(data_n4["runs"], key=lambda d: d["T"])

    t16 = np.array([d["T"] for d in runs_16], dtype=float)
    r16 = np.array([d["rho_s"] for d in runs_16], dtype=float)
    e16 = np.array([d["rho_s_err"] for d in runs_16], dtype=float)

    t4 = np.array([d["T"] for d in runs_4], dtype=float)
    r4 = np.array([d["rho_s"] for d in runs_4], dtype=float)
    e4 = np.array([d["rho_s_err"] for d in runs_4], dtype=float)

    # Mallas continuas para las curvas analíticas exactas de Bose con el mismo P fijo
    t_grid_16 = np.linspace(max(0.35, t16.min() * 0.85), t16.max() * 1.04, 220)
    t_grid_4 = np.linspace(max(0.20, t4.min() * 0.85), t4.max() * 1.05, 200)
    ex_16 = np.array([exact_bose_superfluid(n16, t, n_beads=p16)[0] for t in t_grid_16])
    ex_4 = np.array([exact_bose_superfluid(n4, t, n_beads=p4)[0] for t in t_grid_4])

    tc_16 = critical_temp_2d(n16)
    tc_4 = critical_temp_2d(n4)

    # Curvas teóricas exactas de Bose (P fijo único)
    ax.plot(t_grid_16, ex_16, color=COLOR_N16_EXACT, lw=2.2,
            label=rf"Exacta Bose ($N={n16}$, $P={p16}$)")
    ax.plot(t_grid_4, ex_4, color=COLOR_N4_EXACT, lw=2.0, ls="--",
            label=rf"Exacta Bose ($N={n4}$, $P={p4}$)")

    # Puntos PIMC Worm bosónicos
    ms16 = 5.8 if compact else 6.6
    ms4 = 5.2 if compact else 6.0
    ax.errorbar(t16, r16, yerr=e16, fmt="o", color=COLOR_N16_PIMC,
                ms=ms16, capsize=3.2, elinewidth=1.4, zorder=5,
                label=rf"Worm PIMC ($N={n16}$)")
    ax.errorbar(t4, r4, yerr=e4, fmt="s", color=COLOR_N4_PIMC,
                ms=ms4, capsize=3.2, elinewidth=1.3, zorder=4,
                label=rf"Worm PIMC ($N={n4}$)")

    # Marcas verticales de temperatura crítica característica T_c = sqrt(6N)/pi
    ax.axvline(tc_4, color=COLOR_N4_EXACT, lw=1.1, ls=":", alpha=0.85)
    ax.axvline(tc_16, color=COLOR_N16_EXACT, lw=1.1, ls=":", alpha=0.85)
    ax.text(tc_4 + 0.06, 0.94, rf"$T_c(4)={tc_4:.2f}$", color=COLOR_N4_EXACT,
            fontsize=8.3 if compact else 9.0, va="top", fontweight="bold")
    ax.text(tc_16 + 0.06, 0.25, rf"$T_c(16)={tc_16:.2f}$", color=COLOR_N16_EXACT,
            fontsize=8.3 if compact else 9.0, va="center", fontweight="bold")

    # Recuadro compacto con el estimador de área y la temperatura crítica 2D
    formula_temp = (
        r"$\frac{\rho_s}{\rho} = \frac{4 m k_B T}{\hbar^2 \langle I_{\mathrm{cl}}\rangle}\langle A_z^2\rangle$"
        + "\n"
        + r"$T_c(N) = \frac{\hbar\omega}{k_B}\frac{\sqrt{6N}}{\pi}$"
    )
    ax.text(
        0.975, 0.63 if compact else 0.65,
        formula_temp,
        transform=ax.transAxes, ha="right", va="top",
        fontsize=8.0 if compact else 8.8,
        bbox=FORMULA_BOX,
    )

    ax.set_ylim(-0.02, 1.04)
    ax.set_xlim(0.15, max(t16.max(), t4.max()) * 1.05)


def plot_temperature_dependence(data_n16, data_n4, copy_overleaf=False):
    """Genera las figuras de dependencia térmica: versión limpia (exposición) y con residuos (memoria)."""
    n16, p16 = data_n16["N"], data_n16["P"]
    n4, p4 = data_n4["N"], data_n4["P"]
    runs_16 = sorted(data_n16["runs"], key=lambda d: d["T"])
    runs_4 = sorted(data_n4["runs"], key=lambda d: d["T"])

    # --- Figura 1: rho_s/rho vs T limpia (ideal para exposición) ---
    fig, ax = plt.subplots(figsize=(7.9, 5.4))
    _draw_temperature_panel(ax, data_n16, data_n4, compact=False)
    ax.set_xlabel(r"Temperatura $T$ ($\hbar\omega / k_B$)")
    ax.set_ylabel(r"Fracción superfluida $\rho_s / \rho$")
    ax.set_title(
        rf"Fracción superfluida bosónica vs temperatura (Trampa armónica 2D, $P={p16}$)",
        pad=8,
    )
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94)
    fig.text(
        0.5, -0.02,
        r"Estimador de área (Sindzingre-Ceperley): "
        r"$A_z = \frac{1}{2}\sum_{i,j}(x_{i,j}y_{i,j+1}-y_{i,j}x_{i,j+1}),\;"
        r"I_{\mathrm{cl}} = \frac{m}{P}\sum_{i,j}(x_{i,j}^2+y_{i,j}^2)$",
        ha="center", va="top", fontsize=9.0, color="#333333",
    )
    save_figure(fig, DIR_TEMP / "01_rhos_vs_T_bosones", copy_overleaf=copy_overleaf)

    # --- Figura 2: Verificación cuantitativa con panel de residuos normalizados (Pull plot) ---
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(7.9, 7.0), sharex=True,
        gridspec_kw={"height_ratios": [2.4, 1.0], "hspace": 0.08}
    )
    _draw_temperature_panel(ax1, data_n16, data_n4, compact=False)
    ax1.set_ylabel(r"Fracción superfluida $\rho_s / \rho$")
    ax1.set_title(rf"Verificación térmica de $\rho_s/\rho$ y residuos normalizados ($P={p16}$)")
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94)

    t16 = np.array([d["T"] for d in runs_16], dtype=float)
    r16 = np.array([d["rho_s"] for d in runs_16], dtype=float)
    e16 = np.array([d["rho_s_err"] for d in runs_16], dtype=float)
    ex16_pts = np.array([exact_bose_superfluid(n16, d["T"], n_beads=p16)[0] for d in runs_16])
    pull_16 = (r16 - ex16_pts) / np.maximum(e16, 1e-12)

    t4 = np.array([d["T"] for d in runs_4], dtype=float)
    r4 = np.array([d["rho_s"] for d in runs_4], dtype=float)
    e4 = np.array([d["rho_s_err"] for d in runs_4], dtype=float)
    ex4_pts = np.array([exact_bose_superfluid(n4, d["T"], n_beads=p4)[0] for d in runs_4])
    pull_4 = (r4 - ex4_pts) / np.maximum(e4, 1e-12)

    ax2.axhspan(-3.0, 3.0, color="#e9ecef", alpha=0.75, label=r"Banda $\pm 3\sigma$")
    ax2.axhspan(-1.0, 1.0, color="#dee2e6", alpha=0.85, label=r"Banda $\pm 1\sigma$")
    ax2.axhline(0.0, color="black", lw=1.0, ls=":")
    ax2.plot(t16, pull_16, "o-", color=COLOR_N16_PIMC, ms=5.5, lw=1.2, label=rf"Pull $N={n16}$")
    ax2.plot(t4, pull_4, "s--", color=COLOR_N4_PIMC, ms=5.0, lw=1.1, label=rf"Pull $N={n4}$")
    ax2.set_xlabel(r"Temperatura $T$ ($\hbar\omega / k_B$)")
    ax2.set_ylabel(r"$z = (y - y_{\mathrm{ex}}) / \sigma$")
    ax2.set_ylim(-4.2, 4.2)
    ax2.legend(loc="lower right", ncol=2, fontsize=8.4, frameon=True, facecolor="white", framealpha=0.92)
    save_figure(fig, DIR_TEMP / "02_rhos_vs_T_verificacion_residuos", copy_overleaf=copy_overleaf)


def _draw_cycles_vs_temp_panel(ax, data_n16, compact=False):
    """Dibuja rho_s/rho junto con P(L >= 2) y ciclos largos P(L >= N/2) para N=16."""
    n16, p16 = data_n16["N"], data_n16["P"]
    long_thr = max(2, n16 // 2)
    runs = sorted(data_n16["runs"], key=lambda d: d["T"])

    temps = np.array([d["T"] for d in runs], dtype=float)
    rhos = np.array([d["rho_s"] for d in runs], dtype=float)
    rhos_err = np.array([d["rho_s_err"] for d in runs], dtype=float)
    p_ge2 = np.array([d["P_nontrivial"] for d in runs], dtype=float)
    p_ge2_err = np.array([d.get("P_nontrivial_err", 0.0) for d in runs], dtype=float)
    p_long = np.array([d["P_long"] for d in runs], dtype=float)
    p_long_err = np.array([d.get("P_long_err", 0.0) for d in runs], dtype=float)

    # Curvas exactas discretas (P=60) para las tres magnitudes
    t_grid = np.linspace(max(0.35, temps.min() * 0.85), temps.max() * 1.04, 180)
    ex_rho, ex_ge2, ex_long = [], [], []
    for t in t_grid:
        obs = exact_bose_observables(n16, t, n_beads=p16)
        pl = obs["cycle_fractions"]
        ex_rho.append(obs["rho_s"])
        ex_ge2.append(float(np.sum(pl[1:])))
        ex_long.append(float(np.sum(pl[long_thr - 1:])))

    ax.plot(t_grid, ex_rho, color=COLOR_N16_PIMC, lw=1.8, alpha=0.65)
    ax.plot(t_grid, ex_ge2, color=COLOR_CYC_ALL, lw=1.8, ls="--", alpha=0.65)
    ax.plot(t_grid, ex_long, color=COLOR_CYC_LONG, lw=1.8, ls="-.", alpha=0.70)

    ms = 5.4 if compact else 6.0
    ax.errorbar(temps, rhos, yerr=rhos_err, fmt="o", color=COLOR_N16_PIMC,
                ms=ms, capsize=3.0, elinewidth=1.3, zorder=5,
                label=r"$\rho_s / \rho$ (superfluidez)")
    ax.errorbar(temps, p_ge2, yerr=p_ge2_err, fmt="s", color=COLOR_CYC_ALL,
                ms=ms - 0.3, capsize=3.0, elinewidth=1.2, zorder=4,
                label=r"Intercambio total $P(L \geq 2)$")
    ax.errorbar(temps, p_long, yerr=p_long_err, fmt="^", color=COLOR_CYC_LONG,
                ms=ms + 0.2, capsize=3.0, elinewidth=1.3, zorder=6,
                label=rf"Ciclos largos $P(L \geq {long_thr})$")

    tc = critical_temp_2d(n16)
    ax.axvline(tc, color=COLOR_N16_EXACT, lw=1.1, ls=":", alpha=0.85)
    # Colocar la etiqueta por debajo de la leyenda superior derecha para evitar solapamientos
    ax.text(tc + 0.07, 0.56, rf"$T_c = {tc:.2f}$", color=COLOR_N16_EXACT,
            fontsize=8.3 if compact else 9.0, va="center", fontweight="bold")

    # Fórmula canónica de la fracción de partículas en ciclos de longitud L
    ax.text(
        0.03, 0.05,
        r"$P(L) = \frac{z_1(L\beta)\,Z_{N-L}}{N\,Z_N}$",
        transform=ax.transAxes, ha="left", va="bottom",
        fontsize=8.3 if compact else 9.0,
        bbox=FORMULA_BOX,
    )

    ax.set_ylim(-0.03, 1.04)
    ax.set_xlim(temps.min() * 0.85, temps.max() * 1.05)


def plot_permutation_cycles(data_n16, copy_overleaf=False):
    """
    Figura 1x2 dedicada al origen microscópico de la superfluidez bosónica (N=16):
      - Izquierda: rho_s/rho frente a P(L >= 2) y ciclos largos P(L >= N/2) vs T.
      - Derecha: Distribución completa P(L) (L = 1..16) en régimen superfluido
                 frente a régimen normal (PIMC vs exacto canónico).
    """
    n16, p16 = data_n16["N"], data_n16["P"]
    runs = sorted(data_n16["runs"], key=lambda d: d["T"])

    # Seleccionar un caso claramente superfluido (T ~ 0.75) y uno normal (T ~ 3.0)
    run_sf = min(runs, key=lambda d: abs(d["T"] - 0.75))
    run_norm = min(runs, key=lambda d: abs(d["T"] - 3.0))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2))

    # Panel izquierdo: evolución térmica de rho_s/rho y ciclos largos
    _draw_cycles_vs_temp_panel(ax1, data_n16, compact=False)
    ax1.set_xlabel(r"Temperatura $T$ ($\hbar\omega / k_B$)")
    ax1.set_ylabel("Fracción")
    ax1.set_title(rf"(a) Superfluidez y ciclos largos ($N={n16}$, $P={p16}$)")
    ax1.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=8.8)

    # Panel derecho: histograma P(L) para L = 1..N en régimen superfluido vs normal
    l_vals = np.arange(1, n16 + 1)
    width = 0.38

    pl_sf = np.array(run_sf["P_L"], dtype=float)
    pl_sf_err = np.array(run_sf["P_L_err"], dtype=float)
    pl_norm = np.array(run_norm["P_L"], dtype=float)
    pl_norm_err = np.array(run_norm["P_L_err"], dtype=float)

    ex_sf = exact_bose_observables(n16, run_sf["T"], n_beads=p16)["cycle_fractions"]
    ex_norm = exact_bose_observables(n16, run_norm["T"], n_beads=p16)["cycle_fractions"]

    ax2.bar(l_vals - width / 2, pl_sf, width=width, color=COLOR_CYC_LONG, alpha=0.72,
            edgecolor="black", lw=0.6, yerr=pl_sf_err, capsize=2.0,
            label=rf"PIMC Superfluido ($T={run_sf['T']:g}$, $\rho_s/\rho={run_sf['rho_s']:.2f}$)")
    ax2.bar(l_vals + width / 2, pl_norm, width=width, color=COLOR_CYC_ALL, alpha=0.72,
            edgecolor="black", lw=0.6, yerr=pl_norm_err, capsize=2.0,
            label=rf"PIMC Normal ($T={run_norm['T']:g}$, $\rho_s/\rho={run_norm['rho_s']:.2f}$)")

    ax2.plot(l_vals - width / 2, ex_sf, "o-", color="#3c096c", ms=3.8, lw=1.3,
             label=rf"Exacta Bose ($T={run_sf['T']:g}$)")
    ax2.plot(l_vals + width / 2, ex_norm, "s--", color="#1b4332", ms=3.5, lw=1.3,
             label=rf"Exacta Bose ($T={run_norm['T']:g}$)")

    # Marcar el umbral de ciclos largos L >= N/2 y añadir fórmula canónica de P(L)
    long_thr = max(2, n16 // 2)
    ax2.axvline(long_thr - 0.5, color="#6c757d", lw=1.2, ls=":")
    ax2.text(long_thr - 0.25, max(pl_norm.max(), ex_norm.max()) * 0.62,
             rf"Ciclos largos ($L \geq {long_thr}$)", color="#495057", fontsize=8.8)
    ax2.text(
        0.97, 0.44,
        r"$P(L) = \frac{z_1(L\beta)\,Z_{N-L}}{N\,Z_N}$"
        + "\n"
        + r"$Z_m = \frac{1}{m}\sum_{k=1}^{m} z_1(k\beta)\,Z_{m-k}$",
        transform=ax2.transAxes, ha="right", va="top",
        fontsize=8.8, bbox=FORMULA_BOX,
    )

    ax2.set_xlabel(r"Longitud del ciclo de permutación $L$")
    ax2.set_ylabel(r"Fracción de partículas $P(L)$")
    ax2.set_title(rf"(b) Distribución de longitudes de ciclo $P(L)$ ($N={n16}$)")
    ax2.set_xticks(l_vals)
    ax2.set_ylim(0.0, max(pl_norm.max(), ex_norm.max()) * 1.18)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=8.4)

    fig.suptitle(
        r"Origen bosónico: " + FORMULA_AREA_MAIN,
        fontsize=9.8, y=1.01,
    )
    fig.tight_layout()
    save_figure(fig, DIR_PERM / "03_rhos_vs_ciclos_largos", copy_overleaf=copy_overleaf)


def _draw_beads_panel(ax, data_beads, compact=False):
    """Dibuja la convergencia de Trotter con P frente al límite discreto y continuo."""
    runs_beads = sorted(data_beads["runs"], key=lambda d: d["P"])
    p_vals = np.array([d["P"] for d in runs_beads], dtype=float)
    rhos_p = np.array([d["rho_s"] for d in runs_beads], dtype=float)
    err_p = np.array([d["rho_s_err"] for d in runs_beads], dtype=float)

    n_part = data_beads["N"]
    temp = data_beads["T"]
    p_grid = np.arange(int(p_vals.min()), int(p_vals.max()) + 6, 2)
    exact_disc_p = np.array([exact_bose_superfluid(n_part, temp, n_beads=int(p))[0] for p in p_grid])
    exact_cont, _, _ = exact_bose_superfluid(n_part, temp, n_beads=None)
    exact_p60, _, _ = exact_bose_superfluid(n_part, temp, n_beads=FIXED_BEADS)
    bias_p60 = abs(exact_p60 - exact_cont) / exact_cont * 100.0

    ax.axhline(exact_cont, color=COLOR_CONT, lw=2.0, ls=":",
               label=rf"Límite continuo $P \to \infty$ ({exact_cont:.4f})")
    ax.plot(p_grid, exact_disc_p, color=COLOR_DISC, lw=2.0, ls="--",
            label=r"Teoría exacta discreta $P$")
    ax.axvline(FIXED_BEADS, color="#6c757d", lw=1.1, ls="-.", alpha=0.85)
    ax.errorbar(p_vals, rhos_p, yerr=err_p, fmt="o", color=COLOR_N16_PIMC,
                ms=5.8 if compact else 6.6, capsize=3.5, elinewidth=1.4, zorder=5,
                label="Worm PIMC (Bosones)")

    y_min = min(rhos_p.min() - err_p.max(), exact_disc_p.min())
    y_max = max(rhos_p.max() + err_p.max(), exact_cont)
    span = max(y_max - y_min, 0.05)
    ax.set_ylim(y_min - 0.14 * span, y_max + 0.16 * span)
    # Etiqueta a la izquierda de P=60 para no invadir la leyenda inferior derecha
    ax.text(FIXED_BEADS - 2.0, y_min - 0.07 * span,
            rf"$P={FIXED_BEADS}$ (sesgo {bias_p60:.1f}%)",
            color="#495057", fontsize=8.3 if compact else 9.0, ha="right", va="bottom")

    # Fórmula de convergencia discreta en modos normales (error poligonal O(1/P))
    if compact:
        beads_formula = r"$\tau = \frac{\beta}{P},\;\; \Delta(\rho_s/\rho) = \mathcal{O}(1/P)$"
        ax.text(0.54, 0.44, beads_formula, transform=ax.transAxes,
                ha="right", va="top", fontsize=8.0, bbox=FORMULA_BOX)
    else:
        beads_formula = (
            r"$\tau = \frac{\beta}{P},\;\; \lambda_m = \frac{4}{\tau}\sin^2\!\left(\frac{\pi m}{M}\right)+\tau\omega^2$"
            + "\n"
            + r"$\langle A_z^2\rangle_k = \sum_{m=1}^{M-1}\frac{\sin^2(2\pi m/M)}{\lambda_m^2}\;\;\Rightarrow\;\;\mathcal{O}(1/P)$"
        )
        ax.text(0.55, 0.42, beads_formula, transform=ax.transAxes,
                ha="right", va="top", fontsize=8.5, bbox=FORMULA_BOX)


def _draw_n_scaling_panel(ax, data_n, compact=False):
    """Dibuja la emergencia colectiva bosónica con N (sin partículas distinguibles/clásicas)."""
    runs_n = sorted(data_n["runs"], key=lambda d: d["N"])
    n_vals = np.array([d["N"] for d in runs_n], dtype=int)
    rhos_n = np.array([d["rho_s"] for d in runs_n], dtype=float)
    err_n = np.array([d["rho_s_err"] for d in runs_n], dtype=float)

    temp_n = data_n["T"]
    p_n = data_n["P"]
    n_grid = np.arange(1, int(n_vals.max()) + 1)
    exact_n_bose = np.array([exact_bose_superfluid(int(nn), temp_n, n_beads=p_n)[0] for nn in n_grid])

    # Número característico N_c donde T_c(N_c) = T: N_c = (pi^2 / 6) * (T / omega)^2
    n_crit = (np.pi ** 2 / 6.0) * (temp_n / OMEGA) ** 2

    ax.plot(n_grid, exact_n_bose, "-", color=COLOR_N16_EXACT, lw=2.2,
            label=rf"Teoría exacta Bose ($P={p_n}$)")
    ax.errorbar(n_vals, rhos_n, yerr=err_n, fmt="o", color=COLOR_N16_PIMC,
                ms=6.0 if compact else 6.8, capsize=3.5, elinewidth=1.4, zorder=5,
                label="Worm PIMC (Bosones)")

    if 1.0 < n_crit < n_vals.max():
        ax.axvline(n_crit, color="#6c757d", lw=1.2, ls=":", alpha=0.9)
        # Ubicar debajo de la leyenda superior izquierda y por encima de la curva en N ~ 4..10
        ax.text(n_crit + 0.7, 0.46,
                rf"$T_c(N)=T$" + "\n" + rf"($N_c \approx {n_crit:.1f}$)",
                color="#495057", fontsize=8.3 if compact else 9.0, va="top")

    # Recuadro con la recurrencia canónica y el umbral colectivo N_c(T) en el cuadrante inferior derecho
    n_formula = (
        r"$Z_N = \frac{1}{N}\sum_{k=1}^{N} z_1(k\beta)\,Z_{N-k}$"
        + "\n"
        + r"$N_c(T) = \frac{\pi^2}{6}\left(\frac{k_B T}{\hbar\omega}\right)^2$"
    )
    ax.text(
        0.97, 0.05, n_formula,
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8.2 if compact else 8.8,
        bbox=FORMULA_BOX,
    )

    ax.set_xlim(0.2, int(n_vals.max()) + 1.2)
    ax.set_ylim(-0.02, max(0.75, exact_n_bose.max() * 1.18))


def plot_convergence_and_n_scaling(data_beads, data_n, copy_overleaf=False):
    """Genera las figuras individuales de convergencia en beads P y escalado colectivo en N."""
    # --- Figura 4: Convergencia de Trotter con beads P ---
    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    _draw_beads_panel(ax, data_beads, compact=False)
    ax.set_xlabel(r"Número de beads $P$")
    ax.set_ylabel(r"Fracción superfluida $\rho_s / \rho$")
    ax.set_title(rf"Convergencia de Trotter con el número de beads ($N={data_beads['N']}$, $T={data_beads['T']:g}$)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94)
    save_figure(fig, DIR_CONV / "04_convergencia_beads_P", copy_overleaf=copy_overleaf)

    # --- Figura 5: Emergencia colectiva con N partículas bosónicas ---
    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    _draw_n_scaling_panel(ax, data_n, compact=False)
    ax.set_xlabel(r"Número de bosones $N$")
    ax.set_ylabel(r"Fracción superfluida $\rho_s / \rho$")
    ax.set_title(rf"Emergencia colectiva de la superfluidez bosónica ($T={data_n['T']:g}$, $P={data_n['P']}$)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94)
    save_figure(fig, DIR_CONV / "05_dependencia_N_particulas", copy_overleaf=copy_overleaf)


def plot_mcmc_diagnostics(mcmc_case, copy_overleaf=False):
    """Figura técnica opcional: convergencia MCMC acumulada y simetría temporal <A_z> = 0."""
    blk_data = np.loadtxt(mcmc_case["blocks_file"], comments="#", ndmin=2)
    blk_data = blk_data[blk_data[:, 1] > 0]
    blocks = blk_data[:, 0]
    samples = blk_data[:, 1]
    rho_blk = blk_data[:, 2]
    a_blk = blk_data[:, 4]

    cum_weights = np.cumsum(samples)
    if blk_data.shape[1] >= 6:
        a2_blk = blk_data[:, 3]
        icl_blk = blk_data[:, 5]
        cum_rho = 4.0 * mcmc_case["T"] * np.cumsum(a2_blk * samples) / np.cumsum(icl_blk * samples)
    else:
        cum_rho = np.cumsum(rho_blk * samples) / cum_weights
    cum_a = np.cumsum(a_blk * samples) / cum_weights
    exact_val, _, _ = exact_bose_superfluid(mcmc_case["N"], mcmc_case["T"], n_beads=mcmc_case["P"])
    burn_idx = int(len(blocks) * DEFAULT_BURN_IN)

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(7.6, 6.2), sharex=True,
        gridspec_kw={"height_ratios": [1.6, 1.0], "hspace": 0.10}
    )
    ax_top.plot(blocks, rho_blk, ".", color="#90e0ef", alpha=0.75, label="Estimación por bloque")
    ax_top.plot(blocks, cum_rho, "-", color=COLOR_N16_PIMC, lw=2.2, label="Estimador acumulado PIMC")
    ax_top.axhline(exact_val, color=COLOR_N16_EXACT, lw=2.0, ls="--",
                   label=rf"Exacta Bose ({exact_val:.4f})")
    if 0 < burn_idx < len(blocks):
        ax_top.axvline(blocks[burn_idx], color="#6c757d", lw=1.1, ls=":", label="Fin burn-in (20%)")
        ax_bot.axvline(blocks[burn_idx], color="#6c757d", lw=1.1, ls=":")
    ax_top.set_ylabel(r"$\rho_s / \rho$")
    ax_top.set_title(
        rf"Diagnóstico MCMC y simetría temporal ($N={mcmc_case['N']}$, $T={mcmc_case['T']:g}$, $P={mcmc_case['P']}$)"
    )
    ax_top.text(
        0.98, 0.94,
        r"$\left(\frac{\rho_s}{\rho}\right)_{\mathrm{acum}} = \frac{4T\sum_b n_b \langle A_z^2\rangle_b}{\sum_b n_b \langle I_{\mathrm{cl}}\rangle_b}$",
        transform=ax_top.transAxes, ha="right", va="top",
        fontsize=8.8, bbox=FORMULA_BOX,
    )
    ax_top.legend(frameon=True, facecolor="white", framealpha=0.92, loc="lower left")

    ax_bot.axhline(0.0, color="black", lw=1.2, ls="--", label=r"Simetría exacta $\langle A_z \rangle = 0$")
    ax_bot.plot(blocks, a_blk, ".", color="#adb5bd", alpha=0.7, label=r"$A_z$ por bloque")
    ax_bot.plot(blocks, cum_a, "-", color=COLOR_CYC_ALL, lw=2.0, label=r"Media acumulada $\langle A_z \rangle$")
    ax_bot.set_xlabel("Bloque de medición")
    ax_bot.set_ylabel(r"Área media $\langle A_z \rangle$")
    ax_bot.legend(frameon=True, facecolor="white", framealpha=0.92, ncol=2, fontsize=8.5)
    save_figure(fig, DIR_DIAG / "06_convergencia_mcmc_y_simetria", copy_overleaf=copy_overleaf)


def plot_dashboard(data_n16, data_n4, data_beads, data_n, copy_overleaf=False):
    """Panel resumen 2x2 tipo publicación (100% bosónico y con P=60 consistente)."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.6))
    ((ax1, ax2), (ax3, ax4)) = axes

    # (a) Dependencia térmica bosónica (N=16 vs N=4, P=60 único)
    _draw_temperature_panel(ax1, data_n16, data_n4, compact=True)
    ax1.set_title(rf"(a) Fracción superfluida bosónica vs $T$ ($P={data_n16['P']}$)")
    ax1.set_xlabel(r"Temperatura $T$ ($\hbar\omega / k_B$)")
    ax1.set_ylabel(r"$\rho_s / \rho$")
    ax1.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.94)

    # (b) Origen microscópico: superfluidez y ciclos largos de permutación (N=16)
    _draw_cycles_vs_temp_panel(ax2, data_n16, compact=True)
    ax2.set_title(rf"(b) Superfluidez y ciclos largos de intercambio ($N={data_n16['N']}$)")
    ax2.set_xlabel(r"Temperatura $T$ ($\hbar\omega / k_B$)")
    ax2.set_ylabel("Fracción")
    ax2.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.94)

    # (c) Convergencia de Trotter con beads P (N=16, T=1.0)
    _draw_beads_panel(ax3, data_beads, compact=True)
    ax3.set_title(rf"(c) Convergencia con beads $P$ ($N={data_beads['N']}$, $T={data_beads['T']:g}$)")
    ax3.set_xlabel(r"Número de beads $P$")
    ax3.set_ylabel(r"$\rho_s / \rho$")
    ax3.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.94)

    # (d) Emergencia colectiva con N bosones (T=1.5, P=60)
    _draw_n_scaling_panel(ax4, data_n, compact=True)
    ax4.set_title(rf"(d) Emergencia colectiva con $N$ bosones ($T={data_n['T']:g}$, $P={data_n['P']}$)")
    ax4.set_xlabel(r"Número de bosones $N$")
    ax4.set_ylabel(r"$\rho_s / \rho$")
    ax4.legend(loc="upper left", fontsize=8.3, frameon=True, facecolor="white", framealpha=0.94)

    fig.suptitle(
        "Fracción Superfluida en Bosones 2D mediante Algoritmo Worm (Trampa Armónica)",
        fontsize=14, fontweight="bold", y=0.992
    )
    # Subtítulo con la fórmula maestra del estimador de área de Sindzingre-Ceperley
    fig.text(
        0.5, 0.955,
        FORMULA_AREA_MAIN,
        ha="center", va="top", fontsize=10.0, color="#222222",
    )
    fig.tight_layout(rect=[0, 0, 1, 0.925])
    save_figure(fig, BASE_OUT / "00_panel_completo_superfluidez", copy_overleaf=copy_overleaf)


# ==============================================================================
# 4. ORQUESTACIÓN PRINCIPAL
# ==============================================================================
def _case_dir(n_particles, temp, n_beads):
    """Nombre único de carpeta para cada punto (N, T, P), permitiendo reutilizar puntos compartidos."""
    return DIR_DATA / f"N{n_particles}_T{temp:g}_P{n_beads}"


def _prepare_output_dirs(include_diagnostics=False):
    """Crea la estructura de carpetas de salida necesaria."""
    dirs = [BASE_OUT, DIR_TEMP, DIR_PERM, DIR_CONV, DIR_DATA]
    if include_diagnostics:
        dirs.append(DIR_DIAG)
    for d in dirs:
        d.mkdir(parents=True, exist_ok=True)


def run_full_campaign(jobs, blck_heating=30, blck=120, n_iter=2000):
    """Ejecuta en paralelo todos los puntos únicos (N, T, P) de la campaña bosónica."""
    exe = get_or_compile_mc()
    base_cfg = (SCRIPT_DIR / "MC.cfg").read_text(encoding="utf-8", errors="ignore")
    t0 = time.time()

    # Recopilar el conjunto deduplicado de simulaciones (N, T, P) necesarias
    unique_specs = []
    seen = set()

    def _add(n_val, t_val, p_val):
        key = (int(n_val), float(t_val), int(p_val))
        if key not in seen:
            seen.add(key)
            unique_specs.append(key)

    for t in TEMPS_N16:
        _add(N_MAIN, t, FIXED_BEADS)
    for t in TEMPS_N4:
        _add(N_SMALL, t, FIXED_BEADS)
    for p in BEADS_LIST:
        _add(BEADS_N, BEADS_T, p)
    for nn in N_SWEEP_LIST:
        _add(nn, N_SWEEP_T, N_SWEEP_P)

    single_thread = jobs > 1
    print("====================================================================")
    print("  ESTUDIO BOSÓNICO DE FRACCIÓN SUPERFLUIDA (WORM PIMC 2D)")
    print("====================================================================")
    print(f"  Puntos únicos (N, T, P): {len(unique_specs)} | Paralelo: jobs={jobs}")
    print(f"  Estadística por punto  : blck_heating={blck_heating}, blck={blck}, Niter={n_iter}")

    results_map = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {
            spec: pool.submit(
                run_pimc_bosonic_case,
                exe,
                base_cfg,
                _case_dir(*spec),
                spec[0],
                spec[1],
                spec[2],
                blck_heating,
                blck,
                n_iter,
                single_thread,
            )
            for spec in unique_specs
        }

        for spec in unique_specs:
            res = futures[spec].result()
            results_map[spec] = res
            ex_val = exact_bose_superfluid(spec[0], spec[1], n_beads=spec[2])[0]
            pull = (res["rho_s"] - ex_val) / max(res["rho_s_err"], 1e-12)
            print(
                f"  N={spec[0]:2d} T={spec[1]:4.2f} P={spec[2]:3d} | "
                f"PIMC={res['rho_s']:.4f}+/-{res['rho_s_err']:.4f} | "
                f"Ex={ex_val:.4f} (z={pull:+.2f}) | "
                f"P(L>=2)={res['P_nontrivial']:.3f} P(L>={res['P_long_threshold']})={res['P_long']:.3f}"
            )

    dataset = {
        "schema_version": 2,
        "temp_n16": {
            "N": N_MAIN,
            "P": FIXED_BEADS,
            "runs": [results_map[(N_MAIN, float(t), FIXED_BEADS)] for t in TEMPS_N16],
        },
        "temp_n4": {
            "N": N_SMALL,
            "P": FIXED_BEADS,
            "runs": [results_map[(N_SMALL, float(t), FIXED_BEADS)] for t in TEMPS_N4],
        },
        "beads_sweep": {
            "N": BEADS_N,
            "T": BEADS_T,
            "runs": [results_map[(BEADS_N, float(BEADS_T), int(p))] for p in BEADS_LIST],
        },
        "n_sweep": {
            "T": N_SWEEP_T,
            "P": N_SWEEP_P,
            "runs": [results_map[(int(nn), float(N_SWEEP_T), N_SWEEP_P)] for nn in N_SWEEP_LIST],
        },
    }
    print(f"\n  Campaña completada en {time.time() - t0:.1f} s.")
    return dataset


def main():
    parser = argparse.ArgumentParser(
        description="Generar gráficos bosónicos de fracción superfluida (Worm PIMC 2D)"
    )
    parser.add_argument(
        "--no-run", action="store_true",
        help="Reutilizar resumen_superfluidez.json existente sin re-ejecutar simulaciones C"
    )
    parser.add_argument(
        "-j", "--jobs", type=int, default=min(8, os.cpu_count() or 1),
        help="Número de simulaciones en paralelo (por defecto: hasta 8 núcleos)"
    )
    parser.add_argument(
        "--copy-overleaf", action="store_true",
        help="Exportar también las figuras a ../overleaf/imágenes/ (desactivado por defecto)"
    )
    parser.add_argument(
        "--diagnostics", action="store_true",
        help="Generar además la figura técnica de convergencia MCMC y simetría <A_z>=0"
    )
    parser.add_argument("--blck-heating", type=int, default=30, help="Bloques de termalización")
    parser.add_argument("--blck", type=int, default=120, help="Bloques de medición")
    parser.add_argument("--niter", type=int, default=2000, help="Iteraciones por bloque")
    args = parser.parse_args()

    if args.jobs < 1:
        parser.error("--jobs debe ser >= 1")

    _prepare_output_dirs(include_diagnostics=args.diagnostics)
    summary_json = DIR_DATA / "resumen_superfluidez.json"

    if args.no_run:
        if not summary_json.is_file():
            raise FileNotFoundError(
                f"No existe {summary_json}. Ejecuta primero sin --no-run para generar la campaña."
            )
        print("[1/2] Cargando datos existentes desde resumen_superfluidez.json...")
        raw_ds = json.loads(summary_json.read_text(encoding="utf-8"))
        if raw_ds.get("schema_version") != 2:
            raise RuntimeError(
                "El resumen_superfluidez.json encontrado corresponde al esquema antiguo (N=4 con noswap). "
                "Ejecuta sin --no-run para generar la nueva campaña bosónica."
            )
        dataset = refresh_dataset_stats(raw_ds)
    else:
        dataset = run_full_campaign(
            jobs=args.jobs,
            blck_heating=args.blck_heating,
            blck=args.blck,
            n_iter=args.niter,
        )
        summary_json.write_text(json.dumps(dataset, indent=2), encoding="utf-8")

    print("\nGenerando figuras científicas en Resultados/Verificacion_Superfluidez/...")
    plot_temperature_dependence(
        dataset["temp_n16"], dataset["temp_n4"], copy_overleaf=args.copy_overleaf
    )
    plot_permutation_cycles(dataset["temp_n16"], copy_overleaf=args.copy_overleaf)
    plot_convergence_and_n_scaling(
        dataset["beads_sweep"], dataset["n_sweep"], copy_overleaf=args.copy_overleaf
    )
    plot_dashboard(
        dataset["temp_n16"],
        dataset["temp_n4"],
        dataset["beads_sweep"],
        dataset["n_sweep"],
        copy_overleaf=args.copy_overleaf,
    )
    if args.diagnostics:
        mcmc_case = next(
            (d for d in dataset["temp_n16"]["runs"] if np.isclose(d["T"], 1.0)),
            dataset["temp_n16"]["runs"][0],
        )
        plot_mcmc_diagnostics(mcmc_case, copy_overleaf=args.copy_overleaf)

    print("\n¡Proceso completado!")


if __name__ == "__main__":
    main()
