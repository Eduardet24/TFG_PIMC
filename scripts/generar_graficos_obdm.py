#!/usr/bin/env python3
r"""
generar_graficos_obdm.py

Generación y análisis completo en 1D y 2D de la Matriz de Densidad de Una Partícula
(OBDM) \rho_1(r, r') = <\Psi^\dagger(r)\Psi(r')> y de la distribución de momentos
n_d(k) medidas con las cadenas abiertas (Sector G) del Algoritmo Worm (PIMC).

Incluye:
  1. Soluciones analíticas exactas en el colectivo canónico para dimensión d = 1, 2, 3:
     - Kernel de Mehler 1D normalizado y expansión en ciclos de permutación (Landsberg/Krauth).
     - Distribución de separación de extremos p_d(s) (semi-gaussiana en 1D, Rayleigh en 2D).
     - Distribución de momentos n_d(k) (transformada de Fourier dual de la OBDM).
  2. Carga de datos con barras de error por bloques (Welford ponderado):
     - outworm_obdm.dat (matriz 2D + incertidumbre por bloques).
     - outworm_obdm_density_z.dat (densidad marginal 1D en Sector Z sobre la misma malla).
     - outworm_obdm_dist.dat (p_d(s) + incertidumbre por bloques).
     - outworm_nk.dat (n_d(k) y R(k)=n_d(k)/n_d(0) + incertidumbre por método delta).
  3. Gráficas de publicación con fórmulas analíticas explícitas, barras de error y
     paneles de residuos estandarizados z = (PIMC - ref) / sigma:
     - 01_obdm_mapa_calor_2d_comparativo.png
     - 02_obdm_cortes_coherencia_cuantica.png (incluye compatibilidad diagonal vs Sector Z)
     - 03_obdm_distribucion_distancia_extremos.png
     - 04_obdm_distribucion_momentos.png
"""

import argparse
import os
import shutil
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)
SCRIPT_DIR = os.path.dirname(_THIS_DIR)

from worm_config import get_n_particles
from pimc_common import read_cfg_value, trapezoid

OUTPUT_DIR = os.path.join(SCRIPT_DIR, "Resultados", "Verificacion_OBDM")
OVERLEAF_IMG_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "overleaf", "imágenes")


def _get_cfg_number(cfg_path, key, default=None):
    if os.path.isfile(cfg_path):
        with open(cfg_path, "r", encoding="utf-8", errors="ignore") as f:
            try:
                return read_cfg_value(f.read(), key)
            except ValueError:
                return default
    return default


# Parámetros físicos por defecto (usados solo si no vienen por CLI ni metadatos)
N_PARTICLES = get_n_particles(os.path.join(SCRIPT_DIR, "MC.cfg"), "WORM_FASE4_PARTICLES")
if N_PARTICLES < 2 and "WORM_PARTICLES" not in os.environ and "WORM_FASE4_PARTICLES" not in os.environ:
    N_PARTICLES = 2
TEMP = _get_cfg_number(os.path.join(SCRIPT_DIR, "MC.cfg"), "T", 0.5)
OMEGA = _get_cfg_number(os.path.join(SCRIPT_DIR, "MC.cfg"), "omega_x", 1.0)


# ==============================================================================
# 1. Modelos Analíticos Exactos (Colectivo Canónico, dimensión arbitraria d)
# ==============================================================================

def canonical_bose_partition_dim(n_particles, temp, omega=OMEGA, dim=2):
    r"""
    Calcula las funciones de partición canónicas exactas Z_m^{(d)}(\beta) para m = 0..N
    bosones no interactuantes en una trampa armónica isótropa d-dimensional mediante
    la recurrencia de Landsberg/Krauth:
      z_d(k\beta) = (1 - exp(-k\beta\omega))^{-d},
      Z_0 = 1,   Z_m = (1/m) \sum_{k=1}^{m} z_d(k\beta) Z_{m-k}.
    """
    if n_particles < 1 or temp <= 0.0 or omega <= 0.0 or dim not in (1, 2, 3):
        raise ValueError(f"Parámetros inválidos: N={n_particles}, T={temp}, omega={omega}, dim={dim}")
    beta = 1.0 / temp
    z_can = np.zeros(n_particles + 1, dtype=float)
    z_can[0] = 1.0
    for m in range(1, n_particles + 1):
        acc = 0.0
        for k in range(1, m + 1):
            q = np.exp(-k * beta * omega)
            z_cyc = 1.0 / (1.0 - q) ** dim
            acc += z_cyc * z_can[m - k]
        z_can[m] = acc / m
    return z_can


def normalized_mehler_1d(x, xp, tau, omega=OMEGA):
    r"""
    Kernel de Mehler unidimensional exacto normalizado a traza unidad (\int dx \tilde{\rho}(x,x) = 1):
      \tilde{\rho}_{HO}(x, x'; \tau') = sqrt(\omega tanh(\omega\tau'/2) / \pi)
        * exp(-[\omega / (2 sinh(\omega\tau'))] * [(x^2 + x'^2) cosh(\omega\tau') - 2 x x']).
    """
    u = tau * omega
    sinh_u = np.sinh(u)
    cosh_u = np.cosh(u)
    tanh_half = np.tanh(0.5 * u)
    pref = np.sqrt(omega * tanh_half / np.pi)
    exponent = -(omega / (2.0 * sinh_u)) * ((x ** 2 + xp ** 2) * cosh_u - 2.0 * x * xp)
    return pref * np.exp(exponent)


def analytical_bose_obdm_1d(x, xp, n_particles, temp, omega=OMEGA, per_particle=False, dim=2):
    r"""
    Matriz de densidad de una partícula 1D (completa en d=1, marginal \int dy \rho_1(x,y;x',y) en d=2)
    para N bosones no interactuantes en una trampa armónica isótropa d-dimensional:
      \rho_1^{Bose}(x, x') = \sum_{k=1}^{N} [z_d(k\beta) Z_{N-k}^{(d)}(\beta) / Z_N^{(d)}(\beta)]
                             * \tilde{\rho}_{HO}(x, x'; k\beta).
    """
    z_can = canonical_bose_partition_dim(n_particles, temp, omega=omega, dim=dim)
    beta = 1.0 / temp

    x_arr, xp_arr = np.broadcast_arrays(
        np.asarray(x, dtype=float), np.asarray(xp, dtype=float)
    )
    val = np.zeros_like(x_arr, dtype=float)

    for k in range(1, n_particles + 1):
        q = np.exp(-k * beta * omega)
        z_cyc = 1.0 / (1.0 - q) ** dim
        weight = z_cyc * z_can[n_particles - k] / z_can[n_particles]
        if per_particle:
            weight /= n_particles
        val += weight * normalized_mehler_1d(x_arr, xp_arr, k * beta, omega=omega)

    if np.ndim(x) == 0 and np.ndim(xp) == 0:
        return float(val)
    return val


def analytical_distinguishable_obdm_1d(x, xp, n_particles, temp, omega=OMEGA, per_particle=False):
    """Matriz de densidad 1D para partículas distinguibles (sin intercambio, k = 1)."""
    beta = 1.0 / temp
    norm = 1.0 if per_particle else float(n_particles)
    return norm * normalized_mehler_1d(x, xp, beta, omega=omega)


def _endpoint_separation_pdf_single_cycle(s_vals, sigma2, dim):
    """PDF condicional p_d(s | k) de la separación radial s = |r_ira - r_masha| en dimensión d."""
    if dim == 1:
        # En 1D, s = |z_1 - z_2| >= 0 sigue una distribución semi-gaussiana
        return np.sqrt(2.0 / (np.pi * sigma2)) * np.exp(-s_vals ** 2 / (2.0 * sigma2))
    if dim == 2:
        # En 2D, s = |r_1 - r_2| >= 0 sigue una distribución de Rayleigh
        return (s_vals / sigma2) * np.exp(-s_vals ** 2 / (2.0 * sigma2))
    # En 3D, distribución tipo Maxwell-Boltzmann (\chi_3)
    return np.sqrt(2.0 / np.pi) * (s_vals ** 2 / (sigma2 ** 1.5)) * np.exp(-s_vals ** 2 / (2.0 * sigma2))


def analytical_bose_endpoint_dist(s_vals, n_particles, temp, omega=OMEGA, tau=0.0, dim=2):
    r"""
    Distribución analítica de la separación espacial s = |r_ira - r_masha| en el sector G
    (gap == 1, tiempo efectivo u_k = \omega (k\beta - \tau)) para N bosones en trampa armónica dD.
    """
    z_can = canonical_bose_partition_dim(n_particles, temp, omega=omega, dim=dim)
    beta = 1.0 / temp
    s_arr = np.asarray(s_vals, dtype=float)
    p_s = np.zeros_like(s_arr, dtype=float)
    w_sum = 0.0
    for k in range(1, n_particles + 1):
        q = np.exp(-k * beta * omega)
        z_cyc = 1.0 / (1.0 - q) ** dim
        u_eff = max(k * beta - tau, 1e-6) * omega
        # En dimensión d, la integral \iint d^d r1 d^d r2 \rho_HO^(d) aporta tanh(u_eff/2)^{d/2}
        weight = z_cyc * (z_can[n_particles - k] / z_can[n_particles]) * (np.tanh(0.5 * u_eff) ** (0.5 * dim))
        sigma2 = 2.0 * np.tanh(0.5 * u_eff) / omega
        w_sum += weight
        p_s += weight * _endpoint_separation_pdf_single_cycle(s_arr, sigma2, dim)
    return p_s / w_sum if w_sum > 0.0 else p_s


def analytical_distinguishable_endpoint_dist(s_vals, temp, omega=OMEGA, tau=0.0, dim=2):
    """Distribución de separación espacial s en dimensión d para partículas distinguibles (k = 1)."""
    beta = 1.0 / temp
    u_eff = max(beta - tau, 1e-6) * omega
    sigma2 = 2.0 * np.tanh(0.5 * u_eff) / omega
    return _endpoint_separation_pdf_single_cycle(np.asarray(s_vals, dtype=float), sigma2, dim)


def analytical_bose_nk(k_vals, n_particles, temp, omega=OMEGA, dim=2, tau=0.0):
    r"""
    Distribución de momentos canónica exacta n_d(k) (convención \int d^d k n_d(k) = N)
    para N bosones no interactuantes en trampa armónica isótropa d-dimensional:
      n_d^{Bose}(k) = \sum_{l=1}^{N} [z_d(l\beta) Z_{N-l}^{(d)}(\beta) / Z_N^{(d)}(\beta)]
                      * [tanh(\omega u_l / 2) / (\pi\omega)]^{d/2}
                      * exp(-[tanh(\omega u_l / 2) / \omega] * k^2).
    """
    z_can = canonical_bose_partition_dim(n_particles, temp, omega=omega, dim=dim)
    beta = 1.0 / temp
    k_arr = np.asarray(k_vals, dtype=float)
    nk = np.zeros_like(k_arr, dtype=float)
    for l_cyc in range(1, n_particles + 1):
        q = np.exp(-l_cyc * beta * omega)
        z_cyc = 1.0 / (1.0 - q) ** dim
        weight = z_cyc * z_can[n_particles - l_cyc] / z_can[n_particles]
        u_eff = max(l_cyc * beta - tau, 1e-6) * omega
        alpha = np.tanh(0.5 * u_eff) / omega
        pref = (alpha / np.pi) ** (0.5 * dim)
        nk += weight * pref * np.exp(-alpha * k_arr ** 2)
    return nk


def analytical_distinguishable_nk(k_vals, n_particles, temp, omega=OMEGA, dim=2, tau=0.0):
    """Distribución de momentos n_d(k) para partículas distinguibles (k = 1)."""
    beta = 1.0 / temp
    k_arr = np.asarray(k_vals, dtype=float)
    u_eff = max(beta - tau, 1e-6) * omega
    alpha = np.tanh(0.5 * u_eff) / omega
    pref = (alpha / np.pi) ** (0.5 * dim)
    return float(n_particles) * pref * np.exp(-alpha * k_arr ** 2)


# ==============================================================================
# 2. Carga de Datos PIMC (con barras de error por bloques)
# ==============================================================================

def _parse_kv_header(line):
    """Parsea cabeceras tipo '# key1: val1 key2: val2 ...' o '# key1=val1 ...'."""
    meta = {}
    cleaned = line.lstrip("#").strip()
    tokens = cleaned.split()
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        if "=" in tok:
            k, v = tok.split("=", 1)
            k = k.rstrip(":")
            i += 1
        elif tok.endswith(":") and i + 1 < len(tokens):
            k = tok.rstrip(":")
            v = tokens[i + 1]
            i += 2
        else:
            i += 1
            continue
        try:
            if v.isdigit() or (v.startswith("-") and v[1:].isdigit()):
                meta[k] = int(v)
            else:
                meta[k] = float(v)
        except ValueError:
            meta[k] = v
    return meta


def _symmetrize_if_needed(matrix):
    if not np.array_equal(matrix, matrix.T):
        return 0.5 * (matrix + matrix.T)
    return matrix


def load_worm_obdm_data(data_path):
    """
    Lee outworm_obdm.dat (compatible con 4 columnas legadas y 5 columnas con rho1_err).
    Devuelve x_vals, matrix_norm, matrix_counts, metadata (incluyendo 'matrix_err' en metadata).
    """
    if not os.path.isfile(data_path):
        raise FileNotFoundError(f"No se encontró el fichero de datos: {data_path}")

    metadata = {}
    with open(data_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("#") and ("grid:" in line or "dim:" in line):
                metadata.update(_parse_kv_header(line))
                if "grid" in metadata:
                    break

    grid_size = int(metadata.get("grid", 100))
    min_x = float(metadata.get("min", -3.5))
    max_x = float(metadata.get("max", 3.5))
    step = float(metadata.get("step", (max_x - min_x) / grid_size))

    raw_data = np.loadtxt(data_path, comments="#", dtype=float, ndmin=2)
    if raw_data.size == 0:
        raise ValueError(f"El fichero {data_path} no contiene datos numéricos")

    x_vals = np.linspace(min_x + 0.5 * step, max_x - 0.5 * step, grid_size)
    matrix_counts = np.zeros((grid_size, grid_size), dtype=float)
    matrix_norm = np.zeros((grid_size, grid_size), dtype=float)
    matrix_err = np.zeros((grid_size, grid_size), dtype=float)

    if (
        raw_data.shape[1] >= 3
        and raw_data.shape[0] == grid_size * grid_size
        and np.allclose(raw_data[:, 0], np.repeat(x_vals, grid_size), atol=1e-4 * max(step, 1e-6), rtol=0.0)
        and np.allclose(raw_data[:, 1], np.tile(x_vals, grid_size), atol=1e-4 * max(step, 1e-6), rtol=0.0)
    ):
        matrix_counts = _symmetrize_if_needed(raw_data[:, 2].reshape(grid_size, grid_size).copy())
        if raw_data.shape[1] >= 4:
            matrix_norm = _symmetrize_if_needed(raw_data[:, 3].reshape(grid_size, grid_size).copy())
        if raw_data.shape[1] >= 5:
            matrix_err = _symmetrize_if_needed(raw_data[:, 4].reshape(grid_size, grid_size).copy())
    elif raw_data.shape[1] >= 3:
        ix = np.floor((raw_data[:, 0] - min_x) / step).astype(int)
        ixp = np.floor((raw_data[:, 1] - min_x) / step).astype(int)
        valid = (ix >= 0) & (ix < grid_size) & (ixp >= 0) & (ixp < grid_size)
        ix_v, ixp_v = ix[valid], ixp[valid]
        matrix_counts[ix_v, ixp_v] = raw_data[valid, 2]
        matrix_counts = _symmetrize_if_needed(matrix_counts)
        if raw_data.shape[1] >= 4:
            matrix_norm[ix_v, ixp_v] = raw_data[valid, 3]
            matrix_norm = _symmetrize_if_needed(matrix_norm)
        if raw_data.shape[1] >= 5:
            matrix_err[ix_v, ixp_v] = raw_data[valid, 4]
            matrix_err = _symmetrize_if_needed(matrix_err)

    n_part = int(metadata.get("N", N_PARTICLES))
    raw_trace_integral = float(np.sum(np.diag(matrix_counts)) * step)
    if raw_data.shape[1] < 4 and raw_trace_integral > 0.0:
        matrix_norm = matrix_counts * (float(n_part) / raw_trace_integral)

    metadata["raw_trace_integral"] = raw_trace_integral
    metadata["trace_integral"] = float(np.sum(np.diag(matrix_norm)) * step)
    metadata["matrix_err"] = matrix_err
    return x_vals, matrix_norm, matrix_counts, metadata


def load_worm_density_z_data(density_path):
    """Lee outworm_obdm_density_z.dat (densidad marginal 1D del Sector Z). Devuelve x, n_z, n_z_err, meta."""
    if not density_path or not os.path.isfile(density_path):
        return None, None, None, {}
    meta = {}
    with open(density_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("#") and ("grid:" in line or "dim:" in line):
                meta.update(_parse_kv_header(line))
    raw = np.loadtxt(density_path, comments="#", dtype=float, ndmin=2)
    if raw.size == 0 or raw.shape[1] < 3:
        return None, None, None, meta
    x_vals = raw[:, 0]
    n_z = raw[:, 2]
    n_z_err = raw[:, 3] if raw.shape[1] >= 4 else np.zeros_like(n_z)
    return x_vals, n_z, n_z_err, meta


def load_worm_dist_data(dist_path):
    """Lee outworm_obdm_dist.dat. Devuelve s_vals, p_s, p_s_err, meta."""
    if not dist_path or not os.path.isfile(dist_path):
        return None, None, None, {}
    meta = {}
    with open(dist_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("#") and ("samples=" in line or "dim=" in line):
                meta.update(_parse_kv_header(line))
    raw = np.loadtxt(dist_path, comments="#", dtype=float, ndmin=2)
    if raw.size == 0:
        return None, None, None, meta
    s_vals = raw[:, 0]
    p_s = raw[:, 2] if raw.shape[1] >= 3 else raw[:, 1]
    p_s_err = raw[:, 3] if raw.shape[1] >= 4 else np.zeros_like(p_s)
    return s_vals, p_s, p_s_err, meta


def load_worm_nk_data(nk_path):
    """Lee outworm_nk.dat. Devuelve k_vals, R_k, R_err, nk, nk_err, meta."""
    if not nk_path or not os.path.isfile(nk_path):
        return None, None, None, None, None, {}
    meta = {}
    with open(nk_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("#") and ("grid:" in line or "dim:" in line):
                meta.update(_parse_kv_header(line))
    raw = np.loadtxt(nk_path, comments="#", dtype=float, ndmin=2)
    if raw.size == 0 or raw.shape[1] < 5:
        return None, None, None, None, None, meta
    return raw[:, 0], raw[:, 1], raw[:, 2], raw[:, 3], raw[:, 4], meta


def _find_local_param(data_dir, keys):
    candidates = [
        ("MC.cfg local", os.path.join(data_dir, "MC.cfg")),
        ("MC.log local", os.path.join(data_dir, "MC.log")),
        ("outworm_superfluid.dat", os.path.join(data_dir, "outworm_superfluid.dat")),
    ]
    if os.path.abspath(data_dir) != os.path.abspath(SCRIPT_DIR):
        candidates.extend([
            ("sim_run/MC.cfg", os.path.join(data_dir, "sim_run", "MC.cfg")),
            ("sim_run/MC.log", os.path.join(data_dir, "sim_run", "MC.log")),
        ])
    for label, path in candidates:
        for key in keys:
            val = _get_cfg_number(path, key)
            if val is not None:
                return val, f"{label} ({path})"
    return None, None


def resolve_obdm_parameters(data_dir, metadata, temp=None, n_particles=None, omega=None, dim=None):
    """Resuelve (N, T, omega, dim) priorizando: CLI -> cabecera outworm_obdm.dat -> local -> raíz."""
    sources = {}

    if n_particles is not None:
        resolved_n = int(n_particles)
        sources["N"] = "CLI"
    elif "N" in metadata:
        resolved_n = int(metadata["N"])
        sources["N"] = "cabecera outworm_obdm.dat"
    else:
        local_n, src_n = _find_local_param(data_dir, ("N",))
        resolved_n = int(local_n) if local_n is not None else N_PARTICLES
        sources["N"] = src_n if local_n is not None else "MC.cfg raíz (fallback)"

    if temp is not None:
        resolved_t = float(temp)
        sources["T"] = "CLI"
    elif "T" in metadata:
        resolved_t = float(metadata["T"])
        sources["T"] = "cabecera outworm_obdm.dat"
    else:
        local_t, src_t = _find_local_param(data_dir, ("T",))
        resolved_t = float(local_t) if local_t is not None else float(TEMP)
        sources["T"] = src_t if local_t is not None else "MC.cfg raíz (fallback)"

    if omega is not None:
        resolved_omega = float(omega)
        sources["omega"] = "CLI"
    elif "omega" in metadata:
        resolved_omega = float(metadata["omega"])
        sources["omega"] = "cabecera outworm_obdm.dat"
    else:
        local_omega, src_omega = _find_local_param(data_dir, ("omega_x", "omega_z"))
        resolved_omega = float(local_omega) if local_omega is not None else float(OMEGA)
        sources["omega"] = src_omega if local_omega is not None else "MC.cfg raíz (fallback)"

    if dim is not None:
        resolved_dim = int(dim)
        sources["dim"] = "CLI"
    elif "dim" in metadata:
        resolved_dim = int(metadata["dim"])
        sources["dim"] = "cabecera outworm_obdm.dat"
    else:
        resolved_dim = 2
        sources["dim"] = "defecto (2D)"

    if resolved_n < 1 or resolved_t <= 0.0 or resolved_omega <= 0.0 or resolved_dim not in (1, 2, 3):
        raise ValueError(
            f"Parámetros inválidos: N={resolved_n}, T={resolved_t}, omega={resolved_omega}, dim={resolved_dim}"
        )

    return resolved_n, resolved_t, resolved_omega, resolved_dim, sources


# ==============================================================================
# 3. Utilidades de Formato y Diagnóstico Estadístico
# ==============================================================================

def _coord_symbol(dim):
    return "z" if dim == 1 else "x"


def _compute_reduced_chi2(vals, ref, errs, mask=None):
    """Calcula chi^2 reducido (chi^2 / dof) sobre puntos con error positivo."""
    v = np.asarray(vals, dtype=float)
    r = np.asarray(ref, dtype=float)
    e = np.asarray(errs, dtype=float)
    valid = np.isfinite(v) & np.isfinite(r) & np.isfinite(e) & (e > 0.0)
    if mask is not None:
        valid &= np.asarray(mask, dtype=bool)
    dof = int(np.sum(valid))
    if dof == 0:
        return np.nan, 0
    z = (v[valid] - r[valid]) / e[valid]
    return float(np.mean(z ** 2)), dof


def _save_and_sync_figure(fig, save_dir, filename, copy_overleaf=False):
    os.makedirs(save_dir, exist_ok=True)
    out_file = os.path.join(save_dir, filename)
    fig.savefig(out_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  -> Guardado: {out_file}")

    if copy_overleaf and os.path.exists(OVERLEAF_IMG_DIR):
        shutil.copy2(out_file, os.path.join(OVERLEAF_IMG_DIR, filename))
    return out_file


def _obdm_formula_caption(dim, n_particles, temp, omega, tau=None, blocks=None):
    c = _coord_symbol(dim)
    if dim == 1:
        def_str = rf"$\rho_1({c},{c}')$"
        z_str = r"$z_{1\mathrm{D}}(k\beta)=(1-e^{-k\beta\omega})^{-1}$"
    else:
        def_str = rf"$\rho_1^{{(1\mathrm{{D}})}}({c},{c}')=\int dy\,\rho_1(x,y;x',y)$"
        z_str = rf"$z_{{{dim}\mathrm{{D}}}}(k\beta)=(1-e^{{-k\beta\omega}})^{{-{dim}}}$"
    extra = f", $N={n_particles}$, $T={temp:g}$, $\\omega={omega:g}$"
    if tau is not None and tau > 0:
        extra += rf", $\tau={tau:.4f}$"
    if blocks is not None and blocks > 0:
        extra += f", bloques={int(blocks)}"
    return (
        rf"Ref. analítica ({dim}D Bose canónico, Mehler): "
        rf"{def_str} $= \sum_{{k=1}}^{{N}} \frac{{z_{{{dim}\mathrm{{D}}}}(k\beta) Z_{{N-k}}}}{{Z_N}}\tilde{{\rho}}_{{\mathrm{{HO}}}}({c},{c}';k\beta)$"
        rf" con {z_str}" + extra
    )


# ==============================================================================
# 4. Generación de Gráficos de Publicación (1D y 2D)
# ==============================================================================

def generar_mapa_calor_obdm(
    x_vals,
    pimc_matrix,
    n_particles=N_PARTICLES,
    temp=TEMP,
    save_dir=OUTPUT_DIR,
    omega=OMEGA,
    copy_overleaf=False,
    dim=2,
    pimc_err=None,
    tau=None,
    blocks=None,
):
    """
    Panel comparativo 2D de la OBDM:
      [1] PIMC Worm (Sector G, gap == 1)
      [2] Analítico Bose Canónico (expansión en ciclos de Mehler)
      [3] Residuo estandarizado z = (PIMC - Bose) / sigma si hay error por bloques,
          o residuo absoluto con RMS anotado.
    """
    c = _coord_symbol(dim)
    X, XP = np.meshgrid(x_vals, x_vals)
    bose_exact = analytical_bose_obdm_1d(X, XP, n_particles, temp, omega=omega, dim=dim)
    diff_matrix = pimc_matrix - bose_exact

    vmax = max(float(np.max(pimc_matrix)), float(np.max(bose_exact)))
    half_step = 0.5 * (x_vals[1] - x_vals[0])
    extent = [x_vals[0] - half_step, x_vals[-1] + half_step,
              x_vals[0] - half_step, x_vals[-1] + half_step]

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4), constrained_layout=True)

    # Panel 1: PIMC
    im0 = axes[0].imshow(pimc_matrix.T, extent=extent, origin="lower", cmap="viridis", vmin=0.0, vmax=vmax)
    axes[0].set_title(rf"$\rho_1({c}, {c}')$ — PIMC Worm ({dim}D, Sector G)", fontsize=11.5, fontweight="bold")
    axes[0].set_xlabel(rf"Posición ${c}$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10.5)
    axes[0].set_ylabel(rf"Posición ${c}'$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10.5)
    fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04)

    # Panel 2: Analítico Bose
    im1 = axes[1].imshow(bose_exact.T, extent=extent, origin="lower", cmap="viridis", vmin=0.0, vmax=vmax)
    axes[1].set_title(rf"$\rho_1({c}, {c}')$ — Analítico Bose Canónico ({dim}D)", fontsize=11.5, fontweight="bold")
    axes[1].set_xlabel(rf"Posición ${c}$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10.5)
    axes[1].set_ylabel(rf"Posición ${c}'$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10.5)
    fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.04)

    # Panel 3: Residuos (estandarizados si hay sigma > 0, o absolutos)
    mask_roi = (np.abs(X) <= 2.5) & (np.abs(XP) <= 2.5)
    rms_abs = float(np.sqrt(np.mean(diff_matrix[mask_roi] ** 2)))
    has_err = pimc_err is not None and np.any(pimc_err > 0.0)
    if has_err:
        z_map = np.zeros_like(diff_matrix)
        valid_e = (pimc_err > 0.0) & (bose_exact > 0.02 * vmax)
        z_map[valid_e] = diff_matrix[valid_e] / pimc_err[valid_e]
        mean_sigma = float(np.mean(pimc_err[valid_e])) if np.any(valid_e) else 0.0
        chi2_red, _ = _compute_reduced_chi2(pimc_matrix, bose_exact, pimc_err, mask=valid_e)
        im2 = axes[2].imshow(z_map.T, extent=extent, origin="lower", cmap="coolwarm", vmin=-4.0, vmax=4.0)
        axes[2].set_title(
            rf"Residuo estandarizado $z = (\rho_1^{{\mathrm{{PIMC}}}} - \rho_1^{{\mathrm{{Bose}}}})/\sigma$",
            fontsize=11.0, fontweight="bold",
        )
        axes[2].text(
            0.03, 0.97,
            f"RMS(|Δρ₁|, |{c}|≤2.5) = {rms_abs:.3e}\n"
            f"⟨σ⟩ (región activa) = {mean_sigma:.3e}\n"
            f"χ²/dof = {chi2_red:.2f}",
            transform=axes[2].transAxes, va="top", ha="left", fontsize=8.8,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", alpha=0.88, edgecolor="#888888"),
        )
    else:
        max_err = max(float(np.max(np.abs(diff_matrix))), 1e-4)
        im2 = axes[2].imshow(diff_matrix.T, extent=extent, origin="lower", cmap="coolwarm", vmin=-max_err, vmax=max_err)
        axes[2].set_title(r"Residuo: $\rho_1^{\mathrm{PIMC}} - \rho_1^{\mathrm{Bose}}$", fontsize=11.5, fontweight="bold")

    axes[2].set_xlabel(rf"Posición ${c}$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10.5)
    axes[2].set_ylabel(rf"Posición ${c}'$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10.5)
    fig.colorbar(im2, ax=axes[2], fraction=0.046, pad=0.04)

    fig.suptitle(
        _obdm_formula_caption(dim, n_particles, temp, omega, tau=tau, blocks=blocks),
        fontsize=10.2,
    )
    return _save_and_sync_figure(
        fig, save_dir, "01_obdm_mapa_calor_2d_comparativo.png", copy_overleaf=copy_overleaf
    )


def _plot_residual_panel(ax, x, z, mask, ylabel=r"$z$ [$\sigma$]", label=None, color="#0055aa"):
    """Dibuja subpanel inferior de residuos estandarizados con bandas +-1 sigma y +-3 sigma."""
    ax.axhspan(-3.0, 3.0, color="#eef2f7", alpha=0.9, zorder=0)
    ax.axhspan(-1.0, 1.0, color="#dce6f2", alpha=0.9, zorder=0)
    ax.axhline(0.0, color="crimson", lw=1.0, zorder=1)
    ax.axhline(3.0, color="#888888", ls="--", lw=0.8, zorder=1)
    ax.axhline(-3.0, color="#888888", ls="--", lw=0.8, zorder=1)
    if np.any(mask):
        ax.plot(x[mask], np.clip(z[mask], -4.5, 4.5), "o", color=color, markersize=3.0, alpha=0.85, label=label, zorder=3)
    ax.set_ylim(-4.5, 4.5)
    ax.set_yticks([-3, 0, 3])
    ax.set_ylabel(ylabel, fontsize=9)
    ax.grid(True, linestyle=":", alpha=0.45)


def generar_cortes_obdm(
    x_vals,
    pimc_matrix,
    n_particles=N_PARTICLES,
    temp=TEMP,
    save_dir=OUTPUT_DIR,
    omega=OMEGA,
    copy_overleaf=False,
    dim=2,
    pimc_err=None,
    z_dens_x=None,
    z_dens_vals=None,
    z_dens_err=None,
    tau=None,
    blocks=None,
):
    """
    Genera cortes 1D de la matriz densidad con barras de error por bloques y residuos estandarizados:
      Panel A: Diagonal local rho_1(x, x) (Sector G) vs densidad espacial n_Z(x) (Sector Z) vs Analítico.
      Panel B: Corte anti-diagonal rho_1(x, -x) (coherencia cuántica simétrica).
      Panel C: Coherencia espacial respecto al origen rho_1(x, 0).
    """
    c = _coord_symbol(dim)
    err_mat = pimc_err if pimc_err is not None else np.zeros_like(pimc_matrix)

    diag_pimc = np.diag(pimc_matrix)
    diag_err = np.diag(err_mat)
    diag_bose = analytical_bose_obdm_1d(x_vals, x_vals, n_particles, temp, omega=omega, dim=dim)
    diag_dist = analytical_distinguishable_obdm_1d(x_vals, x_vals, n_particles, temp, omega=omega)

    antidiag_pimc = np.diag(np.fliplr(pimc_matrix))
    antidiag_err = np.diag(np.fliplr(err_mat))
    antidiag_bose = analytical_bose_obdm_1d(x_vals, -x_vals, n_particles, temp, omega=omega, dim=dim)
    antidiag_dist = analytical_distinguishable_obdm_1d(x_vals, -x_vals, n_particles, temp, omega=omega)

    if 0.0 <= x_vals[0]:
        cut_center_pimc = pimc_matrix[:, 0]
        cut_center_err = err_mat[:, 0]
    elif 0.0 >= x_vals[-1]:
        cut_center_pimc = pimc_matrix[:, -1]
        cut_center_err = err_mat[:, -1]
    else:
        hi = int(np.searchsorted(x_vals, 0.0))
        lo = hi - 1
        w = (0.0 - x_vals[lo]) / (x_vals[hi] - x_vals[lo])
        cut_center_pimc = (1.0 - w) * pimc_matrix[:, lo] + w * pimc_matrix[:, hi]
        cut_center_err = np.sqrt(((1.0 - w) * err_mat[:, lo]) ** 2 + (w * err_mat[:, hi]) ** 2)

    zeros_x = np.zeros_like(x_vals)
    cut_center_bose = analytical_bose_obdm_1d(x_vals, zeros_x, n_particles, temp, omega=omega, dim=dim)
    cut_center_dist = analytical_distinguishable_obdm_1d(x_vals, zeros_x, n_particles, temp, omega=omega)

    fig = plt.figure(figsize=(17.0, 6.6), constrained_layout=True)
    gs = GridSpec(2, 3, height_ratios=[3.2, 1.15], figure=fig)

    ax_top = [fig.add_subplot(gs[0, col]) for col in range(3)]
    ax_bot = [fig.add_subplot(gs[1, col], sharex=ax_top[col]) for col in range(3)]

    # --- Panel A: Diagonal local vs Densidad Sector Z ---
    ax_top[0].plot(x_vals, diag_bose, color="crimson", lw=2.2, label="Analítico Bose Canónico", zorder=2)
    ax_top[0].plot(x_vals, diag_dist, color="black", ls="--", lw=1.7, label="Distinguibles ($k=1$)", zorder=1)
    has_zdens = z_dens_x is not None and z_dens_vals is not None and len(z_dens_x) == len(x_vals)
    if has_zdens:
        z_err_arr = z_dens_err if z_dens_err is not None else np.zeros_like(z_dens_vals)
        ax_top[0].fill_between(
            z_dens_x, z_dens_vals - z_err_arr, z_dens_vals + z_err_arr,
            color="#2ca02c", alpha=0.28, zorder=2.5,
        )
        ax_top[0].plot(
            z_dens_x, z_dens_vals, "-", color="#1b7a1b", lw=1.6,
            label=rf"Densidad Sector $Z$: $n_Z({c})\pm\sigma$", zorder=2.8,
        )
    ax_top[0].errorbar(
        x_vals, diag_pimc, yerr=diag_err, fmt="o", color="#0055aa",
        markersize=3.6, elinewidth=1.0, capsize=2.0, alpha=0.9,
        label=rf"Diagonal OBDM (Sector $G$): $\rho_1({c},{c})\pm\sigma$", zorder=4,
    )
    ax_top[0].set_title(rf"Diagonal Local vs. Densidad: $\rho_1({c},{c}) = n({c})$", fontsize=11, fontweight="bold")
    ax_top[0].set_ylabel(rf"Densidad $\rho_1({c}, {c})$", fontsize=10)
    y_max_a = max(float(np.max(diag_bose)), float(np.max(diag_pimc + diag_err)))
    ax_top[0].set_ylim(-0.04 * y_max_a, 1.32 * y_max_a)
    ax_top[0].legend(fontsize=8.2, loc="upper right", framealpha=0.92)
    ax_top[0].grid(True, linestyle=":", alpha=0.5)

    # Subpanel A: compatibilidad directa Sector G (diagonal) vs Sector Z (densidad)
    if has_zdens:
        z_err_arr = z_dens_err if z_dens_err is not None else np.zeros_like(z_dens_vals)
        comb_err = np.sqrt(diag_err ** 2 + z_err_arr ** 2)
        mask_a = (diag_err > 0.0) & (comb_err > 0.0) & (diag_bose > 0.02 * np.max(diag_bose))
        z_a = np.zeros_like(x_vals)
        z_a[mask_a] = (diag_pimc[mask_a] - z_dens_vals[mask_a]) / comb_err[mask_a]
        chi2_gz, dof_gz = _compute_reduced_chi2(diag_pimc, z_dens_vals, comb_err, mask=mask_a)
        _plot_residual_panel(ax_bot[0], x_vals, z_a, mask_a, ylabel=r"$(\rho_1 - n_Z)/\sigma_{\mathrm{comb}}$", color="#1b7a1b")
        ax_bot[0].text(
            0.03, 0.90, rf"$\chi^2/\mathrm{{dof}}\,(G\;\mathrm{{vs}}\;Z) = {chi2_gz:.2f}$ ({dof_gz} bins)",
            transform=ax_bot[0].transAxes, va="top", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.85, edgecolor="none"),
        )
    else:
        mask_a = (diag_err > 0.0) & (diag_bose > 0.02 * np.max(diag_bose))
        z_a = np.zeros_like(x_vals)
        z_a[mask_a] = (diag_pimc[mask_a] - diag_bose[mask_a]) / diag_err[mask_a]
        chi2_a, dof_a = _compute_reduced_chi2(diag_pimc, diag_bose, diag_err, mask=mask_a)
        _plot_residual_panel(ax_bot[0], x_vals, z_a, mask_a, color="#0055aa")
        ax_bot[0].text(0.03, 0.90, rf"$\chi^2/\mathrm{{dof}} = {chi2_a:.2f}$", transform=ax_bot[0].transAxes, va="top", fontsize=8.2)
    ax_bot[0].set_xlabel(rf"Posición ${c}$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10)

    # --- Panel B: Anti-diagonal rho_1(x, -x) ---
    ax_top[1].plot(x_vals, antidiag_bose, color="crimson", lw=2.2, label="Analítico Bose Canónico", zorder=2)
    ax_top[1].plot(x_vals, antidiag_dist, color="black", ls="--", lw=1.7, label="Distinguibles ($k=1$)", zorder=1)
    ax_top[1].errorbar(
        x_vals, antidiag_pimc, yerr=antidiag_err, fmt="s", color="darkorange",
        markersize=3.5, elinewidth=1.0, capsize=2.0, alpha=0.9,
        label=rf"PIMC Worm $\pm\sigma$", zorder=3,
    )
    ax_top[1].set_title(rf"Coherencia Anti-diagonal: $\rho_1({c}, -{c})$", fontsize=11, fontweight="bold")
    ax_top[1].set_ylabel(rf"Coherencia $\rho_1({c}, -{c})$", fontsize=10)
    ax_top[1].legend(fontsize=8.5, loc="upper right")
    ax_top[1].grid(True, linestyle=":", alpha=0.5)

    mask_b = (antidiag_err > 0.0) & (antidiag_bose > 0.02 * np.max(antidiag_bose))
    z_b = np.zeros_like(x_vals)
    z_b[mask_b] = (antidiag_pimc[mask_b] - antidiag_bose[mask_b]) / antidiag_err[mask_b]
    chi2_b, dof_b = _compute_reduced_chi2(antidiag_pimc, antidiag_bose, antidiag_err, mask=mask_b)
    _plot_residual_panel(ax_bot[1], x_vals, z_b, mask_b, ylabel=r"$(\mathrm{PIMC}-\mathrm{Bose})/\sigma$", color="darkorange")
    ax_bot[1].text(
        0.03, 0.90, rf"$\chi^2/\mathrm{{dof}} = {chi2_b:.2f}$ ({dof_b} bins)",
        transform=ax_bot[1].transAxes, va="top", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.85, edgecolor="none"),
    )
    ax_bot[1].set_xlabel(rf"Posición ${c}$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10)

    # --- Panel C: Corte con el centro rho_1(x, 0) ---
    ax_top[2].plot(x_vals, cut_center_bose, color="crimson", lw=2.2, label="Analítico Bose Canónico", zorder=2)
    ax_top[2].plot(x_vals, cut_center_dist, color="black", ls="--", lw=1.7, label="Distinguibles ($k=1$)", zorder=1)
    ax_top[2].errorbar(
        x_vals, cut_center_pimc, yerr=cut_center_err, fmt="^", color="purple",
        markersize=3.6, elinewidth=1.0, capsize=2.0, alpha=0.9,
        label=rf"PIMC Worm $\pm\sigma$", zorder=3,
    )
    ax_top[2].set_title(rf"Coherencia con el Centro: $\rho_1({c}, 0)$", fontsize=11, fontweight="bold")
    ax_top[2].set_ylabel(rf"Amplitud $\rho_1({c}, 0)$", fontsize=10)
    ax_top[2].legend(fontsize=8.5, loc="upper right")
    ax_top[2].grid(True, linestyle=":", alpha=0.5)

    mask_c = (cut_center_err > 0.0) & (cut_center_bose > 0.02 * np.max(cut_center_bose))
    z_c = np.zeros_like(x_vals)
    z_c[mask_c] = (cut_center_pimc[mask_c] - cut_center_bose[mask_c]) / cut_center_err[mask_c]
    chi2_c, dof_c = _compute_reduced_chi2(cut_center_pimc, cut_center_bose, cut_center_err, mask=mask_c)
    _plot_residual_panel(ax_bot[2], x_vals, z_c, mask_c, ylabel=r"$(\mathrm{PIMC}-\mathrm{Bose})/\sigma$", color="purple")
    ax_bot[2].text(
        0.03, 0.90, rf"$\chi^2/\mathrm{{dof}} = {chi2_c:.2f}$ ({dof_c} bins)",
        transform=ax_bot[2].transAxes, va="top", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.85, edgecolor="none"),
    )
    ax_bot[2].set_xlabel(rf"Posición ${c}$ [$a_{{\mathrm{{ho}}}}$]", fontsize=10)

    for ax in ax_top:
        plt.setp(ax.get_xticklabels(), visible=False)

    fig.suptitle(
        _obdm_formula_caption(dim, n_particles, temp, omega, tau=tau, blocks=blocks),
        fontsize=10.2,
    )
    return _save_and_sync_figure(
        fig, save_dir, "02_obdm_cortes_coherencia_cuantica.png", copy_overleaf=copy_overleaf
    )


def generar_grafico_distancia_extremos(
    dist_path,
    n_particles=N_PARTICLES,
    temp=TEMP,
    save_dir=OUTPUT_DIR,
    tau=0.0,
    omega=OMEGA,
    copy_overleaf=False,
    dim=2,
):
    """Grafica p_d(s) con barras de error por bloques, curva analítica exacta y residuos estandarizados."""
    s_vals, p_s, p_s_err, meta = load_worm_dist_data(dist_path)
    if s_vals is None:
        print("  [Aviso] No se encontró outworm_obdm_dist.dat, saltando gráfica de distancia.")
        return None

    mask = s_vals <= 5.5
    s_plot = s_vals[mask]
    p_plot = p_s[mask]
    e_plot = p_s_err[mask]
    p_bose = analytical_bose_endpoint_dist(s_plot, n_particles, temp, omega=omega, tau=tau, dim=dim)
    p_dist = analytical_distinguishable_endpoint_dist(s_plot, temp, omega=omega, tau=tau, dim=dim)

    fig = plt.figure(figsize=(8.6, 6.2), constrained_layout=True)
    gs = GridSpec(2, 1, height_ratios=[3.2, 1.15], figure=fig)
    ax0 = fig.add_subplot(gs[0])
    ax1 = fig.add_subplot(gs[1], sharex=ax0)

    ax0.plot(s_plot, p_bose, color="crimson", lw=2.2, label=f"Analítico Bose Canónico ({dim}D)", zorder=2)
    ax0.plot(s_plot, p_dist, color="black", ls="--", lw=1.7, label=f"Distinguibles ($k=1$, {dim}D)", zorder=1)
    ax0.errorbar(
        s_plot, p_plot, yerr=e_plot, fmt="o", color="teal",
        markersize=3.8, elinewidth=1.0, capsize=2.0, alpha=0.9,
        label=r"PIMC Worm ($gap=1$) $\pm\sigma$", zorder=3,
    )

    if dim == 1:
        formula_txt = (
            r"$p_{1\mathrm{D}}(s) \propto \sum_{k=1}^{N} w_k \sqrt{\frac{2}{\pi\sigma_k^2}} e^{-s^2/(2\sigma_k^2)}$"
            "\n"
            r"$\sigma_k^2 = \frac{2}{\omega}\tanh\!\left(\frac{\omega(k\beta-\tau)}{2}\right)$"
        )
        sep_label = r"$s = |z_{\mathrm{ira}} - z_{\mathrm{masha}}|$"
    else:
        formula_txt = (
            r"$p_{2\mathrm{D}}(s) \propto \sum_{k=1}^{N} w_k \frac{s}{\sigma_k^2} e^{-s^2/(2\sigma_k^2)}$ (Rayleigh)"
            "\n"
            r"$\sigma_k^2 = \frac{2}{\omega}\tanh\!\left(\frac{\omega(k\beta-\tau)}{2}\right)$"
        )
        sep_label = r"$s = |\mathbf{r}_{\mathrm{ira}} - \mathbf{r}_{\mathrm{masha}}|$"

    ax0.text(
        0.97, 0.56,
        formula_txt + f"\n$N={n_particles},\\; T={temp:g},\\; \\omega={omega:g},\\; \\tau={tau:.4f}$",
        transform=ax0.transAxes, ha="right", va="top", fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fafafa", alpha=0.92, edgecolor="#bbbbbb"),
    )
    ax0.set_title(rf"Separación de Extremos del Worm ({dim}D): {sep_label}", fontsize=11.5, fontweight="bold")
    ax0.set_ylabel(r"Densidad de probabilidad $p(s)$", fontsize=10.5)
    ax0.legend(fontsize=9, loc="upper right")
    ax0.grid(True, linestyle=":", alpha=0.5)
    plt.setp(ax0.get_xticklabels(), visible=False)

    valid = (e_plot > 0.0) & (p_bose > 0.01 * np.max(p_bose))
    z = np.zeros_like(s_plot)
    z[valid] = (p_plot[valid] - p_bose[valid]) / e_plot[valid]
    chi2_s, dof_s = _compute_reduced_chi2(p_plot, p_bose, e_plot, mask=valid)
    _plot_residual_panel(ax1, s_plot, z, valid, ylabel=r"$(\mathrm{PIMC}-\mathrm{Bose})/\sigma$", color="teal")
    ax1.text(
        0.02, 0.88, rf"$\chi^2/\mathrm{{dof}} = {chi2_s:.2f}$ ({dof_s} bins, bloques={meta.get('blocks', '-')})",
        transform=ax1.transAxes, va="top", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.85, edgecolor="none"),
    )
    ax1.set_xlabel(r"Distancia de separación $s$ [$a_{\mathrm{ho}}$]", fontsize=10.5)

    return _save_and_sync_figure(
        fig, save_dir, "03_obdm_distribucion_distancia_extremos.png", copy_overleaf=copy_overleaf
    )


def generar_grafico_distribucion_momentos(
    nk_path,
    n_particles=N_PARTICLES,
    temp=TEMP,
    save_dir=OUTPUT_DIR,
    tau=0.0,
    omega=OMEGA,
    copy_overleaf=False,
    dim=2,
):
    """
    Grafica la distribución de momentos n_d(k) medida directamente en Sector G mediante
    transformada de Fourier de los extremos del Worm:
      - Panel izquierdo: escala lineal n_d(k) con barras de error + residuos estandarizados z(k).
      - Panel derecho: escala semilogarítmica log n_d(k) para inspeccionar el pico bosónico en k=0 y las colas.
    """
    k_vals, r_vals, r_err, nk_vals, nk_err, meta = load_worm_nk_data(nk_path)
    if k_vals is None:
        print("  [Aviso] No se encontró outworm_nk.dat, saltando gráfica de distribución de momentos.")
        return None

    k_dense = np.linspace(0.0, float(np.max(k_vals)), 400)
    nk_bose_dense = analytical_bose_nk(k_dense, n_particles, temp, omega=omega, dim=dim, tau=0.0)
    nk_dist_dense = analytical_distinguishable_nk(k_dense, n_particles, temp, omega=omega, dim=dim, tau=0.0)
    nk_bose_grid = analytical_bose_nk(k_vals, n_particles, temp, omega=omega, dim=dim, tau=0.0)

    # Integral de verificación \int d^d k n_d(k) = N
    if dim == 1:
        nk_norm_int = float(2.0 * trapezoid(nk_vals, k_vals))
        kern_label = r"$\langle\cos(k\,|z_{\mathrm{m}}-z_{\mathrm{i}}|)\rangle_G$"
        sum_rule = r"$\int_{-\infty}^{\infty} n(k)\,dk = N$"
    elif dim == 2:
        nk_norm_int = float(2.0 * np.pi * trapezoid(k_vals * nk_vals, k_vals))
        kern_label = r"$\langle J_0(k\,|\mathbf{r}_{\mathrm{m}}-\mathbf{r}_{\mathrm{i}}|)\rangle_G$"
        sum_rule = r"$\int_0^{\infty} 2\pi k\,n(k)\,dk = N$"
    else:
        nk_norm_int = float(4.0 * np.pi * trapezoid((k_vals ** 2) * nk_vals, k_vals))
        kern_label = r"$\langle \mathrm{sinc}(k\,|\mathbf{r}_{\mathrm{m}}-\mathbf{r}_{\mathrm{i}}|)\rangle_G$"
        sum_rule = r"$\int_0^{\infty} 4\pi k^2\,n(k)\,dk = N$"

    fig = plt.figure(figsize=(14.2, 6.4), constrained_layout=True)
    gs = GridSpec(2, 2, height_ratios=[3.2, 1.15], figure=fig)
    ax_lin = fig.add_subplot(gs[0, 0])
    ax_res = fig.add_subplot(gs[1, 0], sharex=ax_lin)
    ax_log = fig.add_subplot(gs[:, 1])

    # Mostrar puntos con paso legible si hay muchos bins en k
    stride = max(1, len(k_vals) // 55)
    idx_plot = np.arange(0, len(k_vals), stride)

    # Panel izquierdo (escala lineal)
    ax_lin.plot(k_dense, nk_bose_dense, color="crimson", lw=2.2, label=f"Analítico Bose Canónico ({dim}D)", zorder=2)
    ax_lin.plot(k_dense, nk_dist_dense, color="black", ls="--", lw=1.7, label=r"Distinguibles ($k_{\mathrm{ciclo}}=1$)", zorder=1)
    ax_lin.errorbar(
        k_vals[idx_plot], nk_vals[idx_plot], yerr=nk_err[idx_plot],
        fmt="o", color="#0055aa", markersize=4.0, elinewidth=1.0, capsize=2.0, alpha=0.92,
        label=rf"PIMC Worm {kern_label} $\pm\sigma$", zorder=3,
    )
    ax_lin.set_title(rf"Distribución de Momentos $n_{{{dim}\mathrm{{D}}}}(k)$ (Escala Lineal)", fontsize=11.5, fontweight="bold")
    unit_str = r"a_{\mathrm{ho}}" if dim == 1 else rf"a_{{\mathrm{{ho}}}}^{{{dim}}}"
    ax_lin.set_ylabel(rf"$n_{{{dim}\mathrm{{D}}}}(k)$ [${unit_str}$]", fontsize=10.5)
    ax_lin.set_xlim(0.0, min(4.5, float(np.max(k_vals))))
    ax_lin.legend(fontsize=8.7, loc="upper right")
    ax_lin.grid(True, linestyle=":", alpha=0.5)
    plt.setp(ax_lin.get_xticklabels(), visible=False)

    # Subpanel de residuos estandarizados z(k)
    valid_k = (nk_err > 0.0) & (nk_bose_grid > 0.01 * np.max(nk_bose_grid))
    z_k = np.zeros_like(k_vals)
    z_k[valid_k] = (nk_vals[valid_k] - nk_bose_grid[valid_k]) / nk_err[valid_k]
    chi2_k, dof_k = _compute_reduced_chi2(nk_vals, nk_bose_grid, nk_err, mask=valid_k)
    _plot_residual_panel(ax_res, k_vals, z_k, valid_k, ylabel=r"$(\mathrm{PIMC}-\mathrm{Bose})/\sigma$", color="#0055aa")
    ax_res.text(
        0.02, 0.88,
        rf"$\chi^2/\mathrm{{dof}} = {chi2_k:.2f}$ ({dof_k} puntos, {sum_rule} = {nk_norm_int:.3f})",
        transform=ax_res.transAxes, va="top", fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.85, edgecolor="none"),
    )
    ax_res.set_xlabel(r"Momento $k$ [$a_{\mathrm{ho}}^{-1}$]", fontsize=10.5)

    # Panel derecho (escala semilogarítmica para ver pico condensado en k=0 y colas térmicas)
    pos_mask = (nk_vals > 0.0) & (nk_vals > 1.5 * nk_err) & (k_vals <= 4.0)
    idx_log = np.where(pos_mask)[0][::stride]
    ax_log.semilogy(k_dense, nk_bose_dense, color="crimson", lw=2.2, label="Analítico Bose Canónico", zorder=2)
    ax_log.semilogy(k_dense, nk_dist_dense, color="black", ls="--", lw=1.7, label=r"Distinguibles ($k_{\mathrm{ciclo}}=1$)", zorder=1)
    if len(idx_log) > 0:
        ax_log.errorbar(
            k_vals[idx_log], nk_vals[idx_log], yerr=nk_err[idx_log],
            fmt="o", color="#0055aa", markersize=4.0, elinewidth=1.0, capsize=2.0, alpha=0.92,
            label=r"PIMC Worm $\pm\sigma$", zorder=3,
        )
    ax_log.set_xlim(0.0, 3.8)
    y_top = 1.6 * max(float(np.max(nk_bose_dense)), float(np.max(nk_vals)))
    ax_log.set_ylim(max(1e-4 * y_top, 1e-4), y_top)
    ax_log.set_title(rf"Escala Semilogarítmica: Pico Bosónico en $k=0$ y Colas Térmicas", fontsize=11.5, fontweight="bold")
    ax_log.set_xlabel(r"Momento $k$ [$a_{\mathrm{ho}}^{-1}$]", fontsize=10.5)
    ax_log.set_ylabel(rf"$n_{{{dim}\mathrm{{D}}}}(k)$ (escala log)", fontsize=10.5)
    ax_log.legend(fontsize=8.8, loc="upper right")
    ax_log.grid(True, which="both", linestyle=":", alpha=0.45)

    nk0_bose = float(nk_bose_dense[0])
    nk0_dist = float(nk_dist_dense[0])
    if dim == 1:
        ft_formula = r"$n(k) = \frac{1}{2\pi}\iint dz\,dz'\,e^{ik(z-z')}\rho_1(z,z')$"
        pow_str = r"1/2"
    elif dim == 2:
        ft_formula = r"$n(k) = \frac{1}{(2\pi)^2}\iint d^2r\,d^2r'\,e^{i\mathbf{k}\cdot(\mathbf{r}-\mathbf{r}')}\rho_1(\mathbf{r},\mathbf{r}')$"
        pow_str = r"1"
    else:
        ft_formula = r"$n(k) = \frac{1}{(2\pi)^3}\iint d^3r\,d^3r'\,e^{i\mathbf{k}\cdot(\mathbf{r}-\mathbf{r}')}\rho_1(\mathbf{r},\mathbf{r}')$"
        pow_str = r"3/2"
    pref_expr = (
        r"\frac{\tanh(l\beta\omega/2)}{\pi\omega}"
        if dim == 2
        else rf"\left(\frac{{\tanh(l\beta\omega/2)}}{{\pi\omega}}\right)^{{{pow_str}}}"
    )
    ax_log.text(
        0.04, 0.05,
        ft_formula
        + "\n"
        + rf"$n^{{\mathrm{{Bose}}}}(k) = \sum_{{l=1}}^{{N}} \frac{{z_{{{dim}\mathrm{{D}}}}(l\beta)Z_{{N-l}}}}{{Z_N}}"
        + pref_expr
        + r" e^{-\frac{\tanh(l\beta\omega/2)}{\omega}k^2}$"
        + "\n"
        + rf"$n(0)$: PIMC = ${nk_vals[0]:.4f}\pm{nk_err[0]:.4f}$ | Bose = ${nk0_bose:.4f}$ | Dist = ${nk0_dist:.4f}$",
        transform=ax_log.transAxes, ha="left", va="bottom", fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fafafa", alpha=0.93, edgecolor="#bbbbbb"),
    )

    fig.suptitle(
        rf"Distribución de Momentos {dim}D — Transformada de Fourier de la OBDM "
        rf"($N={n_particles}$, $T={temp:g}$, $\omega={omega:g}$, $\tau={tau:.4f}$, bloques={meta.get('blocks', '-')})",
        fontsize=10.8,
    )
    return _save_and_sync_figure(
        fig, save_dir, "04_obdm_distribucion_momentos.png", copy_overleaf=copy_overleaf
    )


# ==============================================================================
# 5. Función Principal CLI
# ==============================================================================

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "data_dir",
        nargs="?",
        default=SCRIPT_DIR,
        help="Directorio que contiene outworm_obdm.dat (por defecto: raíz del proyecto)",
    )
    parser.add_argument("-T", "--temp", type=float, default=None, help="Temperatura T para la referencia analítica")
    parser.add_argument("-N", "--particles", type=int, default=None, help="Número de partículas N")
    parser.add_argument("--omega", type=float, default=None, help="Frecuencia armónica omega")
    parser.add_argument("--dim", type=int, choices=(1, 2, 3), default=None, help="Dimensión física (1, 2 o 3)")
    parser.add_argument("-o", "--output-dir", default=OUTPUT_DIR, help="Directorio donde guardar las figuras")
    parser.add_argument("--overleaf", action="store_true", help="Copiar figuras a overleaf/imágenes")
    parser.add_argument("--no-overleaf", action="store_true", help="No copiar figuras a overleaf/imágenes (por defecto)")
    args = parser.parse_args(argv)

    data_dir = os.path.abspath(args.data_dir)
    obdm_file = os.path.join(data_dir, "outworm_obdm.dat")
    dist_file = os.path.join(data_dir, "outworm_obdm_dist.dat")
    zdens_file = os.path.join(data_dir, "outworm_obdm_density_z.dat")
    nk_file = os.path.join(data_dir, "outworm_nk.dat")

    if not os.path.isfile(obdm_file):
        print(f"[Aviso] No se encontró '{obdm_file}'. Ejecute primero una simulación PIMC con Worm.")
        return 1

    print("\n==================================================================")
    print("  ANÁLISIS DE OBDM, DENSIDAD SECTOR Z Y DISTRIBUCIÓN DE MOMENTOS")
    print("==================================================================")
    print(f"  Leyendo archivo: {obdm_file}")

    x_vals, pimc_norm, _, meta = load_worm_obdm_data(obdm_file)
    pimc_err = meta.get("matrix_err")
    n_part, temp, omega, dim, sources = resolve_obdm_parameters(
        data_dir, meta, temp=args.temp, n_particles=args.particles, omega=args.omega, dim=args.dim
    )
    z_x, z_vals, z_err, _ = load_worm_density_z_data(zdens_file)
    tau_gap1 = float(meta.get("tau", 0.0))
    blocks = meta.get("blocks")

    print(f"  -> Dimensión         : {dim}D ({sources['dim']})")
    print(f"  -> Parámetros        : N={n_part} ({sources['N']}), T={temp:g} ({sources['T']}), omega={omega:g} ({sources['omega']})")
    print(f"  -> Malla OBDM        : {len(x_vals)}x{len(x_vals)} en [{x_vals[0]:.2f}, {x_vals[-1]:.2f}], bloques={blocks}")
    print(f"  -> Muestras gap == 1 : {meta.get('samples', 0)} (tau={tau_gap1:.5f})")

    copy_overleaf = bool(args.overleaf) and not bool(args.no_overleaf)

    generar_mapa_calor_obdm(
        x_vals, pimc_norm, n_particles=n_part, temp=temp,
        save_dir=args.output_dir, omega=omega, copy_overleaf=copy_overleaf,
        dim=dim, pimc_err=pimc_err, tau=tau_gap1, blocks=blocks,
    )
    generar_cortes_obdm(
        x_vals, pimc_norm, n_particles=n_part, temp=temp,
        save_dir=args.output_dir, omega=omega, copy_overleaf=copy_overleaf,
        dim=dim, pimc_err=pimc_err,
        z_dens_x=z_x, z_dens_vals=z_vals, z_dens_err=z_err,
        tau=tau_gap1, blocks=blocks,
    )
    generar_grafico_distancia_extremos(
        dist_file, n_particles=n_part, temp=temp,
        save_dir=args.output_dir, tau=tau_gap1, omega=omega,
        copy_overleaf=copy_overleaf, dim=dim,
    )
    generar_grafico_distribucion_momentos(
        nk_file, n_particles=n_part, temp=temp,
        save_dir=args.output_dir, tau=tau_gap1, omega=omega,
        copy_overleaf=copy_overleaf, dim=dim,
    )
    print("==================================================================\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
