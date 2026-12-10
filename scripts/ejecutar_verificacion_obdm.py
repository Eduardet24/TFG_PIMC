#!/usr/bin/env python3
r"""
ejecutar_verificacion_obdm.py

Script de Ejecución y Verificación en 1D y 2D de:
  - Matriz de Densidad de Una Partícula (OBDM) \rho_1(x, x') con barras de error por bloques.
  - Compatibilidad física entre la diagonal local \rho_1(x, x) (Sector G) y la densidad
    espacial marginal n_Z(x) medida directamente en el Sector Z.
  - Distribución de separación de extremos p_d(s) (1D semi-gaussiana, 2D Rayleigh).
  - Distribución de momentos n_d(k) medida directamente como transformada de Fourier de los
    extremos del Worm (<cos(ks)>_G en 1D, <J_0(ks)>_G en 2D), comparada con la solución
    canónica exacta de Bose y con partículas distinguibles.

Uso:
  python3 scripts/ejecutar_verificacion_obdm.py --dim both
  python3 scripts/ejecutar_verificacion_obdm.py --dim 1D -N 4 -T 0.8 --beads 60
  python3 scripts/ejecutar_verificacion_obdm.py --dim 2D -N 4 -T 0.8 --beads 60 --overleaf
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import time
import numpy as np

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)
SCRIPT_DIR = os.path.dirname(_THIS_DIR)

from pimc_common import compile_mc_binary, replace_cfg_value, trapezoid
from generar_graficos_obdm import (
    load_worm_obdm_data,
    load_worm_density_z_data,
    load_worm_dist_data,
    load_worm_nk_data,
    analytical_bose_obdm_1d,
    analytical_bose_endpoint_dist,
    analytical_bose_nk,
    analytical_distinguishable_nk,
    generar_mapa_calor_obdm,
    generar_cortes_obdm,
    generar_grafico_distancia_extremos,
    generar_grafico_distribucion_momentos,
)

BASE_OUTPUT_DIR = os.environ.get(
    "WORM_OBDM_OUTPUT_DIR",
    os.path.join(SCRIPT_DIR, "Resultados", "Verificacion_OBDM"),
)
DEFAULT_CFG_PATH = os.path.join(SCRIPT_DIR, "MC.cfg")


def _upsert_cfg_param(cfg_text, key, value):
    """Actualiza key= value si existe en MC.cfg, o lo añade al final con sintaxis estricta."""
    if re.search(rf"\b{re.escape(key)}\s*=", cfg_text):
        return replace_cfg_value(cfg_text, key, value)
    if not cfg_text.endswith("\n"):
        cfg_text += "\n"
    return cfg_text + f"{key}= {value}\n"


def _get_or_compile_executable(dim_str):
    env_key = f"WORM_OBDM_EXECUTABLE_{dim_str}"
    configured = os.environ.get(env_key) or os.environ.get("WORM_OBDM_EXECUTABLE")
    if configured:
        return configured
    target_name = "MC_1D_worm" if dim_str == "1D" else "MC"
    return str(
        compile_mc_binary(
            SCRIPT_DIR,
            os.path.join(SCRIPT_DIR, target_name),
            only_if_stale=True,
            dim=dim_str,
            worm=True,
            normal_modes=True,
        )
    )


def _reduced_chi2(vals, ref, errs, mask=None):
    v = np.asarray(vals, dtype=float)
    r = np.asarray(ref, dtype=float)
    e = np.asarray(errs, dtype=float)
    valid = np.isfinite(v) & np.isfinite(r) & np.isfinite(e) & (e > 0.0)
    if mask is not None:
        valid &= np.asarray(mask, dtype=bool)
    dof = int(np.sum(valid))
    if dof == 0:
        return float("nan"), 0
    return float(np.mean(((v[valid] - r[valid]) / e[valid]) ** 2)), dof


def run_obdm_verification(
    dim_str,
    n_particles,
    temp,
    omega,
    beads,
    heating_blocks,
    measure_blocks,
    n_iter,
    obdm_max,
    obdm_grid,
    nk_max,
    nk_grid,
    worm_c,
    output_dir,
    copy_overleaf=False,
):
    dim = 1 if dim_str == "1D" else 2
    beta = 1.0 / temp
    tau = beta / beads
    # Fugacidad equilibrada para obtener estadística alta tanto en Sector Z como en Sector G (gap == 1)
    if worm_c is None:
        base_factor = 0.035 if dim == 1 else 0.030
        worm_c = base_factor / (0.40 * n_particles * beads)

    run_dir = os.path.join(output_dir, "sim_run")
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(run_dir, exist_ok=True)
    run_cfg_path = os.path.join(run_dir, "MC.cfg")

    print("=========================================================================")
    print(f"  VERIFICACIÓN OBDM + DENSIDAD SECTOR Z + MOMENTOS n(k)  [{dim_str}]")
    print("=========================================================================")
    print(f"  Dimensión            : {dim_str}")
    print(f"  Partículas N         : {n_particles}")
    print(f"  Temperatura T        : {temp} (beta = {beta:.4f})")
    print(f"  Frecuencia trampa    : {omega}")
    print(f"  Beads M              : {beads} (tau = {tau:.5f})")
    print(f"  Fugacidad worm_C     : {worm_c:.6e}")
    print(f"  Bloques / Niter      : {heating_blocks} heating + {measure_blocks} x {n_iter} iter")
    print(f"  Malla OBDM / n(k)    : {obdm_grid}x{obdm_grid} en [-{obdm_max}, {obdm_max}] | {nk_grid} pts k <= {nk_max}")
    print(f"  Directorio salida    : {output_dir}")
    print("=========================================================================")

    with open(DEFAULT_CFG_PATH, "r", encoding="utf-8", errors="ignore") as f:
        cfg_text = f.read()

    cfg_text = replace_cfg_value(cfg_text, "MC", 3)
    cfg_text = replace_cfg_value(cfg_text, "N", n_particles)
    cfg_text = replace_cfg_value(cfg_text, "T", temp)
    cfg_text = replace_cfg_value(cfg_text, "omega_x", omega)
    cfg_text = replace_cfg_value(cfg_text, "omega_y", omega)
    cfg_text = replace_cfg_value(cfg_text, "omega_z", omega)
    cfg_text = replace_cfg_value(cfg_text, "Npop", beads)
    cfg_text = replace_cfg_value(cfg_text, "NwalkersMax", beads * 2)
    cfg_text = replace_cfg_value(cfg_text, "worm_C", f"{worm_c:.8g}")
    cfg_text = replace_cfg_value(cfg_text, "generate_new_coordinates", 1)
    cfg_text = replace_cfg_value(cfg_text, "blck_heating", heating_blocks)
    cfg_text = replace_cfg_value(cfg_text, "blck", measure_blocks)
    cfg_text = replace_cfg_value(cfg_text, "Niter", n_iter)
    cfg_text = replace_cfg_value(cfg_text, "Nmeasure", 1)
    cfg_text = _upsert_cfg_param(cfg_text, "worm_obdm_max", obdm_max)
    cfg_text = _upsert_cfg_param(cfg_text, "worm_obdm_grid", obdm_grid)
    cfg_text = _upsert_cfg_param(cfg_text, "worm_nk_max", nk_max)
    cfg_text = _upsert_cfg_param(cfg_text, "worm_nk_grid", nk_grid)

    with open(run_cfg_path, "w", encoding="utf-8") as f:
        f.write(cfg_text)

    mc_exe = _get_or_compile_executable(dim_str)
    print(f"[1/3] Ejecutando {os.path.basename(mc_exe)} ({dim_str})...")
    t0 = time.time()
    proc = subprocess.run([mc_exe, "MC.cfg"], cwd=run_dir, capture_output=True, text=True)
    dt = time.time() - t0

    log_path = os.path.join(output_dir, "simulacion_terminal.log")
    with open(log_path, "w", encoding="utf-8") as f:
        f.write(proc.stdout)
        if proc.stderr:
            f.write("\n" + proc.stderr)

    if proc.returncode != 0:
        print(f"[Error] Falló la simulación {dim_str} (código {proc.returncode}):\n{proc.stderr[-1500:]}")
        return 1
    print(f"  -> Simulación {dim_str} completada en {dt:.1f} s")

    # Copiar ficheros crudos al directorio de salida
    raw_files = [
        "outworm_obdm.dat",
        "outworm_obdm_density_z.dat",
        "outworm_obdm_dist.dat",
        "outworm_nk.dat",
        "outworm_obdm_endpoint_radii.dat",
    ]
    for fname in raw_files:
        src = os.path.join(run_dir, fname)
        dst = os.path.join(output_dir, fname)
        if os.path.isfile(src):
            shutil.copy2(src, dst)

    obdm_file = os.path.join(output_dir, "outworm_obdm.dat")
    zdens_file = os.path.join(output_dir, "outworm_obdm_density_z.dat")
    dist_file = os.path.join(output_dir, "outworm_obdm_dist.dat")
    nk_file = os.path.join(output_dir, "outworm_nk.dat")

    print(f"[2/3] Verificando métricas cuantitativas ({dim_str})...")
    x_vals, pimc_norm, _, meta = load_worm_obdm_data(obdm_file)
    pimc_err = meta.get("matrix_err")
    z_x, z_vals, z_err, z_meta = load_worm_density_z_data(zdens_file)
    s_vals, p_s, p_s_err, _ = load_worm_dist_data(dist_file)
    k_vals, _, _, nk_vals, nk_err, nk_meta = load_worm_nk_data(nk_file)

    diag_pimc = np.diag(pimc_norm)
    diag_err = np.diag(pimc_err)
    diag_bose = analytical_bose_obdm_1d(x_vals, x_vals, n_particles, temp, omega=omega, dim=dim)
    mask_diag = diag_bose > 0.02 * np.max(diag_bose)

    chi2_diag_bose, dof_db = _reduced_chi2(diag_pimc, diag_bose, diag_err, mask=mask_diag)
    print(f"  -> Muestras Sector G (gap=1) : {meta.get('samples', 0)} (bloques OBDM={meta.get('blocks', 0)})")
    print(f"  -> Muestras Sector Z         : {z_meta.get('samples', 0)} (bloques Z={z_meta.get('blocks', 0)})")
    print(f"  -> Traza OBDM                : {meta.get('trace_integral', 0.0):.5f} (esperado N={n_particles})")
    print(f"  -> Diagonal G vs Bose        : chi2/dof = {chi2_diag_bose:.2f} ({dof_db} bins)")

    if z_vals is not None:
        dx = float(z_x[1] - z_x[0])
        int_z = float(np.sum(z_vals) * dx)
        comb_err = np.sqrt(diag_err ** 2 + z_err ** 2)
        mask_gz = mask_diag & (diag_err > 0.0)
        chi2_gz, dof_gz = _reduced_chi2(diag_pimc, z_vals, comb_err, mask=mask_gz)
        chi2_zb, dof_zb = _reduced_chi2(z_vals, diag_bose, z_err, mask=mask_diag)
        print(f"  -> Integral n_Z(x)           : {int_z:.5f} (esperado N={n_particles})")
        print(f"  -> Diagonal G vs Densidad Z  : chi2/dof = {chi2_gz:.2f} ({dof_gz} bins)")
        print(f"  -> Densidad Z vs Bose        : chi2/dof = {chi2_zb:.2f} ({dof_zb} bins)")

    if s_vals is not None:
        p_bose_s = analytical_bose_endpoint_dist(s_vals, n_particles, temp, omega=omega, tau=tau, dim=dim)
        mask_s = (s_vals <= 5.5) & (p_bose_s > 0.01 * np.max(p_bose_s))
        chi2_s, dof_s = _reduced_chi2(p_s, p_bose_s, p_s_err, mask=mask_s)
        print(f"  -> Separación p(s) vs Bose   : chi2/dof = {chi2_s:.2f} ({dof_s} bins)")

    if nk_vals is not None:
        nk_bose = analytical_bose_nk(k_vals, n_particles, temp, omega=omega, dim=dim, tau=0.0)
        nk_dist = analytical_distinguishable_nk(k_vals, n_particles, temp, omega=omega, dim=dim, tau=0.0)
        mask_k = nk_bose > 0.01 * np.max(nk_bose)
        chi2_k, dof_k = _reduced_chi2(nk_vals, nk_bose, nk_err, mask=mask_k)
        int_nk = (
            float(2.0 * trapezoid(nk_vals, k_vals))
            if dim == 1
            else float(2.0 * np.pi * trapezoid(k_vals * nk_vals, k_vals))
        )
        print(
            f"  -> Momentos n(0)             : PIMC = {nk_vals[0]:.4f} +/- {nk_err[0]:.4f} | "
            f"Bose = {nk_bose[0]:.4f} | Dist = {nk_dist[0]:.4f}"
        )
        print(f"  -> Momentos n(k) vs Bose     : chi2/dof = {chi2_k:.2f} ({dof_k} pts), integral = {int_nk:.4f}")

    print(f"[3/3] Generando 4 gráficos de publicación ({dim_str})...")
    generar_mapa_calor_obdm(
        x_vals, pimc_norm, n_particles=n_particles, temp=temp,
        save_dir=output_dir, omega=omega, copy_overleaf=copy_overleaf,
        dim=dim, pimc_err=pimc_err, tau=tau, blocks=meta.get("blocks"),
    )
    generar_cortes_obdm(
        x_vals, pimc_norm, n_particles=n_particles, temp=temp,
        save_dir=output_dir, omega=omega, copy_overleaf=copy_overleaf,
        dim=dim, pimc_err=pimc_err,
        z_dens_x=z_x, z_dens_vals=z_vals, z_dens_err=z_err,
        tau=tau, blocks=meta.get("blocks"),
    )
    generar_grafico_distancia_extremos(
        dist_file, n_particles=n_particles, temp=temp,
        save_dir=output_dir, tau=tau, omega=omega,
        copy_overleaf=copy_overleaf, dim=dim,
    )
    generar_grafico_distribucion_momentos(
        nk_file, n_particles=n_particles, temp=temp,
        save_dir=output_dir, tau=tau, omega=omega,
        copy_overleaf=copy_overleaf, dim=dim,
    )
    print("")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dim", choices=("1D", "2D", "both"), default="both", help="Dimensión a ejecutar (1D, 2D o both)")
    parser.add_argument("-N", "--particles", type=int, default=int(os.environ.get("WORM_OBDM_N", 4)), help="Número de bosones N")
    parser.add_argument("-T", "--temp", type=float, default=float(os.environ.get("WORM_OBDM_T", 0.8)), help="Temperatura T")
    parser.add_argument("--omega", type=float, default=1.0, help="Frecuencia de la trampa armónica omega")
    parser.add_argument("--beads", type=int, default=int(os.environ.get("WORM_OBDM_BEADS", 60)), help="Número de beads M")
    parser.add_argument("--heating", type=int, default=int(os.environ.get("WORM_OBDM_HEATING", 20)), help="Bloques de termalización")
    parser.add_argument("--blocks", type=int, default=int(os.environ.get("WORM_OBDM_BLOCKS", 120)), help="Bloques de producción")
    parser.add_argument("--niter", type=int, default=int(os.environ.get("WORM_OBDM_NITER", 15000)), help="Iteraciones por bloque")
    parser.add_argument("--xmax", type=float, default=4.0, help="Rango espacial [-xmax, xmax] de la OBDM")
    parser.add_argument("--grid", type=int, default=64, help="Resolución de la malla OBDM")
    parser.add_argument("--kmax", type=float, default=5.0, help="Momento máximo k_max para n(k)")
    parser.add_argument("--kgrid", type=int, default=100, help="Número de puntos en k para n(k)")
    parser.add_argument("--worm-c", type=float, default=None, help="Fugacidad worm_C (automática si se omite)")
    parser.add_argument("-o", "--output-dir", default=BASE_OUTPUT_DIR, help="Directorio base de resultados")
    parser.add_argument("--overleaf", action="store_true", help="Sincronizar figuras con overleaf/imágenes")
    parser.add_argument("--no-overleaf", action="store_true", help="No copiar a overleaf/imágenes (por defecto)")
    args = parser.parse_args(argv)

    copy_overleaf = bool(args.overleaf) and not bool(args.no_overleaf)
    dims = ["1D", "2D"] if args.dim == "both" else [args.dim]

    rc = 0
    for dim_str in dims:
        # Guardar en subcarpetas 1D/ y 2D/ para no sobreescribir datos previos de la raíz de Verificacion_OBDM
        out_dir = os.path.join(args.output_dir, dim_str)
        # En 2D la marginalización estricta (iy1 == iy2) filtra ~1/15 de las muestras gap==1 para la matriz 2D,
        # por lo que se duplican las iteraciones por bloque en 2D para lograr barras de error igual de limpias.
        n_iter_eff = args.niter if dim_str == "1D" else int(args.niter * 2)
        status = run_obdm_verification(
            dim_str=dim_str,
            n_particles=args.particles,
            temp=args.temp,
            omega=args.omega,
            beads=args.beads,
            heating_blocks=args.heating,
            measure_blocks=args.blocks,
            n_iter=n_iter_eff,
            obdm_max=args.xmax,
            obdm_grid=args.grid,
            nk_max=args.kmax,
            nk_grid=args.kgrid,
            worm_c=args.worm_c,
            output_dir=out_dir,
            copy_overleaf=copy_overleaf,
        )
        if status != 0:
            rc = status
    return rc


if __name__ == "__main__":
    sys.exit(main())
