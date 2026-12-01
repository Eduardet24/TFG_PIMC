"""Utilidades compartidas para modelos analíticos 2D, estadística de bloques y compilación C."""

import os
import re
import shutil
import subprocess
from pathlib import Path
import numpy as np

DEFAULT_OMEGA = 1.0


def canonical_bose_partition(n_particles, temp, omega=DEFAULT_OMEGA):
    """Calcula las sumas de partición canónicas exactas para bosones en oscilador armónico 2D."""
    if n_particles < 1 or temp <= 0 or omega <= 0:
        raise ValueError("N, T y omega deben ser positivos")

    beta = 1.0 / temp
    partition = np.zeros(n_particles + 1)
    excitation_energy_sum = np.zeros(n_particles + 1)
    excited_partition = np.zeros(n_particles + 1)
    partition[0] = 1.0
    excited_partition[0] = 1.0

    for count in range(1, n_particles + 1):
        for cycle in range(1, count + 1):
            q = np.exp(-cycle * beta * omega)
            one_cycle_partition = 1.0 / (1.0 - q) ** 2
            one_cycle_excitation = 2.0 * omega * q / (1.0 - q)
            excited_cycle_partition = one_cycle_partition - 1.0
            partition[count] += one_cycle_partition * partition[count - cycle] / count
            excitation_energy_sum[count] += one_cycle_partition * (
                cycle * one_cycle_excitation * partition[count - cycle]
                + excitation_energy_sum[count - cycle]
            ) / count
            excited_partition[count] += (
                excited_cycle_partition * excited_partition[count - cycle] / count
            )

    return partition, excitation_energy_sum, excited_partition


def analytical_bose_energy(n_particles, temp, omega=DEFAULT_OMEGA):
    """Energía canónica exacta por partícula y fracción de condensado N0/N en 2D."""
    partition, excitation_energy_sum, excited_partition = canonical_bose_partition(
        n_particles, temp, omega
    )
    e_per_particle = omega + excitation_energy_sum[n_particles] / (
        n_particles * partition[n_particles]
    )
    ground_state_occupancy = sum(
        (n_particles - count) * excited_partition[count]
        for count in range(n_particles)
    )
    ground_state_occupancy /= partition[n_particles]
    return e_per_particle, ground_state_occupancy / n_particles


def analytical_distinguishable_energy(temp, omega=DEFAULT_OMEGA):
    """Energía por partícula para partículas distinguibles en oscilador armónico 2D."""
    beta = 1.0 / temp
    return omega / np.tanh(0.5 * beta * omega)


def analytical_bose_cycle_fractions(n_particles, temp, omega=DEFAULT_OMEGA):
    """Fracción canónica de partículas en ciclos de permutación de longitud L."""
    partition, _, _ = canonical_bose_partition(n_particles, temp, omega)
    beta = 1.0 / temp
    return np.array([
        (1.0 / (1.0 - np.exp(-cycle * beta * omega)) ** 2)
        * partition[n_particles - cycle]
        / (n_particles * partition[n_particles])
        for cycle in range(1, n_particles + 1)
    ])


def analytical_bose_density(r_grid, n_particles, temp, omega=DEFAULT_OMEGA):
    """Densidad radial canónica por partícula para N bosones ideales en 2D."""
    partition, _, _ = canonical_bose_partition(n_particles, temp, omega)
    beta = 1.0 / temp
    normalization = n_particles * partition[n_particles]

    density = np.zeros_like(r_grid)
    for cycle in range(1, n_particles + 1):
        q = np.exp(-cycle * beta * omega)
        cycle_partition = 1.0 / (1.0 - q) ** 2
        weight = cycle_partition * partition[n_particles - cycle] / normalization
        sigma_k2 = (0.5 / omega) / np.tanh(0.5 * cycle * beta * omega)
        gauss = (1.0 / (2.0 * np.pi * sigma_k2)) * np.exp(-r_grid ** 2 / (2.0 * sigma_k2))
        density += weight * gauss
    return density


def analytical_distinguishable_density(r_grid, temp, omega=DEFAULT_OMEGA):
    """Densidad radial n(r) para partículas distinguibles (gaussiana térmica 2D)."""
    beta = 1.0 / temp
    sigma2 = (0.5 / omega) / np.tanh(0.5 * beta * omega)
    return (1.0 / (2.0 * np.pi * sigma2)) * np.exp(-r_grid ** 2 / (2.0 * sigma2))


def blocked_ratio_stats(values, counts):
    """Media ponderada y error estándar asintótico para estimador de razón por bloques."""
    values = np.asarray(values, dtype=float)
    counts = np.asarray(counts, dtype=float)
    if len(values) < 2 or np.any(counts < 0) or counts.sum() <= 0:
        raise ValueError("Se necesitan al menos dos bloques válidos para la estadística")
    mean = np.average(values, weights=counts)
    residuals = counts * (values - mean)
    error = np.std(residuals, ddof=1) / (np.sqrt(len(residuals)) * counts.mean())
    return mean, error


def read_pimc_observable(energy_file, column=1):
    """Estima media y error estándar por bloques de producción desde `oute.dat`.

    Devuelve `(mean, error, complete_blocks)` o `None` si el archivo no tiene
    suficientes columnas para el observable solicitado.
    """
    energy_path = Path(energy_file)
    data = np.loadtxt(energy_path, comments="#", ndmin=2)
    if data.shape[1] < 3:
        return None
    if isinstance(column, int) and data.shape[1] <= column:
        return None

    cfg_path = energy_path.parent / "MC.cfg"
    run_config = cfg_path.read_text(encoding="utf-8")
    niter = int(read_cfg_value(run_config, "Niter"))
    nmeasure = int(read_cfg_value(run_config, "Nmeasure"))
    if nmeasure <= 0 or niter % nmeasure != 0:
        raise ValueError(f"Niter/Nmeasure no válido en {cfg_path}")
    samples_per_block = niter // nmeasure

    if column == "etot_half":
        values = 0.5 * data[:, 0]
    else:
        values = data[:, column]

    complete_blocks = values.size // samples_per_block
    if complete_blocks < 2 or values.size % samples_per_block:
        raise ValueError(f"{energy_path} no contiene bloques de producción completos")

    block_means = values[: complete_blocks * samples_per_block].reshape(
        complete_blocks, samples_per_block
    ).mean(axis=1)
    mean = float(np.mean(block_means))
    error = float(np.std(block_means, ddof=1) / np.sqrt(block_means.size))
    return mean, error, complete_blocks


_NUMPY_TRAPEZOID = getattr(np, "trapezoid", getattr(np, "trapz", None))


def trapezoid(y, x=None, dx=1.0, axis=-1):
    """Integración trapezoidal compatible con NumPy 1.x (`trapz`) y NumPy 2.x (`trapezoid`)."""
    if _NUMPY_TRAPEZOID is None:
        raise RuntimeError("NumPy no proporciona ni trapezoid ni trapz")
    return _NUMPY_TRAPEZOID(y, x=x, dx=dx, axis=axis)


def compile_mc_binary(
    project_dir,
    output_path,
    only_if_stale=False,
    compiler=None,
    dim=None,
    worm=None,
    normal_modes=None,
    opt_level="-O3",
    extra_defs=None,
):
    """Compila los fuentes C del repositorio en output_path usando Makefile/gcc.

    Permite fijar dimensionalidad (`dim`: '1D'|'2D'|'3D'), `worm` (bool),
    `normal_modes` (bool), nivel de optimización (`opt_level`) y macros extra
    sin modificar `main.h`.
    """
    project_path = Path(project_dir).resolve()
    output = Path(output_path).resolve()
    sources = sorted(project_path.glob("*.c"))
    if not sources:
        raise RuntimeError(f"No se encontraron fuentes C en {project_path}")

    cc = compiler or os.environ.get("CC", "gcc")
    makefile = project_path / "Makefile"
    make_bin = shutil.which("make")

    if dim is not None:
        dim_norm = str(dim).upper()
        if dim_norm not in ("1D", "2D", "3D"):
            raise ValueError(f"Dimensionalidad no válida: {dim} (esperado 1D, 2D o 3D)")
    else:
        dim_norm = None

    if makefile.is_file() and make_bin:
        jobs = str(max(1, min(os.cpu_count() or 1, 8)))
        cmd = [
            make_bin,
            "-C",
            str(project_path),
            f"-j{jobs}",
            "--no-print-directory",
            f"TARGET={output}",
            f"CC={cc}",
            f"OPT={opt_level}",
        ]
        if dim_norm is not None:
            cmd.append(f"DIM={dim_norm}")
        if worm is not None:
            cmd.append(f"WORM={1 if worm else 0}")
        if normal_modes is not None:
            cmd.append(f"NORMAL_MODES={1 if normal_modes else 0}")
        if extra_defs:
            defs_str = " ".join(
                d if d.startswith("-D") else f"-D{d}" for d in extra_defs
            )
            cmd.append(f"EXTRA_CPPFLAGS={defs_str}")
        result = subprocess.run(cmd, cwd=project_path, capture_output=True, text=True)
        if result.returncode != 0:
            detail = result.stderr or result.stdout
            raise RuntimeError(f"Error compilando {output.name}:\n{detail[-6000:]}")
        return output

    if only_if_stale and output.is_file():
        headers = list(project_path.glob("*.h"))
        newest_src = max(p.stat().st_mtime for p in [*sources, *headers])
        if output.stat().st_mtime >= newest_src:
            return output

    flags = []
    if dim_norm is not None:
        flags.append(f"-DTRIAL_{dim_norm}")
    if worm is True:
        flags.append("-DWORM_ALGORITHM")
    elif worm is False:
        flags.append("-DNO_WORM_ALGORITHM")
    if normal_modes is True:
        flags.append("-DPIMC_HARMONIC_NORMAL_MODES")
    elif normal_modes is False:
        flags.append("-DNO_PIMC_HARMONIC_NORMAL_MODES")
    if extra_defs:
        flags.extend(d if d.startswith("-D") else f"-D{d}" for d in extra_defs)

    output.parent.mkdir(parents=True, exist_ok=True)
    cmd = [cc, opt_level, "-fopenmp", "-std=c99", *flags, *(str(s) for s in sources), "-lm", "-o", str(output)]
    result = subprocess.run(cmd, cwd=project_path, capture_output=True, text=True)
    if result.returncode != 0:
        detail = result.stderr or result.stdout
        raise RuntimeError(f"Error compilando {output.name}:\n{detail[-6000:]}")
    return output


_CFG_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"


def read_cfg_value(config_text, key):
    """Lee un parámetro numérico `key= valor` de un texto MC.cfg."""
    match = re.search(rf"\b{re.escape(key)}\s*=\s*({_CFG_NUMBER})", config_text)
    if match is None:
        raise ValueError(f"No se pudo leer {key} de MC.cfg")
    return float(match.group(1))


def replace_cfg_value(config_text, key, value):
    """Sustituye un parámetro numérico `key= valor` exactamente una vez en MC.cfg."""
    pattern = rf"(\b{re.escape(key)}\s*=\s*){_CFG_NUMBER}"
    updated, replacements = re.subn(
        pattern, lambda match: f"{match.group(1)}{value}", config_text, count=1
    )
    if replacements != 1:
        raise ValueError(f"No se pudo sustituir {key} en MC.cfg")
    return updated


def replace_cfg_line(config_text, key, new_val):
    """Sustituye el valor (numérico o texto) de `key=` en una línea de MC.cfg."""
    pattern = rf"(\b{re.escape(key)}\s*=\s*)[^\s³]+"
    return re.sub(pattern, rf"\g<1>{new_val}", config_text)
