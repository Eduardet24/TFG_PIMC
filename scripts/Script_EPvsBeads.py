"""Plot PIMC potential-energy convergence vs 1/N^2 from archived oute.dat files.

Allows analyzing:
  - Direct / primitive potential energy estimator: Epot = <V> (column 1)
  - Virial theorem potential energy estimator: Epot = <Ekin_virial> (column 2)
  - Primitive kinetic energy estimator (Feynman-Barker): Epot = <Ekin_prim> (column 3)
  - Virial theorem potential energy estimator: Epot = <Etot_virial>/2 (column 0 / 2)
  - Both estimators together (direct + virial)
  - All estimators together (direct + virial + primitive)

Saves figure directly in the root campaign directory (e.g. lote_modos_normales_blck1000).
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import linregress

from pimc_common import read_cfg_value as config_value, read_pimc_observable


PROJECT_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_DIR / 'Resultados' / '1DArmonico'
OUTPUT_NAME = 'convergencia_energia_potencialvsBeads.png'
CAMPAIGN_NAME = 'lote_modos_normales_blck1000'


def fit_and_plot(axis, n_beads, inverse_n2, values, errors, label_name, color, marker='o'):
    axis.errorbar(inverse_n2, values, yerr=errors, fmt=marker, capsize=4,
                  markersize=7, color=color, label=label_name)
    for beads, x_val, y_val in zip(n_beads, inverse_n2, values):
        axis.annotate(f'N={beads}', (x_val, y_val), xytext=(5, 6),
                      textcoords='offset points', fontsize=8, color=color)

    if n_beads.size >= 2:
        fit = linregress(inverse_n2, values)
        fit_x = np.linspace(0.0, inverse_n2.max() * 1.05, 200)
        fit_y = fit.intercept + fit.slope * fit_x
        fit_lbl = f'Ajuste {label_name} (N→∞: {fit.intercept:.5f})'
        axis.plot(fit_x, fit_y, linestyle='--', color=color, alpha=0.85, label=fit_lbl)
        axis.scatter([0.0], [fit.intercept], marker='X', s=90, color=color, zorder=5)
        return fit
    return None


def main():
    parser = argparse.ArgumentParser(
        description='Estudio de convergencia en 1/N^2 de la energía potencial en PIMC.'
    )
    parser.add_argument(
        '--estimator', choices=['direct', 'virial', 'primitive', 'etot_half', 'both', 'all'],
        default='both',
        help='Estimador a graficar: "direct" (V directo, col 1), "virial" (Ekin virial, col 2), '
             '"primitive" (Ekin primitivo del profesor, col 3), "etot_half" (Etot/2, col 0 / 2), '
             '"both" (directo + virial) o "all" (directo + virial + primitivo). '
             'Por defecto: both'
    )
    parser.add_argument(
        '--campaign', default=CAMPAIGN_NAME,
        help=f'Nombre de la campaña dentro de Resultados/1DArmonico/AR... (por defecto: {CAMPAIGN_NAME})'
    )
    parser.add_argument(
        '--temperature', type=float, default=None,
        help='Temperatura T a analizar (por defecto la indicada en MC.cfg)'
    )
    parser.add_argument(
        '--no-show', action='store_true',
        help='No mostrar la ventana interactiva de matplotlib'
    )
    args = parser.parse_args()

    config_text = (PROJECT_DIR / 'MC.cfg').read_text(encoding='utf-8')
    acceptance_rate = config_value(config_text, 'acceptance_rate')
    temperature = args.temperature if args.temperature is not None else config_value(config_text, 'T')

    # Carpeta raíz de la campaña (donde se guarda la figura final)
    campaign_dir = RESULTS_DIR / f'AR{acceptance_rate:g}' / args.campaign
    # Subdirectorio de la temperatura donde están las corridas N*/
    series_dir = campaign_dir / f'Temp{temperature:g}'

    if not series_dir.is_dir():
        raise FileNotFoundError(f'No se encontró el directorio de la serie: {series_dir}')

    # Cargar datos disponibles
    runs_direct = {}
    runs_virial = {}
    runs_primitive = {}
    runs_etot_half = {}

    for energy_file in sorted(series_dir.glob('N*/oute.dat')):
        match = re.fullmatch(r'N(\d+)', energy_file.parent.name)
        if match is None or not (energy_file.parent / '.complete').is_file():
            print(f'Se omite corrida incompleta: {energy_file.parent}')
            continue
        beads = int(match.group(1))

        est_dir = read_pimc_observable(energy_file, column=1)
        est_vir = read_pimc_observable(energy_file, column=2)
        est_prim = read_pimc_observable(energy_file, column=3)
        est_tot = read_pimc_observable(energy_file, column='etot_half')

        if est_dir is None or est_vir is None:
            print(f'Se omite {energy_file}: formato incompatible (< 3 columnas).')
            continue

        runs_direct[beads] = est_dir
        runs_virial[beads] = est_vir
        if est_prim is not None:
            runs_primitive[beads] = est_prim
        runs_etot_half[beads] = est_tot

    if not runs_direct:
        raise FileNotFoundError(f'No hay corridas completas en {series_dir}/N*/')

    n_beads = np.array(sorted(runs_direct), dtype=int)
    inverse_n2 = 1.0 / n_beads**2
    energy_exact = 0.25 / np.tanh(1.0 / (2.0 * temperature))

    figure, axis = plt.subplots(figsize=(9, 6.5))

    print(f'=== Estudio de convergencia en 1/N² (T={temperature:g}, AR={acceptance_rate:g}%) ===')
    print(f'Referencia analítica cuántica Epot(T={temperature:g}) = {energy_exact:.8f}')
    print(f'N_beads disponibles: {n_beads.tolist()}\n')

    fits = {}

    if args.estimator in ('direct', 'both', 'all'):
        vals = np.array([runs_direct[n][0] for n in n_beads])
        errs = np.array([runs_direct[n][1] for n in n_beads])
        fit = fit_and_plot(axis, n_beads, inverse_n2, vals, errs,
                           label_name='Epot directo ⟨V⟩', color='tab:blue', marker='o')
        if fit:
            fits['Directo ⟨V⟩'] = fit
            print(f'[Epot directo ⟨V⟩]        Pendiente = {fit.slope:+.8f}, Intercepto (N→∞) = {fit.intercept:.8f}, '
                  f'Diferencia = {fit.intercept - energy_exact:+.8f}')

    if args.estimator in ('virial', 'both', 'all'):
        vals = np.array([runs_virial[n][0] for n in n_beads])
        errs = np.array([runs_virial[n][1] for n in n_beads])
        fit = fit_and_plot(axis, n_beads, inverse_n2, vals, errs,
                           label_name='Epot virial (⟨Ekin_vir⟩)', color='tab:green', marker='s')
        if fit:
            fits['Virial (⟨Ekin⟩)'] = fit
            print(f'[Epot virial (⟨Ekin⟩)]     Pendiente = {fit.slope:+.8f}, Intercepto (N→∞) = {fit.intercept:.8f}, '
                  f'Diferencia = {fit.intercept - energy_exact:+.8f}')

    if args.estimator in ('primitive', 'all'):
        if len(runs_primitive) == len(n_beads):
            vals = np.array([runs_primitive[n][0] for n in n_beads])
            errs = np.array([runs_primitive[n][1] for n in n_beads])
            fit = fit_and_plot(axis, n_beads, inverse_n2, vals, errs,
                               label_name='Epot primitivo (⟨Ekin_prim⟩)', color='tab:red', marker='D')
            if fit:
                fits['Primitivo (profesor)'] = fit
                print(f'[Epot primitivo (profesor)] Pendiente = {fit.slope:+.8f}, Intercepto (N→∞) = {fit.intercept:.8f}, '
                      f'Diferencia = {fit.intercept - energy_exact:+.8f}')
        else:
            print('Aviso: no todas las corridas contienen la columna 4 (Ekin_prim). Ejecuta nuevas simulaciones para ver este estimador.')

    if args.estimator == 'etot_half':
        vals = np.array([runs_etot_half[n][0] for n in n_beads])
        errs = np.array([runs_etot_half[n][1] for n in n_beads])
        fit = fit_and_plot(axis, n_beads, inverse_n2, vals, errs,
                           label_name='Epot virial (⟨Etot⟩/2)', color='tab:purple', marker='^')
        if fit:
            fits['Virial (⟨Etot⟩/2)'] = fit
            print(f'[Epot virial (⟨Etot⟩/2)]   Pendiente = {fit.slope:+.8f}, Intercepto (N→∞) = {fit.intercept:.8f}, '
                  f'Diferencia = {fit.intercept - energy_exact:+.8f}')

    # Línea analítica exacta
    axis.axhline(energy_exact, color='black', linestyle=':', linewidth=1.8,
                 label=f'Analítico exacto: {energy_exact:.5f}')

    title_est = {
        'direct': 'Epot directo ⟨V⟩',
        'virial': 'Epot vía Virial (⟨Ekin_vir⟩)',
        'primitive': 'Epot vía Primitivo (fórmula profesor)',
        'etot_half': 'Epot vía Virial (⟨Etot⟩/2)',
        'both': 'Comparación Epot directo vs Virial',
        'all': 'Comparación Epot directo, Virial y Primitivo'
    }[args.estimator]

    axis.set_title(f'Convergencia vs 1/N²: {title_est}\n(T={temperature:g}, AR={acceptance_rate:g}%, Campaña: {args.campaign})')
    axis.set_xlabel(r'$1/N_{\mathrm{beads}}^2$', fontsize=11)
    axis.set_ylabel(r'Energía potencial $E_{\mathrm{pot}}$', fontsize=11)
    axis.set_xlim(0.0, inverse_n2.max() * 1.15)
    axis.grid(True, linestyle=':', alpha=0.7)
    axis.legend(loc='best', frameon=True)
    figure.tight_layout()

    out_name = {
        'direct': 'convergencia_Epot_directo_vs_Beads.png',
        'virial': 'convergencia_Epot_virial_vs_Beads.png',
        'primitive': 'convergencia_Epot_primitivo_vs_Beads.png',
        'etot_half': 'convergencia_Epot_Etot_half_vs_Beads.png',
        'both': OUTPUT_NAME,
        'all': 'convergencia_energia_potencialvsBeads_todos.png'
    }[args.estimator]

    output_file = campaign_dir / out_name
    figure.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f'\nFigura guardada en: {output_file}')
    if not args.no_show:
        plt.show()
    plt.close(figure)


if __name__ == '__main__':
    main()