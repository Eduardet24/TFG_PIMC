"""Compare theoretical oscillator energies with the current PIMC measurement."""

import argparse
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pimc_common import read_cfg_value as config_value, read_pimc_observable


PROJECT_DIR = Path(__file__).resolve().parent.parent
CONFIG_FILE = PROJECT_DIR / 'MC.cfg'
RESULTS_DIR = PROJECT_DIR / 'Resultados' / '1DArmonico'
CAMPAIGN_NAME = 'lote_modos_normales_blck1000'


def choose_bead_count(runs_by_temperature, requested_beads=None):
    available_beads = sorted({
        beads for runs in runs_by_temperature.values() for beads in runs
    })
    if requested_beads is not None:
        if requested_beads in available_beads:
            return requested_beads
        raise ValueError(
            f'N={requested_beads} no está disponible. Opciones: {available_beads}'
        )

    print('N_beads disponibles:')
    for beads in available_beads:
        temperatures = [
            temperature for temperature, runs in sorted(runs_by_temperature.items())
            if beads in runs
        ]
        print(f'  {beads}: T={", ".join(f"{value:g}" for value in temperatures)}')

    if not sys.stdin.isatty():
        raise ValueError(
            f'Entrada no interactiva: especifica --beads. Opciones: {available_beads}'
        )

    while True:
        answer = input(f'Elige N_beads ({"/".join(map(str, available_beads))}): ').strip()
        try:
            selected = int(answer)
        except ValueError:
            print('Introduce uno de los números de beads disponibles.')
            continue
        if selected in available_beads:
            return selected
        print(f'N={selected} no está disponible. Opciones: {available_beads}')


def main():
    parser = argparse.ArgumentParser(
        description='Compara Epot(T) de PIMC frente a los modelos clásico y cuántico exacto.'
    )
    parser.add_argument(
        '--beads', type=int, default=None,
        help='Número de beads N_beads a seleccionar sin prompt interactivo'
    )
    parser.add_argument(
        '--campaign', default=CAMPAIGN_NAME,
        help=f'Nombre de la campaña dentro de Resultados/1DArmonico/AR... (por defecto: {CAMPAIGN_NAME})'
    )
    parser.add_argument(
        '--no-show', action='store_true',
        help='No mostrar la ventana interactiva de matplotlib'
    )
    args = parser.parse_args()

    temperature = np.linspace(0.01, 5.0, 500)
    energy_potential_classical = temperature / 2.0
    energy_potential_quantum = 0.25 / np.tanh(1.0 / (2.0 * temperature))

    config_text = CONFIG_FILE.read_text(encoding='utf-8')
    acceptance_rate = config_value(config_text, 'acceptance_rate')
    series_dir = RESULTS_DIR / f'AR{acceptance_rate:g}' / args.campaign
    runs_by_temperature = {}
    for energy_file in sorted(series_dir.glob('Temp*/N*/oute.dat')):
        temperature_match = re.fullmatch(r'Temp([0-9.eE+-]+)', energy_file.parent.parent.name)
        beads_match = re.fullmatch(r'N(\d+)', energy_file.parent.name)
        if (temperature_match is None or beads_match is None or
                not (energy_file.parent / '.complete').is_file()):
            print(f'Se omite corrida incompleta o mal nombrada: {energy_file.parent}')
            continue
        estimate = read_pimc_observable(energy_file, column=1)
        if estimate is None:
            print(f'Se omite {energy_file}: no contiene Epot/Ekin (formato antiguo).')
            continue
        measured_temperature = float(temperature_match.group(1))
        beads = int(beads_match.group(1))
        runs_by_temperature.setdefault(measured_temperature, {})[beads] = estimate[:2]
    if not runs_by_temperature:
        raise FileNotFoundError(f'No hay archivos oute.dat completos en {series_dir}/Temp*/N*/')

    selected_beads = choose_bead_count(runs_by_temperature, requested_beads=args.beads)
    missing_temperatures = [
        temp for temp, runs in runs_by_temperature.items()
        if selected_beads not in runs
    ]
    runs = [
        (temperature_value, *runs_by_temperature[temperature_value][selected_beads])
        for temperature_value in sorted(runs_by_temperature)
        if selected_beads in runs_by_temperature[temperature_value]
    ]

    figure, axis = plt.subplots(figsize=(8, 6))
    axis.plot(temperature, energy_potential_classical, 'k--', linewidth=2,
              label='Modelo clásico: $E_{pot}=T/2$')
    axis.plot(temperature, energy_potential_quantum, 'r-', linewidth=2.5,
              label='Modelo cuántico analítico')
    axis.errorbar([run[0] for run in runs], [run[1] for run in runs],
                  yerr=[run[2] for run in runs], fmt='o', capsize=4,
                  markersize=7, color='tab:blue',
                  label=f'PIMC N={selected_beads}')

    axis.set_title('Energía potencial vs temperatura (oscilador armónico 1D)')
    axis.set_xlabel('Temperatura $T$')
    axis.set_ylabel(r'Energía potencial $\langle U \rangle$')
    axis.set_xlim(0.01, max(5.0, max(run[0] for run in runs) * 1.05))
    axis.grid(True, linestyle=':', alpha=0.7)
    axis.legend()
    figure.tight_layout()
    output_file = series_dir / 'energia_potencial_vs_temperatura.png'
    figure.savefig(output_file, dpi=300, bbox_inches='tight')
    print(f'N seleccionado: {selected_beads}')
    for measured_temperature, potential_mean, potential_error in runs:
        print(f'T={measured_temperature:g}: Epot={potential_mean:.6f} +/- {potential_error:.6f}')
    if missing_temperatures:
        missing = ', '.join(f'{value:g}' for value in sorted(missing_temperatures))
        print(f'Sin datos completos para N={selected_beads} en T={missing}')
    print(f'Figura guardada en {output_file}')
    if not args.no_show:
        plt.show()
    plt.close(figure)


if __name__ == '__main__':
    main()
