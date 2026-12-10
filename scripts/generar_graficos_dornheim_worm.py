#!/usr/bin/env python3
"""
Generador de diagramas de transiciones del algoritmo Worm basados en los
snapshots reales recogidos de las simulaciones PIMC (``outworm_snapshots.dat``),
con el diseño limpio de la bibliografía (Boninsegni, Prokof'ev y Svistunov /
Dornheim) y paleta cromática de alto contraste.

Características principales:
  - Lee directamente las configuraciones ``before`` y ``after`` guardadas por el
    motor en C (``WORM_SAVE_SNAPSHOTS=1``) para todos los movimientos aceptados:
    ``Open``, ``Close``, ``Advance``, ``Recede``, ``Swap`` e ``IraSpatialMove``.
  - Conserva a **escala 1:1 exacta** las fluctuaciones cuánticas reales de cada
    partícula (sin comprimir horizontalmente los desplazamientos del ``.dat``),
    aprovechando únicamente simetrías exactas (desplazamiento cíclico en tiempo
    imaginario módulo β y rotación rígida 2D en la trampa armónica isótropa)
    junto a una traslación rígida de carriles por envolvente para evitar el
    solapamiento entre partículas distintas.
  - Convención visual combinando color propio por partícula y colores de alto
    contraste para las transiciones:
      * Partícula 1 / 2 / 3: Azul, Naranja dorado y Morado sólidos (sin modificar).
      * Verde esmeralda sólido: cuentas y enlaces añadidos/creados.
      * Rojo carmesí discontinuo (círculo hueco y línea discontinua): cuentas y
        enlaces eliminados o cortados.
      * Etiquetas matemáticas limpias sin cajas (I, M, alpha, delta) con
        colocación automática libre de colisiones.

Genera en ``Resultados/Figuras_Worm_Dornheim/`` (y opcionalmente sincroniza con
``../overleaf/imágenes/`` si no se pasa ``--no-overleaf``):
  - ``figura_panel_completo_worm.{png,pdf}`` (panel maestro 4 filas estilo bibliografía:
    Insert/Remove, Open/Close, Advance/Recede y Swap)
  - ``worm_insert_remove.{png,pdf}``
  - ``worm_open_close.{png,pdf}``
  - ``worm_advance_recede.{png,pdf}``
  - ``worm_swap.{png,pdf}``
  - ``worm_ira_spatial.{png,pdf}``
"""

import argparse
from pathlib import Path
import re
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
import numpy as np


# ==============================================================================
# RUTAS Y PALETA DE COLORES DE ALTO CONTRASTE
# ==============================================================================

SCRIPT_DIR = Path(__file__).resolve().parent.parent
OUTPUT_DIR = SCRIPT_DIR / "Resultados" / "Figuras_Worm_Dornheim"
OVERLEAF_DIR = SCRIPT_DIR.parent / "overleaf" / "imágenes"

# Rutas preferentes de snapshots reales en régimen cuántico (baja temperatura)
# SIN cruces de permutación previos en Open/Close/Advance/Recede/IraSpatialMove,
# de modo que las 3 partículas aparecen limpias y separadas y el intercambio solo
# ocurre explícitamente en Swap.
# N_3_swap (T=0.5, P=30, N=3) contiene exactamente 3 partículas reales y los 6
# movimientos completos en un único archivo coherente.
PREFERRED_TOPOLOGICAL_SNAPSHOTS = [
    SCRIPT_DIR / "Resultados" / "Verificacion_Superfluidez" / "datos" / "N_3_swap" / "outworm_snapshots.dat",
    SCRIPT_DIR / "Resultados" / "Verificacion_Superfluidez" / "datos" / "P_30" / "outworm_snapshots.dat",
    SCRIPT_DIR / "Resultados" / "Verificacion_Superfluidez" / "datos" / "T_0.5_swap" / "outworm_snapshots.dat",
    SCRIPT_DIR / "Resultados" / "Verificacion_Superfluidez" / "datos" / "P_20" / "outworm_snapshots.dat",
    SCRIPT_DIR / "Resultados" / "Verificacion_Superfluidez" / "datos" / "P_10" / "outworm_snapshots.dat",
    SCRIPT_DIR / "outworm_snapshots.dat",
]

# Paleta cromática por partícula (Azul / Naranja / Morado) + transiciones
# de alto contraste (Verde esmeralda sólido = añadido, Rojo carmesí discontinuo = eliminado).
PARTICLE_STYLE_BLUE = ("#1d4ed8", "#3b82f6", "#1e3a8a")    # (línea, relleno, borde) Azul real
PARTICLE_STYLE_ORANGE = ("#d97706", "#f59e0b", "#92400e")  # Naranja dorado
PARTICLE_STYLE_PURPLE = ("#7c3aed", "#a78bfa", "#4c1d95")  # Morado intenso
PARTICLE_STYLE_CYAN = ("#0891b2", "#22d3ee", "#164e63")    # Respaldo si hay 4+ partículas

COLOR_ADDED_LINE = "#15803d"   # Verde esmeralda intenso para enlaces añadidos/creados
COLOR_ADDED_FILL = "#22c55e"   # Relleno verde vivo para cuentas añadidas
COLOR_ADDED_EDGE = "#14532d"   # Borde verde bosque

COLOR_REM_LINE = "#dc2626"     # Rojo carmesí vivo para enlaces cortados/eliminados
COLOR_REM_EDGE = "#dc2626"     # Borde rojo carmesí discontinuo para cuentas eliminadas

COLOR_GUIDE = "#64748b"        # Guías horizontales discontinuas j_0 y j_0 + 1
COLOR_BETA_GUIDE = "#334155"   # Guía horizontal discontinua en tau = beta
COLOR_INK = "#111827"          # Tinta neutra para ejes y etiquetas matemáticas


def _particle_styles_for_lanes(n_lanes):
    """Asigna colores diferenciados por carril (Azul, Naranja dorado, Morado)."""
    styles = [PARTICLE_STYLE_BLUE, PARTICLE_STYLE_ORANGE, PARTICLE_STYLE_PURPLE, PARTICLE_STYLE_CYAN]
    return [styles[i % len(styles)] for i in range(n_lanes)]

# Nombres base de gráficos antiguos obsoletos que se limpian automáticamente
OBSOLETE_FIGURE_STEMS = [
    "dornheim_fig7_open_close",
    "dornheim_fig8_advance_recede_bisection",
    "dornheim_fig9_swap",
    "worm_simulacion_open",
    "worm_simulacion_close",
    "worm_simulacion_advance",
    "worm_simulacion_recede",
    "worm_simulacion_iraspatialmove",
    "worm_simulacion_swap",
    "worm_ira_spatial_move",
]


def configure_publication_style():
    """Configura tipografía serif y matemáticas estilo Computer Modern (LaTeX)."""
    plt.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "axes.unicode_minus": False,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


# ==============================================================================
# LECTURA Y ANÁLISIS TOPOLÓGICO DE SNAPSHOTS DE SIMULACIÓN (outworm_snapshots.dat)
# ==============================================================================

def read_worm_snapshots(snapshot_file):
    """Lee todos los eventos ``before``/``after`` de un archivo ``outworm_snapshots.dat``."""
    snapshot_file = Path(snapshot_file)
    events = {}
    current_move = None
    current_phase = None
    current_state = None

    with snapshot_file.open(encoding="utf-8") as source:
        for line in source:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if fields[0] == "EVENT":
                current_move, current_phase = fields[1:3]
                n_beads, n_particles = map(int, fields[3:5])
                current_state = {
                    "n_beads": n_beads,
                    "n_particles": n_particles,
                    "worm_open": int(fields[5]),
                    "ira": tuple(map(int, fields[6:8])),
                    "masha": tuple(map(int, fields[8:10])),
                    "x": np.full((n_beads, n_particles), np.nan),
                    "y": np.full((n_beads, n_particles), np.nan),
                    "next": np.full((n_beads, n_particles), -1, dtype=int),
                    "prev": np.full((n_beads, n_particles), -1, dtype=int),
                }
            elif fields[0] == "BEAD" and current_state is not None:
                bead, particle = map(int, fields[1:3])
                current_state["x"][bead, particle] = float(fields[3])
                current_state["y"][bead, particle] = float(fields[4])
                current_state["next"][bead, particle] = int(fields[5])
                current_state["prev"][bead, particle] = int(fields[6])
            elif fields[0] == "END" and current_state is not None:
                if not np.isfinite(current_state["x"]).all():
                    raise ValueError(f"Snapshot incompleto: {current_move} {current_phase}")
                events.setdefault(current_move, {})[current_phase] = current_state
                current_state = None

    if not events:
        raise ValueError(f"No se encontraron eventos Worm en {snapshot_file}")
    return events


def open_worm_edges(state):
    """Devuelve el conjunto de aristas ``(bead, particle)`` que forman la cadena abierta del gusano."""
    if not state["worm_open"]:
        return set()

    n_beads = state["n_beads"]
    bead, particle = state["masha"]
    ira = state["ira"]
    edges = set()
    visited = set()

    for _ in range(n_beads * state["n_particles"]):
        current = (bead, particle)
        if current == ira or current in visited:
            break
        visited.add(current)
        next_particle = int(state["next"][bead, particle])
        if next_particle < 0:
            break
        edges.add(current)
        bead = (bead + 1) % n_beads
        particle = next_particle
        if (bead, particle) == ira:
            break
    return edges


def bead_exists(state, w, p):
    """Indica si el bead ``(w, p)`` existe físicamente (no está borrado dentro del gap del gusano).

    En el motor C (``pimc.c``), ``Recede`` desconecta el bead eliminado dejando
    ``worm_prev[w][p] == -1`` y ``worm_next[w][p] == -1``. Esos huecos no deben
    dibujarse porque representan espacio vacío entre Ira y Masha en el Sector G.
    """
    if state["next"][w, p] >= 0 or state["prev"][w, p] >= 0:
        return True
    if state["worm_open"] and ((w, p) == state["ira"] or (w, p) == state["masha"]):
        return True
    return False


def _has_required_moves(events, required):
    """Comprueba que un diccionario de snapshots contiene pares completos before/after."""
    return all(
        mv in events and "before" in events[mv] and "after" in events[mv]
        for mv in required
    )


def _read_snapshot_temperature(snapshot_path):
    """Lee la temperatura T de la simulación desde MC.log o MC.cfg vecino, si existe."""
    folder = Path(snapshot_path).parent
    for fname in ("MC.log", "MC.cfg"):
        fpath = folder / fname
        if fpath.is_file():
            txt = fpath.read_text(encoding="utf-8", errors="ignore")
            m = re.search(r"(?:Temperature|\bT)\s*=\s*([0-9.eE+-]+)", txt)
            if m:
                try:
                    return float(m.group(1))
                except ValueError:
                    pass
    return None


def _spatial_displacement_abs(events):
    """Devuelve el desplazamiento euclídeo 2D real de Ira en ``IraSpatialMove``."""
    if not _has_required_moves(events, ["IraSpatialMove"]):
        return 0.0
    b = events["IraSpatialMove"]["before"]
    a = events["IraSpatialMove"]["after"]
    ib, ip = a["ira"]
    return float(np.hypot(a["x"][ib, ip] - b["x"][ib, ip], a["y"][ib, ip] - b["y"][ib, ip]))


def discover_default_snapshots():
    """Selecciona automáticamente snapshots reales en régimen cuántico (baja T).

    Devuelve ``(ruta_topologica, ruta_espacial)``:
      - ``ruta_topologica`` prioriza simulaciones en régimen cuántico con pocas
        rodajas (``P_10``, T=0.5, P=10) para mostrar todo ``[0, beta]`` con
        fluctuaciones cuánticas reales y un ciclo de permutación explícito.
      - ``ruta_espacial`` elige el snapshot de baja temperatura (T <= 0.5) con
        el mayor desplazamiento espacial real de Ira (p. ej. ``T_0.25_swap``,
        T=0.25, desplazamiento 0.202), evitando seleccionar simulaciones de alta
        temperatura donde las trayectorias son casi rígidas/clásicas.
    """
    required_topo = ["Open", "Close", "Advance", "Recede", "Swap"]
    topo_path = None

    for candidate in PREFERRED_TOPOLOGICAL_SNAPSHOTS:
        if candidate.is_file():
            try:
                ev = read_worm_snapshots(candidate)
                if _has_required_moves(ev, required_topo):
                    topo_path = candidate
                    break
            except ValueError:
                continue

    if topo_path is None:
        for candidate in sorted(SCRIPT_DIR.rglob("outworm_snapshots.dat")):
            try:
                ev = read_worm_snapshots(candidate)
                if _has_required_moves(ev, required_topo):
                    topo_path = candidate
                    break
            except ValueError:
                continue

    if topo_path is None:
        raise FileNotFoundError(
            "No se encontró ningún outworm_snapshots.dat completo con Open/Close/Advance/Recede/Swap."
        )

    # Elegir snapshot de baja temperatura (T <= 0.5) con mayor desplazamiento real en IraSpatialMove
    topo_events = read_worm_snapshots(topo_path)
    spatial_path = topo_path
    best_disp = _spatial_displacement_abs(topo_events)

    if best_disp < 0.15:
        for candidate in sorted((SCRIPT_DIR / "Resultados").rglob("outworm_snapshots.dat")):
            temp = _read_snapshot_temperature(candidate)
            # Descartar régimen clásico de alta temperatura (trayectorias rígidas)
            if temp is not None and temp > 0.6:
                continue
            try:
                ev = read_worm_snapshots(candidate)
                if not _has_required_moves(ev, ["IraSpatialMove", "Swap"]):
                    continue
                disp = _spatial_displacement_abs(ev)
                if disp > best_disp:
                    best_disp = disp
                    spatial_path = candidate
            except ValueError:
                continue

    return topo_path, spatial_path


# ==============================================================================
# PROYECCIÓN 2D -> 1D A ESCALA 1:1 EXACTA, VENTANA TEMPORAL Y ETIQUETAS
# ==============================================================================

def _get_active_particles(move, before, after):
    """Identifica las partículas involucradas en el movimiento y su componente conexa de permutación."""
    nb = after["n_beads"]
    npart = after["n_particles"]
    active = set()

    for st in (before, after):
        if st["worm_open"]:
            active.add(st["ira"][1])
            active.add(st["masha"][1])

    for w in range(nb):
        for p in range(npart):
            if before["next"][w, p] != after["next"][w, p]:
                active.add(p)
                if before["next"][w, p] >= 0:
                    active.add(int(before["next"][w, p]))
                if after["next"][w, p] >= 0:
                    active.add(int(after["next"][w, p]))

    # Cerrar bajo ciclos de permutación presentes para no dejar aristas colgantes
    changed = True
    while changed:
        changed = False
        for st in (before, after):
            for w in range(nb):
                for p in range(npart):
                    np_ = int(st["next"][w, p])
                    if np_ >= 0 and np_ != p:
                        if p in active and np_ not in active:
                            active.add(np_)
                            changed = True
                        elif np_ in active and p not in active:
                            active.add(p)
                            changed = True
    return active


def _build_insert_remove_states(events, segment_len=3):
    """Construye los estados ``before``/``after`` de ``Insert`` y ``Remove`` sobre trayectorias reales.

    Nuestro motor en C implementa el algoritmo Worm canónico (N fijo, sin Insert/Remove),
    por lo que para ilustrar el par gran canónico Insert/Remove con fidelidad a la
    bibliografía tomamos las trayectorias reales del estado cerrado (``Open.before``)
    y convertimos un segmento real de ``segment_len`` rodajas de la partícula del gusano
    en el fragmento abierto insertado (en ``Insert``) o eliminado (en ``Remove``).
    """
    ref_closed = events["Open"]["before"]
    ref_open = events["Open"]["after"]
    nb = ref_closed["n_beads"]
    worm_p = ref_open["ira"][1]

    # Segmento contiguo de longitud M = segment_len centrado en el corte de Open
    M = max(1, min(segment_len, nb - 2))
    j0_orig = (ref_open["ira"][0] - 1) % nb
    j1_orig = (j0_orig + M) % nb
    seg_beads = {(j0_orig + k) % nb for k in range(M + 1)}

    def _copy_state(src):
        return {
            "n_beads": src["n_beads"],
            "n_particles": src["n_particles"],
            "worm_open": 0,
            "ira": (-1, -1),
            "masha": (-1, -1),
            "x": src["x"].copy(),
            "y": src["y"].copy(),
            "next": src["next"].copy(),
            "prev": src["prev"].copy(),
        }

    # Estado sin el gusano (solo las partículas espectadoras cerradas; carril worm_p vacío)
    without_worm = _copy_state(ref_closed)
    without_worm["next"][:, worm_p] = -1
    without_worm["prev"][:, worm_p] = -1

    # Estado con el segmento abierto insertado [j0_orig .. j1_orig] en el carril worm_p
    with_worm = _copy_state(without_worm)
    with_worm["worm_open"] = 1
    with_worm["masha"] = (j0_orig, worm_p)
    with_worm["ira"] = (j1_orig, worm_p)
    for k in range(M):
        w_cur = (j0_orig + k) % nb
        w_nxt = (j0_orig + k + 1) % nb
        with_worm["next"][w_cur, worm_p] = worm_p
        with_worm["prev"][w_nxt, worm_p] = worm_p
    # Asegurar que fuera del segmento [j0..j0+M] no queda nada conectado
    for w in range(nb):
        if w not in seg_beads:
            with_worm["next"][w, worm_p] = -1
            with_worm["prev"][w, worm_p] = -1

    return {
        "Insert": {"before": without_worm, "after": with_worm},
        "Remove": {"before": with_worm, "after": without_worm},
    }


def _format_conditions_text(events, temperature=None, note=None):
    """Formatea la cabecera con las condiciones físicas (T, N, P) de la simulación."""
    sample = next(iter(events.values()))["after"]
    n_beads = sample["n_beads"]
    n_particles = sample["n_particles"]
    parts = []
    if temperature is not None:
        parts.append(rf"$T = {temperature:g}$")
    parts.append(rf"$N = {n_particles}$")
    parts.append(rf"$P = {n_beads}$")
    base = "Simulación PIMC 2D: " + ", ".join(parts)
    if note:
        base += f"  ({note})"
    return base


def _select_particles(move, before, after):
    """Selecciona hasta 3 líneas de mundo (activas + espectadoras) en todos los movimientos, incluido Swap."""
    npart = after["n_particles"]
    active = _get_active_particles(move, before, after)

    sel = sorted(active)
    for p in range(npart):
        if p not in sel and len(sel) < 3:
            sel.append(p)
    return sorted(sel)


def _compute_window_and_shift(move, before, after, force_full_beta=False, window_slices=10):
    """Calcula el desplazamiento cíclico en tiempo imaginario y el número de rodajas visibles.

    El desplazamiento cíclico ``w' = (w - shift) mod P`` es una simetría exacta
    de la integral de camino periódica en ``[0, beta]`` y sitúa la transición
    activa en el centro vertical del diagrama.
    """
    nb = after["n_beads"]
    span_slices = 1
    if move == "Open":
        j0_orig = after["ira"][0]
    elif move == "Close":
        j0_orig = before["ira"][0]
    elif move == "Advance":
        j0_orig = before["ira"][0]
    elif move == "Recede":
        j0_orig = after["ira"][0]
    elif move == "Swap":
        j0_orig = before["ira"][0]
    elif move == "IraSpatialMove":
        j0_orig = (after["ira"][0] - 1) % nb
    elif move == "Insert":
        j0_orig = after["masha"][0]
        span_slices = (after["ira"][0] - after["masha"][0]) % nb
    elif move == "Remove":
        j0_orig = before["masha"][0]
        span_slices = (before["ira"][0] - before["masha"][0]) % nb
    else:
        j0_orig = 0

    full_beta = force_full_beta or (nb <= 12)
    n_show = nb if full_beta else min(nb, window_slices)
    target_j0 = max(1, (n_show - span_slices) // 2)
    shift = (j0_orig - target_j0) % nb
    return shift, n_show, full_beta


def _choose_projection_angle(move, before, after, selected_particles, rows):
    """Elige el ángulo de rotación 2D -> 1D ``r = x cos(theta) + y sin(theta)``.

    En una trampa armónica 2D isótropa, cualquier rotación rígida es una simetría
    exacta del hamiltoniano. Elegir ``theta`` según la geometría del evento
    muestra en verdadera magnitud el enlace o desplazamiento activo:
      - ``IraSpatialMove``: alinea ``r`` con el vector de desplazamiento 2D real.
      - ``Open`` / ``Close``: alinea con el enlace cortado/cerrado.
      - ``Swap``: maximiza la separación horizontal entre Ira y delta.
      - ``Advance`` / ``Recede``: maximiza la separación de centroides y la
        inclinación del enlace añadido/eliminado.
    """
    if move == "IraSpatialMove":
        ib, ip = after["ira"]
        dx = after["x"][ib, ip] - before["x"][ib, ip]
        dy = after["y"][ib, ip] - before["y"][ib, ip]
        return float(np.arctan2(dy, dx)) if np.hypot(dx, dy) > 1e-12 else 0.0

    if move in ("Open", "Close"):
        ref = after if move == "Open" else before
        ib, ip = ref["ira"]
        mb, mp = ref["masha"]
        dx = ref["x"][mb, mp] - ref["x"][ib, ip]
        dy = ref["y"][mb, mp] - ref["y"][ib, ip]
        if np.hypot(dx, dy) > 1e-6:
            return float(np.arctan2(dy, dx))

    if move == "Swap":
        w = before["ira"][0]
        p_i = before["ira"][1]
        p_d = after["ira"][1]
        dx = before["x"][w, p_d] - before["x"][w, p_i]
        dy = before["y"][w, p_d] - before["y"][w, p_i]
        if np.hypot(dx, dy) > 1e-6:
            return float(np.arctan2(dy, dx))

    best_th = 0.0
    best_score = -1.0
    for deg in range(0, 180, 5):
        th = np.deg2rad(deg)
        proj = after["x"] * np.cos(th) + after["y"] * np.sin(th)
        means = sorted(float(np.mean(proj[rows, p])) for p in selected_particles)
        sep = min(means[i + 1] - means[i] for i in range(len(means) - 1)) if len(means) > 1 else 0.0
        link_bonus = 0.0
        if move == "Advance":
            w0, p0 = before["ira"]
            w1, p1 = after["ira"]
            link_bonus = 0.35 * abs(float(proj[w1, p1] - proj[w0, p0]))
        elif move == "Recede":
            w0, p0 = after["ira"]
            w1, p1 = before["ira"]
            proj_b = before["x"] * np.cos(th) + before["y"] * np.sin(th)
            link_bonus = 0.35 * abs(float(proj_b[w1, p1] - proj_b[w0, p0]))
        score = sep + link_bonus
        if score > best_score:
            best_score = score
            best_th = th
    return float(best_th)


def _compute_1d_worldlines_exact(move, before, after, selected_particles, shift, n_show, min_gap=0.50):
    """Proyecta las trayectorias 2D -> 1D a **escala 1:1 exacta** sin compresión horizontal.

    Cada partícula mantiene intactas sus fluctuaciones cuánticas reales
    ``r(w, p) - r(w', p)`` en unidades reducidas del ``.dat``. Únicamente se
    aplica una traslación rígida por envolvente entre carriles distintos para
    que dos bosones en la trampa armónica no se superpongan visualmente salvo
    cuando existe una permutación real (``next[w, p] != p``).
    """
    nb = after["n_beads"]
    rows = [(y + shift) % nb for y in range(n_show)]
    theta = _choose_projection_angle(move, before, after, selected_particles, rows)

    r_before = before["x"] * np.cos(theta) + before["y"] * np.sin(theta)
    r_after = after["x"] * np.cos(theta) + after["y"] * np.sin(theta)

    # Orden izquierda -> derecha: espectadoras por centroide real y gusano activo a la derecha
    if move == "Swap":
        p_i = before["ira"][1]
        p_d = after["ira"][1]
        spectators = sorted(
            [p for p in selected_particles if p not in (p_i, p_d)],
            key=lambda p: float(np.mean(r_after[rows, p])),
        )
        ordered = spectators + [p_i, p_d]
    else:
        worm_p = before["ira"][1] if move in ("Close", "Remove") else after["ira"][1]
        others = sorted(
            [p for p in selected_particles if p != worm_p],
            key=lambda p: float(np.mean(r_after[rows, p])),
        )
        ordered = others + ([worm_p] if worm_p in selected_particles else [])

    # Empaquetado por envolvente real a escala 1:1 (cero compresión)
    rb_out = np.zeros_like(r_before)
    ra_out = np.zeros_like(r_after)

    # Margen holgado desde el eje vertical tau (x = 0) para que las etiquetas
    # situadas a la izquierda de la primera línea de mundo nunca toquen el eje.
    cursor_x = 0.80
    for p in ordered:
        valid = [w for w in rows if bead_exists(before, w, p) or bead_exists(after, w, p)]
        vals = np.concatenate([r_before[valid, p], r_after[valid, p]]) if valid else np.array([0.0])
        min_v = float(np.min(vals))
        max_v = float(np.max(vals))
        shift_x = cursor_x - min_v
        rb_out[:, p] = r_before[:, p] + shift_x
        ra_out[:, p] = r_after[:, p] + shift_x
        cursor_x = (max_v + shift_x) + min_gap

    right_edge = cursor_x - min_gap
    return rb_out, ra_out, ordered, right_edge


def _point_to_segment_dist(px, py, x1, y1, x2, y2, aspect=1.0):
    """Distancia euclídea en coordenadas visuales entre un punto y un segmento."""
    pxa, x1a, x2a = px * aspect, x1 * aspect, x2 * aspect
    dx, dy = x2a - x1a, y2 - y1
    l2 = dx * dx + dy * dy
    if l2 < 1e-12:
        return float(np.hypot(pxa - x1a, py - y1))
    t = max(0.0, min(1.0, ((pxa - x1a) * dx + (py - y1) * dy) / l2))
    return float(np.hypot(pxa - (x1a + t * dx), py - (y1 + t * dy)))


def _place_label_auto(
    ax,
    bx,
    by,
    text,
    preferred_dirs,
    beads,
    segments,
    guide_ys,
    placed_labels,
    x_bounds,
    y_bounds,
    aspect=1.0,
    fontsize=12.5,
    color=COLOR_INK,
):
    """Coloca una etiqueta matemática junto a su bead maximizando la holgura libre.

    Evita automáticamente colisiones con cuentas, segmentos, líneas guía
    horizontales (``j_0``, ``j_0+1``, ``beta``), eje vertical ``tau``, eje
    horizontal ``r`` y otras etiquetas ya colocadas.
    """
    best_score = -1e9
    best_pos = (bx + preferred_dirs[0][0], by + preferred_dirs[0][1], preferred_dirs[0][2], preferred_dirs[0][3])

    for rank, (ox, oy, ha, va) in enumerate(preferred_dirs):
        cx, cy = bx + ox, by + oy
        if not (x_bounds[0] <= cx <= x_bounds[1] and y_bounds[0] <= cy <= y_bounds[1]):
            continue
        d_beads = min((float(np.hypot((cx - x) * aspect, cy - y)) for x, y in beads), default=10.0)
        d_segs = min(
            (_point_to_segment_dist(cx, cy, x1, y1, x2, y2, aspect) for x1, y1, x2, y2 in segments),
            default=10.0,
        )
        d_guides = min((abs(cy - gy) for gy in guide_ys), default=10.0)
        d_lbls = min((float(np.hypot((cx - lx) * aspect, cy - ly)) for lx, ly in placed_labels), default=10.0)
        d_yaxis = cx * aspect  # distancia visual al eje vertical tau (x = 0)

        clearance = min(d_beads * 0.95, d_segs * 1.05, d_guides * 1.50, d_lbls * 0.85, d_yaxis * 1.15)
        score = clearance - 0.015 * rank
        if score > best_score:
            best_score = score
            best_pos = (cx, cy, ha, va)

    cx, cy, ha, va = best_pos
    placed_labels.append((cx, cy))
    ax.text(cx, cy, text, fontsize=fontsize, ha=ha, va=va, color=color, zorder=10)


# ==============================================================================
# DIBUJO DE PANELES Y LEYENDA PERSONALIZADA EN COLOR
# ==============================================================================

class _HandlerStyledBeadLine(HandlerBase):
    """Dibuja un icono de leyenda fiel al estilo del gráfico (incluyendo círculo rojo discontinuo)."""

    def __init__(self, line_color, line_style, line_width, face_color, edge_color, edge_style="-"):
        super().__init__()
        self.line_color = line_color
        self.line_style = line_style
        self.line_width = line_width
        self.face_color = face_color
        self.edge_color = edge_color
        self.edge_style = edge_style

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        ymid = ydescent + 0.5 * height
        xmid = xdescent + 0.5 * width
        line = Line2D(
            [xdescent, xdescent + width],
            [ymid, ymid],
            color=self.line_color,
            linestyle=self.line_style,
            linewidth=self.line_width,
            transform=trans,
        )
        if self.line_style == "--":
            line.set_dashes((2.2, 1.8))
        radius = 0.37 * height
        circle = Circle(
            (xmid, ymid),
            radius=radius,
            facecolor=self.face_color,
            edgecolor=self.edge_color,
            linestyle=self.edge_style,
            linewidth=1.20,
            transform=trans,
            zorder=4,
        )
        return [line, circle]


def _add_minimal_legend(fig, n_particles_legend=3, y_anchor=0.015, fontsize=9.4):
    """Añade una leyenda simétrica en dos filas: arriba partículas y abajo transiciones Worm."""
    p_styles = _particle_styles_for_lanes(n_particles_legend)
    p_handles = []
    p_labels = []
    handler_map = {}

    for idx, (lc, fc, ec) in enumerate(p_styles, start=1):
        h = Line2D([], [])
        p_handles.append(h)
        p_labels.append(f"Partícula {idx}")
        handler_map[h] = _HandlerStyledBeadLine(lc, "-", 1.55, fc, ec, "-")

    h_added = Line2D([], [])
    h_removed = Line2D([], [])
    t_handles = [h_added, h_removed]
    t_labels = ["Añadido / creado", "Eliminado / cortado"]
    handler_map[h_added] = _HandlerStyledBeadLine(COLOR_ADDED_LINE, "-", 2.10, COLOR_ADDED_FILL, COLOR_ADDED_EDGE, "-")
    handler_map[h_removed] = _HandlerStyledBeadLine(COLOR_REM_LINE, "--", 1.75, "white", COLOR_REM_EDGE, "--")

    # Separación vertical adaptada a la altura de la figura (en fracción de figura)
    fig_h = fig.get_figheight()
    row_gap = 0.28 / max(fig_h, 3.0)

    # Fila superior: partículas (centrada)
    leg_p = fig.legend(
        p_handles,
        p_labels,
        handler_map=handler_map,
        loc="lower center",
        ncol=len(p_handles),
        frameon=False,
        fontsize=fontsize,
        columnspacing=1.6,
        handlelength=2.2,
        bbox_to_anchor=(0.5, y_anchor + row_gap),
    )
    fig.add_artist(leg_p)

    # Fila inferior: estados añadido/eliminado (centrada)
    fig.legend(
        t_handles,
        t_labels,
        handler_map=handler_map,
        loc="lower center",
        ncol=2,
        frameon=False,
        fontsize=fontsize,
        columnspacing=2.0,
        handlelength=2.2,
        bbox_to_anchor=(0.5, y_anchor),
    )


def draw_worm_move_panel(ax, move, before, after, label_title=None, force_full_beta=False):
    """Dibuja un movimiento Worm real ``before`` -> ``after`` a escala 1:1 con color por partícula."""
    nb = after["n_beads"]
    selected = _select_particles(move, before, after)
    shift, n_show, full_beta = _compute_window_and_shift(
        move, before, after, force_full_beta=force_full_beta, window_slices=10
    )
    rb, ra, ordered, right_edge = _compute_1d_worldlines_exact(
        move, before, after, selected, shift, n_show, min_gap=0.50
    )
    sel_set = set(ordered)
    lane_styles = _particle_styles_for_lanes(len(ordered))
    style_by_p = {p: lane_styles[idx] for idx, p in enumerate(ordered)}

    def y_of(w):
        return (w - shift) % nb

    if move == "Open":
        j0 = y_of(after["ira"][0])
        j1 = j0 + 1
        j1_label = r"$j_0+1$"
    elif move == "Close":
        j0 = y_of(before["ira"][0])
        j1 = j0 + 1
        j1_label = r"$j_0+1$"
    elif move == "Advance":
        j0 = y_of(before["ira"][0])
        j1 = j0 + 1
        j1_label = r"$j_0+1$"
    elif move == "Recede":
        j0 = y_of(after["ira"][0])
        j1 = j0 + 1
        j1_label = r"$j_0+1$"
    elif move == "Swap":
        j0 = y_of(before["ira"][0])
        j1 = j0 + 1
        j1_label = r"$j_0+1$"
    elif move == "IraSpatialMove":
        j0 = y_of((after["ira"][0] - 1) % nb)
        j1 = j0 + 1
        j1_label = r"$j_0+1$"
    elif move == "Insert":
        j0 = y_of(after["masha"][0])
        j1 = y_of(after["ira"][0])
        j1_label = r"$j_0+M$"
    elif move == "Remove":
        j0 = y_of(before["masha"][0])
        j1 = y_of(before["ira"][0])
        j1_label = r"$j_0+M$"
    else:
        j0 = 0
        j1 = 1
        j1_label = r"$j_0+1$"

    x_right = right_edge + 0.72
    unit_x = max(x_right / 4.8, 0.75)  # unidad relativa para flechas y offsets tipográficos

    # Guías horizontales discontinuas en j_0, j_0 + 1 y beta (si se muestra [0, beta])
    guide_ys = [j0, j1]
    if full_beta:
        ax.plot(
            [0.0, x_right - 0.14 * unit_x],
            [n_show, n_show],
            color=COLOR_BETA_GUIDE,
            ls="--",
            lw=0.95,
            dashes=(5.5, 3.2),
            zorder=1,
        )
        guide_ys.append(n_show)
    ax.plot(
        [0.0, x_right - 0.14 * unit_x],
        [j0, j0],
        color=COLOR_GUIDE,
        ls="--",
        lw=0.75,
        dashes=(5.0, 3.5),
        zorder=1,
    )
    ax.plot(
        [0.0, x_right - 0.14 * unit_x],
        [j1, j1],
        color=COLOR_GUIDE,
        ls="--",
        lw=0.75,
        dashes=(5.0, 3.5),
        zorder=1,
    )

    drawn_segments = []
    drawn_beads = []

    # 1. Enlaces en tiempo imaginario (color propio por partícula, verde añadido, rojo discontinuo eliminado)
    n_edge_rows = n_show if full_beta else (n_show - 1)
    for y_row in range(n_edge_rows):
        w = (y_row + shift) % nb
        w_next = (w + 1) % nb
        y_next = y_row + 1
        for p in ordered:
            p_line, _, _ = style_by_p[p]
            nb_p = int(before["next"][w, p])
            na_p = int(after["next"][w, p])

            if move == "IraSpatialMove" and (w_next, na_p) == after["ira"] and nb_p == na_p and na_p in sel_set:
                x1b, x2b = float(rb[w, p]), float(rb[w_next, nb_p])
                x1a, x2a = float(ra[w, p]), float(ra[w_next, na_p])
                ax.plot([x1b, x2b], [y_row, y_next], color=COLOR_REM_LINE, ls="--", lw=1.75, dashes=(2.5, 1.7), zorder=4)
                ax.plot([x1a, x2a], [y_row, y_next], color=COLOR_ADDED_LINE, ls="-", lw=2.20, zorder=5)
                drawn_segments.extend([(x1b, y_row, x2b, y_next), (x1a, y_row, x2a, y_next)])
                continue

            if nb_p == na_p:
                if na_p in sel_set:
                    x1, x2 = float(ra[w, p]), float(ra[w_next, na_p])
                    ax.plot([x1, x2], [y_row, y_next], color=p_line, ls="-", lw=1.55, zorder=3)
                    drawn_segments.append((x1, y_row, x2, y_next))
            else:
                if nb_p in sel_set:
                    x1, x2 = float(rb[w, p]), float(rb[w_next, nb_p])
                    ax.plot([x1, x2], [y_row, y_next], color=COLOR_REM_LINE, ls="--", lw=1.80, dashes=(2.5, 1.7), zorder=4)
                    drawn_segments.append((x1, y_row, x2, y_next))
                if na_p in sel_set:
                    x1, x2 = float(ra[w, p]), float(ra[w_next, na_p])
                    ax.plot([x1, x2], [y_row, y_next], color=COLOR_ADDED_LINE, ls="-", lw=2.20, zorder=5)
                    drawn_segments.append((x1, y_row, x2, y_next))

    # 2. Cuentas (beads) con color propio por partícula
    base_ms = 6.3 if move == "IraSpatialMove" else 7.0
    ms = base_ms if n_show <= 12 else max(3.8, base_ms * (10.0 / n_show))
    scatter_s = (ms ** 2) * 1.15
    n_bead_rows = (n_show + 1) if full_beta else n_show

    for y_row in range(n_bead_rows):
        w = (y_row + shift) % nb
        for p in ordered:
            _, p_fill, p_edge = style_by_p[p]
            # Copia periódica superior en tau = beta
            if full_beta and y_row == n_show:
                w_prev = (n_show - 1 + shift) % nb
                has_in = any(
                    int(after["next"][w_prev, q]) == p or int(before["next"][w_prev, q]) == p
                    for q in ordered
                )
                if not has_in:
                    continue
                bx = float(ra[w, p])
                ax.plot(bx, n_show, marker="o", ms=ms, mfc=p_fill, mec=p_edge, mew=0.95, zorder=6)
                drawn_beads.append((bx, float(n_show)))
                continue

            ex_b = bead_exists(before, w, p)
            ex_a = bead_exists(after, w, p)

            if move == "IraSpatialMove" and (w, p) == after["ira"]:
                xb, xa = float(rb[w, p]), float(ra[w, p])
                ax.scatter(
                    [xb],
                    [y_row],
                    s=scatter_s,
                    facecolors="white",
                    edgecolors=COLOR_REM_EDGE,
                    linewidths=1.35,
                    linestyles="--",
                    zorder=7,
                )
                ax.plot(xa, y_row, marker="o", ms=ms, mfc=COLOR_ADDED_FILL, mec=COLOR_ADDED_EDGE, mew=0.95, zorder=8)
                drawn_beads.extend([(xb, float(y_row)), (xa, float(y_row))])
            elif ex_b and ex_a:
                bx = float(ra[w, p])
                ax.plot(bx, y_row, marker="o", ms=ms, mfc=p_fill, mec=p_edge, mew=0.95, zorder=6)
                drawn_beads.append((bx, float(y_row)))
            elif not ex_b and ex_a:
                bx = float(ra[w, p])
                ax.plot(bx, y_row, marker="o", ms=ms, mfc=COLOR_ADDED_FILL, mec=COLOR_ADDED_EDGE, mew=0.95, zorder=7)
                drawn_beads.append((bx, float(y_row)))
            elif ex_b and not ex_a:
                bx = float(rb[w, p])
                ax.scatter(
                    [bx],
                    [y_row],
                    s=scatter_s,
                    facecolors="white",
                    edgecolors=COLOR_REM_EDGE,
                    linewidths=1.35,
                    linestyles="--",
                    zorder=7,
                )
                drawn_beads.append((bx, float(y_row)))

    # 3. Etiquetas matemáticas limpias (I, M, alpha, delta) sin colisiones
    y_top_axis = n_show + (1.15 if full_beta else 0.55)
    aspect = (y_top_axis / max(x_right, 1.0)) * 0.72
    x_bounds = (0.34 * unit_x, x_right - 0.10 * unit_x)
    y_bounds = (0.35, (n_show - 0.35) if full_beta else (n_show - 0.25))
    placed_labels = []

    dx1, dx2 = 0.24 * unit_x, 0.34 * unit_x
    dy1, dy2 = 0.48, 0.56
    dirs_ur = [(dx1, dy1, "left", "center"), (dx2, dy2, "left", "center"), (-dx1, dy1, "right", "center"), (dx1, -dy1, "left", "center")]
    dirs_lr = [(dx1, -dy1, "left", "center"), (dx2, -dy2, "left", "center"), (-dx1, -dy1, "right", "center"), (dx1, dy1, "left", "center")]
    dirs_ul = [(-dx1, dy1, "right", "center"), (-dx2, dy2, "right", "center"), (dx1, dy1, "left", "center"), (-dx1, -dy1, "right", "center")]
    dirs_ll = [(-dx1, -dy1, "right", "center"), (-dx2, -dy2, "right", "center"), (dx1, -dy1, "left", "center"), (-dx1, dy1, "right", "center")]

    def _place(bx, by, txt, dirs, col=COLOR_INK):
        _place_label_auto(
            ax, bx, by, txt, dirs, drawn_beads, drawn_segments, guide_ys,
            placed_labels, x_bounds, y_bounds, aspect, color=col,
        )

    if move == "Open":
        ib, ip = after["ira"]
        mb, mp = after["masha"]
        _place(float(ra[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_lr, COLOR_REM_LINE)
        _place(float(ra[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ur, style_by_p[mp][2])
    elif move == "Close":
        ib, ip = before["ira"]
        mb, mp = before["masha"]
        _place(float(rb[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_lr, COLOR_ADDED_EDGE)
        _place(float(rb[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ur, style_by_p[mp][2])
    elif move == "Advance":
        ib, ip = after["ira"]
        mb, mp = after["masha"]
        _place(float(ra[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_lr, COLOR_ADDED_EDGE)
        if 0 <= y_of(mb) < n_show:
            _place(float(ra[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ur, style_by_p[mp][2])
    elif move == "Recede":
        ib, ip = before["ira"]
        mb, mp = before["masha"]
        _place(float(rb[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_lr, COLOR_REM_LINE)
        if 0 <= y_of(mb) < n_show:
            _place(float(rb[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ur, style_by_p[mp][2])
    elif move == "Swap":
        w = before["ira"][0]
        wn = (w + 1) % nb
        p_i = before["ira"][1]
        p_d = after["ira"][1]
        p_a = int(after["next"][w, p_i])
        mb, mp = after["masha"]
        _place(float(ra[w, p_i]), float(y_of(w)), r"$\mathcal{I}$", dirs_ll, COLOR_ADDED_EDGE)
        _place(float(ra[w, p_d]), float(y_of(w)), r"$\delta$", dirs_lr, COLOR_REM_LINE)
        _place(float(ra[wn, p_a]), float(y_of(wn)), r"$\alpha$", dirs_ur, style_by_p[p_a][2])
        if 0 <= y_of(mb) < n_show:
            # Explorar ambos lados por encima de Masha (j_0+1) para elegir siempre
            # el hueco blanco más amplio lejos de Ira (j_0) y de las partículas vecinas.
            masha_dirs = [
                (-dx1, dy1, "right", "center"),
                (-dx2, dy2, "right", "center"),
                (dx1, dy1, "left", "center"),
                (dx2, dy2, "left", "center"),
                (0.42 * unit_x, dy1, "left", "center"),
                (-0.42 * unit_x, dy1, "right", "center"),
            ]
            _place(float(ra[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", masha_dirs, style_by_p[mp][2])
    elif move == "Insert":
        ib, ip = after["ira"]
        mb, mp = after["masha"]
        _place(float(ra[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_ul, COLOR_ADDED_EDGE)
        _place(float(ra[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ll, COLOR_ADDED_EDGE)
    elif move == "Remove":
        ib, ip = before["ira"]
        mb, mp = before["masha"]
        _place(float(rb[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_ul, COLOR_REM_LINE)
        _place(float(rb[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ll, COLOR_REM_LINE)
    elif move == "IraSpatialMove":
        ib, ip = after["ira"]
        mb, mp = after["masha"]
        _place(float(rb[ib, ip]), float(y_of(ib)), r"$\mathcal{I}$", dirs_ul, COLOR_REM_LINE)
        _place(float(ra[ib, ip]), float(y_of(ib)), r"$\mathcal{I}'$", dirs_ur, COLOR_ADDED_EDGE)
        if 0 <= y_of(mb) < n_show:
            _place(float(ra[mb, mp]), float(y_of(mb)), r"$\mathcal{M}$", dirs_ur, style_by_p[mp][2])

    # 4. Ejes estilo bibliografía (flechas en tau y r, sin recuadro ni rejilla)
    ax.annotate(
        "",
        xy=(0.0, y_top_axis),
        xytext=(0.0, 0.0),
        arrowprops=dict(arrowstyle="-|>,head_width=0.20,head_length=0.38", color=COLOR_INK, lw=1.05),
        zorder=5,
    )
    ax.annotate(
        "",
        xy=(x_right, 0.0),
        xytext=(0.0, 0.0),
        arrowprops=dict(arrowstyle="-|>,head_width=0.20,head_length=0.38", color=COLOR_INK, lw=1.05),
        zorder=5,
    )

    x_tick = -0.17 * unit_x
    ax.text(x_tick, y_top_axis - 0.15, r"$\tau$", fontsize=12.0, ha="right", va="center", color=COLOR_INK)
    if full_beta:
        ax.text(x_tick, n_show, r"$\beta$", fontsize=11.5, ha="right", va="center", color=COLOR_INK)
        ax.text(-0.12 * unit_x, -0.32, r"$0$", fontsize=10.5, ha="right", va="top", color=COLOR_INK)
    ax.text(x_tick, j1, j1_label, fontsize=10.5, ha="right", va="center", color=COLOR_INK)
    ax.text(x_tick, j0, r"$j_0$", fontsize=10.5, ha="right", va="center", color=COLOR_INK)
    ax.text(x_right - 0.10 * unit_x, -0.32, r"$r$", fontsize=12.0, ha="center", va="top", color=COLOR_INK)

    # Título limpio centrado debajo de cada panel (como en la bibliografía)
    ax.text(x_right * 0.48, -1.08, label_title or move, fontsize=12.5, ha="center", va="top", color=COLOR_INK)

    ax.set_xlim(-1.05 * unit_x, x_right + 0.25 * unit_x)
    ax.set_ylim(-1.62, y_top_axis + 0.32)
    ax.axis("off")
    return len(ordered)


# ==============================================================================
# GUARDADO, LIMPIEZA DE GRÁFICOS ANTIGUOS Y COMPOSICIÓN DE FIGURAS
# ==============================================================================

def save_figure(fig, filename, output_dir=OUTPUT_DIR, copy_overleaf=True):
    """Guarda PNG (300 DPI) y PDF vectorial en ``output_dir`` y opcionalmente en Overleaf."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    png_out = output_dir / filename
    pdf_out = png_out.with_suffix(".pdf")

    fig.savefig(png_out, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_out, bbox_inches="tight", facecolor="white")

    copied_overleaf = False
    if copy_overleaf:
        try:
            OVERLEAF_DIR.mkdir(parents=True, exist_ok=True)
            shutil.copy2(png_out, OVERLEAF_DIR / png_out.name)
            shutil.copy2(pdf_out, OVERLEAF_DIR / pdf_out.name)
            copied_overleaf = True
        except OSError as exc:
            print(f"  [AVISO] No se pudo exportar a {OVERLEAF_DIR}: {exc}")

    plt.close(fig)
    dest = f"{output_dir.name}/ y overleaf/imágenes/" if copied_overleaf else f"{output_dir}/"
    print(f"  [GENERADO] {filename:<34} -> {dest}")
    return copied_overleaf


def clean_obsolete_figures(output_dir=OUTPUT_DIR, clean_overleaf=True):
    """Elimina los gráficos antiguos (Dornheim sintéticos y before/after solapados)."""
    folders = [Path(output_dir)]
    if clean_overleaf:
        folders.append(OVERLEAF_DIR)

    removed = 0
    for folder in folders:
        if not folder.exists():
            continue
        for stem in OBSOLETE_FIGURE_STEMS:
            for ext in (".png", ".pdf"):
                fpath = folder / f"{stem}{ext}"
                if fpath.exists():
                    try:
                        fpath.unlink()
                        removed += 1
                    except OSError:
                        pass
    if removed > 0:
        print(f"  [LIMPIEZA] Eliminados {removed} archivos de gráficos obsoletos.")


def make_panel_completo(events, spatial_events=None, include_spatial=False,
                        temperature=None, force_full_beta=False,
                        output_dir=OUTPUT_DIR, copy_overleaf=True):
    """Genera ``figura_panel_completo_worm.{png,pdf}`` con las 4 filas de la bibliografía
    (Insert/Remove, Open/Close, Advance/Recede y Swap) y cabecera con T, N y P."""
    required = ["Open", "Close", "Advance", "Recede", "Swap"]
    if not _has_required_moves(events, required):
        missing = [m for m in required if m not in events or "before" not in events[m] or "after" not in events[m]]
        raise ValueError(f"Faltan movimientos completos para el panel maestro: {missing}")

    ins_rem = _build_insert_remove_states(events, segment_len=3)
    header_text = _format_conditions_text(events, temperature=temperature)

    if include_spatial and spatial_events is not None and _has_required_moves(spatial_events, ["IraSpatialMove"]):
        fig, axs = plt.subplots(4, 2, figsize=(9.0, 14.8), dpi=300)
        layout = [
            (axs[0, 0], "Insert", ins_rem["Insert"]),
            (axs[0, 1], "Remove", ins_rem["Remove"]),
            (axs[1, 0], "Open", events["Open"]),
            (axs[1, 1], "Close", events["Close"]),
            (axs[2, 0], "Advance", events["Advance"]),
            (axs[2, 1], "Recede", events["Recede"]),
            (axs[3, 0], "IraSpatialMove", spatial_events["IraSpatialMove"]),
            (axs[3, 1], "Swap", events["Swap"]),
        ]
        fig.subplots_adjust(hspace=0.14, wspace=0.14, top=0.955, bottom=0.075)
        max_p = 1
        for ax, move, pair in layout:
            max_p = max(max_p, draw_worm_move_panel(ax, move, pair["before"], pair["after"], force_full_beta=force_full_beta))
        fig.suptitle(header_text, fontsize=12.5, y=0.985, color=COLOR_INK)
        _add_minimal_legend(fig, n_particles_legend=max_p, y_anchor=0.012, fontsize=9.6)
    else:
        # Disposición exacta de la bibliografía: Insert|Remove, Open|Close, Advance|Recede y Swap centrado
        fig = plt.figure(figsize=(8.8, 14.8), dpi=300)
        gs = fig.add_gridspec(4, 4, hspace=0.12, wspace=0.14, top=0.955, bottom=0.075)
        axes = [
            (fig.add_subplot(gs[0, 0:2]), "Insert", ins_rem["Insert"]),
            (fig.add_subplot(gs[0, 2:4]), "Remove", ins_rem["Remove"]),
            (fig.add_subplot(gs[1, 0:2]), "Open", events["Open"]),
            (fig.add_subplot(gs[1, 2:4]), "Close", events["Close"]),
            (fig.add_subplot(gs[2, 0:2]), "Advance", events["Advance"]),
            (fig.add_subplot(gs[2, 2:4]), "Recede", events["Recede"]),
            (fig.add_subplot(gs[3, 1:3]), "Swap", events["Swap"]),
        ]
        max_p = 1
        for ax, move, pair in axes:
            max_p = max(
                max_p,
                draw_worm_move_panel(
                    ax,
                    move,
                    pair["before"],
                    pair["after"],
                    force_full_beta=force_full_beta,
                ),
            )
        fig.suptitle(header_text, fontsize=12.5, y=0.985, color=COLOR_INK)
        _add_minimal_legend(fig, n_particles_legend=max_p, y_anchor=0.012, fontsize=9.6)

    save_figure(fig, "figura_panel_completo_worm.png", output_dir=output_dir, copy_overleaf=copy_overleaf)


def make_pair_figure(events, move_left, move_right, filename,
                     temperature=None, note=None, force_full_beta=False,
                     output_dir=OUTPUT_DIR, copy_overleaf=True):
    """Genera una figura horizontal 1x2 para una pareja de movimientos inversos con cabecera T, N, P."""
    if not _has_required_moves(events, [move_left, move_right]):
        print(f"  [OMITIDO] {filename}: faltan eventos {move_left}/{move_right}")
        return
    fig, axs = plt.subplots(1, 2, figsize=(8.8, 4.75), dpi=300)
    fig.subplots_adjust(wspace=0.16, top=0.89, bottom=0.20)
    n1 = draw_worm_move_panel(axs[0], move_left, events[move_left]["before"], events[move_left]["after"], force_full_beta=force_full_beta)
    n2 = draw_worm_move_panel(axs[1], move_right, events[move_right]["before"], events[move_right]["after"], force_full_beta=force_full_beta)
    fig.suptitle(_format_conditions_text(events, temperature=temperature, note=note), fontsize=11.5, y=0.965, color=COLOR_INK)
    # En Insert/Remove el tercer carril es el gusano insertado/eliminado (verde/rojo),
    # por lo que solo se listan en la leyenda las partículas espectadoras sin modificar.
    n_leg = max(1, max(n1, n2) - 1) if move_left == "Insert" else max(n1, n2)
    _add_minimal_legend(fig, n_particles_legend=n_leg, y_anchor=0.015, fontsize=9.3)
    save_figure(fig, filename, output_dir=output_dir, copy_overleaf=copy_overleaf)


def make_single_figure(events, move, filename,
                       temperature=None, note=None, force_full_beta=False,
                       output_dir=OUTPUT_DIR, copy_overleaf=True):
    """Genera una figura individual limpia para un movimiento concreto con cabecera T, N, P."""
    if not _has_required_moves(events, [move]):
        print(f"  [OMITIDO] {filename}: falta evento {move}")
        return
    fig, ax = plt.subplots(figsize=(5.6, 5.05), dpi=300)
    fig.subplots_adjust(left=0.14, right=0.86, top=0.89, bottom=0.20)
    n_p = draw_worm_move_panel(ax, move, events[move]["before"], events[move]["after"], force_full_beta=force_full_beta)
    fig.suptitle(_format_conditions_text(events, temperature=temperature, note=note), fontsize=10.8, y=0.965, color=COLOR_INK)
    _add_minimal_legend(fig, n_particles_legend=n_p, y_anchor=0.015, fontsize=9.0)
    save_figure(fig, filename, output_dir=output_dir, copy_overleaf=copy_overleaf)


# ==============================================================================
# PUNTO DE ENTRADA PRINCIPAL
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--from-simulation",
        type=Path,
        default=None,
        metavar="SNAPSHOTS",
        help="Archivo outworm_snapshots.dat concreto para generar todas las figuras",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=OUTPUT_DIR,
        metavar="DIR",
        help=f"Directorio de salida (por defecto: {OUTPUT_DIR})",
    )
    parser.add_argument(
        "--no-overleaf",
        action="store_true",
        help="No copiar ni limpiar figuras en ../overleaf/imágenes/",
    )
    parser.add_argument(
        "--full-beta",
        action="store_true",
        help="Mostrar todas las rodajas [0, beta] incluso cuando P > 12",
    )
    parser.add_argument(
        "--include-spatial-in-panel",
        action="store_true",
        help="Incluir IraSpatialMove en el panel completo (rejilla 3x2 en lugar de 2+2+1)",
    )
    args = parser.parse_args()

    configure_publication_style()
    copy_overleaf = not args.no_overleaf

    if args.from_simulation is not None:
        topo_path = args.from_simulation
        spatial_path = args.from_simulation
    else:
        topo_path, spatial_path = discover_default_snapshots()

    topo_T = _read_snapshot_temperature(topo_path)
    spatial_T = _read_snapshot_temperature(spatial_path)
    print("=" * 72)
    print("Generando figuras Worm estilo bibliografía en color (escala 1:1 real)")
    print("=" * 72)
    print(f"  Snapshot principal (Open/Close/Advance/Recede/Swap): {topo_path}"
          + (f" (T={topo_T:g})" if topo_T is not None else ""))
    if spatial_path != topo_path:
        print(f"  Snapshot IraSpatialMove (baja T, salto visible):     {spatial_path}"
              + (f" (T={spatial_T:g})" if spatial_T is not None else ""))

    topo_events = read_worm_snapshots(topo_path)
    spatial_events = topo_events if spatial_path == topo_path else read_worm_snapshots(spatial_path)
    ins_rem_events = _build_insert_remove_states(topo_events, segment_len=3)

    clean_obsolete_figures(output_dir=args.output_dir, clean_overleaf=copy_overleaf)

    make_panel_completo(
        topo_events,
        spatial_events=spatial_events,
        include_spatial=args.include_spatial_in_panel,
        temperature=topo_T,
        force_full_beta=args.full_beta,
        output_dir=args.output_dir,
        copy_overleaf=copy_overleaf,
    )
    make_pair_figure(
        ins_rem_events,
        "Insert",
        "Remove",
        "worm_insert_remove.png",
        temperature=topo_T,
        note="gran canónico",
        force_full_beta=args.full_beta,
        output_dir=args.output_dir,
        copy_overleaf=copy_overleaf,
    )
    make_pair_figure(
        topo_events,
        "Open",
        "Close",
        "worm_open_close.png",
        temperature=topo_T,
        force_full_beta=args.full_beta,
        output_dir=args.output_dir,
        copy_overleaf=copy_overleaf,
    )
    make_pair_figure(
        topo_events,
        "Advance",
        "Recede",
        "worm_advance_recede.png",
        temperature=topo_T,
        force_full_beta=args.full_beta,
        output_dir=args.output_dir,
        copy_overleaf=copy_overleaf,
    )
    make_single_figure(
        topo_events,
        "Swap",
        "worm_swap.png",
        temperature=topo_T,
        force_full_beta=args.full_beta,
        output_dir=args.output_dir,
        copy_overleaf=copy_overleaf,
    )
    make_single_figure(
        spatial_events,
        "IraSpatialMove",
        "worm_ira_spatial.png",
        temperature=spatial_T,
        force_full_beta=args.full_beta,
        output_dir=args.output_dir,
        copy_overleaf=copy_overleaf,
    )

    print("=" * 72)
    print(f"Figuras actualizadas en: {args.output_dir}")
    if copy_overleaf:
        print(f"Sincronizadas también en: {OVERLEAF_DIR} (si es accesible)")
    print("=" * 72)


if __name__ == "__main__":
    main()
