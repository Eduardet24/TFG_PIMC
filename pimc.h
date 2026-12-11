/**
 * @file pimc.h
 * @brief Declaraciones de movimientos PIMC, modos normales armónicos y algoritmo Worm.
 */

#ifndef _PIMC_H_
#define _PIMC_H_

/* ============================================================================
 * Movimientos PIMC añadidos o adaptados en el TFG sobre el código base:
 *  - PIMCMoveOneByOneSweep: barrido en paralelo por rodajas pares/impares.
 *  - PIMCMoveHarmonicNormalModes: muestreo exacto en modos de Fourier para
 *    trampa armónica (compatible también con los anillos permutados del Worm).
 * ============================================================================ */

/** @brief Mueve una a una todas las partículas de la rodaja temporal @p w. */
void PIMCMoveOneByOne(int w);

/** @brief Barrido completo sobre todas las rodajas con esquema par/impar en OpenMP. */
void PIMCMoveOneByOneSweep(void);

/** @brief Movimiento PIMC de una rodaja para el pseudopotencial 1D heredado de PIGS. */
void PIMCPseudopotentialMoveOneByOne(int w);

#ifdef PIMC_HARMONIC_NORMAL_MODES
/** @brief Remuestrea de forma exacta todos los anillos cerrados en la trampa armónica. */
void PIMCMoveHarmonicNormalModes(void);
#endif

/**
 * @brief Estado geométrico de los dos extremos abiertos del gusano (Ira y Masha).
 */
struct Worm {
  DOUBLE x_ira;    /**< Coordenada x actual de la cabeza Ira. */
  DOUBLE y_ira;    /**< Coordenada y actual de la cabeza Ira. */
  DOUBLE z_ira;    /**< Coordenada z actual de la cabeza Ira. */
  DOUBLE x_masha;  /**< Coordenada x actual de la cola Masha. */
  DOUBLE y_masha;  /**< Coordenada y actual de la cola Masha. */
  DOUBLE z_masha;  /**< Coordenada z actual de la cola Masha. */
  int w;           /**< Rodaja temporal donde se encuentra Ira (-1 en sector Z). */
  int i;           /**< Índice de partícula de Ira (-1 en sector Z). */
};

/** @brief Instancia global con las coordenadas actuales de Ira y Masha. */
extern struct Worm worm;

#ifdef WORM_ALGORITHM
/* --- Memoria e inicialización del algoritmo Worm --- */

/** @brief Reserva enlaces, búferes temporales e histogramas del algoritmo Worm. */
void InitWorm(void);

/** @brief Libera toda la memoria dinámica reservada por InitWorm() y los cachés del Worm. */
void FreeWorm(void);

/* --- Dinámica en tiempo imaginario y transiciones Z <-> G --- */

/** @brief Actualiza con Metropolis únicamente los beads de la cadena abierta en sector G. */
void PIMCMoveOpenWormChain(void);

/** @brief Lanza los subpasos del Worm (Open, Close, Advance, Recede, Swap e IraSpatial). */
void PIMCWormMoves(void);

/** @brief Muestra por pantalla/log el resumen del bloque (fracción G, aceptaciones y rho_s/rho). */
void WormDiagnostic(void);

/** @brief Guarda en disco el histograma de separaciones temporales (gap) observadas en sector G. */
void SaveWormGapHistogram(const char *filename);

/* --- Observables propios del algoritmo Worm --- */

/** @brief Cuenta las longitudes L = 1..N de los ciclos de permutación cerrados en sector Z. */
void MeasureWormPermutations(void);

/** @brief Escribe la distribución de ciclos de permutación acumulada. */
void SaveWormPermutations(const char *filename);

/** @brief Muestrea la matriz densidad de un cuerpo rho_1 y la distribución de momentos n(k) en sector G. */
void MeasureWormOBDM(void);

/** @brief Acumula la densidad espacial 1D n_Z(x) en sector Z sobre la misma malla que la OBDM. */
void MeasureWormDensityZ1D(void);

/** @brief Cierra el bloque actual de OBDM, p(s), n_Z(x) y n(k) actualizando sus errores por bloques. */
void FlushWormOBDMBlock(void);

/** @brief Escribe en disco la OBDM, p(s), n_Z(x), n(k) y radios de extremos. */
void SaveWormOBDM(const char *filename);

/** @brief Mide en sector Z el área encerrada por las trayectorias (o winding number en PBC) y I_cl. */
void MeasureWormSuperfluid(void);

/** @brief Calcula la fracción superfluida rho_s/rho a partir de los acumuladores de área o winding. */
DOUBLE ComputeWormSuperfluidFraction(long long samples, const DOUBLE A_sum[3], const DOUBLE A2_sum[3], const DOUBLE Icl_sum[3], DOUBLE W2_sum);

/** @brief Añade el valor de rho_s/rho de un bloque al promedio y error ponderados entre bloques. */
void AccumulateWormSuperfluidBlock(long long block_samples, DOUBLE rho_s_block);

/** @brief Guarda la fracción superfluida global y su error entre bloques. */
void SaveWormSuperfluid(const char *filename);
#endif

#endif
