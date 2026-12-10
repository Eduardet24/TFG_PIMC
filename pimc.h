/** @file pimc.h
 *  @brief Interfaz autocontenida del motor PIMC, modos normales armónicos y algoritmo Worm.
 *
 *  Centraliza las macros de compilación condicional, los hooks de ciclo de vida
 *  para main.c / rw.c / quantities.c y las declaraciones de movimientos y observables
 *  PIMC/Worm, manteniendo al mínimo los cambios en el resto del código base.
 */
/*pimc.h*/

#ifndef _PIMC_H_
#define _PIMC_H_

#include <stdio.h>
#include "main.h"

/* ============================================================================
 * Macros de compilación condicional e invariantes físicas de PIMC / Worm
 * ============================================================================ */

/* Muestreo exacto en modos normales de Fourier para partículas no interactuantes
   en trampa armónica. Definir NO_PIMC_HARMONIC_NORMAL_MODES para desactivarlo. */
#if defined(PIMC_HARMONIC_NORMAL_MODES) && defined(NO_PIMC_HARMONIC_NORMAL_MODES)
#  error "PIMC_HARMONIC_NORMAL_MODES and NO_PIMC_HARMONIC_NORMAL_MODES cannot both be defined"
#endif
#ifndef NO_PIMC_HARMONIC_NORMAL_MODES
#  ifndef PIMC_HARMONIC_NORMAL_MODES
#    define PIMC_HARMONIC_NORMAL_MODES
#  endif
#endif

/* Algoritmo Worm (Prokof'ev-Svistunov) para estadística de Bose-Einstein (1D/2D/3D).
   Requiere: PIMC + INTERACTION_ABSENT (+ BC_ABSENT o PBC ortogonales).
   Definir NO_WORM_ALGORITHM al compilar para desactivarlo sin editar cabeceras. */
#if defined(WORM_ALGORITHM) && defined(NO_WORM_ALGORITHM)
#  error "WORM_ALGORITHM and NO_WORM_ALGORITHM cannot both be defined"
#endif
#ifndef NO_WORM_ALGORITHM
#  ifndef WORM_ALGORITHM
#    define WORM_ALGORITHM
#  endif
#endif

/* Comprobación en tiempo de compilación de las hipótesis físicas de cada modo */
#if defined(PIMC_HARMONIC_NORMAL_MODES) && \
  ((!defined(TRIAL_1D) && !defined(TRIAL_2D) && !defined(TRIAL_3D)) || !defined(TRAP_POTENTIAL) || !defined(BC_ABSENT) || \
   defined(SPECKLES) || defined(VEXT_SPLINE_1D) || defined(VEXT_COS2) || \
   defined(VEXT_SOLITON_FIXED_PHASE) || defined(EXTERNAL_POTENTIAL_Uo_R2) || \
   defined(VEXT_IMPURITY_3DSW) || defined(EXTERNAL_POTENTIAL_CONSTANT_SPINFULL) || \
   defined(VEXT_GAUSSIAN) || defined(VEXT_TRAP_DOUBLE_WELL))
#  error PIMC_HARMONIC_NORMAL_MODES requires an unmodified harmonic trap
#endif

#if defined(PIMC_HARMONIC_NORMAL_MODES) && !defined(INTERACTION_ABSENT)
#  error PIMC_HARMONIC_NORMAL_MODES requires INTERACTION_ABSENT
#endif

#if defined(WORM_ALGORITHM) && !defined(INTERACTION_ABSENT)
#  error WORM_ALGORITHM requires INTERACTION_ABSENT
#endif

#if defined(WORM_ALGORITHM) && \
  (defined(BC_SPHERE) || defined(BC_2DPBC_HEXAGON) || defined(BC_2DPBC_NON_ORTHOGONAL) || \
   defined(BC_3DPBC_TRUNCATED_OCTAHEDRON))
#  error WORM_ALGORITHM requires BC_ABSENT or orthogonal periodic boundary conditions
#endif

/* ============================================================================
 * Hooks mínimos de integración con el motor base (main.c, rw.c, quantities.c)
 * ============================================================================ */

/** @brief Lee desde MC.cfg los parámetros específicos de PIMC y Worm.
 *  @return 1 si la clave @p key fue reconocida y consumida, 0 en caso contrario. */
int PIMCLoadParameter(const char *key, FILE *in);

/** @brief Imprime en el log el esquema de actualización PIMC compilado. */
void PIMCPrintConfig(void);

/** @brief Inicializa ficheros de bloques y estado de ejecución PIMC/Worm. */
void PIMCInitRun(void);

/** @brief Reinicia acumuladores por bloque al comienzo de cada bloque MC. */
void PIMCStartBlock(void);

/** @brief Ejecuta un paso completo de evolución PIMC (modos normales / Metropolis + Worm). */
void PIMCStep(void);

/** @brief Gestiona la medida de una iteración PIMC (Sector Z canónico vs Sector G OBDM). */
void PIMCMeasureStep(int block, int iter);

/** @brief Ejecuta las medidas canónicas en Sector Z desde Measure() en main.c.
 *  @return 1 si se midió energía en esta iteración (para acumular Evar/Epotvar/Ekinvar en main.c). */
int PIMCMeasureCanonical(int iter);

/** @brief Indica si el volcado de bloques PIMC se gestiona en PIMCEndBlock() (1 en Worm, 0 sin Worm). */
int PIMCUseWormBlockOutput(void);

/** @brief Consolida y vuelca a disco las estadísticas del bloque finalizado (block >= 0). */
void PIMCEndBlock(int block);

/** @brief Imprime el diagnóstico de cierre de bloque del algoritmo Worm (si está activo). */
void PIMCEndBlockDiagnostic(void);

/** @brief Cierra ficheros, guarda histogramas finales y libera memoria temporal PIMC/Worm. */
void PIMCFinalizeRun(void);

/* ============================================================================
 * Estimador unificado y salida de energía PIMC
 * ============================================================================ */

/** @brief Estimador unificado en Sector Z (energía, densidad radial, permutaciones y superfluidez). */
DOUBLE MeasurePIMCSectorZ(DOUBLE *Epot, DOUBLE *Ekin, DOUBLE *Eff, DOUBLE *Edamping, DOUBLE *Eint, DOUBLE *Eext,
                          int do_rad, int do_worm_perm, int do_worm_sf);

int SaveEnergyPIMC(DOUBLE E, DOUBLE Epot, DOUBLE Ekin, DOUBLE Ekin_prim_val);
void FlushEnergyPIMC(void);
void CloseEnergyPIMC(void);

/* ============================================================================
 * Movimientos PIMC (una componente)
 * ============================================================================ */

void PIMCMoveOneByOne(int w);
void PIMCMoveOneByOneSweep(void);
void PIMCPseudopotentialMoveOneByOne(int w);
#ifdef PIMC_HARMONIC_NORMAL_MODES
void PIMCMoveHarmonicNormalModes(void);
#endif

/* Estructura compartida con pigs.c para los extremos Ira y Masha */
struct Worm {
  DOUBLE x_ira;
  DOUBLE y_ira;
  DOUBLE z_ira;
  DOUBLE x_masha;
  DOUBLE y_masha;
  DOUBLE z_masha;
  int w;
  int i;
};

/* Instancia global con las coordenadas actuales de los extremos Ira y Masha */
extern struct Worm worm;

#ifdef WORM_ALGORITHM
/* --- Gestión de memoria e inicialización del algoritmo Worm --- */
void InitWorm(void);
void FreeWorm(void);

/* --- Dinámica en tiempo imaginario y muestreo Worm (Sector Z <-> Sector G) --- */
void PIMCMoveOpenWormChain(void); /* Metropolis solo en la cadena abierta (Sector G) */
void PIMCWormMoves(void);         /* Subpasos Open / Close / Advance / Recede / Swap / IraSpatial */
void WormDiagnostic(void);        /* Resumen por bloque de tasas de aceptación y observables */
void SaveWormGapHistogram(const char *filename);

/* --- Observables exclusivos del algoritmo Worm --- */
void MeasureWormPermutations(void);
void SaveWormPermutations(const char *filename);
void MeasureWormOBDM(void);       /* Matriz densidad de 1 cuerpo rho_1 y n(k) en Sector G */
void MeasureWormDensityZ1D(void); /* Densidad espacial marginal 1D n(x) en Sector Z (misma malla que OBDM) */
void FlushWormOBDMBlock(void);    /* Estadística por bloques (Welford ponderado) de OBDM, n_Z(x), p(s) y n(k) */
void SaveWormOBDM(const char *filename);
void MeasureWormSuperfluid(void);
DOUBLE ComputeWormSuperfluidFraction(long long samples, const DOUBLE A_sum[3], const DOUBLE A2_sum[3], const DOUBLE Icl_sum[3], DOUBLE W2_sum);
void AccumulateWormSuperfluidBlock(long long block_samples, DOUBLE rho_s_block);
void SaveWormSuperfluid(const char *filename);
#endif

#endif
