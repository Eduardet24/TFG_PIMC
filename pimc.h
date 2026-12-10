/*pimc.h*/

#ifndef _PIMC_H_
#define _PIMC_H_

/* ============================================================================
 * Movimientos PIMC añadidos / adaptados en el TFG (respecto al código base):
 *  - PIMCMoveOneByOneSweep: barrido paralelo libre de carreras (checkerboard).
 *  - PIMCMoveHarmonicNormalModes: muestreo exacto en modos normales de Fourier
 *    para trampa armónica (también soporta anillos permutados del algoritmo Worm).
 * ============================================================================ */

// one component
void PIMCMoveOneByOne(int w);
void PIMCMoveOneByOneSweep(void);
void PIMCPseudopotentialMoveOneByOne(int w);
#ifdef PIMC_HARMONIC_NORMAL_MODES
void PIMCMoveHarmonicNormalModes(void);
#endif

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
