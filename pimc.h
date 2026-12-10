/** @file pimc.h
 *  @brief Interfaz pública autocontenida del motor PIMC, muestreo en modos normales armónicos
 *         y algoritmo Worm bosónico (Prokof'ev-Svistunov).
 *
 *  Este fichero centraliza:
 *  - Las macros de compilación condicional (`WORM_ALGORITHM`, `PIMC_HARMONIC_NORMAL_MODES`)
 *    y sus comprobaciones de invariantes físicas en tiempo de compilación.
 *  - Los *hooks* mínimos de integración con el código base (`main.c`, `rw.c`, `quantities.c`).
 *  - Los movimientos PIMC/Worm, el estimador unificado en Sector Z y los observables Worm
 *    (permutaciones, matriz densidad de un cuerpo OBDM, distribución de momentos \f$n(k)\f$
 *    y fracción superfluida \f$\rho_s/\rho\f$).
 *
 *  @note Unidades reducidas del motor: \f$\hbar = m = k_B = 1\f$, temperatura inversa
 *        \f$\beta = 1/T\f$ y paso en tiempo imaginario \f$\tau = \beta / M = 1/(T \cdot \text{Nwalkers})\f$.
 */
/*pimc.h*/

#ifndef _PIMC_H_
#define _PIMC_H_

#include <stdio.h>
#include "main.h"

/** @name Macros de compilación condicional e invariantes físicas
 *  Controlan desde `Makefile` (sin editar cabeceras) si se compila el muestreo exacto
 *  en modos normales armónicos y/o el algoritmo Worm bosónico.
 *  @{
 */

/** @def PIMC_HARMONIC_NORMAL_MODES
 *  @brief Activa el muestreo exacto (aceptación 100%) en modos normales de Fourier
 *         para partículas no interactuantes en trampa armónica pura.
 *
 *  Definir `NO_PIMC_HARMONIC_NORMAL_MODES` al compilar (o `NORMAL_MODES=0` en `Makefile`)
 *  para desactivarlo y usar barridos Metropolis bead a bead (`PIMCMoveOneByOneSweep`).
 */
#if defined(PIMC_HARMONIC_NORMAL_MODES) && defined(NO_PIMC_HARMONIC_NORMAL_MODES)
#  error "PIMC_HARMONIC_NORMAL_MODES and NO_PIMC_HARMONIC_NORMAL_MODES cannot both be defined"
#endif
#ifndef NO_PIMC_HARMONIC_NORMAL_MODES
#  ifndef PIMC_HARMONIC_NORMAL_MODES
#    define PIMC_HARMONIC_NORMAL_MODES
#  endif
#endif

/** @def WORM_ALGORITHM
 *  @brief Activa el algoritmo Worm (Prokof'ev-Svistunov) para estadística de Bose-Einstein (1D/2D/3D).
 *
 *  Requiere `INTERACTION_ABSENT` y condiciones de contorno abiertas (`BC_ABSENT`) o periódicas
 *  ortogonales. Definir `NO_WORM_ALGORITHM` (o `WORM=0` en `Makefile`) para desactivarlo.
 */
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

/** @} */

/** @name Hooks mínimos de integración con el motor base (main.c, rw.c, quantities.c)
 *  Permiten invocar toda la lógica PIMC/Worm desde el programa principal sin incluir
 *  directivas `#ifdef WORM_ALGORITHM` ni `#ifdef PIMC_HARMONIC_NORMAL_MODES` fuera de `pimc.c`.
 *  @{
 */

/** @brief Lee desde `MC.cfg` los parámetros específicos de PIMC y del algoritmo Worm.
 *
 *  Reconoce `save_energy_iter=` y, con `WORM_ALGORITHM`, `worm_C=`, `worm_swap=`,
 *  `worm_save_snapshots=`, `worm_obdm_max=`, `worm_obdm_grid=`, `worm_nk_max=` y `worm_nk_grid=`.
 *
 *  @param[in] key Token clave leído por `LoadParameters()` en `rw.c` (p. ej. `"worm_C="`).
 *  @param[in] in  Flujo de fichero `MC.cfg` posicionado justo tras el token clave.
 *  @return 1 si la clave pertenecía a PIMC/Worm y fue procesada; 0 en caso contrario.
 */
int PIMCLoadParameter(const char *key, FILE *in);

/** @brief Imprime en `MC.log` el esquema de actualización PIMC activo (modos normales o Metropolis). */
void PIMCPrintConfig(void);

/** @brief Inicializa ficheros de salida por bloque (`outworm_*_blocks.dat`) y estado de ejecución PIMC/Worm. */
void PIMCInitRun(void);

/** @brief Reinicia los acumuladores por bloque al comienzo de cada bloque Monte Carlo. */
void PIMCStartBlock(void);

/** @brief Ejecuta un paso completo de evolución PIMC (modos normales / Metropolis + subpasos Worm). */
void PIMCStep(void);

/** @brief Gestiona las medidas de una iteración PIMC separando Sector Z (canónico) y Sector G (OBDM).
 *  @param[in] block Índice del bloque actual (`block >= 0` en producción).
 *  @param[in] iter  Índice de la iteración dentro del bloque (`1..Niter`).
 */
void PIMCMeasureStep(int block, int iter);

/** @brief Ejecuta las medidas canónicas en Sector Z invocadas desde `Measure()` en `main.c`.
 *  @param[in] iter Índice de la iteración actual dentro del bloque (`1..Niter`).
 *  @return 1 si se midió energía en esta iteración (para acumular `Evar`, `Epotvar`, `Ekinvar` en `main.c`);
 *          0 en caso contrario.
 */
int PIMCMeasureCanonical(int iter);

/** @brief Indica si el volcado de bloques PIMC se gestiona desde `PIMCEndBlock()`.
 *  @return 1 cuando `WORM_ALGORITHM` está habilitado (evita duplicar volcados en `SaveBlockData()`);
 *          0 en compilaciones sin Worm.
 */
int PIMCUseWormBlockOutput(void);

/** @brief Consolida y vuelca a disco las estadísticas del bloque finalizado (`block >= 0`).
 *  @param[in] block Índice del bloque de producción que acaba de terminar (`0..blck-1`).
 */
void PIMCEndBlock(int block);

/** @brief Imprime al final de cada bloque la línea de diagnóstico del algoritmo Worm (`Worm F4`). */
void PIMCEndBlockDiagnostic(void);

/** @brief Cierra ficheros PIMC/Worm, guarda los histogramas finales y libera memoria temporal de bloques. */
void PIMCFinalizeRun(void);

/** @} */

/** @name Estimador unificado en Sector Z y salida de energía PIMC
 *  @{
 */

/** @brief Medida unificada en Sector Z para PIMC en una única pasada sobre todas las rodajas temporales.
 *
 *  Calcula energía potencial, energía cinética primitiva (Feynman-Barker) y virial armónica,
 *  y opcionalmente acumula densidad radial (`RD`/`RDz`/`RD_MATRIX`), histograma de ciclos de
 *  permutación y estimador de superfluidez (área en trampa o número de arrollamiento en PBC).
 *
 *  @param[out] Epot_out     Energía potencial total por partícula (`*Eext_out + *Eint_out`).
 *  @param[out] Ekin_out     Energía cinética por partícula (virial en trampa armónica pura; primitiva en otro caso).
 *  @param[out] Eff_out      Energía efectiva (siempre 0 en PIMC).
 *  @param[out] Edamping_out Energía de amortiguamiento (siempre 0 en PIMC).
 *  @param[out] Eint_out     Energía de interacción entre pares por partícula.
 *  @param[out] Eext_out     Energía de potencial externo por partícula.
 *  @param[in]  do_rad       Distinto de 0 para acumular `RD`, `RDz`, `RD_MATRIX` y `R2` en la misma pasada.
 *  @param[in]  do_worm_perm Distinto de 0 para acumular la estadística de ciclos de permutación Worm.
 *  @param[in]  do_worm_sf   Distinto de 0 para acumular el estimador de fracción superfluida Worm.
 *  @return Energía total por partícula (`*Epot_out + *Ekin_out`).
 */
DOUBLE MeasurePIMCSectorZ(DOUBLE *Epot_out, DOUBLE *Ekin_out, DOUBLE *Eff_out,
                          DOUBLE *Edamping_out, DOUBLE *Eint_out, DOUBLE *Eext_out,
                          int do_rad, int do_worm_perm, int do_worm_sf);

/** @brief Añade una muestra de energía (`Etot Epot Ekin Ekin_prim`) al fichero `file_energy` (`oute.dat`).
 *  @param[in] E_val         Energía total por partícula (en unidades internas).
 *  @param[in] Epot_val      Energía potencial por partícula.
 *  @param[in] Ekin_val      Energía cinética principal (virial o primitiva) por partícula.
 *  @param[in] Ekin_prim_val Estimador primitivo de energía cinética por partícula.
 *  @return 0 en caso de éxito (o si `save_energy_iter == OFF`); 1 si hubo error de E/S.
 */
int SaveEnergyPIMC(DOUBLE E_val, DOUBLE Epot_val, DOUBLE Ekin_val, DOUBLE Ekin_prim_val);

/** @brief Vacía el búfer de escritura de `oute.dat` hacia disco. */
void FlushEnergyPIMC(void);

/** @brief Cierra de forma segura el descriptor de fichero de `oute.dat`. */
void CloseEnergyPIMC(void);

/** @} */

/** @name Movimientos PIMC (una componente)
 *  @{
 */

/** @brief Ejecuta un barrido Metropolis de todas las partículas en una única rodaja temporal.
 *  @param[in] w Índice de la rodaja temporal (*bead*) a actualizar (`0..Nwalkers-1`).
 */
void PIMCMoveOneByOne(int w);

/** @brief Ejecuta un barrido Metropolis paralelo (OpenMP) libre de carreras sobre todas las rodajas.
 *
 *  Utiliza coloreado *checkerboard* par/impar y aísla la rodaja `Nwalkers - 1` cuando
 *  `Nwalkers` es impar para evitar conflictos en las condiciones periódicas en tiempo imaginario.
 */
void PIMCMoveOneByOneSweep(void);

/** @brief Ejecuta un movimiento Metropolis PIMC/PIGS 1D con propagador de pseudopotencial delta.
 *  @param[in] w Índice de la rodaja temporal (*bead*) a actualizar (`0..Nwalkers-1`).
 */
void PIMCPseudopotentialMoveOneByOne(int w);

#ifdef PIMC_HARMONIC_NORMAL_MODES
/** @brief Remuestrea de forma exacta (aceptación 100%) todos los anillos cerrados en trampa armónica
 *         mediante transformación directa a modos normales de Fourier.
 */
void PIMCMoveHarmonicNormalModes(void);
#endif

/** @} */

/** @brief Coordenadas e índices de los extremos del gusano (*Ira* y *Masha*), compartida con `pigs.c`. */
struct Worm {
  DOUBLE x_ira;   /**< Coordenada X de la cabeza abierta Ira. */
  DOUBLE y_ira;   /**< Coordenada Y de la cabeza abierta Ira. */
  DOUBLE z_ira;   /**< Coordenada Z de la cabeza abierta Ira. */
  DOUBLE x_masha; /**< Coordenada X de la cola abierta Masha. */
  DOUBLE y_masha; /**< Coordenada Y de la cola abierta Masha. */
  DOUBLE z_masha; /**< Coordenada Z de la cola abierta Masha. */
  int w;          /**< Índice de la rodaja temporal (*bead*) actual de Ira (`-1` en Sector Z). */
  int i;          /**< Índice de la partícula actual de Ira (`-1` en Sector Z). */
};

/** @brief Instancia global (definida en `pigs.c`) con la posición e índices actuales de Ira y Masha. */
extern struct Worm worm;

#ifdef WORM_ALGORITHM
/** @name Gestión de memoria, dinámica y observables del algoritmo Worm
 *  @{
 */

/** @brief Inicializa perezosamente los enlaces (`worm_next`/`worm_prev`), variables de entorno
 *         (`WORM_DISABLE_SWAP`, `WORM_SAVE_SNAPSHOTS`) e histogramas del algoritmo Worm.
 */
void InitWorm(void);

/** @brief Libera toda la memoria dinámica y cierra ficheros pendientes del algoritmo Worm. */
void FreeWorm(void);

/** @brief Ejecuta actualizaciones Metropolis bead a bead únicamente sobre la cadena abierta en Sector G. */
void PIMCMoveOpenWormChain(void);

/** @brief Ejecuta 5 subiteraciones Worm (`Open`/`Close`/`Advance`/`Recede`/`Swap`/`IraSpatialMove`). */
void PIMCWormMoves(void);

/** @brief Imprime el resumen diagnóstico por bloque del algoritmo Worm (fracción G, tasas y \f$\rho_s/\rho\f$). */
void WormDiagnostic(void);

/** @brief Guarda en disco el histograma de separaciones temporales *gap* entre Ira y Masha.
 *  @param[in] filename Ruta del fichero de salida (habitualmente `"outworm_gap.dat"`).
 */
void SaveWormGapHistogram(const char *filename);

/** @brief Recorre los ciclos de permutación cerrados en Sector Z y acumula el histograma de longitudes `1..N`. */
void MeasureWormPermutations(void);

/** @brief Guarda la distribución normalizada de longitudes de ciclo de permutación bosónica.
 *  @param[in] filename Ruta del fichero de salida (habitualmente `"outworm_perm.dat"`).
 */
void SaveWormPermutations(const char *filename);

/** @brief Muestrea en Sector G la matriz densidad de un cuerpo \f$\rho_1(r, r')\f$,
 *         la distribución de distancia \f$p(s)\f$ y la distribución de momentos \f$n(k)\f$.
 */
void MeasureWormOBDM(void);

/** @brief Acumula en Sector Z la densidad espacial marginal 1D \f$n_Z(x)\f$ sobre la misma malla que la OBDM. */
void MeasureWormDensityZ1D(void);

/** @brief Consolida al final de cada bloque la estadística Welford ponderada de OBDM, \f$p(s)\f$,
 *         \f$n_Z(x)\f$ y \f$n(k)\f$, reiniciando los acumuladores del bloque.
 */
void FlushWormOBDMBlock(void);

/** @brief Vuelca a disco la OBDM 2D (`filename`) y los ficheros auxiliares `outworm_obdm_*.dat` y `outworm_nk.dat`.
 *  @param[in] filename Ruta del fichero principal de la matriz OBDM (habitualmente `"outworm_obdm.dat"`).
 */
void SaveWormOBDM(const char *filename);

/** @brief Mide de forma independiente en Sector Z el área encerrada (trampa) o el arrollamiento (PBC)
 *         para el estimador de fracción superfluida.
 */
void MeasureWormSuperfluid(void);

/** @brief Evalúa la fracción superfluida \f$\rho_s / \rho\f$ a partir de acumuladores de área o arrollamiento.
 *
 *  En condiciones abiertas (`BC_ABSENT`) aplica el estimador de área de Sindzingre-Klein-Ceperley
 *  \f$\rho_s/\rho = 4 T \langle A^2 \rangle / \langle I_{\mathrm{cl}} \rangle\f$ (en 2D sobre eje Z;
 *  en 3D promediado en X, Y, Z). En PBC aplica \f$\rho_s/\rho = T \langle W^2 \rangle / (D N)\f$.
 *
 *  @param[in] samples Número de muestras acumuladas en Sector Z.
 *  @param[in] A_sum   Suma de las 3 componentes del área \f$\mathbf{A}\f$ (diagnóstico de simetría).
 *  @param[in] A2_sum  Suma de los cuadrados \f$A_x^2, A_y^2, A_z^2\f$.
 *  @param[in] Icl_sum Suma de los momentos de inercia clásicos \f$I_{\mathrm{cl},x}, I_{\mathrm{cl},y}, I_{\mathrm{cl},z}\f$.
 *  @param[in] W2_sum  Suma del cuadrado del vector de arrollamiento \f$W^2\f$ (usado en PBC).
 *  @return Fracción superfluida estimada \f$\rho_s / \rho\f$ (0 si no hay muestras válidas o en 1D abierto).
 */
DOUBLE ComputeWormSuperfluidFraction(long long samples, const DOUBLE A_sum[3], const DOUBLE A2_sum[3],
                                     const DOUBLE Icl_sum[3], DOUBLE W2_sum);

/** @brief Incorpora la estimación de un bloque a la media y varianza ponderadas de \f$\rho_s / \rho\f$ (Welford).
 *  @param[in] block_samples Número de muestras en Sector Z dentro del bloque (peso del bloque).
 *  @param[in] rho_s_block   Valor de \f$\rho_s / \rho\f$ evaluado sobre el bloque.
 */
void AccumulateWormSuperfluidBlock(long long block_samples, DOUBLE rho_s_block);

/** @brief Guarda el resumen final de fracción superfluida (estimador global y media/error por bloques).
 *  @param[in] filename Ruta del fichero de salida (habitualmente `"outworm_superfluid.dat"`).
 */
void SaveWormSuperfluid(const char *filename);

/** @} */
#endif

#endif
