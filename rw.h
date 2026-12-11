/**
 * @file rw.h
 * @brief Declaraciones de lectura de configuración (@c MC.cfg) y escritura de resultados en disco.
 */

#ifndef _RW_H_
#define _RW_H_

#include "main.h"

/** @brief Lee @c MC.cfg del directorio de trabajo y rellena los parámetros globales de la simulación. */
int LoadParameters(void);

/** @brief Carga las coordenadas iniciales de todos los walkers desde @c file_particles. */
int LoadParticleCoordinates(void);
void LoadParametersSk(void);

void SaveWaveFunction(struct Grid *G, char *file_name, DOUBLE min, DOUBLE max);
void SaveImpurityWaveFunction(void);
int SaveCoordinates(char *file_particles);
int SaveEnergyVMC(DOUBLE E, DOUBLE EFF);
int SaveEnergyDMC(DOUBLE E);
int SaveEnergyCls(DOUBLE E);
/** @brief Escribe una línea de energías PIMC (@c Etot, @c Epot, @c Ekin, @c Ekin_prim) en @c file_energy. */
int SaveEnergyPIMC(DOUBLE E, DOUBLE Epot, DOUBLE Ekin, DOUBLE Ekin_prim);

/** @brief Fuerza el volcado a disco del búfer de @c file_energy sin cerrar el fichero. */
void FlushEnergyPIMC(void);

/** @brief Cierra el descriptor persistente de @c file_energy si estaba abierto. */
void CloseEnergyPIMC(void);
int SaveOBDM(void);
int SaveOBDMpure(void);
int SaveTBDM(void);
int SaveOBDMMatrix(void);
int SaveTBDMMatrix(void);
int SavePairDistribution(void);
/** @brief Escribe en disco la distribución radial @c RD (y @c RD_pure en DMC) acumulada en el bloque. */
int SaveRadialDistribution(void);

/** @brief Cierra los descriptores persistentes de salida de la distribución radial. */
void CloseRadialDistribution(void);
int SaveRadialZDistribution(void);
int LoadRadialZDistribution(void);
int SaveR2(DOUBLE f1, DOUBLE f2);
int SaveZ2(DOUBLE f1, DOUBLE f2);
int SavePureR2(DOUBLE f);
int SavePureZ2(DOUBLE f);
int SaveSuperfluidDensity(void);
/*int SavePureDistribution(void);
int SaveCoordinates(void);
int SaveControlVariables(void);*/
void SaveBlockData(int);
void SaveMeanR2(void);
void SaveMeanR2DMC(void);
void SaveOrderParameter(void);
int LoadSuperfluidDensityArray(void);
int SaveSuperfluidDensity5Array(void);
int SaveStaticStructureFactor(void);
int SavePairDistribtuionMatrix(void);
int SaveMomentumDistributionPure(void);
int SaveRadialDistributionMatrix(void);
int LoadCrystalCoordinates(void);
int SaveFormFactor(void);
int SaveDefectBarrier(void);
int SaveMomentumDistributionMatrix(void);
void SaveLattice(void);
void SaveVext(void);
void SaveOneBodyWaveFunction(void);
void SaveThreeBodyWaveFunction(void);
void SaveSpinPolarization(void);
int SaveHyperRadius(void);
int SaveEffectivePotential(void);
void CopyPureCoordinates(void);
int SavePureCoordinates(void);
int SaveEpotPure(void);
int SavePairDistribtuionR2(void);

#define Fopen(out, fname, mode, text) \
  out = fopen(fname, mode);\
  if(out == NULL) {        \
    perror("\nError:");    \
    Warning("Can't load/save %s from/to file %s\n", text, fname);\
  }

#endif
