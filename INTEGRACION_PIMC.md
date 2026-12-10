# Integración autocontenida de PIMC / Modos Normales / Algoritmo Worm

En esta rama (`pimc-autocontenido`) se ha centralizado en `pimc.c` y `pimc.h` toda la lógica añadida para **PIMC**, muestreo exacto en **modos normales armónicos** y **algoritmo Worm bosónico**, incluyendo:

- Macros de compilación condicional (`WORM_ALGORITHM`, `PIMC_HARMONIC_NORMAL_MODES`) y sus comprobaciones de invariantes físicas (`#error`) en `pimc.h`.
- Todas las variables de estado internas (ahora `static` en `pimc.c`), buffers de ciclos/OBDM/superfluidez y ficheros de salida por bloque (`outworm_*_blocks.dat`).
- Lectura de parámetros específicos de `MC.cfg` (`PIMCLoadParameter`).
- Escritura de la serie de energía PIMC (`SaveEnergyPIMC`, `FlushEnergyPIMC`, `CloseEnergyPIMC`).
- Estimador unificado en Sector Z (`MeasurePIMCSectorZ`: energía primitiva/virial, densidad radial, ciclos de permutación y fracción superfluida).
- Ciclo de vida completo del bucle PIMC/Worm.

---

## Puntos de enganche (*hooks*) mínimos fuera de `pimc.c` / `pimc.h`

Para llevar `pimc.c` y `pimc.h` a otra rama o versión del código base solo se necesitan estos pequeños *hooks* (sin ningún `#ifdef WORM_ALGORITHM` ni `#ifdef PIMC_HARMONIC_NORMAL_MODES` fuera de `pimc.c`/`pimc.h`):

### 1. `rw.c`
- Incluir `#include "pimc.h"`.
- Dentro del bucle `while(fscanf(in, "%511s", ch) == 1)` de `LoadParameters()`:
  ```c
  if(PIMCLoadParameter(ch, in)) continue;
  ```

### 2. `quantities.c`
- Incluir `#include "pimc.h"`.
- Al comienzo de `Energy(...)`:
  ```c
  if(MC == PIMC) {
    return MeasurePIMCSectorZ(Epot, Ekin, Eff, Edamping, Eint, Eext, 0, 0, 0);
  }
  ```

### 3. `main.c`
- Incluir `#include "pimc.h"`.
- Tras `LoadParameters()`:
  ```c
  if(MC == PIMC) PIMCPrintConfig();
  ```
- Antes del bucle de bloques:
  ```c
  if(MC == PIMC) PIMCInitRun();
  ```
- Al comienzo de cada bloque:
  ```c
  if(MC == PIMC) PIMCStartBlock();
  ```
- En el cuerpo de cada iteración:
  ```c
  if(MC == PIMC) {
    PIMCStep();
  }
  ```
- En el punto de medida (`if(block >= 0 && iter % Nmeasure == 0)`):
  ```c
  if(MC == PIMC) {
    PIMCMeasureStep(block, (int)iter);
  } else {
    Measure(block, (int)iter);
  }
  ```
- Al cierre del bucle de iteraciones del bloque:
  ```c
  if(MC == PIMC && block >= 0) PIMCEndBlock(block);
  ```
- Tras imprimir la línea de resumen del bloque (`Message("\n");`):
  ```c
  if(MC == PIMC) PIMCEndBlockDiagnostic();
  ```
- Al finalizar la simulación:
  ```c
  if(MC == PIMC) PIMCFinalizeRun();
  ```
- Dentro de `Measure(int block, int iter)`:
  - Saltar `MeasureRadialDistributionWalker` cuando `MC == PIMC` (se mide dentro de `MeasurePIMCSectorZ`).
  - En la rama `else if(MC == PIMC)`:
    ```c
    else if(MC == PIMC) {
      if(PIMCMeasureCanonical(iter)) {
        Evar += E;
        Evar2 += E*E;
        EFFvar += EFF;
        EFFvar2 += EFF*EFF;
        Epotvar += Epot;
        Epotvar2 += Epot*Epot;
        Ekinvar += Ekin;
        Ekinvar2 += Ekin*Ekin;
      }
    }
    ```
  - Al final de `Measure()`:
    ```c
    if(!(MC == PIMC && PIMCUseWormBlockOutput()) && iter % Niter == 0) SaveBlockData(block);
    ```

### 4. `main.h`, `quantities.h`, `rw.h`
- No requieren declaraciones específicas de Worm ni de modos normales.

---

## Compilación

Igual que en `main`, a través de `Makefile`:

```bash
make -j                    # ./MC (2D + Worm + modos normales)
make -j MC_1D              # 1D sin Worm
make -j MC_noworm          # 2D sin Worm
make -j MC_3D              # 3D con Worm
make -j MC_asan            # 2D + Worm con AddressSanitizer
```
