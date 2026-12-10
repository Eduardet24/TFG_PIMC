# Reglas del Proyecto — Grigori_codigo (QMC / PIMC / Worm)

Este repositorio contiene el motor en C (`C99` + OpenMP) de Monte Carlo Cuántico (enfocado en **PIMC**, muestreo exacto en **modos normales armónicos** y **algoritmo Worm** bosónico) y los scripts Python de campañas, verificación y graficación del TFG.

---

## 1. Convenciones físicas y representación en C

- **Unidades reducidas**: $\hbar = m = \omega = k_B = 1$, temperatura inversa $\beta = 1/T$ y paso en tiempo imaginario $\tau = \beta / M = 1 / (T \cdot \text{Nwalkers})$.
- **Dimensiones y ejes activos**:
  - `TRIAL_1D`: coordenada activa `z` (`omega_z`).
  - `TRIAL_2D` (por defecto): coordenadas activas `x, y` (`omega_x`, `omega_y`).
  - `TRIAL_3D`: coordenadas activas `x, y, z`.
- **Estructuras PIMC**:
  - `Nwalkers` (leído como `Npop=` en `MC.cfg`) es el número de *beads* o rodajas temporales $M$.
  - `W[w].x[i]`, `W[w].y[i]`, `W[w].z[i]` almacenan la posición de la partícula `i` (`0..N-1`) en la rodaja temporal `w` (`0..Nwalkers-1`).
  - Usar siempre el tipo `DOUBLE` para magnitudes físicas y coordenadas.
- **Estado del algoritmo Worm (`#ifdef WORM_ALGORITHM`)**:
  - `worm_open`: `0` = Sector $Z$ (anillos cerrados), `1` = Sector $G$ (cadena abierta).
  - Enlaces en tiempo imaginario: `worm_next[w][i]` y `worm_prev[w][i]` deben mantenerse siempre consistentes (inversos entre sí) fuera de la ruptura Ira/Masha.
  - Extremos del gusano: cabeza Ira (`worm_bead`, `worm_particle`, `worm.{x,y,z}_ira`) y cola Masha (`worm_bead_masha`, `worm_particle_masha`, `worm.{x,y,z}_masha`); fugacidad `worm_C`.
- **Invariantes de macros (`main.h`)**:
  - `WORM_ALGORITHM` y `PIMC_HARMONIC_NORMAL_MODES` requieren `INTERACTION_ABSENT`.
  - `PIMC_HARMONIC_NORMAL_MODES` requiere además `TRAP_POTENTIAL` sin modificar y `BC_ABSENT`.

---

## 2. Compilación (usar siempre `Makefile`)

- **No editar `main.h`** para cambiar dimensión, Worm, modos normales o depuración; pasar siempre variables al `Makefile`:
  - `make -j` -> `./MC` (2D + Worm + modos normales)
  - `make -j MC_1D` (1D sin Worm), `MC_2D_worm`, `MC_noworm`, `MC_3D`, `MC_asan` (AddressSanitizer)
  - Personalizado: `make -j DIM=1D|2D|3D WORM=1|0 NORMAL_MODES=1|0 TRAP=1|0 DEBUG=0|1 ASAN=0|1 OPENMP=1|0`
- Cualquier edición en código compartido debe preservar la compilación limpia de las variantes con y sin `#ifdef WORM_ALGORITHM`, `#ifdef PIMC_HARMONIC_NORMAL_MODES` y en `1D`/`2D`/`3D`.
- No introducir warnings nuevos bajo `-std=c99 -Wall -Wextra` en los archivos modificados.

---

## 3. Reglas de implementación en C (`*.c`, `*.h`)

- **Rigor físico en movimientos MC (`pimc.c`) y estimadores (`quantities.c`)**:
  - Antes de dar por bueno un cambio en un movimiento PIMC/Worm (`Open`, `Close`, `Advance`, `Recede`, `Swap`, `IraSpatial`, `PIMCMoveHarmonicNormalModes`, `PIMCMoveOpenWormChain`, `PIMCMoveOneByOne*`), comprobar explícitamente:
    1. Balance detallado (razón de pesos de acción $\Delta S$ y razón de probabilidades de propuesta $T(x \to x') / T(x' \to x)$, incluyendo factores geométricos, de normalización gaussiana y la fugacidad `worm_C` en $Z \leftrightarrow G$).
    2. Factores de $\tau = 1/(T \cdot \text{Nwalkers})$, $\frac{1}{2\tau}$ en el término cinético y signos de acción/energía.
    3. Consistencia de `worm_next` / `worm_prev` en todos los caminos de aceptación y rechazo.
- **Concurrencia OpenMP**:
  - Mantener ausencia de condiciones de carrera (p. ej., en barridos por rodajas usar esquema *checkerboard* par/impar y aislar la rodaja `Nwalkers - 1` cuando `Nwalkers` es impar).
  - Al depurar paso a paso con `gdb`, compilar con `DEBUG=1 OPENMP=0`.
- **Gestión de memoria**:
  - Prohibido hacer `malloc`/`free` dentro del bucle interno de pasos Monte Carlo; reutilizar búferes persistentes (`EnsureWormRingScratch`, `NormalModeCache1D`) y asegurar liberación limpia en `FreeWorm` / `FreeNormalModeCache` para pasar `MC_asan` sin fugas ni accesos fuera de rango.
- **Comentarios en cada cambio**:
  - Comentar siempre todo el código que se añada o modifique (tanto en C como en los scripts de Python), en español, explicando el motivo físico, matemático o algorítmico del cambio (p. ej., factores de balance detallado, índices de permutación, condiciones de contorno o motivo de una corrección).
  - Para funciones nuevas o modificadas en C, mantener comentarios breves de cabecera compatibles con Doxygen (`/** @brief ... */`), coherentes con `Doxyfile` y `pimc.c`.
- **Código heredado**:
  - Tratar `dmc.c`, `vmc.c`, `trial.c`, `ewald.c` y `libigor.c` con cambios quirúrgicos; no hacer refactorizaciones cosméticas masivas fuera del alcance de la tarea.

---

## 4. Configuración, scripts y protección de datos

- **`MC.cfg`**:
  - **Sintaxis estricta**: sin espacio antes de `=` (`T= 0.5`, **nunca** `T = 0.5`).
  - El binario lee siempre `MC.cfg` desde el directorio de trabajo actual (`cwd`).
  - Mantener siempre `NwalkersMax >= Npop`.
- **Aislamiento de pruebas**:
  - No modificar el `MC.cfg` de la raíz ni sobreescribir los `.dat`/`.log` de la raíz para hacer pruebas rápidas; ejecutar siempre los tests cortos en un directorio temporal (p. ej. `/tmp/pimc_test_...`) con un `MC.cfg` temporal.
- **Protección de resultados y TFG**:
  - Nunca borrar ni sobrescribir datos de campañas en `Resultados/` ni exportar figuras hacia `../overleaf/imágenes/` sin confirmación explícita del usuario (al probar scripts de graficación, usar `--no-overleaf` o directorios de salida temporales).
- **Variables de entorno soportadas**: preferir `WORM_DISABLE_SWAP=1`, `WORM_SAVE_SNAPSHOTS=1`, `WORM_PARTICLES` y `WORM_FASE*_*` antes que hardcodear cambios temporales en código.

---

## 5. Verificación obligatoria tras cambios en C

Tras cualquier modificación en archivos `.c` o `.h`:
1. **Compilar** la variante principal afectada y `make -j MC_asan` (añadir `MC_1D` y `MC_noworm` si se tocaron bloques condicionales o firmas compartidas).
2. **Ejecutar un smoke test rápido con `./MC_asan`** en un directorio temporal (pocos bloques/iteraciones) comprobando salida limpia (código 0, sin errores de AddressSanitizer/LeakSanitizer y sin `NaN`/`Inf` en energías o tasas de aceptación).
3. **Verificación física**: si el cambio afecta a movimientos Worm, permutaciones, OBDM, superfluidez o estimadores 1D/2D, ejecutar (o proponer ejecutar si es largo) el verificador correspondiente en `scripts/` (`ejecutar_verificacion_fase2.py`, `fase3`, `fase4`, `obdm` o `Script_Armonico1D_basico.py`).
