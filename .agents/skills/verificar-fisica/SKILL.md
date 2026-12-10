---
name: verificar-fisica
description: >-
  Use this skill when the user asks to verify physics, check detailed balance,
  audit Monte Carlo / PIMC / Worm moves or estimators, inspect tau = beta/M
  factors, check permutation pointers or memory leaks before approving C code
  changes (including requests like "verificar física", "/verificarfisica", or
  reviewing edits to pimc.c, quantities.c, main.c, or memory.c).
---

# Auditoría Física y de Memoria (PIMC / Algoritmo Worm)

Realiza una revisión analítica y de seguridad en memoria **antes de aprobar** cualquier cambio en el código C de simulación (`pimc.c`, `quantities.c`, `main.c`, `main.h`, `memory.c`, `rw.c`). No apruebes un cambio por intuición: deriva explícitamente cada cociente de balance detallado y verifica cada factor en el código real.

> **Profundidad de razonamiento**: si la revisión cubre varios movimientos acoplados o un diff grande y conviene una segunda mirada independiente, puedes delegar una verificación cruzada de solo lectura con `invoke_subagent` (`TypeName: "research"`, `Model: "pro"`).

---

## Paso 1: Identificar el alcance exacto del cambio

1. Inspecciona los cambios pendientes (`git diff` y `git status`) o las funciones que el usuario indique.
2. Lee **el bloque completo** de las funciones tocadas y sus pares conjugados (nunca audites solo las líneas del diff):
   - Pares conjugados del algoritmo Worm en `pimc.c`:
     - `WormOpenMove` $\leftrightarrow$ `WormCloseMove`
     - `WormAdvanceMove` $\leftrightarrow$ `WormRecedeMove`
     - `WormSwapMove` (autoinverso respecto a los candidatos $w_{\text{cand}}$ y factor $\Sigma_P / \Sigma_{P'}$)
     - `WormIraSpatialMove` (autoinverso)
   - Dinámica PIMC en `pimc.c`: `PIMCMoveHarmonicNormalModes`, `SampleHarmonicNormalRing1D/2D`, `PIMCMoveSingleBeadParticle`, `PIMCMoveOneByOneSweep`, `PIMCMoveOpenWormChain`.
   - Estimadores en `quantities.c` y `pimc.c`: `MeasurePIMCSectorZ`, `MeasureWormPermutations`, `MeasureWormOBDM`, `MeasureWormSuperfluid`, `ComputeWormSuperfluidFraction`.
3. Comprueba si hay cambios en firmas o macros `#ifdef` (`TRIAL_1D`, `TRIAL_2D`, `TRIAL_3D`, `WORM_ALGORITHM`, `PIMC_HARMONIC_NORMAL_MODES`, `TRAP_POTENTIAL`, `BC_ABSENT`).

---

## Paso 2: Checklist de verificación analítica

Evalúa cada bloque aplicable citando archivo y líneas concretas:

### A. Balance detallado ($W(x)\,T(x \to x')\,A(x \to x') = W(x')\,T(x' \to x)\,A(x' \to x)$)
- **Acción en unidades reducidas** ($\hbar = m = \omega = k_B = 1$, $\beta = 1/T$, $\tau = \beta / M$):
  - Término cinético por enlace: $S_{\text{kin}}(r, r') = \frac{|r - r'|^2}{2\tau}$.
  - Término de potencial armónico por bead: $S_{\text{pot}}(r) = \frac{\tau}{2}\sum_\alpha \omega_\alpha^2 r_\alpha^2$ (solo en ejes activos: `z` en 1D; `x, y` en 2D; `x, y, z` en 3D).
  - Verifica el signo de $\Delta S = S_{\text{nuevo}} - S_{\text{viejo}}$ y que la razón de pesos sea $\exp(-\Delta S)$.
- **Probabilidades de propuesta $T(x \to x') / T(x' \to x)$**:
  - **Selección de movimiento**: comprueba que las probabilidades de elegir cada movimiento en `PIMCWormMoves` coinciden en la pareja directa/inversa (o aparecen explícitamente en el cociente de aceptación).
  - **Factores combinatorios**: número de beads $M = \text{Nwalkers}$, partículas $N$, longitud de salto $j$ o número de enlaces modificados.
  - **Normalización gaussiana / propagador libre**: en dimensión $D$ (`1`, `2`, `3`), el propagador libre tiene prefactor $(2\pi\tau)^{-D/2}$ (o $(2\pi \Delta\tau)^{-D/2}$); comprueba que el exponente $D/2$ coincide con la macro de dimensión activa (`TRIAL_1D`/`2D`/`3D`) y que no sobra ni falta ningún factor $(2\pi\tau)^{D/2}$ en `Open`/`Close`/`Advance`/`Recede`/`Swap`.
  - **Transición de sector $Z \leftrightarrow G$**: verifica la simetría de la fugacidad `worm_C` (aparece en el numerador al abrir $Z \to G$ y en el denominador al cerrar $G \to Z$, con el mismo peso de configuración).
  - **Swap (`WormSwapMove`)**: comprueba la suma de pesos de candidatos $\Sigma_P$ (antes) y $\Sigma_{P'}$ (después) y que el criterio de aceptación usa $\Sigma_P / \Sigma_{P'}$ con la misma definición de distancia/propagador libre en ambos sentidos.
  - **Modos normales (`PIMCMoveHarmonicNormalModes`)**: comprueba autovalores del anillo de longitud $M_{\text{ciclo}} = k \cdot \text{Nwalkers}$:
    $$\lambda_m = \frac{4}{\tau}\sin^2\!\left(\frac{\pi m}{M_{\text{ciclo}}}\right) + \tau\omega^2, \qquad \sigma_m^2 = \frac{1}{\lambda_m}$$
    y el caso especial del modo DC ($m = 0$) y Nyquist ($m = M_{\text{ciclo}}/2$ cuando $M_{\text{ciclo}}$ es par).

### B. Factores de $\tau = \beta / M$, dimensiones y estimadores
- Verifica que `tau = 1. / (T * (DOUBLE)Nwalkers)` se calcule en `DOUBLE` (sin división entera accidental).
- Verifica todos los factores $\frac{1}{2\tau}$ (cinética), $\tau$ (potencial) y $\frac{D}{2\tau}$ (término constante del estimador primitivo de energía cinética).
- En estimadores:
  - **Energía virial / centroide** (`MeasurePIMCSectorZ`): el centroide debe calcularse sobre cada **macro-ciclo cerrado** (siguiendo `worm_next`), no asumiendo ciclos de longitud `Nwalkers` cuando `WORM_ALGORITHM` está activo.
  - **OBDM** (`MeasureWormOBDM`): comprueba que solo acumula en Sector $G$ (`worm_open == 1`), distingue correctamente `gap == 1` vs todos los gaps, y usa los límites y pasos consistentes con `SyncWormOBDMGeometry`.
  - **Superfluidez** (`MeasureWormSuperfluid`, `ComputeWormSuperfluidFraction`): solo en Sector $Z$ (`worm_open == 0`), fórmula de área $\rho_s/\rho = \frac{4 T \langle A_z^2 \rangle}{\langle I_{\text{cl}} \rangle}$ (2D en trampa) con consistencia de signos en los enlaces que cruzan el paso temporal.
- Comprueba que los ejes inactivos no contaminan distancias ni energías en `TRIAL_1D` (solo `z`) y `TRIAL_2D` (solo `x, y`).

### C. Invariantes topológicos y concurrencia OpenMP
- **Punteros Worm**: fuera de la ruptura Ira/Masha, todo `(w, i)` debe cumplir `worm_prev[w_next][worm_next[w][i]] == i` y `worm_next[w_prev][worm_prev[w][i]] == i`. Comprueba que en caso de **rechazo** no queda ningún puntero ni coordenada modificada a medias.
- **Estado de extremos**: al cerrar (`WormCloseMove`), `worm_open` vuelve a `0` y el enlace Ira–Masha queda restaurado; al abrir (`WormOpenMove`), `worm_open = 1` y `worm.{x,y,z}_ira` / `worm.{x,y,z}_masha` coinciden con `W[worm_bead]` / `W[worm_bead_masha]` (o con la convención exacta del código).
- **OpenMP**: ningún hilo escribe en un bead vecino que otro hilo está leyendo simultáneamente (p. ej., esquema *checkerboard* par/impar + aislamiento de `Nwalkers - 1` cuando `Nwalkers` es impar en `PIMCMoveOneByOneSweep`), ni muta acumuladores globales sin `reduction` o variables privadas por hilo.

### D. Gestión de memoria, estabilidad numérica y estilo
- **Sin `malloc`/`calloc`/`realloc`/`free` por paso MC**: solo búferes persistentes que crecen bajo demanda (`EnsureWormRingScratch`, `NormalModeCache1D`, `EnsurePIMCVisited`, `EnsurePIMCVirialBuf`, `worm_swap_*`).
- **Liberación simétrica**: toda reserva en `InitWorm` o caché estática debe liberarse en `FreeWorm`, `FreeNormalModeCache` o `FreePIMCScratch`, dejando punteros en `NULL` y contadores en `0`.
- **Protección frente a `realloc` fallido y desbordes**: comprobar que un fallo de `realloc` no filtra el puntero anterior, y que no hay accesos fuera de rango en `[0..Nwalkers-1]` ni `[0..N-1]` ni en histogramas (OBDM, gap, ciclos).
- **Estabilidad numérica**: proteger divisiones por cero (`tau`, `Icl`, `samples`, `sum_weights`), argumentos de `sqrt`/`log` y posibles desbordes de `exp(...)`.
- **Comentarios del cambio**: comprobar que el código añadido o modificado está comentado en español (explicando el porqué físico/algorítmico) según `GEMINI.md`.

---

## Paso 3: Emitir el informe de auditoría

Presenta el resultado en este formato conciso:

1. **Veredicto**: `APROBADO` | `APROBADO CON OBSERVACIONES` | `BLOQUEADO (requiere corrección)`
2. **Resumen de balance detallado** (ecuación directa vs inversa y si cancelan los factores de $\tau$, $(2\pi\tau)^{D/2}$, $N$, $M$ y `worm_C`).
3. **Hallazgos clasificados por severidad**:
   - **Crítico** (rompe balance detallado, física errónea, corrupción de punteros, fuga/UB de memoria).
   - **Importante** (riesgo en otra dimensión `#ifdef`, caso borde `Nwalkers` impar, `N=1`, estabilidad numérica).
   - **Menor** (comentarios faltantes, legibilidad, limpieza).
   Cada hallazgo debe incluir archivo, rango de líneas y corrección concreta propuesta.
4. **Siguiente paso recomendado**: indica si procede ejecutar `compilar-y-testear` (`MC_asan`) y qué verificador físico de `scripts/` conviene correr (`ejecutar_verificacion_fase2.py`, `fase3`, `fase4`, `obdm` o `Script_Armonico1D_basico.py`).
