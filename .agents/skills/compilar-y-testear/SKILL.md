---
name: compilar-y-testear
description: >-
  Use this skill after modifying C source or header files, or when the user asks
  to strictly compile and run a quick test ("compilar y testear",
  "/compilarytestear", "smoke test", "probar con ASan", or validating a C build
  in Grigori_codigo).
---

# Compilación Estricta y Test Rápido (C / AddressSanitizer)

Valida cualquier cambio en el motor C (`*.c`, `*.h`) ejecutando compilación estricta en terminal y un *smoke test* aislado con `MC_asan`, sin modificar el `MC.cfg` ni los archivos `.dat`/`.log` de la raíz del repositorio.

---

## Paso 1: Elegir el modo de compilación

- **Cambio local en `pimc.c` o funciones de 2D+Worm**: ejecuta el modo estándar.
- **Cambio en `main.h`, `pimc.h`, `quantities.c`, `memory.c`, `rw.c`, `main.c` o bloques `#ifdef` compartidos**: añade `--all-variants` para compilar también `MC_1D`, `MC_noworm` y `MC_3D` y pasar el *smoke test* 1D.

---

## Paso 2: Ejecutar el script de compilación y smoke test

Desde la raíz del repositorio (`Grigori_codigo/`), ejecuta:

- Modo estándar:
  ```bash
  bash .agents/skills/compilar-y-testear/scripts/compilar_y_testear.sh
  ```
- Modo completo (multi-variante):
  ```bash
  bash .agents/skills/compilar-y-testear/scripts/compilar_y_testear.sh --all-variants
  ```

El script [compilar_y_testear.sh](./scripts/compilar_y_testear.sh) realiza automáticamente:
1. **Comprobación estricta (`-std=c99 -Wall -Wextra -Werror`)** de `pimc.c` en las 4 combinaciones `#ifdef` (`2D+Worm`, `1D`, `2D-NoWorm`, `3D+Worm`) y revisión de warnings en cualquier otro `.c` modificado en `git diff`.
2. **Compilación incremental vía `Makefile`** de `MC` y `MC_asan` (y `MC_1D`, `MC_noworm`, `MC_3D` con `--all-variants`).
3. **Smoke test aislado en `/tmp/pimc_smoke_*`** con `./MC_asan` (`ASAN_OPTIONS=detect_leaks=1:halt_on_error=1`, `N=2`, `Npop=11` impar para ejercitar también el aislamiento del último *bead* en OpenMP), verificando:
   - Código de salida `0` y cero errores de AddressSanitizer/LeakSanitizer.
   - `oute.dat` no vacío y sin `NaN`/`Inf`.
   - Resumen final en `MC.log` (`Evar`, `Epot`, `Ekin`, `Total energy`) finito.
   - Actividad en ambos sectores del algoritmo Worm (`Z > 0` y `G > 0`).
4. Con `--all-variants`, un *smoke test* adicional en 1D con `./MC_1D` (`N=1`, `Npop=11`).

---

## Paso 3: Diagnosticar fallos o proponer verificación física

- **Si falla la compilación o hay warnings nuevos** en los archivos modificados: corrígelos antes de continuar y vuelve a ejecutar el script.
- **Si falla AddressSanitizer/LeakSanitizer**: inspecciona el *stack trace* de `asan_run.log` (puedes recompilar con `make DEBUG=1 OPENMP=0` si necesitas depurar paso a paso) y verifica reservas/liberaciones en `InitWorm`/`FreeWorm`, `EnsureWormRingScratch`, `FreeNormalModeCache` o `FreePIMCScratch`.
- **Si todo pasa (`TODO OK`)**: informa de forma breve las variantes compiladas, el resultado del *smoke test* (`Etot`, `Z`, `G`) y, si el cambio afectó a la física de movimientos o estimadores, sugiere el verificador de `scripts/` más adecuado:
  - Energía Worm: `python3 scripts/ejecutar_verificacion_fase2.py`
  - Permutaciones y ciclos: `python3 scripts/ejecutar_verificacion_fase3.py`
  - OBDM (Sector $G$): `python3 scripts/ejecutar_verificacion_obdm.py`
  - Trazas y movimientos completos: `python3 scripts/ejecutar_verificacion_fase4.py`
  - Armónico 1D: `python3 scripts/Script_Armonico1D_basico.py --no-show`
