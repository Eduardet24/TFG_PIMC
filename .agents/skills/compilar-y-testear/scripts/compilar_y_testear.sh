#!/usr/bin/env bash
# ==============================================================================
# compilar_y_testear.sh
# Compilación estricta multi-variante y smoke test aislado con AddressSanitizer
# para el motor PIMC/Worm de Grigori_codigo.
#
# Uso:
#   ./.agents/skills/compilar-y-testear/scripts/compilar_y_testear.sh
#   ./.agents/skills/compilar-y-testear/scripts/compilar_y_testear.sh --all-variants
# ==============================================================================

set -euo pipefail

# Resolver la raíz del repositorio a partir de la ubicación de este script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../../../.." && pwd)"
cd "${REPO_ROOT}"

ALL_VARIANTS=0
for arg in "$@"; do
  case "${arg}" in
    --all-variants)
      ALL_VARIANTS=1
      ;;
    -h|--help)
      echo "Uso: $0 [--all-variants]"
      echo "  (sin flags)     Comprueba pimc.c en 4 variantes #ifdef, compila MC y MC_asan, y pasa smoke test ASan."
      echo "  --all-variants  Compila además MC_1D, MC_noworm y MC_3D, y añade smoke test 1D."
      exit 0
      ;;
    *)
      echo "[ERROR] Opción desconocida: ${arg}" >&2
      exit 2
      ;;
  esac
done

# Directorio temporal aislado para no modificar MC.cfg ni los .dat/.log de la raíz
TMP_DIR="$(mktemp -d /tmp/pimc_smoke_XXXXXX)"
cleanup() {
  rm -rf "${TMP_DIR}"
}
trap cleanup EXIT

NPROC="$(nproc 2>/dev/null || echo 2)"

echo "=== [1/4] Comprobación estricta (-Werror) de pimc.c en variantes #ifdef ==="
# Se valida pimc.c con -Werror en las 4 combinaciones físicas principales para
# detectar warnings o ramas rotas en compilación condicional antes de enlazar.
STRICT_CFLAGS="-O1 -g -fopenmp -std=c99 -Wall -Wextra -Werror -fsyntax-only"
gcc -DTRIAL_2D -DWORM_ALGORITHM    -DPIMC_HARMONIC_NORMAL_MODES -DTRAP_POTENTIAL ${STRICT_CFLAGS} pimc.c
gcc -DTRIAL_1D -DNO_WORM_ALGORITHM -DPIMC_HARMONIC_NORMAL_MODES -DTRAP_POTENTIAL ${STRICT_CFLAGS} pimc.c
gcc -DTRIAL_2D -DNO_WORM_ALGORITHM -DPIMC_HARMONIC_NORMAL_MODES -DTRAP_POTENTIAL ${STRICT_CFLAGS} pimc.c
gcc -DTRIAL_3D -DWORM_ALGORITHM    -DPIMC_HARMONIC_NORMAL_MODES -DTRAP_POTENTIAL ${STRICT_CFLAGS} pimc.c
echo "[OK] pimc.c limpio de warnings en 2D+Worm, 1D, 2D-NoWorm y 3D+Worm."

# Comprobar también si hay otros archivos .c modificados en git para reportar sus warnings
if command -v git >/dev/null 2>&1 && git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
  MODIFIED_C="$(git diff --name-only -- '*.c' 2>/dev/null | grep -v '^pimc\.c$' || true)"
  if [[ -n "${MODIFIED_C}" ]]; then
    echo "=== [1b] Comprobación de warnings en otros .c modificados ==="
    while IFS= read -r cfile; do
      [[ -f "${cfile}" ]] || continue
      echo "  -> Revisando ${cfile} (-Wall -Wextra -std=c99)"
      gcc -DTRIAL_2D -DWORM_ALGORITHM -DPIMC_HARMONIC_NORMAL_MODES -DTRAP_POTENTIAL \
        -O1 -g -fopenmp -std=c99 -Wall -Wextra -fsyntax-only "${cfile}"
    done <<< "${MODIFIED_C}"
  fi
fi

echo "=== [2/4] Compilación con Makefile ==="
if [[ "${ALL_VARIANTS}" -eq 1 ]]; then
  make -j"${NPROC}" MC MC_1D MC_noworm MC_3D MC_asan
else
  make -j"${NPROC}" MC MC_asan
fi

echo "=== [3/4] Smoke test aislado 2D + Worm con ./MC_asan ==="
# Se usa Npop=11 (impar) para ejercitar también la rama de aislamiento de la
# última rodaja en barridos OpenMP y el muestreo de ciclos abiertos/cerrados.
RUN_2D="${TMP_DIR}/run_2d_asan"
mkdir -p "${RUN_2D}"
cp "${REPO_ROOT}/MC.cfg" "${RUN_2D}/MC.cfg"
sed -i \
  -e 's/^.*Npop=.*/Npop= 11/' \
  -e 's/^.*NwalkersMax=.*/NwalkersMax= 30/' \
  -e 's/^.*N= .*/N= 2/' \
  -e 's/^.*blck_heating=.*/blck_heating= 5/' \
  -e 's/^.*blck=.*/blck= 10/' \
  -e 's/^.*Niter=.*/Niter= 100/' \
  -e 's/^.*Nmeasure=.*/Nmeasure= 1/' \
  "${RUN_2D}/MC.cfg"

# Ejecutar ./MC_asan en el directorio aislado capturando stdout/stderr
ASAN_LOG="${RUN_2D}/asan_run.log"
(
  cd "${RUN_2D}"
  ASAN_OPTIONS="detect_leaks=1:halt_on_error=1" "${REPO_ROOT}/MC_asan" > "${ASAN_LOG}" 2>&1
)

# Validar ausencia de errores de sanitizers en la salida
if grep -qiE "AddressSanitizer|LeakSanitizer|ERROR: .*Sanitizer|runtime error:" "${ASAN_LOG}"; then
  echo "[ERROR] Se detectaron errores de AddressSanitizer/LeakSanitizer:" >&2
  tail -n 60 "${ASAN_LOG}" >&2
  exit 1
fi

# Validar que oute.dat tiene muestras y ningún NaN/Inf, y revisar resumen final de MC.log
python3 - "${RUN_2D}" <<'PY'
import math
import os
import re
import sys

run_dir = sys.argv[1]
oute_path = os.path.join(run_dir, "oute.dat")
log_path = os.path.join(run_dir, "MC.log")

if not os.path.isfile(oute_path):
    sys.exit("[ERROR] No se generó oute.dat en el smoke test 2D+Worm.")

# Comprobar que todas las filas numéricas de oute.dat son finitas
rows = 0
with open(oute_path, "r", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        vals = [float(tok) for tok in s.split()]
        if not all(math.isfinite(v) for v in vals):
            sys.exit(f"[ERROR] Valor no finito en oute.dat: {s}")
        rows += 1

if rows == 0:
    sys.exit("[ERROR] oute.dat no contiene filas de medida.")

# Comprobar el bloque de resumen final (tras 'Starting measurements...') en MC.log
with open(log_path, "r", encoding="utf-8", errors="replace") as fh:
    log_text = fh.read()

meas_idx = log_text.find("Starting measurements...")
if meas_idx == -1:
    sys.exit("[ERROR] No se encontró 'Starting measurements...' en MC.log.")
meas_section = log_text[meas_idx:]

for key in ("Evar =", "Epot =", "Ekin =", "Total energy"):
    m = re.search(rf"{re.escape(key)}\s*([^\s]+)", meas_section)
    if not m:
        sys.exit(f"[ERROR] Falta '{key}' en el resumen final de MC.log.")
    val = float(m.group(1))
    if not math.isfinite(val):
        sys.exit(f"[ERROR] Valor no finito en '{key}': {m.group(1)}")

# Verificar actividad en ambos sectores del Worm (Z y G) en la última línea Worm F4
worm_lines = re.findall(r"Worm F4: Z=(\d+)\s+G=(\d+).*", meas_section)
if not worm_lines:
    sys.exit("[ERROR] No se encontraron diagnósticos Worm F4 en MC.log.")
last_z, last_g = int(worm_lines[-1][0]), int(worm_lines[-1][1])
if last_z <= 0 or last_g <= 0:
    sys.exit(f"[ERROR] El Worm no visitó ambos sectores (Z={last_z}, G={last_g}).")

etot_m = re.search(r"Total energy\s+([^\s]+)", meas_section)
print(f"[OK] Smoke test 2D+Worm (ASan): {rows} muestras, Z={last_z}, G={last_g}, Etot={etot_m.group(1)}")
PY

if [[ "${ALL_VARIANTS}" -eq 1 ]]; then
  echo "=== [4/4] Smoke test aislado 1D con ./MC_1D ==="
  RUN_1D="${TMP_DIR}/run_1d"
  mkdir -p "${RUN_1D}"
  cp "${REPO_ROOT}/MC.cfg" "${RUN_1D}/MC.cfg"
  sed -i \
    -e 's/^.*Npop=.*/Npop= 11/' \
    -e 's/^.*NwalkersMax=.*/NwalkersMax= 30/' \
    -e 's/^.*N= .*/N= 1/' \
    -e 's/^.*blck_heating=.*/blck_heating= 5/' \
    -e 's/^.*blck=.*/blck= 10/' \
    -e 's/^.*Niter=.*/Niter= 100/' \
    -e 's/^.*Nmeasure=.*/Nmeasure= 1/' \
    "${RUN_1D}/MC.cfg"

  (
    cd "${RUN_1D}"
    "${REPO_ROOT}/MC_1D" > "${RUN_1D}/run_1d.log" 2>&1
  )

  python3 - "${RUN_1D}" <<'PY'
import math
import os
import re
import sys

run_dir = sys.argv[1]
oute_path = os.path.join(run_dir, "oute.dat")
log_path = os.path.join(run_dir, "MC.log")

rows = 0
with open(oute_path, "r", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        vals = [float(tok) for tok in s.split()]
        if not all(math.isfinite(v) for v in vals):
            sys.exit(f"[ERROR] Valor no finito en oute.dat (1D): {s}")
        rows += 1

if rows == 0:
    sys.exit("[ERROR] oute.dat (1D) no contiene filas de medida.")

with open(log_path, "r", encoding="utf-8", errors="replace") as fh:
    log_text = fh.read()

etot_m = re.search(r"Total energy\s+([^\s]+)", log_text)
if not etot_m or not math.isfinite(float(etot_m.group(1))):
    sys.exit("[ERROR] Total energy inválida en el smoke test 1D.")

print(f"[OK] Smoke test 1D: {rows} muestras, Etot={etot_m.group(1)}")
PY
else
  echo "=== [4/4] Smoke test 1D omitido (usa --all-variants para incluirlo) ==="
fi

echo "=== TODO OK: compilación estricta y smoke test completados sin errores ==="
