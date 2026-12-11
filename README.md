# Motor QMC / PIMC y Algoritmo Worm — Versión Autocontenida (TFG)

Código de trabajo del TFG para simulaciones de **Monte Carlo Cuántico (QMC)** en C (`C99` + OpenMP), centrado en **Path Integral Monte Carlo (PIMC)** y el **algoritmo Worm** bosónico en **1D, 2D y 3D**. En esta rama (`pimc-autocontenido`) toda la lógica PIMC, los modos normales y el algoritmo Worm están encapsulados en `pimc.c` y `pimc.h`, conectándose al motor base de G. E. Astrakharchik (2001–2017) mediante un conjunto mínimo de *hooks* (ver [Guía de integración autocontenida](INTEGRACION_PIMC.md)).

Qué regímenes soporta el código:

- **Trampa armónica con modos normales** (`TRAP=1`, `NORMAL_MODES=1`): muestreo directo y exacto (aceptación 100%) en modos de Fourier para partículas no interactuantes, eliminando la autocorrelación lenta al aumentar el número de *beads*. Es el banco de pruebas principal del TFG porque dispone de soluciones analíticas exactas en 1D y 2D.
- **Sin trampa armónica, otros potenciales o interacciones** (`NORMAL_MODES=0`): el motor cambia automáticamente al barrido Metropolis *bead-a-bead* en paralelo (`PIMCMoveOneByOneSweep`), válido para **potenciales no armónicos** (`VEXT_COS2`, doble pozo, gaussiano, etc.), **sistemas homogéneos con condiciones periódicas (PBC)** (`TRAP=0`, donde la superfluidez del Worm usa el *winding number* $\rho_s/\rho = T\langle W^2\rangle/(DN)$) e incluso **sistemas interactuantes** (desactivando el Worm con `WORM=0`), además de conservar VMC, DMC y MC clásico.
- **Algoritmo Worm** (`WORM=1`): movimientos *Open*, *Close*, *Advance*, *Recede*, *Swap* e *IraSpatialMove*, junto con estimadores de energía (primitivo y virial centroidal por ciclos), densidad, ciclos de permutación, matriz densidad de un cuerpo (**OBDM**), distribución de momentos $n(k)$ y fracción superfluida.

## 1. Mapa rápido del código en C

| Fichero | Qué contiene |
| :--- | :--- |
| `pimc.c` / `pimc.h` | Motor PIMC/Worm completo y autocontenido: macros, lectura de parámetros (`PIMCLoadParameter`), modos normales, barrido par/impar, cadena abierta, movimientos Worm, `MeasurePIMCSectorZ`, `SaveEnergyPIMC`, OBDM, $n(k)$, superfluidez y ciclo de vida por bloques. |
| `main.c` / `main.h` | Bucle principal del simulador con los *hooks* mínimos hacia `pimc.h` (`PIMCInitRun`, `PIMCStep`, `PIMCMeasureStep`, `PIMCEndBlock`, `PIMCFinalizeRun`). |
| `quantities.c` / `quantities.h` | Estimadores VMC/DMC/clásico y delegación en `Energy()` hacia `MeasurePIMCSectorZ()` cuando `MC == PIMC`. |
| `rw.c` / `rw.h` | Lectura de `MC.cfg` (delegando claves PIMC/Worm en `PIMCLoadParameter`), carga segura de coordenadas y salida con búfer de la densidad radial. |
| `randnorm.c` / `parallel.c` | Generador `ran2parallel` aislado por hilo OpenMP (sin *false sharing*) y sembrado seguro en paralelo. |
| `utils.c` / `memory.c` / `memory.h` | Log persistente seguro con `vsnprintf`, reserva contigua de coordenadas `x, y, z` y matrices 2D contiguas. |

## 2. Estructura del repositorio

```text
Grigori_codigo/
├── MC                      # Binario principal (por defecto: 2D + Worm + modos normales)
├── MC_*                    # Variantes opcionales: MC_1D, MC_2D_worm, MC_noworm, MC_3D, MC_asan
├── MC.cfg                  # Configuración leída desde el directorio de trabajo actual
├── pimc.c, pimc.h          # Motor PIMC, modos normales y algoritmo Worm autocontenido
├── *.c, *.h                # Motor base en C (hooks mínimos en main.c, rw.c y quantities.c)
├── INTEGRACION_PIMC.md     # Resumen de los hooks mínimos fuera de pimc.c / pimc.h
├── Makefile                # Compilación incremental en build/ sin tocar cabeceras
├── Doxyfile                # Configuración de Doxygen para generar esta documentación HTML
├── docs/                   # Estilos CSS y configuración de MathJax para Doxygen
├── build/                  # Objetos y dependencias compiladas por configuración
├── scripts/                # Campañas PIMC, benchmarks, verificación Worm y gráficas
└── Resultados/             # Salidas numéricas, trazas y figuras por campaña
```

> **Nota:** varios scripts de análisis 2D y verificación Worm (`generar_densidad_comparativa.py`, `generar_graficos_energia.py`, `generar_graficos_obdm.py`, `generar_graficos_superfluidez.py`, `generar_graficos_dornheim_worm.py`) copian también las figuras a `../overleaf/imágenes/` si existe esa carpeta (se puede evitar con `--no-overleaf` cuando esté disponible).

## 3. Requisitos y compilación

- **Compilador C:** `gcc` con soporte OpenMP (recomendado; configurable vía `CC`) o `icc`.
- **Python 3.8+:** `pip install numpy matplotlib scipy`
- **Opcionales:** `gnuplot` (`scritpt_Rdz_grigori`), `doxygen` (`Doxyfile`), `pdftocairo` (`poppler-utils`, opcional para extraer esquemas SVG desde PDF en `generar_graficos_dornheim_worm.py`).

Compilación desde la raíz (`Grigori_codigo/`):

```bash
# Compilación incremental recomendada (genera ./MC con 2D + Worm + modos normales)
make -j

# Targets predefinidos para distintas configuraciones físicas y de depuración
make -j MC_1D                       # 1D sin algoritmo Worm y con modos normales
make -j MC_2D_worm                  # 2D con Worm y modos normales
make -j MC_noworm                   # 2D sin Worm
make -j MC_3D                       # 3D con Worm y modos normales
make -j MC_asan                     # 2D con AddressSanitizer (-fsanitize=address)

# Compilación personalizada sobre ./MC
make -j DIM=1D WORM=0 NORMAL_MODES=1
make -j DIM=2D WORM=1 DEBUG=1 OPENMP=0

# Utilidades del Makefile
make help
make clean                          # Borra build/
make distclean                      # Borra build/ y los binarios compilados

# Compilación manual equivalente con GCC (configuración por defecto de main.h: 2D + Worm)
gcc -O3 -fopenmp -std=c99 *.c -lm -o MC
```

Las opciones aceptadas por `make` son `DIM=1D|2D|3D`, `WORM=1|0`, `NORMAL_MODES=1|0`, `TRAP=1|0`, `OPT=-O3`, `DEBUG=0|1`, `ASAN=0|1`, `OPENMP=1|0`, `TARGET=MC` y `EXTRA_CPPFLAGS=...`. Cada combinación compila de forma incremental en `build/<CFG_TAG>/` y recompila automáticamente cuando cambian las macros.

> **Nota sobre simulaciones no armónicas o sin trampa:** las macros por defecto de `main.h` y `pimc.h` (`TRIAL_2D`, `BC_ABSENT`, `TRAP_POTENTIAL`, `PIMC_HARMONIC_NORMAL_MODES`, `WORM_ALGORITHM`) se cambian desde el `Makefile` sin editar cabeceras. Por ejemplo, para simular sin trampa armónica ni modos normales usa `make -j TRAP=0 NORMAL_MODES=0 EXTRA_CPPFLAGS="-DBC_2DPBC_SQUARE"` (o añade otro potencial externo como `-DVEXT_COS2` o `-DVEXT_TRAP_DOUBLE_WELL` con `NORMAL_MODES=0`).

## 4. Configuración (`MC.cfg`), variables de entorno y salidas

> **Importante:**
> - **Sintaxis estricta:** en `MC.cfg` no puede haber espacio antes de `=` (escribe `T= 0.5`, nunca `T = 0.5`).
> - **Directorio de trabajo:** el ejecutable lee siempre el `MC.cfg` de la carpeta desde donde lo lanzas (`./MC`).

### Parámetros principales de `MC.cfg`

| Parámetro | Valor típico | Descripción |
| :--- | :--- | :--- |
| `MC=` | `3` | Método: `0` (VMC), `1` (DMC), `3` (PIMC). |
| `Npop=` | `5` .. `64` | Número de *beads* o réplicas temporales ($N_{\text{beads}}$). |
| `NwalkersMax=` | `>= Npop` (ej. `60`) | Tamaño máximo reservado para *beads*/*walkers* (mantener `NwalkersMax >= Npop`). |
| `T=` | `0.2` .. `4.0` | Temperatura en unidades reducidas ($\hbar = m = \omega = k_B = 1$). |
| `N=` | `1` .. `8` | Número de partículas. |
| `omega_x=`, `omega_y=`, `omega_z=` | `1` | Frecuencias del potencial armónico (1D usa `z`; 2D usa `x, y`; 3D usa `x, y, z`). |
| `acceptance_rate=` | `50` | Tasa de aceptación objetivo (%). Con `0` usa paso fijo `dt_vmc`. |
| `blck_heating=` / `blck=` | `20` / `50` (base) | Bloques de termalización y de producción (en campañas suelen usarse `100` / `400`–`1000`). |
| `Niter=` / `Nmeasure=` | `500` / `1` | Iteraciones por bloque y periodo de muestreo. |
| `measure_energy=` | `1` | Activa (`1`) o desactiva (`0`) la medida de energía. |
| `measure_RadDistr=` / `measure_PairDistr=` | `1` / `0` | Activa el guardado de densidad radial/espacial (`outrd.dat`) y de pares. |
| `save_energy_iter=` | `1` (defecto C) | Activa (`1`) o desactiva (`0`) la escritura iteración a iteración en `oute.dat`. |
| `worm_C=` | `0.004167` | Parámetro de fugacidad $C$ del algoritmo Worm (escala con $N$ y $N_{\text{beads}}$). |
| `worm_swap=` | `1` | Activa (`1`) o desactiva (`0`) movimientos *Swap* de permutación bosónica. |
| `worm_save_snapshots=` | `0` (defecto C) | Activa (`1`) o desactiva (`0`) el guardado de trazas en `outworm_snapshots.dat`. |
| `worm_obdm_max=` / `worm_obdm_grid=` | `3.5` / `100` | Rango `[-max, max]` y resolución de la malla OBDM del Worm. |

### Variables de entorno útiles

- **Motor en C (`pimc.c`):**
  - `WORM_DISABLE_SWAP=1`: desactiva permutaciones *Swap* (partículas distinguibles) sin modificar `MC.cfg`.
  - `WORM_SAVE_SNAPSHOTS=1`: habilita el guardado de `outworm_snapshots.dat` en ejecución.
- **Scripts Python:**
  - `WORM_PARTICLES`: sobrescribe el número de partículas $N$ leído por `worm_config.py`.
  - `PIMC_RESULTS_BASE`: directorio base de salida para `Script_Comparacion_N_Particulas_2D.py`.
  - `DORNHEIM_PDF`: ruta opcional al PDF de referencia para `generar_graficos_dornheim_worm.py`.
  - `WORM_FASE2_*`, `WORM_FASE3_*`, `WORM_FASE4_*`, `WORM_OBDM_*` (`*_RUN_DIR`, `*_OUTPUT_DIR`, `*_EXECUTABLE`): personalizan rutas de ejecución, salida o ejecutable en los scripts de verificación.

### Archivos de salida generados

- `oute.dat`: energías registradas cada `Nmeasure` iteraciones de producción (si `save_energy_iter= 1`), en 4 columnas: `# Etot Epot Ekin Ekin_prim`.
- `outrd.dat` / `outrdz.dat`: perfil de densidad radial o axial $n(r)$.
- `MC.log`: registro de ejecución, configuración compilada y tasas de aceptación por bloque.
- `in3Dprev.in`: coordenadas del último bloque en configuración cerrada (usado por `Script_Caminos_Armonico_2D.py`).
- `outworm_energy_blocks.dat`, `outworm_cycle_blocks.dat`, `outworm_superfluid_blocks.dat`: promedios y muestras por bloque (`# block samples ...`) usados para estadísticas ponderadas en 2D/Worm.
- `outworm_perm.dat`, `outworm_gap.dat`, `outworm_superfluid.dat`: histograma final de longitud de ciclos, distribución de *gap* entre cabeza/cola del Worm y resumen del estimador de área superfluida.
- `outworm_obdm.dat`, `outworm_obdm_dist.dat`, `outworm_obdm_endpoint_radii.dat`, `outworm_obdm_all.dat`: matriz OBDM $\rho_1(x, x')$ en el sector $G$ (`gap == 1`), distribución de separación entre extremos, radios de extremos y estadística de todos los pares.
- `outworm_snapshots.dat`: capturas *before/after* de eventos del algoritmo Worm (solo se crea si `worm_save_snapshots= 1` o `WORM_SAVE_SNAPSHOTS=1`).

## 5. Uso rápido

Ejecuta los comandos desde la raíz del repositorio (`Grigori_codigo/`).

### Simulación individual 1D y diagnóstico básico

> **Consejo:** el binario `./MC` por defecto compila en **2D + Worm**, mientras que `Script_Armonico1D_basico.py` compara contra la solución exacta **1D de 1 partícula**. Compila `./MC_1D` (o usa `DIM=1D WORM=0`) y fija `N= 1` en `MC.cfg` antes de lanzarlo.

```bash
make -j MC_1D
./MC_1D
python3 scripts/Script_Armonico1D_basico.py --no-show
```

*(Alternativa pasando directorio o temperatura manualmente: `python3 scripts/Script_Armonico1D_basico.py --input-dir . -T 0.5 --plot-convergencia --no-show`.)*

### Campaña automatizada por lotes (1D)
```bash
# Previsualizar el plan sin ejecutar simulaciones (dry-run)
python3 scripts/Script_Lote_PIMC.py

# Compilar ./MC_1D (si falta o está desactualizado) y lanzar en paralelo
python3 scripts/Script_Lote_PIMC.py --run --build -j 4

# Barrido personalizado en temperaturas y beads
python3 scripts/Script_Lote_PIMC.py --run --build \
  --temperatures 0.5,1.0,2.0 \
  --beads 5,10,15,20,25,30 \
  --campaign lote_modos_normales_blck1000 \
  -j 4
```
Las corridas completadas se guardan en `Resultados/1DArmonico/AR<rate>/<campaña>/Temp<T>/N<beads>/` con un marcador `.complete` (usa `--clean-incomplete` para limpiar corridas interrumpidas o `--force` para recalcular).

Una vez terminada la campaña, pueden generarse las gráficas de convergencia y dependencia térmica:
```bash
python3 scripts/Script_EPvsBeads.py --campaign lote_modos_normales_blck1000 --temperature 0.5 --no-show
python3 scripts/Script_EPvsT.py --campaign lote_modos_normales_blck1000 --beads 30 --no-show
```

### Caminos térmicos 2D y Benchmark Worm ($N > 1$)
```bash
# Compilar binario 2D + Worm por defecto (./MC)
make -j

# Visualizar caminos cerrados en tiempo imaginario en 2D (requiere ./MC en 2D)
python3 scripts/Script_Caminos_Armonico_2D.py

# Benchmark de N bosones ideales en 2D (compila binario aislado y ejecuta en paralelo)
python3 scripts/Script_Comparacion_N_Particulas_2D.py --run --particles 5 -j 4
```

### Baterías de verificación Worm y generación de figuras 2D
```bash
# Verificación paso a paso (compilan el binario 2D+Worm necesario y ejecutan simulaciones aisladas)
python3 scripts/ejecutar_verificacion_fase2.py
python3 scripts/ejecutar_verificacion_fase3.py
python3 scripts/ejecutar_verificacion_obdm.py
python3 scripts/ejecutar_verificacion_fase4.py    # Activa WORM_SAVE_SNAPSHOTS=1

# Generadores de figuras (algunos reutilizan datos existentes salvo --run; superfluidez usa --no-run para solo graficar)
python3 scripts/generar_densidad_comparativa.py                 # o --replot
python3 scripts/generar_graficos_energia.py --run --particles 5
python3 scripts/generar_graficos_superfluidez.py -j 4            # o --no-run
python3 scripts/generar_graficos_obdm.py Resultados/Verificacion_OBDM/sim_run
python3 scripts/generar_graficos_dornheim_worm.py               # o --from-simulation outworm_snapshots.dat
```

## 6. Scripts de análisis y verificación (`scripts/`)

| Script | Propósito | Opciones CLI principales |
| :--- | :--- | :--- |
| `Script_Lote_PIMC.py` | Campañas 1D automatizadas en malla $(T, N_{\text{beads}})$. | `--run`, `--build`, `--temperatures`, `--beads`, `--campaign`, `--clean-incomplete`, `--force`, `-j` |
| `Script_Armonico1D_basico.py` | Densidad $n(x)$, residuos y energía por virial de una simulación 1D. | `-T/--temperature`, `--burn-in`, `--input-dir`, `--output-dir`, `--plot-convergencia`, `--no-show` |
| `Script_EPvsBeads.py` | Estudio de convergencia de $E_{\text{pot}}$ en $1/N_{\text{beads}}^2$ y extrapolación al continuo. | `--estimator`, `--campaign`, `--temperature`, `--no-show` |
| `Script_EPvsT.py` | Comparación de $E_{\text{pot}}(T)$ frente a los límites clásico y cuántico. | `--beads`, `--campaign`, `--no-show` |
| `Script_Convergencia_AR0.py` | Ajustes cuadráticos de convergencia para series `AR0` y `AR50`. | — |
| `Script_Caminos_Armonico_2D.py` | Visualización de polímeros cerrados y centroide en trampa 2D (`./MC`). | `--t-high`, `--t-low`, `--intermediate-temperatures`, `--beads`, `--heating`, `--blocks`, `--iterations`, `--use-existing` |
| `Script_Comparacion_N_Particulas_2D.py` | Benchmark canónico de $N$ bosones ideales en 2D frente a teoría exacta. | `--particles`, `--beads`, `--temperatures`, `--temp-density`, `--blocks`, `--iterations`, `--run`, `-j` |
| `ejecutar_verificacion_fase2.py` | Verificación de energía Worm (virial y termodinámica) frente a teoría. | Configurable vía `WORM_FASE2_*` |
| `ejecutar_verificacion_fase3.py` | Verificación de permutaciones, densidad y ciclos del algoritmo Worm. | Configurable vía `WORM_FASE3_*` |
| `ejecutar_verificacion_fase4.py` | Validación integral de trazas/movimientos Worm con `outworm_snapshots.dat`. | Configurable vía `WORM_FASE4_*` |
| `ejecutar_verificacion_obdm.py` | Verificación de la matriz densidad de un cuerpo (OBDM) en sector $G$. | Configurable vía `WORM_OBDM_*` y `WORM_PARTICLES` |
| `generar_densidad_comparativa.py` | Gráficos de densidad radial 2D (con/sin *swap*, bandas $3\sigma$). | `--replot` |
| `generar_graficos_energia.py` | Figuras de energía Worm (efecto *swap*, virial, convergencia MCMC, $E(T)$). | `--particles`, `--temp`, `--temperatures`, `--run` |
| `generar_graficos_obdm.py` | Mapas de calor 2D, cortes y coherencia de la OBDM. | `[data_dir]`, `-T/--temp`, `-N/--particles`, `--omega`, `-o/--output-dir`, `--no-overleaf` |
| `generar_graficos_superfluidez.py` | Fracción superfluida $\rho_s/\rho$ frente a $T$, $P$, $N$ y ciclos no triviales. | `--no-run`, `-j/--jobs` |
| `generar_graficos_dornheim_worm.py` | Diagramas esquemáticos y eventos reales de movimientos Worm. | `--from-simulation SNAPSHOTS`, `--dornheim-pdf PDF` |
| `pimc_common.py` | Módulo común: fórmulas analíticas 2D, lectura/estadística por bloques y compilador `make`/`gcc`. | Biblioteca importada por los scripts |
| `worm_config.py` | Resolución unificada del parámetro `N` (entorno `WORM_PARTICLES` o `MC.cfg`). | Biblioteca importada por los scripts |

## 7. Referencias analíticas (oscilador armónico 1D y 2D)

En unidades reducidas ($\hbar = m = \omega = k_B = 1$) con $\beta = 1/T$:

### Oscilador Armónico 1D (1 partícula, $\alpha = \tanh(\beta/2)$)
- **Densidad:** $n(x) = \sqrt{\frac{\alpha}{\pi}}\, e^{-\alpha x^2}$
- **Dispersión cuadrática media:** $\langle x^2 \rangle = \frac{1}{2\alpha}$
- **Energías (virial):** $E_{\text{pot}} = E_{\text{kin}} = \frac{1}{2}\langle x^2 \rangle = \frac{1}{4}\coth\left(\frac{1}{2T}\right)$, $\quad E_{\text{tot}} = 2E_{\text{pot}}$
- **Límites de $E_{\text{pot}}$:** $0.25$ cuando $T \to 0$ (estado fundamental); $\frac{1}{2}T$ cuando $T \to \infty$ (equipartición clásica).

### Oscilador Armónico 2D ($N$ partículas ideales)
- **Partículas distinguibles (sin intercambio):**
  - **Energía por partícula:** $\frac{E}{N} = \omega \coth\left(\frac{\beta\omega}{2}\right)$ ($1$ cuando $T \to 0$ y $\omega=1$; $2T$ cuando $T \to \infty$).
  - **Densidad radial:** $n(r) = \frac{1}{2\pi\sigma^2} e^{-r^2/(2\sigma^2)}$ con $\sigma^2 = \frac{1}{2\omega\tanh(\beta\omega/2)}$.
  - **Fracción superfluida (estimador de área):** $\frac{\rho_s}{\rho} = 1 - \frac{\beta\omega}{\sinh(\beta\omega)}$.
- **Bosones idénticos (estadística canónica exacta a $N$ fijo):**
  - Implementada mediante la recursión exacta sobre longitudes de ciclo $k = 1, \dots, N$ en `scripts/pimc_common.py` (`canonical_bose_partition`) y `scripts/generar_graficos_superfluidez.py`, proporcionando $E/N$, fracción condensada $N_0/N$, fracciones de ciclos $P_k$, densidad radial $n(r)$ y fracción superfluida $\frac{\rho_s}{\rho} = \frac{4 T \langle A_z^2 \rangle}{\langle I_{\text{cl}} \rangle}$.
