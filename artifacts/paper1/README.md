
### Paper 1 — Artefacto científico C1

Estudio empírico de métodos iterativos no lineales matrix-free. La campaña confirmatoria ha concluido. Esta página identifica el software y la evidencia experimental; el manuscrito y los documentos editoriales no se incluyen.

#### Versiones científicas

| Estado | Commit |
|---|---|
| Código científico ejecutable | [`70e565b`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/70e565b726595697ccc09c7a1d58b3a0e2dc8eff) |
| Prerregistro enmendado | [`ee612ed`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/ee612ed0dc8b308bb71fb5d369cbf1373191f04f) |
| Estado operacional final C1 | [`7fdbf94`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df) |

El desarrollo posterior de `main` no sustituye estos identificadores. El tag previsto para el artefacto es `paper1-c1-v1.0.0`, asociado al estado operacional final.

#### Software y experimentos

No se duplican las implementaciones C++. Los enlaces apuntan al estado histórico pertinente.

| Componente | Ubicación |
|---|---|
| Newton–Krylov, Chebyshev–Krylov inexacto y configuración de reciclaje | [`krylov_newton.hpp`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/include/numa/methods/krylov_newton.hpp) |
| Baseline tensor-free | [`tf_chebyshev_2018.hpp`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/include/numa/methods/tf_chebyshev_2018.hpp) |
| Álgebra lineal iterativa | [`linalg/`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/include/numa/linalg) |
| Operadores matrix-free e instrumentación | [`operators/`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/include/numa/operators) |
| Familias de problemas | [`problems/`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/include/numa/problems) |
| Ejecutor de campaña | [`run_campaign.cpp`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/apps/run_campaign.cpp) |
| Comparador PETSc | [`petsc_baseline.cpp`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/apps/petsc_baseline.cpp) |
| Pruebas | [`tests/`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/70e565b726595697ccc09c7a1d58b3a0e2dc8eff/tests) |
| Prerregistro y calibración congelada | [`amendment01/`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/ee612ed0dc8b308bb71fb5d369cbf1373191f04f/experiments/c1/amendment01) |
| Plan y herramientas operacionales | [`confirmation_tools/`](https://github.com/kapumota/chebyshev-nonlinear-lab/tree/7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df/experiments/c1/confirmation_tools) |
| Incidente operacional documentado | [`C1_EXECUTION_INCIDENT_01.md`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df/docs/research/C1_EXECUTION_INCIDENT_01.md) |
| Trabajo equivalente | [`compute_weq.py`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df/scripts/compute_weq.py) |
| Análisis confirmatorio | [`analyze_c1_confirmatory.py`](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df/scripts/analyze_c1_confirmatory.py) |

#### Resultados y evidencia

Los paquetes se conservan fuera del historial Git. La distribución pública se consulta en [Releases](https://github.com/kapumota/chebyshev-nonlinear-lab/releases); buscar el tag `paper1-c1-v1.0.0`. Si esa release o un activo no aparece, su publicación aún está pendiente. No se presupone disponibilidad pública de los archivos locales.

| Paquete previsto | Contenido | SHA-256 del archivo congelado |
|---|---|---|
| `PAPER1_C1_DERIVED_EVIDENCE.zip` | Datos canónicos, trabajo equivalente, análisis y resultados post-hoc archivados | `5a90270150aaa4319b07ce15db0a475cc46345c4b4e62831088c713e829a78b2` |
| `PAPER1_C1_CONFIRMATION_EVIDENCE.tar.gz` | Evidencia confirmatoria completa | `7ec4d1fa2a6b5b0ed158536c913c56729e59bebce0a0315bbd64c8397aaef0e6` |
| `PAPER1_C1_CONFIRMATION_FILES_SHA256.txt` | Manifiesto de integridad de archivos | `e12b0b34504b55791cb0f4108c9db2a9f730cb72b1725e58b52f6a657e31e32e` |

El archivo `analysis/paired_effects.csv` del ZIP contiene las comparaciones confirmatorias; `analysis/analysis_manifest.json` documenta el análisis. Los resultados exploratorios se conservan por separado en `posthoc/`. El inventario de código de reproducción post-hoc y de figuras no se declara completo.

####  Compilación y reproducción del análisis

En un clon limpio e independiente, bajo Linux con Git, CMake, Ninja, un compilador C++20, Python 3 y unzip instalados:

```bash
git clone https://github.com/kapumota/chebyshev-nonlinear-lab.git
cd chebyshev-nonlinear-lab
git switch --detach 7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df
cmake -S . -B build-paper1 -G Ninja -DCMAKE_BUILD_TYPE=Release -DNUMA_BUILD_BENCH=OFF -DNUMA_BUILD_PETSC=OFF
cmake --build build-paper1 -j"$(nproc)"
ctest --test-dir build-paper1 --output-on-failure
```

PETSc requiere instalación adicional; véase [protocolo del runner](https://github.com/kapumota/chebyshev-nonlinear-lab/blob/7fdbf94a8a8b2a8842c1a6195a3b2c35e63b29df/docs/research/C1_PETSC_RUNNER.md). Las pruebas de software no equivalen a repetir C1.

Para reproducir el análisis confirmatorio a partir de observaciones congeladas, colocar el ZIP derivado verificado en la raíz de ese clon y ejecutar:

```bash
printf '%s  %s\n' '5a90270150aaa4319b07ce15db0a475cc46345c4b4e62831088c713e829a78b2' 'PAPER1_C1_DERIVED_EVIDENCE.zip' | sha256sum -c - && unzip -n PAPER1_C1_DERIVED_EVIDENCE.zip
printf '%s  %s\n' '5d7a889c3f30f7a18d753117e12a61ba4d8ee767543b514c510843774a538fab' 'experiments/c1/confirmation/canonical/c1_weq.csv' | sha256sum -c -
python3 scripts/analyze_c1_confirmatory.py --self-test
mkdir -p "$HOME/paper1-reproduction"
OUT=$(mktemp -d "$HOME/paper1-reproduction/analysis.XXXXXX")
python3 scripts/analyze_c1_confirmatory.py experiments/c1/confirmation/canonical/c1_weq.csv "$OUT"
```

Ejecutar cada paso únicamente si la comprobación anterior es satisfactoria. Comparar las salidas CSV reconstruidas con los archivos archivados en `experiments/c1/confirmation/analysis/`. No ejecutar `run_c1.py` para esta reproducción ni sobrescribir la evidencia original. La reproducción estadística no requiere repetir las mediciones temporales de C1.

####  Estado editorial

[Manuscrito: información de disponibilidad](../../manuscript/paper1/README.md).


#### Análisis complementarios post-hoc

El script `recalcular.py` conserva los procedimientos de análisis exploratorio utilizados durante la auditoría científica V2.

Estos análisis no forman parte del protocolo confirmatorio prerregistrado.

Dependencias: Python 3, NumPy y pandas.

Uso:

    python3 artifacts/paper1/recalcular.py \
        /ruta/entradas /ruta/salida

Las entradas deben contener la evidencia experimental congelada
y los costos primitivos correspondientes.

El directorio de salida debe ser independiente de los datos originales.

## Verificación de reproducibilidad

La versión científica `paper1-c1-v1.0.0` fue recuperada desde
un clon independiente y validada el 5 de diciembre de 2026.

- Compilación C++20: satisfactoria.
- Pruebas CPU/OpenMP: 49 de 49 satisfactorias, sin PETSc.
- Integridad de datos: verificada mediante SHA-256.
- Análisis confirmatorio: ejecutado satisfactoriamente.
- Los cuatro CSV estadísticos reconstruidos coinciden byte a byte
  con los resultados originales archivados.
