# Kaiju v1: Figure 1 reanalysis

This is a separate, versioned implementation of the taxonomic Figure 1 analysis
using Kaiju species assignments. The original Kraken workflow at the parent
`03_taxonomic_structure/` level is retained unchanged. See the
[methods and provenance guide](../../../../../docs/TAXONOMIC_FIGURE1_KAIJU.md).

## Alcance

- 51 metagenomas, 17 perfiles completos y 22.220 taxids de especie.
- Bacteria y Archaea; se conservan nombres formales y provisionales.
- Se excluyen explícitamente U, las asignaciones sin resolución a especie y
  la categoría viral agregada. U se conserva únicamente en el balance de lecturas.
- Se repiten diversidad de Hill, composición, dispersión, selección exploratoria
  de candidatos y partición de varianza. No se generan OTUs ni clusters nuevos.
- Los scripts de Kraken y su documentación permanecen en sus rutas originales.

## Entradas externas

El paquete `14_Figura1_Kaiju_reanalisis_completo_20261208.zip`, ya entregado al
proyecto, contiene `14_figura1_Kaiju_20261208_181236/insumos/`. Usa esa carpeta
como `--inputs`. Incluye los conteos de Kaiju, los metadatos, los balances y las
entradas del benchmark de Kraken; no se publica una copia de las matrices aquí.
`analysis_inputs.json` registra nombres relativos, tamaños y SHA-256 de los
20 archivos. Si falta alguno, solicita el paquete al responsable del proyecto.
No hay todavía un DOI ni un enlace público de descarga de esos datos.

Opcionalmente, `--depuration-inputs` acepta `insumos/` del paquete
`13_depurar_matriz_Kaiju_20261208`: 51 reportes nativos y cinco archivos de
metadatos, taxonomía y control. Sus 56 hashes están en `depuration_inputs.json`.
Con esa opción se reconstruye la matriz y se exige igualdad exacta de los cinco
archivos canónicos de conteos, taxonomía, metadatos y balances antes de analizar.

## Entorno

Referencia comprobada: Python 3.12.16; R 4.5.0; vegan 2.6-10, permute 0.9-7 y
diptest 0.77-1. Las dependencias Python están fijadas en `requirements.txt`.
La sesión completa de R está en `provenance/R_session_reference.txt`.

Desde la raíz del repositorio:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r workflow/03_taxonomic_structure/kaiju/v1/requirements.txt
Rscript workflow/03_taxonomic_structure/kaiju/v1/install_R_dependencies.R
```

El instalador R solo instala paquetes ausentes o con versión distinta a la
referencia. Requiere acceso a CRAN y herramientas de compilación cuando no hay
binarios. La ejecución del análisis no instala paquetes ni descarga datos.
El benchmark y los controles numéricos detectan diferencias con otras versiones.

## Ejecución

```bash
# Solo comprobar las entradas; no crea resultados.
python workflow/03_taxonomic_structure/kaiju/v1/14_run_kaiju.py \
  --inputs /ruta/14_figura1_Kaiju_20261208_181236/insumos \
  --check-only

# Una carpeta nueva por ejecución; usar fecha/hora de CDMX.
KAIJU_OUT="local_runs/14_run_kaiju_$(TZ=America/Mexico_City date +%Y%m%d_%H%M%S)"
python workflow/03_taxonomic_structure/kaiju/v1/14_run_kaiju.py \
  --inputs /ruta/14_figura1_Kaiju_20261208_181236/insumos \
  --out "$KAIJU_OUT" \
  --precision-check
```

Añade `--depuration-inputs /ruta/13_depurar_matriz_Kaiju_20261208/insumos`
para reconstruir también la matriz desde los reportes. El análisis principal
usa 999 permutaciones solicitadas; `--precision-check` añade, por separado, el
control posterior de precisión con 9.999. No sustituye el resultado principal.
`--rscript` y `--python` permiten elegir ejecutables de un entorno existente.

El lanzador rechaza carpetas existentes y escribe progreso cada 30 segundos.
El `STATUS.txt` de la raíz de salida identifica `RUNNING`, `FAILED` o `COMPLETED`;
este estado abarca todo el flujo, incluida la validación y el renderizado.

## Salidas y código

| Archivo o carpeta | Función |
|---|---|
| `code/13_depurar_matriz_Kaiju.py` | Reconstruir y validar los conteos desde los reportes nativos |
| `code/14_figura1_Kaiju.R` | Benchmark de Kraken y análisis estadísticos de Kaiju |
| `code/14_validar_independientemente.py` | 28 comprobaciones numéricas independientes en Python |
| `code/14_precision_permutaciones.R` | Control opcional de precisión de permutaciones |
| `code/14_classification_ranges.py` | Rango y media de clasificación sobre todos los pares de entrada |
| `code/14_check_reference.py` | Comparar resultados nuevos con el registro numérico de referencia |
| `code/14_render_figura1_Kaiju.py` | Generar paneles B–D y diagnósticos; A sigue como arte manual |
| `provenance/11_kaiju_cf51.py` | Copia histórica de la clasificación; no la ejecuta este flujo |

Cada ejecución genera `tables/`, `figures/`, `logs/`, `code_snapshot/`,
`classification_ranges.json`, `independent_validation.json` y
`reference_validation.json`. Los modelos, permutaciones, figuras y tablas
completas se generan localmente. El historial de scripts se verifica con
`provenance/source_code.json` y el contenido de esta versión con `SHA256SUMS.txt`.

El renderizador v1 registra explícitamente cero candidatos bimodales y no crea
una ordenación vacía. Está diseñado para esta cohorte y esta versión de la matriz;
si cambian los datos o criterios, crear otra versión y revisar sus controles.

## Inferencia del panel D

La extensión [panel_d/](panel_d/README.md) añade pruebas de RDA parcial para las
nueve contribuciones únicas, con corrección BH, sin cambiar las fracciones
originales. Localidad recibe apoyo a 20 y 40 cm; los demás componentes no.
Incluye el nuevo renderizador con el 2.5% en negritas y las instrucciones para
regenerar la figura con sus símbolos de significancia.
