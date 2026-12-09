# Reproduce the current Kaiju figure

The v1 launcher can now run the existing panel-D conditional tests and their
independent validator before rendering the annotated figure. The original
Kraken workflow and the statistical model implementations are unchanged.

Use the dependencies and external input layout described in [README.md](README.md).
Replace the input placeholder with the verified input directory. The output
directory must be new; the launcher refuses to overwrite existing results.

```bash
KAIJU_OUT="local_runs/14_run_kaiju_$(TZ=America/Mexico_City date +%Y%m%d_%H%M%S)"
python workflow/03_taxonomic_structure/kaiju/v1/14_run_kaiju.py \
  --inputs /path/to/verified/insumos \
  --out "$KAIJU_OUT" \
  --precision-check \
  --panel-d-tests
```

The two options have different purposes:

- `--precision-check` adds the separately labelled Monte Carlo precision check
  for the global restoration-stage test. It does not replace the primary test.
- `--panel-d-tests` runs the existing partial-RDA component-by-depth tests,
  independently validates their statistics, and renders the current panel D.
  The tests use reduced-model residual permutations and BH adjustment across
  the nine conditional tests, as documented in [panel_d/README.md](panel_d/README.md).

The launcher records both options in `run.json`. With `--panel-d-tests`, it
creates `18_unique_fraction_tests/` alongside `tables/`, `logs/` and `figures/`.
The current figure files are named `18_Figure1_Kaiju_B-D.*`; their source table is
`figures/18_panelD_source_data.csv`. Models, permutation matrices, numerical
outputs and figures are generated locally from the verified external inputs.

The root `STATUS.txt` reaches `COMPLETED` only after the requested models,
validators and renderer finish successfully. Any failed step stops the run
with `FAILED`. The end-to-end invocation with both options has been tested;
the conditional-test table was identical to the previously validated output.

Without `--panel-d-tests`, the launcher retains the initial unannotated render.
No classification is rerun. To add the tests to an already completed analysis,
use the standalone commands in [panel_d/README.md](panel_d/README.md).

Significance concerns the unique conditional components, not the rescaled
percentages displayed in the stacked bars. These tests do not test differences
between depths.
