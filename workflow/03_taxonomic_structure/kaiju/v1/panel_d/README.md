# Figure 1D: significance of unique conditional fractions

This optional extension tests the existing Kaiju variance fractions and adds
significance symbols to panel D. It preserves the original matrix, fractions,
panels B/C and whole-community stage test. Kraken remains unchanged.

## Inputs and execution

Use the same verified external species matrix and the completed v1 `tables/`
directory (called `tablas/` in the original delivered 14 package). R and Python
dependencies are those of the [parent version](../README.md).

```bash
KAIJU_MATRIX=/path/to/insumos/13_Kaiju_especies_conteos_pares.tsv
KAIJU_TABLES=/path/to/14_run_kaiju/tables
KAIJU_TESTS="local_runs/18_test_unique_fractions_$(TZ=America/Mexico_City date +%Y%m%d_%H%M%S)"
KAIJU_CODE=workflow/03_taxonomic_structure/kaiju/v1/panel_d

Rscript "$KAIJU_CODE/18_test_unique_fractions.R" \
  "$KAIJU_MATRIX" "$KAIJU_TABLES" "$KAIJU_TESTS"
python "$KAIJU_CODE/18_validate_unique_fractions.py" \
  "$KAIJU_MATRIX" "$KAIJU_TESTS"
python "$KAIJU_CODE/18_render_figure1_Kaiju.py" \
  "$KAIJU_TABLES" "$KAIJU_TESTS" "$KAIJU_TESTS/figures"
```

The test and figure output directories must be new. The numerical validator
must pass before rendering. `STATUS.txt` refers to completion of the R tests;
`18_independent_validation.json` separately records validation success.

## Hypotheses and permutation design

At each depth there is one row per profile (17 observations). Each partial RDA
tests one component conditional on both other components, using the unchanged
CLR `ln(count + 1)` matrix. The full model has rank 8 and 9 residual degrees of
freedom; numerator df are 4 for stage, 1 for ECI_PC1 and 2 for locality.
`anova.cca(model="reduced")` permutes reduced-model residuals. Stage and ECI
tests permute within locality; locality tests permute within restoration stage.
Blocking locality tests by locality would not test the intended hypothesis.

Each scheme uses 9,999 distinct nonidentity permutations. Seeds are 18000 + depth
for within-locality permutations and 18100 + depth for within-stage permutations.
Stage and ECI use the same matrix at a given depth. BH correction covers all nine
component-by-depth tests; q < 0.05 is the declared support threshold. This is an
additional exploratory analysis, not a replacement for the complete-community
primary test. Residual exchangeability within the specified blocks is assumed.
The locality comparison concerns the three sampled localities, not a random
sample of regions; these tests do not compare the fractions between depths.

The response is represented using all 16 nonzero orthogonal axes to accelerate
permutations without changing the sample Gram matrix. Direct full-CLR fits
verify observed F; partial-RDA adjusted R² must match the original fractions.
The independent NumPy implementation recomputes all 89,991 null F statistics,
observed statistics, raw P and BH q directly from the full-CLR Gram matrices.
All 28 independent comparisons passed. The model design is full rank at all
depths, with residual df = 9; this does not itself establish exchangeability.

| Depth (cm) | Component | Raw P | BH q (nine tests) |
|---|---|---:|---:|
| 5 | Stage | 0.0657 | 0.17406 |
| 5 | Environment | 0.5414 | 0.54140 |
| 5 | Locality | 0.0967 | 0.17406 |
| 20 | Stage | 0.2044 | 0.26280 |
| 20 | Environment | 0.3107 | 0.3495375 |
| 20 | Locality | 0.0015 | 0.00675 |
| 40 | Stage | 0.1981 | 0.26280 |
| 40 | Environment | 0.0896 | 0.17406 |
| 40 | Locality | 0.0004 | 0.00360 |

Only locality at 20 and 40 cm receives `**` (q < 0.01). All other fractions are
unmarked (q ≥ 0.05), including the negative environmental estimate at 5 cm,
which has zero display width. The 2.5% environmental display label at 20 cm is
bold and placed outside its narrow segment. All underlying fractions remain
unchanged. Significance concerns the unique conditional components, not the
rescaled display percentages. No significant between-depth contrast is claimed.

Outputs include all nine results, design diagnostics, permutation matrices,
null statistics, models and session information. The renderer adds a source
table joining the original fractions to the tests and regenerates PNG/PDF/SVG.
These numerical outputs and images remain external to GitHub.

The plan is in `18_varpart_significance_plan.md`. API semantics were verified
against installed vegan 2.6-10 help and the official
[varpart](https://vegandevs.github.io/vegan/reference/varpart.html) and
[anova.cca](https://vegandevs.github.io/vegan/reference/anova.cca.html) documentation.
