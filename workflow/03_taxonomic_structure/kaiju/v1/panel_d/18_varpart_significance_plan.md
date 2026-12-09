# Kaiju Figure 1D: conditional tests of unique fractions

Scope: add inference to the three existing unique fractions at each of three depths,
then annotate the figure and insert it into the Kaiju manuscript. Existing fractions
and whole-community tests remain unchanged. This is an additional exploratory analysis.

- Response: canonical 22,220-taxid count matrix, CLR ln(count+1), no new filtering.
- At each depth: one observation from each of 17 independent profiles; fixed locality,
  five-level stage and numeric ECI_PC1 from the current metadata.
- Test each component using partial RDA, conditioning on the other two components.
- Test statistic: constrained/residual mean-square ratio, with 4/1/2 numerator df for
  stage/environment/locality and 9 residual df; check actual rank before fitting.
- Permute reduced-model residuals (vegan anova.cca model='reduced'). Stage and ECI:
  permutations within locality. Locality: permutations within restoration stage,
  allowing locality to vary while retaining the stage design. Each depth contains
  a single row per profile; there is no within-profile depth pseudoreplication.
- Fixed 9,999 distinct nonidentity permutations for each of the two designs per depth.
  Seed = 18000 + depth for within-locality and 18100 + depth for within-stage.
  The same permutation matrices are used for stage and ECI at each depth.
- BH adjustment across all nine component-by-depth tests; q<0.05 marks support.
  Keep raw P and adjusted q for all tests, including nonsignificant/negative fractions.
- Verify partial-RDA adjusted R2 equals the original full-minus-reduced fractions.
  All nonzero axes of an exact orthogonal response representation may be used to
  accelerate permutations; verify its Gram matrix against full CLR and observed F.
- Independently reconstruct all null F statistics and P values using NumPy projectors.
- Interpretation: conditional association among the sampled profiles/localities,
  assuming residual exchangeability within the stated blocks; not causal effects or
  a test that fractions increase with depth. Shared/rescaled display percentages
  are not the statistics being tested. Negative adjusted estimates stay in tables.
- Sources: installed vegan 2.6-10 help for varpart, rda, RsquareAdj and anova.cca;
  https://vegandevs.github.io/vegan/reference/varpart.html
  https://vegandevs.github.io/vegan/reference/anova.cca.html
