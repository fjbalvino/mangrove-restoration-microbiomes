# Taxonomic Figure 1 — Kaiju v1

Kaiju v1 independently repeats the Figure 1 analysis using classified species
counts from the 51 restoration metagenomes. Its code is in
[`workflow/03_taxonomic_structure/kaiju/v1/`](../workflow/03_taxonomic_structure/kaiju/v1/README.md).
The existing [Kraken Figure 1 workflow](TAXONOMIC_FIGURE1.md), scripts 03_01–03_05,
contracts and input manifests are unchanged. The reference commit is
`bb1fb1e092219dc1716f02710afce3634adface8`.

This version covers Figure 1 B–D only. It does not rerun TITAN, functional
analyses or assembly-process models. Panel A remains the original manual artwork.

## Classification provenance

The historical batch was run at
`/data/Ciencia-Frontera/Results/11.kaiju_taxonomy/11_kaiju_cf51_20261117_015151/`.
The recovered classifier script is preserved byte-for-byte as
`kaiju/v1/provenance/11_kaiju_cf51.py`. Its SHA-256 is
`1294444b25e49977d58481de1f3674e7bd32c09eea1ec6d6aa39a20d3bc80f75`.

The script reads quality-filtered R1/R2 pairs from
`/data/Ciencia-Frontera/Results/02-trimmed/trim_autoadapt_20260109_225807/trimmed/`
and uses the historical RefSeq_ref index
`/data/BD/kaiju/refseq_ref/kaiju_db_refseq_ref.fmi`. The recorded classifier flags
are `-a greedy -m 11 -s 65 -e 3 -E 0.01 -x -z 12 -v`, with paired inputs
`-i R1 -j R2`, `-t nodes.dmp` and `-f INDEX`. The executable path was
`/data/env/kaiju/bin/kaiju`; the table helper was `/data/bin/kaiju2table`.
The latter produced phylum, genus and species tables with `-m 0`, using the
historical `nodes.dmp` and `names.dmp` in the pilot directory.

The classifier checks expected pair counts against fastp, validates every output
as C/U records and compares totals with the input count. The full batch reuses
the CC3_2 pilot and processes the other 50 samples sequentially with 12 threads.
The pilot is not counted as an additional sample. Kaiju 1.10.1 was recorded for
the pilot; the exact historical RefSeq protein release and the table-helper
binary version have not been established. They must not be inferred from the
current software or a newly downloaded database.

The archived classifier writes into the directory containing its own script
and has server-specific paths. It is provenance, not the entry point for this
reanalysis. Running classification again would require the original FASTQs,
index, taxonomy and executables. The v1 launcher never invokes it or claims a
fresh raw-read classification. See the [official Kaiju repository](https://github.com/bioinformatics-centre/kaiju)
and [Menzel et al. (2016)](https://doi.org/10.1038/ncomms11257) for the classifier.

## Canonical matrix and exclusions

`13_depurar_matriz_Kaiju.py` reconstructs the matrix from 51 complete native
species reports and verifies every retained taxid against historical NCBI nodes
and lineages. The first column is `taxon_id`; the remaining 51 columns are integer
read-pair counts. Names and taxonomy are separate. Taxids, rather than names,
identify rows; formal and provisional names are both retained. These are
database-resolved assignments, not de novo OTUs/ASVs or independently verified
biological species.

| Component | Read pairs | Treatment |
|---|---:|---|
| Species matrix: 21,454 bacterial + 766 archaeal taxids | 819,442,897 | Retained |
| U / unclassified | 5,362,164,353 | Excluded from ecological rows |
| Classified, unresolved at nonviral species rank | 232,556,005 | Excluded from species rows |
| Collapsed Viruses category, taxid 10239 | 439,042 | Excluded; cannot be decomposed into viral species |
| All input pairs | 6,414,602,297 | Denominator for classification percentages |

The four mutually exclusive components balance to the input in every sample.
The 22,220 × 51 matrix SHA-256 is
`e1f04537c14ca34ba6aa0f21d18c98664b6172556d58a63b497781674abef409`.
The primary matrix has no additional abundance, prevalence or name filter.
All-zero rows would be removed, but none were found. Duplicate taxids, missing
samples, noninteger/negative counts and inconsistent balances stop reconstruction.
Taxids absent from a complete, unthresholded report receive zero; missing samples
are not imputed. The duplicated pilot report was checked against the batch report;
the canonical input bundle contains one batch report per sample.

Across samples, classification at any rank was **12.39–21.00%**, with an
unweighted sample mean of **16.46%**. Species assignments retained in the
bacterial/archaeal matrix represented **9.63–16.32%**, mean **12.81%**.
Both percentages use all quality-filtered pairs submitted to Kaiju as denominator.
The minima are CC1_2 and the maxima TX6_3. `14_classification_ranges.py`
recomputes these quantities from integer counts; it does not average rounded
report percentages. Within-matrix relative abundances instead use each retained
column sum. The inherited metadata field `total_reads_rank` belongs to Kraken
and is never used as the Kaiju library size.

## Design and statistical methods

The design contains 17 complete profiles at 5, 20 and 40 cm: six profiles in
Carmen, six in Cozumel and five in Tuxpan. Stage profile counts are 3, 3, 5, 3 and
3 for Degraded, Early, Intermediate, Advanced and Conserved. Metadata supply
`sample_id`, `locality`, `restoration4`, `depth_cm`, `lat_block` and `ECI_PC1`.
Profiles are identified by `locality::lat_block`. Depth is read from metadata:
sample suffixes do not have the same depth order across localities. ECI_PC1
retains the canonical 003b values and is not refitted using Kaiju.

| Objective | Calculation and inference |
|---|---|
| Diversity | Observed richness, exponential Shannon and inverse Simpson from retained counts per sample; mean of three depths per profile. Stage + locality model, Freedman–Lane residual permutations within locality, 999 permutations, seed 143. BH correction across the three metrics. Adjusted means weight localities equally; intervals are model-based 95% t intervals. No rarefaction. |
| Composition | CLR of `ln(count + 1)`, centred within each sample; Euclidean/Aitchison distance. Marginal `adonis2` stage test adjusted for locality and categorical depth. Whole profiles permuted within locality, depth order preserved; seed 123, 999 requested and 998 distinct permutations. Nuisance-term P values are not interpreted under this scheme. |
| Dispersion and PCoA | Spatial medians with small-sample bias adjustment; same whole-profile permutations. PCoA uses the original Lingoes convention. Stage ellipses are 68% descriptive normal ellipses, not confidence intervals for stage means. |
| Exploratory candidates | Prevalence ≥5 samples, ≥20 total pairs, SD CLR ≥0.05, moment-based bimodality coefficient >0.555 and Hartigan dip BH q ≤0.05. CLR is recalculated after the abundance/prevalence screen and before the SD screen. Stage labels do not enter selection. These filters apply only to this exploratory screen. |
| Variance partition | At each depth, multivariate CLR variation partitioned among stage, ECI_PC1 and locality with `vegan::varpart`, using 17 samples. Raw unique adjusted fractions may be negative. Only display values are truncated at zero and the three unique fractions rescaled to 100%; shared and unexplained components are excluded from that display. |

All eligible taxa and thresholds are retained when no candidates are selected.
The script records the candidate subcomposition as not estimable and continues
the complete-community analyses. It never changes thresholds to obtain candidates.

Sensitivity analyses add log10 retained library size to the diversity models,
change the compositional pseudocount to 0.5 or 2, apply prevalence ≥5/total ≥20
to composition, and omit one complete profile at a time. They do not replace the
primary analysis. A single post-analysis precision check uses 9,999 distinct
whole-profile permutations, seed 123, and is explicitly labelled separately.

## Numerical reference and interpretation

| Result | Kaiju v1 |
|---|---|
| Primary diversity BH q: richness / exponential Shannon / inverse Simpson | 0.452 / 0.452 / 0.279 |
| Adjusted stage composition | R² = 0.1149908464; pseudo-F = 2.216783954; P = 0.0540540541 |
| Stage dispersion | P = 0.7297297297 |
| Eligible taxa / candidate bimodal taxa | 22,090 / 0 |
| Separately labelled permutation-precision P | 0.0586 |

| Depth | Stage unique adjusted % | Environment unique adjusted % | Locality unique adjusted % |
|---|---:|---:|---:|
| 5 cm | 10.6410 | −0.5743 | 8.1347 |
| 20 cm | 4.4068 | 0.8925 | 29.8570 |
| 40 cm | 2.7261 | 3.9029 | 40.5500 |

This table refers to total community variation, not the relative shares plotted
in panel D. The locality fraction increases with depth. The global stage test
does not provide support at the 0.05 threshold; it does not establish ecological
equivalence or absence of a restoration association. Leave-one-profile-out
P values span 0.001–0.166, so stage inference is sensitive to profile inclusion;
no profile is removed on that basis. Zero selected candidates does not prove
unimodality of every taxon. These analyses address associations, not causal
effects or community-assembly mechanisms.

Kraken included viral assignments, whereas these Kaiju tables collapse viruses
into one category that is excluded. Classifier, database, retained taxonomic
scope and assigned depth also differ. Consequently, differences between the two
analyses cannot be attributed solely to the classification algorithm.

## Reproduction and validation

See the [version README](../workflow/03_taxonomic_structure/kaiju/v1/README.md)
for exact commands and external-input layout. The launcher validates 20 analysis
input hashes, optionally another 56 reconstruction inputs, and creates a fresh
output directory. It snapshots its code and records logs, statuses and checks.
It then runs the original Kraken benchmark before fitting Kaiju, independently
validates the numerical results and renders Figure 1 B–D in PNG/PDF/SVG.

The benchmark reproduces the original 1,031 candidate IDs, Hill tests and BH
values, full/candidate composition and spatial-median dispersion tests. Seven
benchmark comparisons passed. The independent Python implementation verifies
28 quantities/check groups, including Hill values, permutation P values,
variance fractions, PCoA geometry and all 22,090 dip/bimodality results.
`reference_checks.json` is a compact validation fixture; its values never enter
model fitting. Full tables, fitted models, permutation matrices, metadata,
databases, reads and figures remain external to this code publication.

The computational source files are copied unchanged from the completed 13/14
packages; their hashes and source paths are in `provenance/source_code.json`.
New files provide orchestration, input checks, the classification-range summary
and reference checks. The narrative-generation helper from the original delivery
is not a model dependency; manuscript editing is maintained separately in the
[Kaiju Methods and Results document](https://docs.google.com/document/d/1nWVin9A9jxw1PLKotcAT4cCFsbWKnu2nN2qqlSeflm4).

## Additional inference for panel D

The [panel D extension](../workflow/03_taxonomic_structure/kaiju/v1/panel_d/README.md)
tests each unique fraction by partial RDA conditional on the other two
components. At each depth, 9,999 reduced-model residual permutations are
restricted within locality for stage/ECI and within stage for locality. BH
correction covers all nine tests. Locality is supported at 20 cm (q = 0.00675)
and 40 cm (q = 0.00360); all other component-by-depth q values are at least
0.17406. These are additional exploratory conditional tests, not tests of
differences between depths or of the rescaled display shares. The corrected
figure is embedded in the Kaiju Methods and Results document; the original
Kraken implementation and existing Kaiju fractions remain unchanged.
