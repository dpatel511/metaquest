# Research screening and comparative analysis

These features are included in the research beta (`2.0.0b3`; introduced in
`2.0.0b1`). Follow the [installation guide](installation.md) for the Python package
and separate native-tool environments. The older PyPI alpha does not contain them.

## Run the complete workflow with screening

Use the same database root for installation, checking and analysis:

```bash
metaquest databases --db-dir databases --database taxonomy
metaquest databases --db-dir databases --database functional
metaquest databases --db-dir databases --database amr
metaquest check --db-dir databases --screen-pathogens
metaquest run --db-dir databases \
  --paired sample_R1.fastq.gz sample_R2.fastq.gz \
  --screen-pathogens --output results/sample
```

Install `environment/screening.yml` separately and append its bin directory to
PATH as shown in [installation](installation.md). Its modern curl/zlib stack
cannot share the older DIAMOND stack required by eggNOG-mapper. Keep MetaQuest's
core Python environment active while running the commands above.
Screening is optional by default. It needs species-level classification (`S`)
and gene prediction, so it cannot be combined with `--taxonomy-only`.
It can run with `--skip-functional` or `--skip-abundance`; unavailable abundance
is left blank rather than reported as zero.

For an existing AMRFinderPlus database or a custom taxon target table:

```yaml
screening:
  enabled: true
  database_dir: /data/amrfinder/2026-08-07.1
  taxa_catalog: /data/study/species_targets.tsv
  threads: 4
```

Custom catalogs require unique numeric `taxid`, `name`, `source` and `note`
columns in a tab-separated file. Bracken IDs are matched exactly at species
rank; genus/name similarity does not create a hit. The bundled table is a
16-species human-associated bacterial research subset informed by the
[WHO bacterial priority pathogen list](https://www.who.int/publications/i/item/9789240093461).
It is neither a complete pathogen catalog nor a classifier for resistant strains.
WHO's resistance-specific priority categories are not assigned to species hits.

`screening/taxon_candidates.tsv` reports estimated species counts and fractions
of all cleaned input reads/fragments. `screening/protein_evidence.tsv` preserves
native AMRFinderPlus types, methods, reference identity/coverage and gene IDs.
Gene coordinates are **1-based inclusive**, matching the Pyrodigal GFF3. Native
HMM values such as `NA` remain `NA`; they are not fabricated percent identities.
Gene abundance joins require complete, unique ID agreement.

AMRFinderPlus uses protein-only `--plus` mode and its curated thresholds. This
covers AMR plus selected virulence/stress families with organism-dependent
coverage. It does not assess nucleotide mutations, expression, phenotype, all
pathogens, or all virulence mechanisms. In a mixed metagenome a protein hit is
linked to its contig, not attributed to a species by co-occurrence. No hit does
not establish absence. See the upstream [output interpretation](https://github.com/ncbi/amr/wiki/Interpreting-results).

## Inspect the evidence

- `report.html`: consolidated report with links to every stage.
- `reports/00_validation.html` through `reports/07_screening.html`: stage reports
  with JSON and TSV counterparts, explicit status, metrics and relevant figures.
- `plots/`: PNG/SVG figures (or configured formats); `plots/plot_data/`: plotted data.
- `analysis_metadata.json`: inputs/checksums, settings, tool/database versions and timings.
- `screening/summary.json`, `amrfinder.tsv`, `amrfinder.log`: screening provenance
  and native results. The species and protein evidence tables are independent.

Skipped, not run, and zero detected hits are distinct states. If input validation
was bypassed, its report says so. Sequence evidence is for research interpretation,
not a clinical diagnosis or a calculated pathogen-risk score.

## Descriptive sample comparison

Create `samples.tsv`; paths are relative to the sheet. Each directory must be a
completed MetaQuest run with compatible recorded database/tool/settings provenance.

```text
sample_id	result_dir	group	subject_id
C01	results/C01	control	person01
C02	results/C02	control	person02
C03	results/C03	control	person03
T01	results/T01	case	person04
T02	results/T02	case	person05
T03	results/T03	case	person06
```

Use real tabs in a TSV or a comma-separated CSV. `group` and `subject_id` are
optional for descriptive comparisons. Leading zeros in sample IDs are preserved.

```bash
metaquest compare --sample-sheet samples.tsv --feature taxonomy \
  --group-column group --output comparisons/taxonomy
metaquest compare --sample-sheet samples.tsv --feature KO \
  --group-column group --output comparisons/KO
```

Features are aligned by taxonomy ID or functional term ID using full source
profiles, never a report's top-N display. Functional inputs are summed gene TPM
from the BBMap abundance stage. Namespace choices are `COG`, `KO`, `EC`, `GO`.
Raw values, relative profiles, feature labels, sample QC, Bray–Curtis distances,
offline HTML and source-data plots are exported. Relative profiles sum to one
within reported features; unclassified/unassembled material is excluded.
They are compositional, not absolute organism loads or gene copy numbers.

## Cohort QC with technical controls

For taxonomy comparisons, add a `sample_role` column and specify `sample`,
`negative_control`, or `positive_control` on every row. Use `sample` for both
case and biological control subjects. Leave group labels blank for technical
controls. At least two study samples are required. Without `sample_role`, the
command uses the original comparison behavior. Functional comparisons with
technical controls are unsupported.

```csv
sample_id,result_dir,group,sample_role,batch,control_type
S01,results/S01,case,sample,kit01,
S02,results/S02,control,sample,kit01,
E01,results/E01,,negative_control,kit01,extraction_blank
L01,results/L01,,negative_control,kit01,library_blank
M01,results/M01,,positive_control,kit01,mock
```

If supplied, `batch` must be populated on every row. Choose the batch identifier
that corresponds to the controls, such as the extraction kit lot or processing
plate. Without `batch`, all profiles share one unstratified summary. If supplied,
`control_type` must be populated for every negative control. Different negative
control types are summarized separately within each batch. These columns describe
sample processing and do not adjust the statistical model.

`sample_qc.tsv` shows every row, the recorded classifier input, the reported
profile total, and inclusion in study matrices, plots, distances and formal tests.
`control_taxa.tsv` lists stable taxon IDs with a positive Bracken estimate in at
least one negative control in the relevant batch and control type. It shows
detection counts and numbers profiled, maximum estimated counts, and maximum
fractions of all classification input for negative controls and corresponding
study samples. Each maximum is computed separately. Positive controls appear in
sample QC. Positive-control taxa are not compared with expected mock composition.

A completed control with a valid Bracken table, positive classification input,
and zero assigned taxa counts in the profiled denominator. The report distinguishes
that case from a batch with no negative controls. Missing tables, incomplete runs,
incompatible provenance, or duplicate raw inputs are rejected. If upstream
preprocessing or Bracken failed, the run is unavailable for this comparison.
A blank with no reported taxa does not establish an absence of contamination.

Detection refers to the configured Bracken rank and threshold. All-input
fractions use each profile's own Kraken input denominator, including the
unclassified fraction and after host filtering if enabled. They do not estimate
absolute load. A taxon reported in a blank can also be present in study samples
for biological, technical, or classification reasons. The QC report applies no
contamination score, taxa removal, or multiple-testing correction. Formal study
tests use the CLR transformation, prevalence filter, and BY/BH correction
described below.

Batch and control metadata follow concerns documented by [Salter et al.](https://doi.org/10.1186/s12915-014-0087-z),
[STORMS](https://doi.org/10.1038/s41591-021-01552-x), and [Fierer et al.](https://doi.org/10.1038/s41564-025-02035-2).
[decontam](https://doi.org/10.1186/s40168-018-0605-2) fits frequency and prevalence
models with assumptions beyond this evidence report. Its maintainers describe
[single-control limitations](https://github.com/benjjneb/decontam/issues/52)
and [sparse processing batches](https://github.com/benjjneb/decontam/issues/27).
[nf-core/ampliseq](https://github.com/nf-core/ampliseq/blob/master/docs/usage.md)
separates results reporting from decisions to filter. Its amplicon workflow
and the [MicrobIEM amplicon benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC10666409/)
do not supply thresholds for Bracken profiles. [nf-core/taxprofiler](https://nf-co.re/taxprofiler/2.0.1/docs/usage/faq-troubleshooting/)
documents Bracken failures on fully unclassified input. Joining by taxon ID avoids
the [identical-name merge problem](https://github.com/jenniferlu717/Bracken/issues/304).

## Exploratory tests for two independent groups

```bash
metaquest compare --sample-sheet samples.tsv --feature taxonomy \
  --group-column group --test clr-mannwhitney \
  --reference-group control --pseudocount 0.000001 \
  --fdr-method by --alpha 0.05 --min-prevalence 0.1 \
  --output comparisons/taxonomy-groups
```

The pseudocount is an explicit user choice on the relative-proportion scale,
not a default biological detection limit. The method filters by overall
prevalence without using group labels, retains at least two features, adds the
pseudocount, then computes the centered log-ratio (natural log minus the mean
log across retained features for each sample). Each feature receives a
two-sided Mann–Whitney U test on these CLR values. Its null concerns equal
distributions; a median difference alone does not define that null.
If every pooled CLR value for a feature is identical, all ranks are tied: the
report records centered U, zero rank-biserial effect and p=1. Other undefined
p-values are rejected rather than silently replaced or passed to FDR correction.

`group_tests.tsv` records U, raw p, FDR-adjusted q, median CLR difference
(comparison minus reference), rank-biserial effect, prevalence and sample counts.
The default Benjamini–Yekutieli (`by`) correction allows arbitrary dependence
among tests; `bh` assumes independence or appropriate positive dependence.
The correction includes every tested feature, not just displayed features.
The report records the retained feature count, settings and SciPy version.

The supported design requires exactly two independent groups with at least three
samples per group for untied data. Nonconstant tied CLR features require at least
10 samples in each group; smaller tied studies fail with a permutation-test
explanation. Constant pooled features retain p=1. Three is not a power recommendation;
small groups have very limited power after correction. Duplicate input hashes
and repeated nonempty `subject_id` values are rejected for formal tests. Subject
IDs are stripped of surrounding whitespace; even one shared raw-file hash across
samples prevents treating them as independent.
Users must still verify biological independence, batch balance, confounding and
replicate identity: different files do not prove different biological samples.
Paired, longitudinal, covariate-adjusted and multi-group designs are unsupported.

Treat these as exploratory log-ratio distribution tests. Check sensitivity to
pseudocount and prevalence, and inspect QC and effect sizes before interpreting
q values. Separate sample assemblies recover different gene catalogs, so apparent
functional changes can reflect assembly recovery. Full multi-term attribution
can count a gene in several terms. These tests do not establish absolute fold
changes, causality or clinical risk. See the primary
[Mann–Whitney documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html)
and [FDR correction documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html).


## Comparison audit and input compatibility

Beta 3 includes the [checkpoint 4 audit](comparison-validation.md), with frozen
synthetic studies and independent arithmetic checks. It does not establish
biological accuracy. Original `2.0.0b2` artifacts retain their behavior.

Beta 3 requires matching selected Bracken read-length models,
compatible preprocessing/tool provenance, integer taxonomic counts matching the
source summary, unique valid identifiers and consistent labels. Formal studies
require complete raw-file SHA-256 values. Legacy results missing this evidence
must be reprocessed; do not insert fabricated metadata. Comparison output must
be new or empty before the CLI starts (its diagnostic log is allowed). Text methods now state the actual contrast, CLR definition,
pseudocount, filtering and correction, and reject nonconstant tied CLR features when either group has fewer than 10
samples. A supplemental exact null calculation found miscalibration in beta 2
for small, unequal tied groups. No permutation-based
or batch-adjusted method is silently substituted.
