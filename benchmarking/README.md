# CaliciTyper benchmarking

The measurements behind the CaliciTyper manuscript: what was tested, what it
found, and which file every reported number came out of.

This repository holds **benchmarking and figure-generation scripts only**. The
tool itself is a dependency, installed separately from
[CaliciTyper](https://github.com/ahfitzpa/CaliciTyper)
([doi:10.5281/zenodo.25007211](https://doi.org/10.5281/zenodo.25007211);
concept [doi:10.5281/zenodo.25007210](https://doi.org/10.5281/zenodo.25007210));
the scored benchmark tables are deposited on Zenodo
([doi:10.5281/zenodo.25292515](https://doi.org/10.5281/zenodo.25292515);
concept [doi:10.5281/zenodo.25292514](https://doi.org/10.5281/zenodo.25292514)).

```
benchmarking/
  scripts/        analysis and figure-generation scripts; paths.py resolves the three roots below
  slurm/          templated SLURM batch scripts for reproducing the benchmarks
  gii4_epitopes/  GII.4 VP1 antigenic-site curation and validation
  insilico_pcr/   45-assay in silico PCR primer panel and evaluation
  README.md       this file
../data/          benchmark inputs      (gitignored; amplicon panel at doi:10.5281/zenodo.7271067)
../outputs/       scored benchmark output (gitignored -> doi:10.5281/zenodo.25292515)
```

Three roots, each overridable, so nothing has to be edited to run elsewhere:

| variable | default | what it is |
|---|---|---|
| `CALICITYPER_REPO` | `../CaliciTyper` | the tool checkout, for `validation/` and the reference alignments |
| `CALICITYPER_BENCH_DATA` | `../data` | downloaded panels and build products |
| `CALICITYPER_BENCH_OUT` | `../outputs` | the scored tables |

The outputs are deposited as `benchmarking-datasets-0.8.1.tar.gz`
([doi:10.5281/zenodo.25292515](https://doi.org/10.5281/zenodo.25292515);
concept [doi:10.5281/zenodo.25292514](https://doi.org/10.5281/zenodo.25292514)),
built by `scripts/build_benchmark_archive.py` and kept **separate to the
reference-data archive** (`calicityper-reference-0.8.1.tar.gz`,
[doi:10.5281/zenodo.24354774](https://doi.org/10.5281/zenodo.24354774);
concept [doi:10.5281/zenodo.24161235](https://doi.org/10.5281/zenodo.24161235)):
the reference set decides what a call is and is verified on install, whereas
these record how well those calls did. The two version independently, and a
benchmark rerun should not oblige a new reference set.

`validation/results_rivm.csv`, the Norovirus Typing Tool's own export, is in
neither archive: this project does not redistribute it (see the tool's
`validation/README.md`). The comparison tables derived from it are ours and
are included. The archive builder excludes it by name and re-opens the
finished tarball to confirm it is absent.

Updated 2026-11-17, against calicityper 0.8.0.
Four independent evaluations, because no single one is sufficient. Agreement
with another tool measures agreement, not correctness. Leave-one-out measures
the algorithm but only over types it already knows. The published distance
ranges test the reference sets rather than the code. Only the amplicon
benchmark has a ground truth known by construction.
All runs are SLURM batch jobs; scripts are in `scripts/` and `slurm/`, and job
logs write to `logs/`.

## 1. Against the RIVM Norovirus Typing Tool

Panel: 5,986 Caliciviridae sequences retrieved from GenBank by **versioned**
accession in February 2024 and submitted to the Norovirus Typing Tool. 4,295
norovirus, 515 sapovirus, 1,176 other or unassigned.

| Level | Agreement | n typed by both |
|---|---|---|
| Genogroup, whole panel | 98.1% | 5,887 |
| Genogroup, norovirus only | 98.4% | — |
| ORF2 capsid genotype | 99.6% | 4,042 |
| ORF1 P-type | 99.8% | 3,787 |
| GII.4 variant | 96.2% | — |

Most residual difference is disagreement about which sequences each tool
*declines*, not conflicting assignments. GVI, GVIII, GIX and GX are absent
from the comparator's reference set, so those sequences count as
disagreements however we type them.

This is agreement, not accuracy. Where the classification has moved on, the
comparator is scored as right and we are scored as wrong: 62 sapovirus
sequences reassigned under Zhao et al. 2024 pull whole-panel genogroup
agreement down from 98.06% to 97.59%, while norovirus agreement rises.

Script: `scripts/validate_vs_rivm.py`. Any new comparison code must reuse its
`genotype()` and `norm()` helpers, which strip the legacy alias RIVM carries
in parentheses (`GII.P31 (GII.Pe)`) and our GII.4 variant suffix
(`GII.4_Sydney`). Comparing raw strings invents disagreements that are purely
nomenclature.

## 2. Leave-one-out recovery

Each reference strain is removed from both the alignment and the tree, then
re-typed against what remains, and scored against its published type. This
isolates the typing algorithm from the composition of the reference set.

**Norovirus:** 267 of 270 region/strain combinations recovered (98.9%), with
**no incorrect assignment**. Complete for ORF1 GI (36/36), ORF2 GI (34/34) and
ORF2 GII (91/91); 97.2% for ORF1 GII (106/109). All three failures were
declines, all GII.P4 (X76716.1, AF145896.1, GQ845368.2), and all three had
bootstrap support of 45-59%, below the 70% acceptance threshold. Median
support across successful recoveries was 100%.

**Sapovirus, complete length:** RdRp 68 of 72 (94.4%), VP1 106 of 125 (84.8%),
no discordant call in either region.

What it cannot measure: recovery of a *known* type is not detection of a novel
one. A removed genotype evolved inside the surviving radiation and sits on a
shorter branch than genuinely novel lineage would, so these are lower bounds.
The singleton and temporal hold-out tests below address that.

## 3. Against the published distance ranges

Recomputes every pairwise within-genotype distance from the aligned reference
sets and compares with the ranges published by Zhao et al. 2024.

| | Within published range | Separated from every other type in its genogroup |
|---|---|---|
| VP1 | 31 of 32 | **22 of 22** |
| RdRp | 19 of 20 | **1 of 20** |

The VP1 exception is GXVI (0.330 against a published 0.273), represented by
only two strains. The RdRp exception is GI.P1 at 0.144 against 0-0.085, which
is AJ606693 sitting atypically within its own type.

The 1-of-20 RdRp separation figure is the headline limitation; see
`$TOOL/docs/SAPOVIRUS_STATUS.md` for why it does not mean the 0.266 cut-off is
wrong, and what it does mean in practice.

### Singleton test

A genotype with one reference cannot be recovered once that reference is
removed, so `untypeable` is the only correct answer. This measures how often a
genuinely novel type would be handed an existing label.

- VP1: **6 of 6** correctly untypeable.
- RdRp: **0 of 5**. All five singleton P-types were given another known
  P-type's label.

## 4. Surveillance-length amplicons

The only benchmark with ground truth known by construction: the simulated
capsid amplicon datasets of Fitzpatrick et al. (doi:10.5281/zenodo.7271067,
CC BY 4.0). Ten simulations, 1,069 amplicons of 330-344 nt from the GI
(GISKF/GISKR) and GII (G2SKF/G2SKR) primer pairs, 1,057 carrying an expected
genotype. Norovirus capsid only.

| | Result |
|---|---|
| Genogroup | 1,057 of 1,067 (99.1%) |
| Genotype, all amplicons | 1,042 of 1,057 (98.6%) |
| Genotype, among typed | 98.8% |
| **Precision among accepted calls** | **917 of 918 (99.9%)** |
| Correct calls withheld | 125 |

Ten of the 13 errors are GI.8 amplicons typed as GI.3, from ten distinct
source accessions, with one reciprocal GI.3 typed as GI.8. Across the 314
aligned sites these amplicons provide, GI.3 and GI.8 are not reliably
separable. That is a limit of the amplicon, not of the implementation: no
method can separate types that differ at too few sites within the amplified
region.

Twelve of the 13 errors had support of 0-66% and were declined. The one that
got through had 71% support, one point over the threshold.

### Why the threshold stays at 70%

Calibration across three datasets put every error at support <= 71, making 75
the lowest threshold with no errors anywhere. The entire margin is that single
observation at 71%, and raising the threshold would withhold correct calls to
catch it. Decision taken 2026-11-17: keep 70, and report support beside every
call so a borderline result is visible. Revisit with more than one observation
in the gap.

## 5. Truncation behaviour (sapovirus)

Each of 208 references cut to 150-1,200 nt at its 5' end, centre and 3' end,
then typed leave-one-out: 5,824 assignments.

- VP1: 82.9-87.2% correct across the whole range, against 84.8% at complete
  length. No fragment at any length produced a discordant genotype, so
  precision is 1.000 at every coverage floor from 0.0 to 0.95 while recall
  falls from 1.000 to 0.030.
- RdRp: 91.2-93.1%, against 93.1% at complete length.

This is why no minimum coverage is applied to sapovirus calls. Coverage is
recorded for every call; a floor would only withhold correct ones.

## 6. Recombination

Nine synthetic datasets with planted breakpoints, three on a sapovirus genome
model: all nine returned the expected status. A tenth reported the same
planted event as an RdRp-VP1 junction under the sapovirus model and an
ORF1-ORF2 junction under the norovirus model, which is the point of having
genus-specific models.

Worked examples, with output, in `$TOOL/examples/recombination/`.

**Determinism is verified, not assumed:** two runs of the same sapovirus
dataset with the same seed return identical status, score and event counts.

Against the 13 strains of Zhao et al. Table 3, scored on that paper's own
expectation, counting only `likely` and `strong` as detections so that
`possible` is a non-detection. All twelve the paper reports as recombinant
are `strong`; the one it reports as *not* recombinant, the sea lion strain
JN420370, is `possible`. Precision and recall at `strong` are both 1.000.

The separating criterion is the three-scanner floor, not the phylogenetic
signal: JN420370 has two supporting scanners and flanking support of 0.83,
higher than three of the true recombinants, which is why
`strong_require_phylo` was dropped.

One negative control cannot measure a false-positive rate. Treat precision
here as a tripwire rather than an estimate, and do not tune the rules on
thirteen strains: `scripts/sweep_recomb_rules.py` exists to show what a rule
change would do, not to pick one.

A tool failure is never reported as a negative. If no scanner ran, the status
is `not_assessed`, not `none`; a query that raised is `failed`. Both sit in
`UNASSESSED` alongside `insufficient_sequence`, and the reason is recorded in
`provenance.tools_skipped`.

## Manuscript claim to output file

| Claim in the manuscript | Script | Output |
|---|---|---|
| 98.1% genogroup / 99.6% ORF2 / 99.8% ORF1 agreement with the Norovirus Typing Tool | `scripts/validate_vs_rivm.py` via `slurm/rivm_benchmark_070.sh` | `outputs/norovirus_0.7.0/rivm_comparison_all_0.7.0.csv` (+ the four `*_discordant.csv`) |
| Rebuilt-environment comparison, 68 genogroup changes | `slurm/rivm_benchmark_dev.sh` | `outputs/rivm_comparison_all_dev.csv` (+ `*_discordant.csv`) |
| Norovirus leave-one-out, 267/270 (98.9%) | `scripts/truncation_loo.py` via `slurm/truncation_loo.sh` | `outputs/norovirus_0.7.0/loo_0.7.0.csv` — the 270 rows with `truncated=0`; `sum(call==truth)` is 267. Run record: `outputs/loo_default.log` |
| Per-type concordance (Fig. 3) | `scripts/validate_vs_rivm.py` | the `*_discordant.csv` sets above and `outputs/benchmark_sapovirus/rivm_comparison.csv` |
| Pairwise distance distributions (Fig. 4) | `make_figures.py`, computed from the reference alignments in `calicityper/data/` | figure only; no intermediate table |
| Published sapovirus ranges: VP1 31/32, RdRp 19/20 | `scripts/benchmark_sapovirus.py` via `slurm/rebuild_sapovirus.sh` | `outputs/benchmark_sapovirus/distance_ranges.csv` |
| Sapovirus vs the Norovirus Typing Tool, 265/286 and 198/207 | `scripts/benchmark_sapovirus.py` | `outputs/benchmark_sapovirus/rivm_comparison.csv`, `rivm_sapovirus_typed.tsv` |
| Truncation: VP1 82.9–87.2%, RdRp 91.2–93.1%; precision 1.000 at every floor | `scripts/truncation_loo_sapovirus.py` via `slurm/truncation_loo_sapovirus.sh` | `outputs/truncation_loo_sapovirus.csv`, `truncation_loo_sapovirus.floors.csv` |
| Amplicon benchmark: 98.6% accuracy, 917/918 accepted correct | `scripts/benchmark_zenodo_amplicons.py` via `slurm/benchmark_zenodo.sh` | `outputs/benchmark_zenodo/zenodo_comparison.csv`, `zenodo_per_genotype.csv`, `zenodo_typed.tsv` |
| Recombination, Zhao Table 3: 8 strong / 2 likely / 2 possible, control possible | `scripts/validate_recombination_table3.py` via `slurm/recomb_table3.sh` | `outputs/recomb_table3/table3_summary.csv`, plus per-strain `result.json`, `panel_hits.tsv` and `recomb/recombination.{tsv,json}` |
| Acceptance threshold kept at 70% | `scripts/calibrate_thresholds.py` via `slurm/calibrate.sh` | `outputs/calibration/calibration_sweep.csv` |
| GI.P5 is two P-types; GI.P6 restored | `$TOOL/scripts/analyse_gi5_ptype.py` via `slurm/analyse_gi5.sh` | `outputs/gi5_ptype/gi5_clusters.json`, `gi5_sequences.csv` |
| Cross-check against both published Zhao tables | `$TOOL/scripts/check_against_zhao_tables.py` via `slurm/check_zhao_tables.sh` | printed report; see `$TOOL/docs/SAPOVIRUS_STATUS.md` for the adjudicated deviations |
| Temporal hold-out of the novelty screen | `scripts/temporal_holdout_novelty.py` via `slurm/temporal_holdout.sh` | `outputs/temporal_holdout*/temporal_holdout.csv` (four cut-offs) |
| Leave-one-genotype-out novelty screen: ORF2 sensitivity 0.950, ORF1 0.639 | `scripts/logo_novelty.py` via `slurm/logo_novelty.sh` | `outputs/logo_novelty.csv` (17,238 rows); run record `outputs/logo_novelty.log` |
| Our parse of Zhao Supplemental Table 1 against an independent one | `$TOOL/scripts/third_party/convert_sapovirus_table.py` | `$TOOL/validation/zhao_supplement_independent_parse.csv`; asserted by `$TOOL/tests/test_zhao_independent_parse.py` |
| Synthetic recombination datasets, 9/9 expected status | `$TOOL/tests/test_recomb.py` (`needs_openrdp`, `slow`) | test assertions; worked examples in `$TOOL/examples/recombination/` |

## Reproducing

Order matters: the reference sets must exist before anything is typed. From
this directory, with the tool installed and `CALICITYPER_REPO` pointing at its
checkout:

```bash
calicityper setup                              # reference data
sbatch slurm/fetch_zenodo_benchmark.sh         # amplicon benchmark data
sbatch slurm/rebuild_sapovirus.sh "reason"     # tables, refsets, benchmarks
sbatch slurm/benchmark_zenodo.sh
sbatch slurm/recomb_table3.sh                  # needs OpenRDP
```

`rebuild_sapovirus.sh` spans both repositories, which is the one place the
split is visible: it runs the reference-set builders from `$TOOL/scripts/`
and the measurement scripts from `scripts/` here. Every batch script names
`TOOL`, `BENCH` and `OUT` at the top; set those three and the rest follows.

`scripts/make_figures.py` reads its sapovirus, amplicon and
truncation tables from `../outputs/`, so those figures regenerate from the
deposit as it stands. Two sources are still site-specific: `BENCH070` (the
0.7.0 norovirus benchmark) and `DEV` (the rebuilt-environment comparison),
both under `../data/`.

## Known reproducibility caveats

Stated plainly, because they affect whether these numbers can be reproduced
exactly rather than approximately.

- **OpenRDP is not on PyPI.** `pip install openrdp` fails outright. It is
  installed from `github.com/PoonLab/OpenRDP`, and the environment used for the
  results here was built from a local checkout that no longer exists, so
  byte-identical reproduction cannot be guaranteed. Its recorded metadata
  (`numpy<2.0.0,>=1.17.4`) matches commit `b42d9e5` on master, not the `v0.1.0`
  tag, which does not cap numpy and therefore resolves numpy 2.x and breaks
  OpenRDP's isolation. `$TOOL/containers/calicityper-tools.def` pins `b42d9e5` and
  asserts at build time that numpy resolves below 2. Anyone reproducing the
  recombination analysis should expect the same statuses but should verify
  rather than assume.
- **OpenRDP must be present or the recombination tests are skipped.** Without
  it, 13 tests are deselected and a result is reported as `not_assessed`, which
  is not the same as "no recombination found". See `$TOOL/docs/INSTALL_TOOLS.md`.
- **The reference set version is part of the result.** Every output carries a
  `*.provenance.json` recording the tool version, parameters and the reference
  manifest hash. A different reference set changes calls, which is why
  `calicityper setup` refuses to install one that does not match its manifest.
- **The 0.7.0 norovirus figures were produced before the sapovirus corrections.**
  They are deposited under `outputs/norovirus_0.7.0/` and are
  unaffected by those corrections, which touch only sapovirus tables. The
  manuscript says where each number comes from.
