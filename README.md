# CaliciTyper benchmarking

Benchmarking scripts, SLURM batch scripts, curated evaluation inputs and figure-generation code for [CaliciTyper](https://github.com/ahfitzpa/CaliciTyper).

```
benchmarking/
  scripts/        core norovirus, sapovirus, novelty, recombination and figure scripts
  slurm/          SLURM batch scripts for reproducing the benchmarks
  gii4_epitopes/  GII.4 VP1 antigenic-site curation and validation
  insilico_pcr/   45-assay in silico PCR primer panel, evaluation and tests
  README.md       detailed benchmark descriptions and output mapping
data/             benchmark inputs       (not in git; amplicon panel at doi:10.5281/zenodo.7271067)
outputs/          scored benchmark output (not in git; archived as benchmarking-datasets-0.8.1.tar.gz at doi:10.5281/zenodo.25292515)
logs/             HPC job logs           (not in git)
```

## Associated Zenodo deposits

All archived datasets and software snapshots supporting the CaliciTyper v0.8.1 evaluation are deposited on Zenodo:

| Artefact | Archive / Scope | Version DOI | Concept DOI (all versions) |
|---|---|---|---|
| **Benchmarking dataset (v0.8.1)** | `benchmarking-datasets-0.8.1.tar.gz`: scored concordance, LOO, LOGO, truncation, amplicon, in silico PCR, recombination, prospective GenBank and GII.4 antigenic tables | [10.5281/zenodo.25292515](https://doi.org/10.5281/zenodo.25292515) | [10.5281/zenodo.25292514](https://doi.org/10.5281/zenodo.25292514) |
| **Reference dataset (v0.8.1)** | `calicityper-reference-0.8.1.tar.gz`: curated norovirus and sapovirus reference alignments, BLAST databases and SHA-256 manifest required to run CaliciTyper | [10.5281/zenodo.24354774](https://doi.org/10.5281/zenodo.24354774) | [10.5281/zenodo.24161235](https://doi.org/10.5281/zenodo.24161235) |
| **CaliciTyper software (v0.8.1)** | Command-line tool source archive ([ahfitzpa/CaliciTyper](https://github.com/ahfitzpa/CaliciTyper)) | [10.5281/zenodo.25007211](https://doi.org/10.5281/zenodo.25007211) | [10.5281/zenodo.25007210](https://doi.org/10.5281/zenodo.25007210) |
| **Simulated capsid amplicon panel** | Fitzpatrick *et al.* (2022) norovirus GI/GII Region C amplicon benchmark (fetched by `benchmarking/slurm/fetch_zenodo_benchmark.sh`) | [10.5281/zenodo.7271067](https://doi.org/10.5281/zenodo.7271067) | — |

Raw comparator exports from the RIVM Norovirus Typing Tool (`results_rivm.csv`) are not redistributed in the benchmarking deposit; they can be obtained from the upstream repository ([zhuzhanji/NorovirusGenotyping](https://github.com/zhuzhanji/NorovirusGenotyping), commit `b02c2b4`).

## Running the benchmarks

Install `calicityper` in your Python environment (`pip install git+https://github.com/ahfitzpa/CaliciTyper.git` or an editable install of the tool repository) and download the verified reference set (`calicityper setup`). Three environment variables control the directory roots (all have sensible defaults):

```bash
export CALICITYPER_REPO=/path/to/CaliciTyper       # for validation/ and reference alignments
export CALICITYPER_BENCH_DATA=/path/to/data
export CALICITYPER_BENCH_OUT=/path/to/outputs
```

See [`benchmarking/README.md`](benchmarking/README.md) for benchmark details, reproduction commands and the mapping from reported metrics to scripts and output files.
