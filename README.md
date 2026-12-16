# CaliciTyper benchmarking

Benchmarking scripts, SLURM batch scripts, curated evaluation inputs, and figure-generation code for [CaliciTyper](https://github.com/ahfitzpa/CaliciTyper).

```
benchmarking/
  scripts/        core norovirus, sapovirus, novelty, recombination, and figure scripts
  slurm/          SLURM batch scripts for reproducing the benchmarks
  gii4_epitopes/  GII.4 VP1 antigenic-site curation and validation
  insilico_pcr/   45-assay in silico PCR primer panel, evaluation, and tests
  README.md       detailed benchmark descriptions and output mapping
data/             benchmark inputs       (not in git; see Zenodo deposit)
outputs/          scored benchmark output (not in git; archived as benchmarking-datasets-<version>.tar.gz on Zenodo)
logs/             HPC job logs           (not in git)
```

## Running the benchmarks

Install `calicityper` in your Python environment (`pip install calicityper` or an editable install of the tool repository). Three environment variables control the directory roots (all have sensible defaults):

```bash
export CALICITYPER_REPO=/path/to/CaliciTyper       # for validation/ and reference alignments
export CALICITYPER_BENCH_DATA=/path/to/data
export CALICITYPER_BENCH_OUT=/path/to/outputs
```

See [`benchmarking/README.md`](benchmarking/README.md) for benchmark details, reproduction commands, and the mapping from reported metrics to scripts and output files.
