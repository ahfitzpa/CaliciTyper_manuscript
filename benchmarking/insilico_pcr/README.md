# *In silico* PCR amplicon and RT-qPCR specificity benchmarking

Scripts and curated primer tables for the 45-assay *in silico* genotyping PCR sweep and ISO 15216-1 RT-qPCR GI/GII genogroup specificity evaluation.

## Contents

| File | Purpose |
| :--- | :--- |
| `primers_caliciviridae.tsv` | Curated 45-assay non-qPCR genotyping primer panel across norovirus and sapovirus typing regions. |
| `literature/` | Source primer compilation tables (`norovirus_primers.csv`, `norovirus_papers.csv.xlsx`). |
| `insilico_pcr_panel.py` | Vectorised NumPy sliding-window *in silico* PCR extractor supporting IUPAC ambiguity and deoxyinosine (`I`) codes, mismatch limits (`--max-mismatches`), 3′-end clamp (`--three-prime-clamp`), bundled-reference exclusion, and trimmed/full amplicon outputs. |
| `evaluate_amplicon_panel.py` | Runs `calicityper type` across extracted assay FASTAs across `--min-sites` thresholds and reports ORF1, ORF2, dual (`Genotype[P-type]`), and GII.4 variant accuracy, call rate, accepted precision, and 95% Wilson CIs. |
| `summarize_amplicon_sweep.py` | Aggregates multi-assay sweep results into compact summary tables. |
| `check_rtqpcr_specificity.py` | Evaluates ISO 15216-1 GI/GII RT-qPCR primer/probe specificity across the *Caliciviridae* panel. |
| `test_insilico_pcr.py` | Unit tests covering primer extraction, reference exclusion, amplicon scoring, and RT-qPCR specificity (`pytest test_insilico_pcr.py`). |

## Usage

### 1. Extract *in silico* PCR amplicons

```bash
python insilico_pcr_panel.py \
    --fasta /path/to/caliciviridae_5986.fasta \
    --primers primers_caliciviridae.tsv \
    --exclude-accessions /path/to/reference_accessions.tsv \
    --max-mismatches 3 \
    --three-prime-clamp 2 \
    --min-genome-len 2000 \
    --outdir results/insilico_pcr
```

### 2. Evaluate typing across `--min-sites` thresholds

```bash
# Generate full-length reference truth calls if not already present:
calicityper type /path/to/caliciviridae_5986.fasta \
    -o results/full_panel_truth.tsv \
    --threads 8

# Evaluate trimmed and full amplicons across site thresholds:
python evaluate_amplicon_panel.py \
    --amplicon-dir results/insilico_pcr \
    --truth-tsv results/full_panel_truth.tsv \
    --outdir results/amplicon_eval \
    --mode both \
    --min-sites-grid 170,200,250,300 \
    --threads 8
```

### 3. Run ISO 15216-1 RT-qPCR genogroup specificity check

```bash
python check_rtqpcr_specificity.py \
    --fasta /path/to/caliciviridae_5986.fasta \
    --typed-tsv results/full_panel_truth.tsv \
    --out-tsv results/rtqpcr_specificity.tsv
```
