# Reanalysis and robustness checks (December 2026)

These scripts were written after the notebook run, in response to review of the
manuscript. They test whether the main dN/dS result depends on the estimator,
on recombination, on subspecies structure or on the choice of genes, and they
repeat the panel screen with reviewed UniProtKB/Swiss-Prot queries. Their output
is Supplementary Tables S29 to S36 and Figure 6 of the article.

The scripts do not need Prokka, Panaroo or any other command-line tool. Genes
are called again with Pyrodigal so that the whole reanalysis runs from the
assemblies in Python.

## Layout

```
reanalysis/
├── an/                        scripts
│   ├── ref/*.faa              reviewed Swiss-Prot query proteins (Table S31)
│   ├── orth_*.json            orthologue groups of the ten DNA-repair genes
│   └── bg/core_genes.json     the 427 single-copy core genes (Tables S33, S34)
├── study_query_proteins.faa   study-derived tblastn queries of the primary screen (Table S5)
├── results/                   Tables S28 to S36 as CSV
├── corrected_panel_tables/    panel tables with the glutathione correction (see below)
├── figures/                   Figure 6 (PDF and PNG)
└── software_versions.csv        Table S27, including the packages used here
```

The scripts write their tables to `reanalysis/extra/` and their intermediate
files to `reanalysis/an/`; the copies used for the article are in `results/`.

Before running, put the 93 assemblies in `reanalysis/g93/` as
`<accession>.fna`, with the focal strains as `Vahe.fna`, `IAHAHI.fna` and
`ZPZ.fna` (the files in `../genomes/`). The accession list is in
`../paper1_results/paper1_publication_final/input_manifest_all93.csv`.

## Order of the scripts

Run each script from the repository root, for example `python reanalysis/an/orth.py`.

| Step | Script | Output |
|---|---|---|
| 1 | `call.py g93 cds` (run inside `reanalysis/`) | Pyrodigal proteins and coding sequences |
| 2 | `orth.py` | orthologue groups of the ten DNA-repair genes |
| 3 | `dnds.py`, `summ.py` | pairwise NG86 sensitivity analyses (Table S29) |
| 4 | `m0_run.py`, `m2_run.py` (`codon.py` holds the model) | GY94 codon models (Table S30) |
| 5 | `sim_test.py`, `sim_test2.py` | recovery of known ω from simulated alignments (Table S30C) |
| 6 | `panel_uniprot.py` | panel screen with reviewed queries (Table S31) |
| 7 | `core.py`, `bg_dnds.py`, `bg_compare.py`, `bg_tables.py` | background core genes (Table S33) |
| 8 | `phi.py`, `phi_run.py bg`, `phi_sim.py` | PHI recombination test (Table S34) |
| 9 | `subsp.py` | ω within the subsp. *lactis* group (Table S35) |
| 10 | `decay.py`, `extra_tables.py` | truncation of conserved genes (Tables S35, S36) |
| 11 | `fig_robust.py figures` | Figure 6 |

Requirements: Python 3.9 or later, pyrodigal 3.7.1, pyhmmer 0.12.3,
pyfamsa 0.7.0, Biopython 1.85, NumPy 2.0.2, SciPy 1.13.1, pandas and
matplotlib. Steps 4, 7 and 8 use ten processes; the whole set takes about an
hour on a laptop.

## Main results

- The reconstructed gene families reproduce the published pairwise ω to four
  decimal places for 24 of 30 gene-by-species estimates.
- On internal branches of the codon model, ω in *L. delbrueckii* is higher than
  in both other species for all ten DNA-repair genes. Under a single ω per
  alignment it is higher than in *L. rhamnosus* but not significantly higher
  than in *L. plantarum*, whose recent branches carry extra nonsynonymous change.
- Across 418 single-copy core genes, median ω is 0.140 in *L. delbrueckii*,
  0.036 in *L. plantarum* and 0.022 in *L. rhamnosus*. The DNA-repair genes sit
  in the middle of each species' background, so the elevated ω is genome-wide.
- The difference persists among genes without a recombination signal and within
  the 18 genomes nearest to subsp. *lactis*.
- Conserved genes are truncated about three times as often in *L. delbrueckii*
  reference genomes (median 1.1%, against 0.3% and 0.4%).

## Correction to the panel calls

The notebook scored glutathione synthesis from the gene symbols `gshF`, `gshA`
and `gshB`. In *L. plantarum* the bifunctional enzyme is annotated `gshAB`, so
it was missed. The reviewed-reference screen found it in all 31 *L. plantarum*
genomes (99.3% identity to UniProt Q88UW5 in ZPZ). The tables in
`corrected_panel_tables/` replace the corresponding notebook outputs for this
target; ZPZ now carries 11 of 13 targets instead of 10. All other calls are
unchanged.
