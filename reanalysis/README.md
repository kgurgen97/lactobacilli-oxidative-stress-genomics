# Reanalysis and robustness checks (December 2026)

These scripts were written after the notebook run, in response to review of the
manuscript. They test whether the main dN/dS result depends on the estimator,
on recombination, on subspecies structure or on the choice of genes, and they
repeat the panel screen with reviewed UniProtKB/Swiss-Prot queries. Their output
is Supplementary Tables S29 to S36 and Figure 6 of the article.

Apart from HyPhy for RELAX, the scripts do not need Prokka, Panaroo or any other command-line tool. Genes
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
| 4 | `m0_run.py`, `m2_run.py` (`codon.py` holds the model) | GY94 codon models |
| 5 | `sim_test.py`, `sim_test2.py` | recovery of known ω on a stretched tree (Table S30C) |
| 6 | `sim_real.py` | simulation on the real trees and refits from three starts (Tables S30D, S30E) |
| 7 | `refit_best.py`, `s30_tables.py` | refit of *L. delbrueckii* uvrA, the one local optimum; Tables S30A, S30B |
| 8 | `panel_uniprot.py`, `partial_loci.py` | panel screen with reviewed queries and locus check of partial hits (Table S31) |
| 9 | `gsh_correction.py` | corrected panel tables (see below) |
| 10 | `core.py`, `bg_dnds.py`, `bg_compare.py`, `bg_tables.py` | background core genes (Table S33) |
| 11 | `phi.py`, `phi_run.py bg`, `phi_sim.py` | PHI recombination test (Table S34) |
| 12 | `subsp.py` | ω within the subsp. *lactis* group (Table S35) |
| 13 | `decay.py`, `extra_tables.py` | truncation of conserved genes (Tables S35, S36) |
| 14 | `fig_robust.py figures` | Figure 6 |
| 15 | `relax_prep.py`, `relax_bg_prep.py` | joint alignments of the three species and labelled trees for RELAX (ten repair genes, 50 background genes); between-species dS |
| 16 | `run_relax.sh`, `relax_summary.py` | RELAX tests (Tables S30F, S30G) |
| 17 | `hyphy_check_prep.py`, `run_slac.sh`, `hyphy_check_summary.py` | global MG94xREV ω in HyPhy against the GY94 fits (Table S30H) |

Steps 16 and 17 call HyPhy. `run_relax.sh` and `run_slac.sh` take the path of the
`hyphy` binary first and are run inside the folder that holds the alignments, for example

```
(cd reanalysis/an/relax && ../run_relax.sh hyphy recN internal)
(cd reanalysis/an/relax_bg && ../run_relax.sh hyphy core0002 internal)
(cd reanalysis/an/hyphy_check && ../run_slac.sh hyphy recN.del)
python reanalysis/an/relax_summary.py an/relax an/relax/relax_repair.csv
```

Repair genes are run with the labellings `internal` and `all`, background genes with `internal`.

Requirements: Python 3.9 or later, pyrodigal 3.7.1, pyhmmer 0.12.3,
pyfamsa 0.7.0, Biopython 1.85, NumPy 2.0.2, SciPy 1.13.1, pandas and
matplotlib; steps 16 and 17 need HyPhy 2.5 (we used 2.5.104 from Bioconda). Steps 4, 7 and 8 use ten processes; the whole set takes about an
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
  in the middle of each species' background, so the elevated ω is genome-wide
  rather than specific to DNA repair.
- The difference persists among genes without a recombination signal and within
  the 18 genomes nearest to subsp. *lactis*.
- On simulated alignments with the real trees, the codon model shows no systematic
  bias (median estimated/true ω 0.91 to 1.00). The terminal/internal test is
  somewhat liberal on the short *L. plantarum* branches (4 of 30 significant at 5%).
- Synonymous sites are saturated between the three genera, so RELAX was run on
  branches within species only. *L. delbrueckii* branches showed relaxed selection
  (K < 1) in 9 of 10 repair genes on internal branches (5 significant after Holm
  correction) and in 40 of 49 background genes (10 significant after correction),
  with no difference between the two sets.
- HyPhy (MG94xREV) and the GY94 implementation give closely matching ω
  (Spearman rho 0.96) and the same species comparisons.
- Conserved genes are truncated about three times as often in *L. delbrueckii*
  reference genomes (median 1.1%, against 0.3% and 0.4%).

## Correction to the panel calls

The notebook scored glutathione synthesis from the gene symbols `gshF`, `gshA`
and `gshB`. In *L. plantarum* the bifunctional enzyme is annotated `gshAB`, so
it was missed. The reviewed-reference screen found it in all 31 *L. plantarum*
genomes (99.3% identity to UniProt Q88UW5 in ZPZ). The tables in
`corrected_panel_tables/` replace the corresponding notebook outputs for this
target; ZPZ now carries 11 of 13 targets instead of 10. All other calls are
unchanged. The tables are produced from the notebook output by

```
python reanalysis/an/gsh_correction.py paper1_results/paper1_publication_final reanalysis/corrected_panel_tables
```

which scores GshAB from the reviewed query (at least 25% identity over 65% of
its length) and recomputes the summary tables from the corrected calls.

Two further notes on the panel tables. The Nox target is called from NADH oxidase
annotations and does not separate water-forming from peroxide-forming enzymes; the
label in `corrected_panel_tables/` says so. Catalase is scored from gene sequence: in
five *L. plantarum* reference genomes the locus is complete but carries a premature
stop codon (Table S31D), so these genomes have the gene but probably not an intact
enzyme. ZPZ carries an intact copy.
