# 06 Taxonomic and functional profiles of the stool metagenomes

Paired stool samples (before and after neoadjuvant treatment) were sequenced and profiled by the collaborating
sequencing laboratory, which delivered a combined Bracken table of species counts and the HUMAnN tables. The
notebook turns the Bracken table into the count tables of the data bundle.

## Profiling

- Taxonomy: reads quality-filtered, human reads removed, taxa classified with Kraken2 and Bracken against a HumGut
  index (Methods). The delivered table (`Innsbruck_bracken_combined.tsv`, one row per species, a count and a
  fraction column per sample) uses GTDB-style species names.
- Function: HUMAnN v4.0.0.alpha.1. The analyses use the community totals (rows without a species suffix) of the
  pathway abundance table and of the gene-family table regrouped to KEGG orthologs.
- Library sizes after filtering were delivered as a table.

## File

`1_Stool_Analysis_CleanDataset.ipynb` (first part): reads the Bracken table, attaches the GTDB lineage of each genus
(`bac120_taxonomy.tsv.gz`, `ar53_taxonomy.tsv.gz`), sums counts per rank, matches samples to the sample table, and
writes `MB_<rank>_counts.csv`, `MB_<rank>_relabund.csv` and the matched sample table. The analyses are in
`analyses/70_stool`. The notebook reads the data folder from the environment variable `INNWOP_DATA_DIR`.

## Software

Profiling at the sequencing laboratory; count tables in Jupyter on the cluster of step 01.

| software | version | recorded in |
|---|---|---|
| HUMAnN | v4.0.0.alpha.1 | header of the delivered tables |

## Output in the data bundle

Species and genus count tables, community-level pathway and KEGG ortholog tables, library sizes and the sample
table, under `tables/stool/`.
