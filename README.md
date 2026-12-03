# PGVcom50 analysis scripts

This directory contains the principal commands used for read processing,
viral-genome identification, vOTU clustering, host prediction, taxonomic
annotation, auxiliary metabolic gene detection, and community analysis.
Paths to software databases and input files are placeholders and must be set
for the local computing environment. The software and database versions should
match those reported in the manuscript.

## Scripts

- `qc_and_assemble.sh`: quality control, removal of reads mapped to the pig
  reference genome, and short-read or PacBio HiFi assembly.
- `pgv_virus_identification.sh`: independent VirSorter2, VIBRANT, and DeepVirFinder
  predictions.
- `votu_clustering.sh`: all-versus-all nucleotide comparison and vOTU
  clustering at 95% ANI and 85% alignment coverage.
- `host_prediction.sh`: MinCED spacer extraction and full-length BLASTn-short
  matching against `pgvcom50.fa`, allowing at most one mismatch.
- `taxonomy.sh`: PhaGCN2 annotation and vConTACT2 clustering of complete viral
  genomes.
- `amg_detection.sh`: VirSorter2/DRAM-v and VIBRANT candidate-AMG workflows.
- `statistical_analysis.R`: prevalence, family abundance, alpha diversity,
  Bray-Curtis PCoA, group comparisons, and optional Procrustes analysis.
- `ancom_ii_analysis.R`: global and pairwise ANCOM-II analyses using raw vOTU
  counts.

## Additional requirements

`votu_clustering.sh` requires the study's `blastani.py` and `cluster.py`.
`ancom_ii_analysis.R` requires the archived ANCOM-II `ancom.R` implementation.
These files should be supplied in the repository or linked to an exact,
versioned source. Large reference genomes and software databases are not
included.

The scripts retain native program outputs. Study-specific curation and final
result integration are described in the manuscript and are not reimplemented
unless explicitly indicated in a script.

## License

The custom analysis scripts are licensed under the [MIT License](LICENSE). This license does not apply to the PGVcom50 sequence dataset or to third-party software.
