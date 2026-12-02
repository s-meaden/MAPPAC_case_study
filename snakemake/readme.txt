README file for usage of snakelike pipeline for read subsampling + kraken.

1. Update the config.yaml file with a list of sample names.
2. You may need to also update the "all" rule in the Snakefile if the original
sequence filenames are different to "{sample}_R1.fq.gz
3. Also check that raw sequence data is in a folder called raw_reads/
4. The pipeline will produce an aggregate report combining all the samples into one abundance table that can further be used for diversity analysis and data visualisation e.g. in Rstudio.


Usage:

Load required modules:

module load Kraken2/2.1.2-gompi-2021a
module load seqtk/1.3-GCC-11.3.0
module load snakemake/7.22.0-foss-2022a

snakemake -j1 aggregate_kraken_report.txt --configfile=config.yaml -n

