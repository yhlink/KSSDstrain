# SNP Cluster and KSSDstrain Accuracy Comparison Workflow with NMI

This workflow compares KSSDstrain placement IDs with NCBI SNP cluster labels. The comparison uses normalized mutual information (NMI) to measure agreement between the two label systems.

The workflow has three steps:

1. Prepare SNP cluster metadata and download genomes.
2. Run KSSDstrain on the downloaded SNP cluster genomes.
3. Compare SNP cluster labels and KSSDstrain placement IDs with NMI.

---

## 1. Prepare SNP Cluster Metadata and Download Genomes

Download SNP cluster metadata TSV files manually from the NCBI Pathogen Detection Isolates Browser. For example:

```text
https://www.ncbi.nlm.nih.gov/pathogens/isolates#Streptococcus%20pneumoniae
```

The download script expects one TSV file per species:

```text
acinetobacter_baumannii_snp_cluster.tsv
listeria_monocytogenes_snp_cluster.tsv
streptococcus_pyogenes_snp_cluster.tsv
campylobacterd_jejuni_snp_cluster.tsv
streptococcus_pneumoniae_snp_cluster.tsv
```

Place these TSV files in the SNP cluster data working directory. The NCBI Datasets executable should also be available in this directory as `./datasets`.

```bash
cd snp_cluster_data
wget https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets
chmod +x datasets
python download_snp_cluster_fasta.py
```

The download script excludes samples that were already used to build the KSSDstrain backbone tree. These samples are read from:

```text
../data/allthebacteria/<species>/<species>.list
```

Download logic:

1. Read `<species>_snp_cluster.tsv`.
2. Keep records with non-empty `Assembly` and `SNP cluster` fields.
3. Exclude BioSamples already present in `../data/allthebacteria/<species>/<species>.list`.
4. Randomly select 5030 unique genome assemblies.
5. Download each assembly with `./datasets download genome accession`.
6. Extract `.fna` files from the downloaded zip files.
7. Copy `.fna` files into `<species>_snp_cluster_5000`.
8. Randomly trim each species folder to 5000 genome files.

Expected genome directories:

```text
acinetobacter_baumannii_snp_cluster_5000
listeria_monocytogenes_snp_cluster_5000
streptococcus_pyogenes_snp_cluster_5000
campylobacterd_jejuni_snp_cluster_5000
streptococcus_pneumoniae_snp_cluster_5000
```

---

## 2. Run KSSDstrain on SNP Cluster Genomes

Use the SNP cluster genome folders as query genomes. The species directories are the existing KSSDstrain reference directories under `../data/allthebacteria`.

```bash
python kssdstrain.py --species_dir ../../data/allthebacteria/acinetobacter_baumannii --genomes_dir ./acinetobacter_baumannii_snp_cluster_5000 --jplace_txt KSSDstrain_acinetobacter_baumannii_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../../data/allthebacteria/listeria_monocytogenes --genomes_dir ./listeria_monocytogenes_snp_cluster_5000 --jplace_txt KSSDstrain_listeria_monocytogenes_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../../data/allthebacteria/streptococcus_pyogenes --genomes_dir ./streptococcus_pyogenes_snp_cluster_5000 --jplace_txt KSSDstrain_streptococcus_pyogenes_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../../data/allthebacteria/campylobacterd_jejuni --genomes_dir ./campylobacterd_jejuni_snp_cluster_5000 --jplace_txt KSSDstrain_campylobacterd_jejuni_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../../data/allthebacteria/streptococcus_pneumoniae --genomes_dir ./streptococcus_pneumoniae_snp_cluster_5000 --jplace_txt KSSDstrain_streptococcus_pneumoniae_placement_id.txt --threads 30
```

Expected KSSDstrain placement files:

```text
KSSDstrain_acinetobacter_baumannii_placement_id.txt
KSSDstrain_listeria_monocytogenes_placement_id.txt
KSSDstrain_streptococcus_pyogenes_placement_id.txt
KSSDstrain_campylobacterd_jejuni_placement_id.txt
KSSDstrain_streptococcus_pneumoniae_placement_id.txt
```

---

## 3. Compare SNP Cluster Labels and KSSDstrain Placement IDs

Run the NMI comparison script:

```bash
python compare_KSSDstrain_SNP_cluster_NMI.py
```

For each species, the script reads:

```text
<species>_snp_cluster.tsv
KSSDstrain_<species>_placement_id.txt
```

Comparison logic:

1. Read SNP cluster labels from the `SNP cluster` column of `<species>_snp_cluster.tsv`.
2. Read KSSDstrain placement IDs from `KSSDstrain_<species>_placement_id.txt`.
3. Match samples shared by both files.
4. Compare SNP cluster labels and KSSDstrain placement IDs using NMI.
5. Write one summary row per species.

The script reports:

```text
Species
SNP cluster samples
KSSDstrain samples
Common samples
SNP cluster type number
KSSDstrain type number
NMI
```

Summary output:

```text
KSSDstrain_SNP_cluster_compare_results/KSSDstrain_SNP_cluster_NMI_summary.tsv
KSSDstrain_SNP_cluster_compare_results/acinetobacter_baumannii_KSSDstrain_SNP_cluster.txt
KSSDstrain_SNP_cluster_compare_results/listeria_monocytogenes_KSSDstrain_SNP_cluster.txt
KSSDstrain_SNP_cluster_compare_results/streptococcus_pyogenes_KSSDstrain_SNP_cluster.txt
KSSDstrain_SNP_cluster_compare_results/campylobacterd_jejuni_KSSDstrain_SNP_cluster.txt
KSSDstrain_SNP_cluster_compare_results/streptococcus_pneumoniae_KSSDstrain_SNP_cluster.txt
```

