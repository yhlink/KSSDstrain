# MLST, chewBBACA, and KSSDstrain Accuracy Comparison Workflow with NMI

This document organizes NMI evaluation workflow for comparing MLST, chewBBACA, and KSSDstrain across five bacterial species.

---

## Workflow Overview

1. Run MLST on the regular genome datasets.
2. Run chewBBACA on the regular genome datasets.
3. Run KSSDstrain on the regular genome datasets.
4. Define chewBBACA STs from the existing 100-gene allele calling result.
5. Evaluate KSSDstrain vs MLST using NMI.
6. Evaluate KSSDstrain vs chewBBACA using NMI.

## Data
```text
<species>_refs: Reference genomes used for constructing the species backbone tree.
<species>_5000: A random set of 5,000 query genomes excluded from backbone-tree construction and used for phylogenetic-placement evaluation.
allthebacteria: Pre-built species-level backbone trees and sketches.
```

## 1. Run MLST
MLST schemes:

- `abaumannii`
- `listeria_2`
- `spyogenes`
- `campylobacter`
- `spneumoniae`


```bash
conda activate mlst_env

/home/yanghang/miniconda3/envs/mlst_env/bin/mlst --legacy --scheme abaumannii --threads 30  --outfile MLST_acinetobacter_baumannii_ST.txt ../data/acinetobacter_baumannii_5000/*.fa
/home/yanghang/miniconda3/envs/mlst_env/bin/mlst --legacy --scheme listeria_2 --threads 30  --outfile MLST_listeria_monocytogenes_ST.txt ../data/listeria_monocytogenes_5000/*.fa
/home/yanghang/miniconda3/envs/mlst_env/bin/mlst --legacy --scheme spyogenes --threads 30  --outfile MLST_streptococcus_pyogenes_ST.txt ../data/streptococcus_pyogenes_5000/*.fa
/home/yanghang/miniconda3/envs/mlst_env/bin/mlst --legacy --scheme campylobacter --threads 30 --outfile MLST_campylobacterd_jejuni_ST.txt ../data/campylobacterd_jejuni_5000/*.fa
/home/yanghang/miniconda3/envs/mlst_env/bin/mlst --legacy --scheme spneumoniae --threads 30  --outfile MLST_streptococcus_pneumoniae_ST.txt ../data/streptococcus_pneumoniae_5000/*.fa
```

Expected raw MLST results:

```text
MLST_acinetobacter_baumannii_ST.txt
MLST_listeria_monocytogenes_ST.txt
MLST_streptococcus_pyogenes_ST.txt
MLST_campylobacterd_jejuni_ST.txt
MLST_streptococcus_pneumoniae_ST.txt
```

---

## 2. Run chewBBACA

Script:

```bash
./chewBBACA.sh <species> <ref_genomes_dir> <qry_genomes_dir> <threads>
```

Arguments:

- `<species>`: species name used for output directory and file prefixes.
- `<ref_genomes_dir>`: reference genome directory used to build the schema.
- `<qry_genomes_dir>`: query genome directory used for cgMLST allele calling.
- `<threads>`: number of CPU threads.

Internal chewBBACA steps:

1. `CreateSchema`: build wgMLST schema seed from reference genomes.
2. `AlleleCall`: run wgMLST allele calling on reference genomes.
3. `RemoveGenes`: remove paralogous loci.
4. `ExtractCgMLST`: extract cgMLST loci with threshold `0.99`.
5. Select 100 cgMLST genes using `shuf` and `head -n 100`.
6. `AlleleCall`: run cgMLST allele calling on query genomes using the selected 100 genes.
7. Copy final `results_alleles.tsv` to `chewBBACA_${SPECIES}_ST.tsv`.

Run commands:

```bash
./chewBBACA.sh acinetobacter_baumannii ../data/acinetobacter_baumannii_refs ../data/acinetobacter_baumannii_5000 30
./chewBBACA.sh listeria_monocytogenes ../data/listeria_monocytogenes_refs ../data/listeria_monocytogenes_5000 30
./chewBBACA.sh streptococcus_pyogenes ../data/streptococcus_pyogenes_refs ../data/streptococcus_pyogenes_5000 30
./chewBBACA.sh campylobacterd_jejuni ../data/campylobacterd_jejuni_refs ../data/campylobacterd_jejuni_5000 30
./chewBBACA.sh streptococcus_pneumoniae ../data/streptococcus_pneumoniae_refs ../data/streptococcus_pneumoniae_5000 30
```

Main outputs per species:

```text
<species>_schema
<species>_wgMLST_results
<species>_cgMLST_99_results
<species>_cgMLSTschema99_100genes.txt
chewBBACA_<species>_ST.tsv
```

Expected raw chewBBACA allele calling results:

```text
chewBBACA_acinetobacter_baumannii_ST.tsv
chewBBACA_listeria_monocytogenes_ST.tsv
chewBBACA_streptococcus_pyogenes_ST.tsv
chewBBACA_campylobacterd_jejuni_ST.tsv
chewBBACA_streptococcus_pneumoniae_ST.tsv
```

---

## 3. Run KSSDstrain

Script:

```bash
python kssdstrain.py --species_dir <species_dir> --genomes_dir <genomes_dir> --jplace_txt <output_txt> --threads <threads>
```

Arguments:

- `--species_dir`: KSSDstrain species directory containing reference sketch and tree.
- `--genomes_dir`: query genome directory.
- `--jplace_txt`: output file for genome placement IDs.
- `--threads`: number of CPU threads.

Internal KSSDstrain steps:

1. Run `kssd dist` on query genomes to generate query sketches.
2. Run `kssd3 matrix` against the reference sketch.
3. Rename the matrix header using query genome names.
4. Run `run_apples.py` with the distance matrix and species tree.
5. Parse the `.jplace` file and write genome-to-placement ID mappings.
6. Remove intermediate matrix, sketch, `.jplace`, and log files.

Run commands:

```bash
python kssdstrain.py --species_dir ../data/allthebacteria/acinetobacter_baumannii --genomes_dir ../data/acinetobacter_baumannii_5000 --jplace_txt KSSDstrain_acinetobacter_baumannii_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../data/allthebacteria/listeria_monocytogenes --genomes_dir ../data/listeria_monocytogenes_5000 --jplace_txt KSSDstrain_listeria_monocytogenes_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../data/allthebacteria/streptococcus_pyogenes --genomes_dir ../data/streptococcus_pyogenes_5000 --jplace_txt KSSDstrain_streptococcus_pyogenes_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../data/allthebacteria/campylobacterd_jejuni --genomes_dir ../data/campylobacterd_jejuni_5000 --jplace_txt KSSDstrain_campylobacterd_jejuni_placement_id.txt --threads 30

python kssdstrain.py --species_dir ../data/allthebacteria/streptococcus_pneumoniae --genomes_dir ../data/streptococcus_pneumoniae_5000 --jplace_txt KSSDstrain_streptococcus_pneumoniae_placement_id.txt --threads 30
```

Expected raw KSSDstrain results:

```text
KSSDstrain_acinetobacter_baumannii_placement_id.txt
KSSDstrain_listeria_monocytogenes_placement_id.txt
KSSDstrain_streptococcus_pyogenes_placement_id.txt
KSSDstrain_campylobacterd_jejuni_placement_id.txt
KSSDstrain_streptococcus_pneumoniae_placement_id.txt
```

---

## 5. Evaluate KSSDstrain vs MLST with NMI

Script:

```bash
python compare_KSSDstrain_MLST_NMI.py
```

Input files per species:

```text
MLST_<species>_ST_cleaned.txt
KSSDstrain_<species>_placement_id_cleaned.txt
```

Evaluation logic:

1. Read `MLST_<species>_ST.txt`.
2. Remove MLST rows with undefined ST value `-`.
3. Write `MLST_<species>_ST_cleaned.txt`.
4. Keep only KSSDstrain placement rows whose samples remain in the cleaned MLST file.
5. Write `KSSDstrain_<species>_placement_id_cleaned.txt`.
6. Match common samples shared by both cleaned files.
7. Compare MLST ST labels and KSSDstrain placement IDs.
8. Report normalized mutual information.

Reported metrics:

```text
Species
MLST samples
KSSDstrain samples
Common samples
MLST type number
KSSDstrain type number
NMI
```

Summary output:

```text
KSSDstrain_MLST_compare_results/KSSDstrain_MLST_NMI_summary.tsv
KSSDstrain_MLST_compare_results/acinetobacter_baumannii_KSSDstrain_MLST.txt
KSSDstrain_MLST_compare_results/listeria_monocytogenes_KSSDstrain_MLST.txt
KSSDstrain_MLST_compare_results/streptococcus_pyogenes_KSSDstrain_MLST.txt
KSSDstrain_MLST_compare_results/campylobacterd_jejuni_KSSDstrain_MLST.txt
KSSDstrain_MLST_compare_results/streptococcus_pneumoniae_KSSDstrain_MLST.txt
```

---

## 6. Evaluate KSSDstrain vs chewBBACA with NMI

Script:

```bash
python compare_KSSDstrain_chewBBACA_NMI.py
```

For NMI evaluation, use the following logic:

1. Read `chewBBACA_<species>_ST.tsv`.
2. Define chewBBACA STs from the full 100-gene allele profile.
3. Write `chewBBACA_<species>_ST_defined.tsv`.
4. Read KSSDstrain placement IDs from `KSSDstrain_<species>_placement_id.txt`.
5. Match common samples shared by both files.
6. Compare chewBBACA ST labels and KSSDstrain placement IDs.
7. Report normalized mutual information.

Input files per species:

```text
chewBBACA_<species>_ST_defined.tsv
KSSDstrain_<species>_placement_id.txt
```

Reported metrics:

```text
Species
chewBBACA samples
KSSDstrain samples
Common samples
chewBBACA ST number
KSSDstrain type number
NMI
```

Summary output:

```text
KSSDstrain_chewBBACA_compare_results/KSSDstrain_chewBBACA_NMI_summary.tsv
KSSDstrain_chewBBACA_compare_results/acinetobacter_baumannii_KSSDstrain_chewBBACA.txt
KSSDstrain_chewBBACA_compare_results/listeria_monocytogenes_KSSDstrain_chewBBACA.txt
KSSDstrain_chewBBACA_compare_results/streptococcus_pyogenes_KSSDstrain_chewBBACA.txt
KSSDstrain_chewBBACA_compare_results/campylobacterd_jejuni_KSSDstrain_chewBBACA.txt
KSSDstrain_chewBBACA_compare_results/streptococcus_pneumoniae_KSSDstrain_chewBBACA.txt

```

---

