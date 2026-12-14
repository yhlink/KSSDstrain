# AllTheBacteria Phylogenetic Placement Workflow

This directory is used to perform phylogenetic placement for AllTheBacteria samples onto species-level reference trees.

The main idea is to iterate over species listed in `data/species.txt`. For each species, the workflow uses the species-specific reference tree and sketch built in the previous `01_construct_backbone_tree` step, then places the remaining genomes from that species onto its own reference tree with `kssdstrain.py`, producing `.jplace` placement results.

## Directory Layout

```text
01_place_allthebacteria/
├── data/
│   ├── allthebacteria/
│   ├── sig.txt
│   ├── mul.txt
│   ├── dustbin.txt
│   ├── species.txt
│   ├── sample2species2file.tsv
│   ├── hq_set.removed_samples.tsv
│   ├── sample_info_country.txt
│   ├── sample_info_city.txt
│   ├── country_lat_lon.txt
│   └── city_lat_lon.txt
├── scripts/
│   ├── kssdstrain.py
│   ├── L3K10.shuf
│   ├── place_sig.py
│   ├── place_mul.py
│   └── place_dustbin.py
└── results/
    └── <species>/
```

## Main Inputs

`data/allthebacteria/` stores the reference backbone trees and sketches built in the previous step. Each species has one directory:

```text
data/allthebacteria/<species>/
```

Typical files include:

```text
<species>.newick
<species>.list
<species>_filter_sketch/
```

`data/species.txt` records species that have successfully built backbone trees. The placement scripts only process species listed in this file, and each species is placed onto its corresponding species tree.

`data/sig.txt`, `data/mul.txt`, and `data/dustbin.txt` describe the three AllTheBacteria assembly sources.

`data/hq_set.removed_samples.tsv` lists low-quality samples that should be removed before placement.

`data/sample_info_country.txt` and `data/sample_info_city.txt` store sample country-level and city-level metadata, including location, collection date, and submission institute.

`data/country_lat_lon.txt` and `data/city_lat_lon.txt` store longitude and latitude information for country-level and city-level locations.

## Placement Scripts

### `place_sig.py`

Handles `sig` species, where each species corresponds to one assembly archive.

Workflow:

1. Read `data/sig.txt`.
2. Keep only species listed in `data/species.txt`.
3. Copy and extract the corresponding `sig` assembly archive from the previous data directory.
4. Remove samples already used in the backbone tree, low-quality samples, and samples without required metadata.
5. Use the remaining genomes as query genomes and run `kssdstrain.py` for placement.

### `place_mul.py`

Handles `mul` species, where each species corresponds to multiple assembly archives.

Workflow:

1. Read `data/mul.txt` by blank-line-separated species groups.
2. Keep only species listed in `data/species.txt`.
3. Copy and extract all assembly archives for the species.
4. Merge samples that were not used in the backbone tree, were not removed by QC, and have required metadata.
5. Run `kssdstrain.py` to place these query genomes onto the species reference tree.

### `place_dustbin.py`

Handles samples from the `dustbin` source.

Workflow:

1. Read `data/sample2species2file.tsv`.
2. Keep samples whose source file contains `dustbin`.
3. Group samples by species and keep only species listed in `data/species.txt`.
4. Copy the corresponding FASTA files from the dustbin FASTA directory.
5. Remove samples already used in the backbone tree, low-quality samples, and samples without required metadata.
6. Run `kssdstrain.py` for phylogenetic placement.

## Core Placement Command

All three scripts eventually run a command like:

```bash
python kssdstrain.py \
  --species_dir ../data/allthebacteria/<species> \
  --genomes_dir <species>_qrys \
  --jplace_txt KSSDstrain_<species>_placement_id.txt \
  --threads 30
```

Arguments:

`--species_dir` is the reference tree and sketch directory for the species.

`--genomes_dir` is the query genome directory.

`--jplace_txt` records query samples and their placement IDs.

## Running

Run the scripts from the `scripts/` directory:

```bash
cd scripts

python place_sig.py
python place_mul.py
python place_dustbin.py
```

The three scripts process `sig`, `mul`, and `dustbin` samples separately.

## Outputs

Each species writes results to:

```text
results/<species>/
```

Main output files:

```text
<species>.jplace
<species>.log
KSSDstrain_<species>_placement_id.txt
```

The `.jplace` file stores APPLES phylogenetic placement results, the `.log` file records APPLES information, and `KSSDstrain_<species>_placement_id.txt` records query samples and their placement IDs.

