# Construct Species-Level Sketches and Backbone Trees

This workflow downloads AllTheBacteria release 0.2 assemblies and constructs species-level sketches and backbone trees.

## Directory layout

```text
01_construct_backbone_tree                    # Current working directory
├── scripts/
│   ├── download_allthebacteria_data.py
│   ├── construct_sig_backbone_tree.py
│   ├── construct_mul_backbone_tree.py
│   └── construct_dustbin_backbone_tree.py
└── results/                     # Generated backbone-tree resources

../data/                         # All input data and downloaded assemblies
├── sig.txt
├── mul.txt
├── dustbin.txt
├── sample2species2file.tsv.gz
├── hq_set.removed_samples.tsv
├── L3K10.shuf
├── sig/
├── mul/
└── dustbin/
```

Before running the construction scripts, set `kssd3_path` in those scripts to the path of the local KSSD3 binary.

## 1. Download and prepare AllTheBacteria assemblies

```bash
python scripts/download_allthebacteria_data.py \
  --sig_file ../data/sig.txt \
  --mul_file ../data/mul.txt \
  --dustbin_file ../data/dustbin.txt \
  --output ../data
```

The downloaded/prepared inputs are written to:

```text
../data/sig/
../data/mul/
../data/dustbin/
```

Input groups:

- `sig`: species represented by one assembly archive.
- `mul`: species represented by multiple assembly archives; blank lines in `mul.txt` separate species groups.
- `dustbin`: samples extracted from dustbin archives and assigned to species using `sample2species2file.tsv.gz`.

## 2. Construct backbone trees

All construction workflows remove samples listed in `../data/hq_set.removed_samples.tsv`, filter near-duplicate genomes, remove infinite-distance genomes, create filtered KSSD sketches, and construct NJ backbone trees.

### Shared parameters

- `--distance_threshold`: genomes with Mash distance less than or equal to this value are treated as near duplicates.
- `--min_sample_size`: species with fewer retained samples are skipped.
- `--max_sample_size`: maximum number of samples retained for a backbone tree.

### `sig` resources

```bash
python scripts/construct_sig_backbone_tree.py \
  --input_file ../data/sig.txt \
  --min_sample_size 30 \
  --max_sample_size 2000 \
  --distance_threshold 0.001
```

### `mul` resources

```bash
python scripts/construct_mul_backbone_tree.py \
  --input_file ../data/mul.txt \
  --min_sample_size 30 \
  --max_sample_size 2000 \
  --distance_threshold 0.001
```

### `dustbin` resources

```bash
python scripts/construct_dustbin_backbone_tree.py \
  --input_file ../data/dustbin \
  --min_sample_size 30 \
  --max_sample_size 2000 \
  --distance_threshold 0.001
```

## Outputs

Each retained species is written to:

```text
results/allthebacteria/<species>/
├── <species>.newick
├── <species>.list
└── <species>_filter_sketch/
```

`results/species.txt` records successfully constructed species and their final backbone sample counts.
