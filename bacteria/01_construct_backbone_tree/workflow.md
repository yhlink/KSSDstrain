# Construct Species-Level Sketches and Backbone Trees

This workflow builds species-level sketches and backbone trees from AllTheBacteria assembly data.

Samples are processed in three groups:

1. `sig`: species represented by a single assembly archive.
2. `mul`: species represented by multiple assembly archives.
3. `dustbin`: samples collected from dustbin archives and assigned to species using `sample2species2file.tsv`.

The workflow has two stages:

1. Download and prepare assembly data under `data/`.
2. Build species-level backbone trees with scripts under `scripts/`, writing outputs to `results/`.

## Directory Layout

```text
01_construct_backbone_tree/
├── data/
│   ├── download_allthebacteria_data.py
│   ├── sig.txt
│   ├── mul.txt
│   ├── dustbin.txt
│   ├── sample2species2file.tsv
│   ├── hq_set.removed_samples.tsv
│   ├── L3K10.shuf
│   ├── sig/
│   ├── mul/
│   └── dustbin/
├── scripts/
│   ├── construct_sig_backbone_tree.py
│   ├── construct_mul_backbone_tree.py
│   ├── construct_dustbin_backbone_tree.py
│   └── deal_infinite_2.py
└── results/
    ├── allthebacteria
    └── species.txt
```

The order above follows the workflow order:

1. `data/`: input lists, downloaded assemblies, QC metadata, and the KSSD shuffle file.
2. `scripts/`: scripts for constructing backbone trees.
3. `results/`: tree outputs, retained species summary, and error logs.

## Data Source

Assembly archives are downloaded from AllTheBacteria release 0.2:

```text
https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/assembly/
```

The download script is:

```text
data/download_allthebacteria_data.py
```

These functions download archives listed in `sig.txt`, `mul.txt`, and `dustbin.txt`. The dustbin function also extracts dustbin archives and merges their FASTA files into `data/dustbin/`.

Run the download step from the `data/` directory:

```bash
cd data

python download_allthebacteria_data.py \
  --sig_file sig.txt \
  --mul_file mul.txt \
  --dustbin_file dustbin.txt
```

After this step, the expected prepared data directories are:

```text
data/sig/
data/mul/
data/dustbin/
```

## Dependencies

Install or prepare KSSD3 and Python dependencies before running the workflow:

```bash
git clone https://github.com/yhg926/KSSD3.git
cd KSSD3
make

pip install kssdtree pandas
```

The construction scripts currently use this KSSD3 binary path:

```python
kssd3_path = '/home/yanghang/KSSD3/bin/kssd3'
```

If KSSD3 is installed elsewhere, update `kssd3_path` in the construction scripts before running.

## Input Files

### `data/sig.txt`

Lists assembly archives for the `sig` group. Each line is one archive:

```text
achromobacter_xylosoxidans__01.asm.tar.xz
acinetobacter_nosocomialis__01.asm.tar.xz
...
```

Used by:

```text
data/download_allthebacteria_data.py
scripts/construct_sig_backbone_tree.py
```

The construction script derives the species name from the archive name before `__`.

### `data/mul.txt`

Lists assembly archives for the `mul` group. Archives belonging to the same species are grouped together, and species groups are separated by blank lines:

```text
acinetobacter_baumannii__01.asm.tar.xz
acinetobacter_baumannii__02.asm.tar.xz
acinetobacter_baumannii__03.asm.tar.xz
acinetobacter_baumannii__04.asm.tar.xz

bordetella_pertussis__01.asm.tar.xz
bordetella_pertussis__02.asm.tar.xz
...
```

Used by:

```text
data/download_allthebacteria_data.py
scripts/construct_mul_backbone_tree.py
```

Each block represents one species with multiple source archives.

### `data/dustbin.txt`

Lists dustbin assembly archives:

```text
dustbin__01.asm.tar.xz
dustbin__02.asm.tar.xz
...
```

Used by:

```text
data/download_allthebacteria_data.py
```

The download script downloads, extracts, and merges dustbin FASTA files into:

```text
data/dustbin/
```

### `data/sample2species2file.tsv`

Maps samples to species and source files. The dustbin backbone-tree script reads this file, keeps rows whose source file contains `dustbin`, and groups samples by species.

Used by:

```text
scripts/construct_dustbin_backbone_tree.py
```

### `data/hq_set.removed_samples.tsv`

Lists low-quality samples to remove during QC. All three construction scripts read the first column and exclude matching samples.

### `data/L3K10.shuf`

KSSD sketch parameter file.

`L3K10.shuf` means dimensionality reduction level `L=3` and k-mer parameter `K=10`. The effective k-mer length is `2K=20`, and the reduction factor is `16^L=4096`.

## Build Backbone Trees

Run tree construction from the `scripts/` directory because the scripts use relative paths such as `../data` and `../results`:

```bash
cd scripts
```

### Distance filtering parameter

`--distance_threshold` is used to remove highly similar genomes before building the backbone tree. During KSSD distance filtering, genomes with pairwise Mash distance `<= distance_threshold` are treated as near-duplicate genomes and filtered so that only representative genomes are kept for the species backbone tree.

### Backbone tree size parameters

`--min_sample_size` and `--max_sample_size` are used to control the final backbone tree size for each species.

After QC, Mash-distance filtering, and infinite-distance filtering:

1. If the number of remaining samples is smaller than `--min_sample_size`, the species is skipped and no backbone tree is kept.
2. If the number of remaining samples is larger than `--max_sample_size`, `--max_sample_size` samples are randomly selected to build the species backbone tree.
3. If the number of remaining samples is between `--min_sample_size` and `--max_sample_size`, all remaining samples are used to build the species backbone tree.

### 1. Build `sig` backbone trees

```bash
python construct_sig_backbone_tree.py \
  --input_file ../data/sig.txt \
  --min_sample_size 30 \
  --max_sample_size 2000 \
  --distance_threshold 0.001
```

Main steps:

1. Read `../data/sig.txt`; each line is one assembly archive.
2. Copy the archive from `../data/sig/` into the working directory.
3. Extract the archive into a species sample directory such as `<species>__01/`.
4. Remove low-quality samples listed in `../data/hq_set.removed_samples.tsv`.
5. Skip species with fewer than `min_sample_size` post-QC samples and write the reason to `../results/error_log.txt`.
6. Build KSSD sketches, filter genomes with Mash distance `<= distance_threshold`, remove infinite-distance genomes, apply the `min_sample_size` and `max_sample_size` backbone-size rules, and build an NJ Newick tree.

Output directory:

```text
../results/allthebacteria/<species>/
```

Main outputs:

```text
<species>.newick
<species>.list
<species>_filter_sketch/
```

### 2. Build `mul` backbone trees

```bash
python construct_mul_backbone_tree.py \
  --input_file ../data/mul.txt \
  --min_sample_size 30 \
  --max_sample_size 2000 \
  --distance_threshold 0.001
```

Main steps:

1. Read `../data/mul.txt` as blank-line-separated species groups.
2. If one species has more than 30 archives, randomly select 30 archives.
3. Copy selected archives from `../data/mul/`, extract them, and remove low-quality samples.
4. Merge post-QC samples from the same species into `<species>_all/`.
5. If the merged sample count is greater than 50,000, randomly keep 50,000 genomes in `<species>_50000/`; otherwise rename the merged directory to `<species>_50000/`.
6. Build KSSD sketches, filter genomes with Mash distance `<= distance_threshold`, remove infinite-distance genomes, apply the `min_sample_size` and `max_sample_size` backbone-size rules, and build an NJ Newick tree.

Output directory:

```text
../results/allthebacteria/<species>/
```

Main outputs:

```text
<species>.newick
<species>.list
<species>_filter_sketch/
```

Note: if the script default for `--input_file` still points to `sig.txt`, pass `--input_file ../data/mul.txt` explicitly.

### 3. Build `dustbin` backbone trees

```bash
python construct_dustbin_backbone_tree.py \
  --input_file ../data/dustbin \
  --min_sample_size 30 \
  --max_sample_size 2000 \
  --distance_threshold 0.001
```

Main steps:

1. Read `../data/sample2species2file.tsv`.
2. Keep samples whose source file column contains `dustbin`.
3. Group retained samples by species.
4. Remove low-quality samples listed in `../data/hq_set.removed_samples.tsv`.
5. Skip species with fewer than `min_sample_size` post-QC samples and write the reason to `../results/error_log.txt`.
6. Copy the corresponding `.fa` files from `../data/dustbin/` into a temporary species directory such as `<species>__01/`.
7. Build KSSD sketches, filter genomes with Mash distance `<= distance_threshold`, remove infinite-distance genomes, apply the `min_sample_size` and `max_sample_size` backbone-size rules, and build an NJ Newick tree.

Output directory:

```text
../results/allthebacteria/<species>/
```

Main outputs:

```text
<species>.newick
<species>.list
<species>_filter_sketch/
```

A species is skipped if the distance-filtered genome count is smaller than `min_sample_size`. Otherwise, the final backbone tree size is controlled as:

```text
min_sample_size <= backbone_tree_size <= max_sample_size
```

## Summary Files

All three construction scripts append summary information to:

```text
../results/species.txt
```

`species.txt` records successfully built species and their final sample counts in the filtered sketch and backbone tree.

