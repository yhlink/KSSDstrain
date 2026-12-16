# AllTheBacteria Phylogenetic Placement

This workflow places AllTheBacteria query genomes onto species-level backbone trees constructed in the previous step.

## Directory layout

```text
01_place_allthebacteria/ # Current working directory
├── scripts/
│   ├── kssdstrain.py
│   ├── place_sig.py
│   ├── place_mul.py
│   └── place_dustbin.py
└── results/ # Generated Allthebacteria placement results

../../data/ # All input data
├── allthebacteria/
├── sig.txt
├── mul.txt
├── species.txt
├── sample2species2file.tsv
├── hq_set.removed_samples.tsv
├── allthebacteria_sample_info_country.txt
├── sig/
├── mul/
└── dustbin/
```
Before running the placement script, set `kssd_path` and `kssd3_path` in `scripts/kssdstrain.py` to the local KSSD and KSSD3 binary paths.

## 1. Place `sig` samples

```bash
python scripts/place_sig.py
```

## 2. Place `mul` samples

```bash
python scripts/place_mul.py
```

## 3. Place `dustbin` samples

```bash
python scripts/place_dustbin.py
```

All placement workflows remove samples used in the backbone tree, samples listed in `../../data/hq_set.removed_samples.tsv`, and samples without country-level metadata. The dustbin workflow assigns samples to species using `../../data/sample2species2file.tsv`.

## Outputs

Each placed species is written to:

```text
results/<species>/
├── <species>.jplace
├── <species>.log
└── KSSDstrain_<species>_placement_id.txt
```
