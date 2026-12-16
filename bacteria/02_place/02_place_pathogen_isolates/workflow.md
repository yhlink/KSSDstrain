# Pathogen Isolate Phylogenetic Placement

This workflow downloads pathogen isolate assemblies from NCBI, identifies the closest reference species using MarkerDB, and places each isolate onto the corresponding species-level backbone tree.

## Directory layout

```text
02_place_pathogen_isolates/ # Current working directory
├── datasets # NCBI Datasets command-line executable
├── scripts/
│   └── place_pathogen_isolates.py
└── results/ # Generated pathogen isolate placement results

../../data/ # All input data
├── L3K10.shuf
├── markerdb.gtdbr214_L3K10_sketch/
├── allthebacteria/
├── species.txt
└── pathogen_isolates_cleaned.tsv
```

Before running the placement script, set `kssd_path` and `kssd3_path` in `scripts/place_pathogen_isolates.py` to the local KSSD and KSSD3 binary paths.

## 1. Install NCBI Datasets

Download the NCBI Datasets executable into the current working directory:

```bash
wget https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets
chmod +x datasets
```

Ensure `run_apples.py` is available on `PATH` before running placement.

## 2. Place pathogen isolates

```bash
python scripts/place_pathogen_isolates.py
```

For each isolate listed in `../../data/pathogen_isolates_cleaned.tsv`, the script:

1. downloads the assembly using its NCBI Assembly accession;
2. sketches the isolate with `../../data/L3K10.shuf`;
3. searches `../../data/markerdb.gtdbr214_L3K10_sketch/` to identify the closest reference species;
4. places the isolate on the corresponding backbone tree in `../../data/allthebacteria/`.

## Outputs

Placement records are appended to:

```text
results/KSSDstrain_<species>_placement_id.txt
```

Each row contains the BioSample identifier, selected species, MarkerDB species, placement edge ID, likelihood, likelihood-weight ratio, distal length, and pendant length.
