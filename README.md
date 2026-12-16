# KSSDstrain

## Download and prepare data

| Path / file                                       | Description                                                                                                 |
|---------------------------------------------------|-------------------------------------------------------------------------------------------------------------|
| `markerdb.gtdbr214_L3K10_sketch/`                 | Pre-built MarkerDB.                                                                                         |
| `L3K10.shuf`                                      | KSSD shuffle file for sketch.                                                                               |
| `sig.txt`                                         | Source assembly archives for species represented by one archive.                                            |
| `mul.txt`                                         | Source assembly archives for species represented by multiple archives; blank lines separate species groups. |
| `dustbin.txt`                                     | Dustbin source assembly archives.                                                                           |
| `sample2species2file.tsv.gz`                      | Compressed sample-to-species-to-source-archive mapping; used to assign dustbin samples to species.          |
| `hq_set.removed_samples.tsv`                      | Used for removing low quality samples.                                                                      |
| `*_sample_info_country.txt`, `*_sample_info_city.txt` | Sample location, collection-date, and submission-institute metadata at country or city/province resolution. |
| `country_lat_lon.txt`, `city_lat_lon.txt`         | Geographic lookup tables used for map display.                                                              |
| `pathogen_isolates_cleaned.tsv`                   | Pathogen isolates metadata.                                                                                 |
| `USA_code.txt`                                    | US state/territory name-to-code lookup table.                                                               |
| `allthebacteria/`                                 | Species-level backbone trees and sketches built from AllTheBacteria release 0.2 assemblies.                 |
| `allthebacteria/<species>/<species>.newick`       | Backbone tree.                                                                                              |
| `allthebacteria/<species>/<species>.list`         | Samples retained for the species backbone tree.                                                             |
| `allthebacteria/<species>/<species>_filter_sketch/` | Species sketch.                                                                                             |
| `species.txt`                                     | Successfully species for constrcut sketches and backbone trees and their final backbone sample counts.      |

```bash
mkdir -p data
cd data
```

```bash
wget -O data.tar.gz "<ZENODO_DIRECT_DOWNLOAD_URL>"
tar -xzf data.tar.gz
```

## Client and Command-Line Submission to the KSSDstrain Database

`kssdstrain` is a Python package for submitting strain data to the KSSDstrain database. After installation, it supports
both an interactive UI client and command-line submission.

## Installation

### Linux

```bash
pip install kssdstrain
```

### macOS

`kssdstrain` is compiled with OpenMP support on macOS and uses `/opt/homebrew/bin/gcc-12`. Install GCC 12 before
installing the package.

```bash
# Install GCC 12 (provides /opt/homebrew/bin/gcc-12)
brew install gcc@12

# Create a virtual environment
conda create --name kssdstrain python=3.10

# Activate the virtual environment
conda activate kssdstrain

# Install kssdstrain
pip install kssdstrain
```

### Windows

```bash
# Create a virtual environment
conda create --name kssdstrain python=3.6.13

# Activate the virtual environment
conda activate kssdstrain

# Install the C compiler toolchain (if needed)
conda install libpython m2w64-toolchain -c msys2

# Install kssdstrain
pip install kssdstrain
```

## Usage

### Interactive client submission

After installation, run the following command in a terminal to launch the KSSDstrain UI client for interactive
submission:

```bash
kssdstrain
```

![client](bacteria/images/client.png)

### Command-line submission

You can also submit strains from the command line:

```bash
kssdstrain-cli \
  --input sample.fa \
  --collection_location China:Shenzhen \
  --collection_date 2026-12-04 \
  --submission_institute your_institute \
  --contact_email your_email
```

Supported input suffixes are `.fa`, `.fasta`, `.fna`, `.fastq`, and `.fq`, with optional `.gz` compression.