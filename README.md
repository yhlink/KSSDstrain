# KSSDstrain

## Client and Command-Line Submission to the KSSDstrain Database

`kssdstrain` is a Python package for submitting strain data to the KSSDstrain database. After installation, it supports both an interactive UI client and direct command-line submission.

## Installation

### Linux

```bash
pip install kssdstrain
```

### macOS

`kssdstrain` is compiled with OpenMP support on macOS and uses `/opt/homebrew/bin/gcc-12`. Install GCC 12 before installing the package.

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

After installation, run the following command in a terminal to launch the KSSDstrain UI client for interactive submission:

```bash
kssdstrain
```
![client](bacteria/images/client.png)

### Command-line submission

You can also submit a strain record directly from the command line:

```bash
kssdstrain-cli \
  --input sample.fa \
  --collection_location China:Shenzhen \
  --collection_date 2026-12-04 \
  --submission_institute your_institute \
  --contact_email your_email
```

Supported input suffixes are `.fa`, `.fasta`, `.fna`, `.fastq`, and `.fq`, with optional `.gz` compression.