# Runtime and Memory Benchmark Workflow

This workflow compares the runtime and memory usage of MLST, chewBBACA, and KSSDstrain across different dataset sizes.

---

## 1. Benchmark Target

The current script `all_methods_runtime_memory.sh` is configured for one test species `acinetobacter_baumannii`:
```bash
SPECIES="acinetobacter_baumannii"
GENOMES_DIR="../data/acinetobacter_baumannii_5000"
THREADS=30
```

Method-specific settings:

```bash
MLST_SCHEME="abaumannii"
CHEWBBACA_SCHEMA="acinetobacter_baumannii_schema/schema_seed"
CHEWBBACA_GENE_LIST="acinetobacter_baumannii_cgMLSTschema99_100genes.txt"
KSSDSTRAIN_SPECIES_DIR="../data/allthebacteria/acinetobacter_baumannii"
```

---

## 2. Benchmark Design

The script tests four dataset sizes:

```bash
datasetSize=(1 10 100 1000)
```

Each dataset size is repeated 10 times:

```bash
maxIter=10
```

For each dataset size and iteration:

1. Randomly sample genomes once from `GENOMES_DIR`.
2. Copy the sampled genomes into one temporary directory.
3. Run MLST on that same temporary directory.
4. Run chewBBACA on that same temporary directory.
5. Run KSSDstrain on that same temporary directory.
6. Record runtime and memory for each method.
7. Remove all temporary files.

This ensures the three methods are benchmarked on exactly the same sampled genomes for each iteration.

---

## 3. Run the Benchmark

Run from the pipeline working directory:

```bash
conda activate kssdstrain_compare_env
cp -r ../01_accuracy/acinetobacter_baumannii_schema ./
cp ../01_accuracy/acinetobacter_baumannii_cgMLSTschema99_100genes.txt ./
./all_methods_runtime_memory.sh
```

---

## 4. Output Files

The benchmark creates three result files:

```text
acinetobacter_baumannii_MLST_runtime_memory.txt
acinetobacter_baumannii_chewBBACA_runtime_memory.txt
acinetobacter_baumannii_KSSDstrain_runtime_memory.txt
```

Each result row has this format:

```text
dataset_size    iteration    elapsed_time    system_cpu_time    user_cpu_time    cpu_percentage    max_memory_kb    exit_status
```

Column meanings:

- `dataset_size`: number of genomes sampled for the current run.
- `iteration`: replicate index for the current dataset size.
- `elapsed_time`: wall-clock runtime in seconds.
- `system_cpu_time`: CPU time spent in kernel/system mode.
- `user_cpu_time`: CPU time spent in user mode.
- `cpu_percentage`: percentage of CPU used by the process.
- `max_memory_kb`: maximum resident set size in KB.
- `exit_status`: command exit code; `0` means the run completed successfully.

---

## 5. Plot Runtime and Memory

After the benchmark finishes, use `plot_runtime_memory.py` to summarize the three result files and draw runtime and memory comparisons.

Run from the same working directory:

```bash
python plot_runtime_memory.py
```

The plotting script reads:

```text
acinetobacter_baumannii_MLST_runtime_memory.txt
acinetobacter_baumannii_chewBBACA_runtime_memory.txt
acinetobacter_baumannii_KSSDstrain_runtime_memory.txt
```

The script generates:

```text
acinetobacter_baumannii_three_methods_runtime_memory.png
acinetobacter_baumannii_three_methods_runtime_memory.pdf
```
