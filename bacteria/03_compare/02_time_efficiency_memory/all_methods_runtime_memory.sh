#!/bin/bash

# ================ fixed configuration ================
# pip install "setuptools<82.0.0"

SPECIES="acinetobacter_baumannii"
MLST_SCHEME="abaumannii"
GENOMES_DIR="../data/acinetobacter_baumannii_5000"
CHEWBBACA_SCHEMA="acinetobacter_baumannii_schema/schema_seed"
CHEWBBACA_GENE_LIST="acinetobacter_baumannii_cgMLSTschema99_100genes.txt"
KSSDSTRAIN_SPECIES_DIR="../data/allthebacteria/acinetobacter_baumannii"

THREADS=30
MLST="/home/yanghang/miniconda3/envs/mlst_env/bin/mlst"

datasetSize=(1 10 100 1000)
maxIter=10
TIME_FMT="%e\t%S\t%U\t%P\t%M\t%x"

MLST_TIME_OUTFILE="${SPECIES}_MLST_runtime_memory.txt"
CHEWBBACA_TIME_OUTFILE="${SPECIES}_chewBBACA_runtime_memory.txt"
KSSDSTRAIN_TIME_OUTFILE="${SPECIES}_KSSDstrain_runtime_memory.txt"

# ================ benchmark ================

echo "========================================"
echo "Species: $SPECIES"
echo "Genomes dir: $GENOMES_DIR"
echo "Threads: $THREADS"
echo "========================================"

for i in "${datasetSize[@]}"
do
    echo "======================="
    echo "Dataset: $i"
    echo "======================="

    for j in $(seq 1 "$maxIter")
    do
        echo " Iteration: $j/$maxIter"

        TEMP_GENOME_DIR="${SPECIES}_${i}_${j}"
        MLST_OUTFILE="MLST_${SPECIES}_${i}_${j}_ST.txt"
        CHEWBBACA_OUT_DIR="${SPECIES}_results_cgMLST_99_${i}_${j}"
        KSSDSTRAIN_JPLACE_TXT="${SPECIES}_${i}_${j}_placement_id.txt"

        mkdir -p "$TEMP_GENOME_DIR"

        echo "  Extracting genomes once for all methods..."
        ls "$GENOMES_DIR" | shuf | head -n "$i" | xargs -I {} cp "${GENOMES_DIR}/{}" "$TEMP_GENOME_DIR/"

        echo "  Running MLST..."
        /usr/bin/time \
            -o "$MLST_TIME_OUTFILE" \
            -a \
            -f "${i}\t${j}\t${TIME_FMT}" \
            "$MLST" \
                --legacy \
                --scheme "$MLST_SCHEME" \
                --threads "$THREADS" \
                --outfile "$MLST_OUTFILE" \
                "$TEMP_GENOME_DIR"/*.fa

        echo "  Running chewBBACA..."
        /usr/bin/time \
            -o "$CHEWBBACA_TIME_OUTFILE" \
            -a \
            -f "${i}\t${j}\t${TIME_FMT}" \
            chewBBACA.py AlleleCall \
                -i "$TEMP_GENOME_DIR" \
                -g "$CHEWBBACA_SCHEMA" \
                --gl "$CHEWBBACA_GENE_LIST" \
                -o "$CHEWBBACA_OUT_DIR" \
                --cpu "$THREADS"

        echo "  Running KSSDstrain..."
        /usr/bin/time \
            -o "$KSSDSTRAIN_TIME_OUTFILE" \
            -a \
            -f "${i}\t${j}\t${TIME_FMT}" \
            python kssdstrain.py \
                --species_dir "$KSSDSTRAIN_SPECIES_DIR" \
                --genomes_dir "$TEMP_GENOME_DIR" \
                --jplace_txt "$KSSDSTRAIN_JPLACE_TXT" \
                --threads "$THREADS"

        rm -rf "$TEMP_GENOME_DIR"
        rm -f "$MLST_OUTFILE"
        rm -rf "$CHEWBBACA_OUT_DIR"
        rm -f "$KSSDSTRAIN_JPLACE_TXT"

        echo " ----------------------"
    done
done

