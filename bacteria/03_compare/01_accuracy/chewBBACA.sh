#!/bin/bash

if [[ $# -ne 4 ]]; then
    echo "Usage: $0 <species> <ref_genomes_dir> <qry_genomes_dir> <threads>"
    echo "Example: $0 acinetobacter_baumannii acinetobacter_baumannii_refs acinetobacter_baumannii_5000 30"
    exit 1
fi

SPECIES="$1"
REF_GENOMES_DIR="$2"
QRY_GENOMES_DIR="$3"
CPU="$4"

SCHEMA_OUT="./${SPECIES}_schema"
WGMLST_OUT="./${SPECIES}_wgMLST_results"
CG99_OUT="${WGMLST_OUT}/cgMLST_99"
CG99_RES="${SPECIES}_cgMLST_99_results"
CG99_100="${SPECIES}_cgMLSTschema99_100genes.txt"


echo "Running chewBBACA wg/cgMLST pipeline for species: ${SPECIES}"

echo -e "\n==== Step1 CreateSchema build wgMLST schema seed ===="
chewBBACA.py CreateSchema \
    -i "${REF_GENOMES_DIR}" \
    -o "${SCHEMA_OUT}" \
    --l 0 \
    --cpu "${CPU}"

echo -e "\n==== Step2 AlleleCall wgMLST on reference genomes ===="
chewBBACA.py AlleleCall \
    -i "${REF_GENOMES_DIR}" \
    -g "${SCHEMA_OUT}/schema_seed" \
    -o "${WGMLST_OUT}" \
    --cpu "${CPU}"

echo -e "\n==== Step3 Remove paralogous loci ===="
chewBBACA.py RemoveGenes \
    -i "${WGMLST_OUT}/results_alleles.tsv" \
    -g "${WGMLST_OUT}/paralogous_loci.tsv" \
    -o "${WGMLST_OUT}/results_alleles_NoParalogs.tsv"

echo -e "\n==== Step4 ExtractCgMLST threshold 0.99 ===="
chewBBACA.py ExtractCgMLST \
    -i "${WGMLST_OUT}/results_alleles_NoParalogs.tsv" \
    -o "${CG99_OUT}" \
    --t 0.99

shuf "${CG99_OUT}/cgMLSTschema99.txt" | head -n 100 > "${CG99_100}"

echo -e "\n==== Step5 AlleleCall cgMLST 0.99 for assemblies ===="
chewBBACA.py AlleleCall \
    -i "${QRY_GENOMES_DIR}" \
    -g "${SCHEMA_OUT}/schema_seed" \
    --gl "${CG99_100}" \
    -o "${CG99_RES}" \
    --cpu "${CPU}"

cp "${CG99_RES}/results_alleles.tsv" "./chewBBACA_${SPECIES}_ST.tsv"

echo -e "\n======== Pipeline finished for ${SPECIES} ========"
