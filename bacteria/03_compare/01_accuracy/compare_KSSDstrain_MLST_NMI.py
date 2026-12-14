import os
from sklearn.metrics import normalized_mutual_info_score


def remove_MLST_undefined(species):
    MLST_file = f'MLST_{species}_ST.txt'
    new_MLST_file = f'MLST_{species}_ST_cleaned.txt'
    MLST_samples = set()
    with open(MLST_file, 'r') as f_in, open(new_MLST_file, 'w') as f_out:
        for line in f_in:
            line = line.strip()
            parts = line.split('\t')
            if not parts or not parts[0]:
                continue
            if len(parts) >= 3 and parts[2] == '-':
                continue
            if parts[0] != 'FILE':
                MLST_samples.add(parts[0].split('/')[-1].split('.fa')[0])
            f_out.write(line + '\n')

    placement_id_file = f'KSSDstrain_{species}_placement_id.txt'
    new_placement_id_file = f'KSSDstrain_{species}_placement_id_cleaned.txt'
    with open(placement_id_file, 'r') as f_in, open(new_placement_id_file, 'w') as f_out:
        for line in f_in:
            line = line.strip()
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            if parts[0] in MLST_samples:
                f_out.write(line + '\n')


def calculate_nmi(species, out_handle=None):
    sample_MLST = {}
    MLST_file = f"MLST_{species}_ST_cleaned.txt"
    with open(MLST_file, "r") as f:
        lines = f.readlines()
        for line in lines[1:]:
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            sample = parts[0].split('/')[-1].split('.fa')[0]
            ST = parts[2]
            if sample not in sample_MLST:
                sample_MLST[sample] = ST

    sample_placement_id = {}
    KSSDstain_file = f"KSSDstrain_{species}_placement_id_cleaned.txt"
    with open(KSSDstain_file, "r") as f:
        lines = f.readlines()
        for line in lines:
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            sample = parts[0]
            placement_id = parts[1]
            if sample not in sample_placement_id:
                sample_placement_id[sample] = placement_id

    common_samples = sorted(set(sample_MLST) & set(sample_placement_id))

    mlst_labels = [sample_MLST[sample] for sample in common_samples]
    kssdstrain_labels = [sample_placement_id[sample] for sample in common_samples]

    save_dir = "KSSDstrain_MLST_compare_results"
    os.makedirs(save_dir, exist_ok=True)
    out_txt = f"{save_dir}/{species}_KSSDstrain_MLST.txt"
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("Sample\tMLST(ST)\tKSSDstrain(Placement ID)\n")
        for sample in common_samples:
            f.write(f"{sample}\t{sample_MLST[sample]}\t{sample_placement_id[sample]}\n")

    if common_samples:
        nmi = normalized_mutual_info_score(mlst_labels, kssdstrain_labels)
        nmi_str = f"{nmi:.4f}"
    else:
        nmi = None
        nmi_str = "NA"

    mlst_type_num = len(set(mlst_labels))
    kssdstrain_type_num = len(set(kssdstrain_labels))

    print("#############################")
    print(f"Species: {species}")
    print(f"MLST samples: {len(sample_MLST)}")
    print(f"KSSDstrain samples: {len(sample_placement_id)}")
    print(f"Common samples: {len(common_samples)}")
    print(f"MLST type number: {mlst_type_num}")
    print(f"KSSDstrain type number: {kssdstrain_type_num}")
    print(f"NMI: {nmi_str}")
    print("#############################")

    os.remove(MLST_file)
    os.remove(KSSDstain_file)

    if out_handle is not None:
        row = [
            species,
            str(len(sample_MLST)),
            str(len(sample_placement_id)),
            str(len(common_samples)),
            str(mlst_type_num),
            str(kssdstrain_type_num),
            nmi_str,
        ]
        out_handle.write("\t".join(row) + "\n")
    

if __name__ == "__main__":
    select_species = [
        "acinetobacter_baumannii",
        "listeria_monocytogenes",
        "streptococcus_pyogenes",
        "campylobacterd_jejuni",
        "streptococcus_pneumoniae",
    ]

    save_dir = "KSSDstrain_MLST_compare_results"
    os.makedirs(save_dir, exist_ok=True)
    out_tsv = f"{save_dir}/KSSDstrain_MLST_NMI_summary.tsv"
    
    with open(out_tsv, "w") as fh:
        header = [
            "Species",
            "MLST samples",
            "KSSDstrain samples",
            "Common samples",
            "MLST type number",
            "KSSDstrain type number",
            "NMI",
        ]
        fh.write("\t".join(header) + "\n")
        for species in select_species:
            remove_MLST_undefined(species)
            calculate_nmi(species, out_handle=fh)

