import os
import csv
from sklearn.metrics import normalized_mutual_info_score



def define_chewBBACA_ST(species):
    chewBBACA_file = f"chewBBACA_{species}_ST.tsv"
    new_chewBBACA_file = f"chewBBACA_{species}_ST_defined.tsv"

    if os.path.exists(new_chewBBACA_file):
        os.remove(new_chewBBACA_file)

    ST = {}
    ST_num = 1

    with open(chewBBACA_file, "r", encoding="utf-8") as infile, \
            open(new_chewBBACA_file, "w", newline="", encoding="utf-8") as outfile:
        reader = csv.reader(infile, delimiter="\t")
        writer = csv.writer(outfile, delimiter="\t")

        header = next(reader)
        selected_col_names = header[1:]
        writer.writerow(["FILE", "ST"] + selected_col_names)

        for row in reader:
            if not row:
                continue
            sample = row[0]
            alleles = tuple(row[1:])

            if alleles not in ST:
                ST[alleles] = ST_num
                ST_num += 1

            current_ST = ST[alleles]
            writer.writerow([sample, current_ST] + list(alleles))

    print(f"{species}: {len(ST)} STs")
    print(f"Output: {new_chewBBACA_file}")


def calculate_nmi(species, out_handle=None):
    sample_chewBBACA = {}
    chewBBACA_file = f'chewBBACA_{species}_ST_defined.tsv'
    with open(chewBBACA_file, 'r') as f:
        lines = f.readlines()
        for line in lines[1:]:
            parts = line.strip().split('\t')
            if len(parts) < 3:
                continue
            sample = parts[0]
            ST = parts[1]
            if sample not in sample_chewBBACA:
                sample_chewBBACA[sample] = ST

    sample_placement_id = {}
    KSSDstain_file = f"KSSDstrain_{species}_placement_id.txt"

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

    common_samples = sorted(set(sample_chewBBACA) & set(sample_placement_id))

    chewbbaca_labels = [sample_chewBBACA[sample] for sample in common_samples]
    kssdstrain_labels = [sample_placement_id[sample] for sample in common_samples]

    save_dir = "KSSDstrain_chewBBACA_compare_results"
    os.makedirs(save_dir, exist_ok=True)
    out_txt = f"{save_dir}/{species}_KSSDstrain_chewBBACA.txt"
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("Sample\tchewBBACA(ST)\tKSSDstrain(Placement ID)\n")
        for sample in common_samples:
            f.write(f"{sample}\t{sample_chewBBACA[sample]}\t{sample_placement_id[sample]}\n")

    if common_samples:
        nmi = normalized_mutual_info_score(chewbbaca_labels, kssdstrain_labels)
        nmi_str = f"{nmi:.4f}"
    else:
        nmi = None
        nmi_str = "NA"

    chewbbaca_type_num = len(set(chewbbaca_labels))
    kssdstrain_type_num = len(set(kssdstrain_labels))

    print("#############################")
    print(f"Species: {species}")
    print(f"chewBBACA samples: {len(sample_chewBBACA)}")
    print(f"KSSDstrain samples: {len(sample_placement_id)}")
    print(f"Common samples: {len(common_samples)}")
    print(f"chewBBACA type number: {chewbbaca_type_num}")
    print(f"KSSDstrain type number: {kssdstrain_type_num}")
    print(f"NMI: {nmi_str}")
    print("#############################")

    if out_handle is not None:
        row = [
            species,
            str(len(sample_chewBBACA)),
            str(len(sample_placement_id)),
            str(len(common_samples)),
            str(chewbbaca_type_num),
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
    save_dir = "KSSDstrain_chewBBACA_compare_results"
    os.makedirs(save_dir, exist_ok=True)
    out_tsv = f"{save_dir}/KSSDstrain_chewBBACA_NMI_summary.tsv"

    with open(out_tsv, "w") as fh:
        header = [
            "Species",
            "chewBBACA samples",
            "KSSDstrain samples",
            "Common samples",
            "chewBBACA type number",
            "KSSDstrain type number",
            "NMI",
        ]
        fh.write("\t".join(header) + "\n")
        for species in select_species:
            define_chewBBACA_ST(species)
            calculate_nmi(species, out_handle=fh)
