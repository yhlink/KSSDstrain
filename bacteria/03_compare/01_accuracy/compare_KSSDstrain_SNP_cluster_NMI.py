import csv
import os
from sklearn.metrics import normalized_mutual_info_score

def calculate_nmi(species, out_handle=None):
    sample_snp_cluster = {}
    snp_cluster_file = f"{species}_snp_cluster.tsv"
    with open(snp_cluster_file, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row['Assembly'] != '' and row['SNP cluster'] != '':
                sample = row['Assembly']
                snp_cluster = row['SNP cluster']
                if sample not in sample_snp_cluster:
                    sample_snp_cluster[sample] = snp_cluster

    sample_placement_id = {}
    KSSDstain_file = f"KSSDstrain_{species}_placement_id.txt"
    with open(KSSDstain_file, 'r') as f:
        lines = f.readlines()
        for line in lines:
            parts = line.strip().split('\t')
            if len(parts) < 2:
                continue
            sample = parts[0].split('/')[-1]
            placement_id = parts[1]
            if sample not in sample_placement_id:
                sample_placement_id[sample] = placement_id

    common_samples = sorted(set(sample_snp_cluster) & set(sample_placement_id))

    snp_cluster_labels = [sample_snp_cluster[sample] for sample in common_samples]
    kssdstrain_labels = [sample_placement_id[sample] for sample in common_samples]

    save_dir = "KSSDstrain_SNP_cluster_compare_results"
    os.makedirs(save_dir, exist_ok=True)
    out_txt = f"{save_dir}/{species}_KSSDstrain_SNP_cluster.txt"
    with open(out_txt, "w", encoding="utf-8") as f:
        f.write("Sample\tSNP cluster\tKSSDstrain(Placement ID)\n")
        for sample in common_samples:
            f.write(f"{sample}\t{sample_snp_cluster[sample]}\t{sample_placement_id[sample]}\n")

    if common_samples:
        nmi = normalized_mutual_info_score(snp_cluster_labels, kssdstrain_labels)
        nmi_str = f"{nmi:.4f}"
    else:
        nmi = None
        nmi_str = "NA"

    snp_cluster_type_num = len(set(snp_cluster_labels))
    kssdstrain_type_num = len(set(kssdstrain_labels))

    print("#############################")
    print(f"Species: {species}")
    print(f"SNP cluster samples: {len(sample_snp_cluster)}")
    print(f"KSSDstrain samples: {len(sample_placement_id)}")
    print(f"Common samples: {len(common_samples)}")
    print(f"SNP cluster type number: {snp_cluster_type_num}")
    print(f"KSSDstrain type number: {kssdstrain_type_num}")
    print(f"NMI: {nmi_str}")
    print("#############################")

    if out_handle is not None:
        row = [
            species,
            str(len(sample_snp_cluster)),
            str(len(sample_placement_id)),
            str(len(common_samples)),
            str(snp_cluster_type_num),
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

    save_dir = "KSSDstrain_SNP_cluster_compare_results"
    os.makedirs(save_dir, exist_ok=True)
    out_tsv = f"{save_dir}/KSSDstrain_SNP_cluster_NMI_summary.tsv"

    with open(out_tsv, "w") as fh:
        header = [
            "Species",
            "SNP cluster samples",
            "KSSDstrain samples",
            "Common samples",
            "SNP cluster type number",
            "KSSDstrain type number",
            "NMI",
        ]
        fh.write("\t".join(header) + "\n")
        for species in select_species:
            calculate_nmi(species, out_handle=fh)

