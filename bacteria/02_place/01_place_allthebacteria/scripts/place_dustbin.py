import os
import shutil
import tarfile
import lzma
import pandas as pd


def decompress_asm_tar_xz(file_path):
    current_directory = os.getcwd()
    with lzma.open(file_path, 'rb') as f_in:
        with tarfile.open(fileobj=f_in, mode='r') as tar:
            tar.extractall(path=current_directory)


def build_sample_dict_from_txt(file_path):
    result_dict = {}
    with open(file_path, 'r', encoding='utf-8') as f:
        lines = f.readlines()
        for line in lines[1:]:
            parts = line.strip().split('\t')
            if len(parts) == 4:
                key = parts[0]
                value = (parts[1], parts[2], parts[3])
                result_dict[key] = value
    return result_dict


def remove_no_info_sample(data_dir, source_dir):
    sample_info_dicts = build_sample_dict_from_txt(f'{data_dir}/allthebacteria_sample_info_country.txt')
    sample_files = os.listdir(source_dir)
    total = 0
    for sample_file in sample_files:
        file_path = os.path.join(source_dir, sample_file)
        biosample = os.path.splitext(sample_file)[0]

        if biosample not in sample_info_dicts.keys():
            total += 1
            print(f'remove {file_path}...')
            os.remove(file_path)
    print(f'remove {total} samples')


def place_dustbin(data_dir, dustbin_path, results_dir):
    species_list = []
    with open(f'{data_dir}/species.txt', 'r') as f:
        lines = f.readlines()
        for line in lines:
            parts = line.split()
            if len(parts) > 1:
                species_list.append(parts[0])

    data = pd.read_csv(f'{data_dir}/sample2species2file.tsv', sep='\t')
    samples = data.iloc[:, 0]
    species_names = data.iloc[:, 1]
    folders = data.iloc[:, 2]

    species_fasta_dict = {}
    for i in range(len(folders)):
        if 'dustbin' in folders[i]:
            species = species_names[i]
            if species in species_list:
                if species not in species_fasta_dict:
                    species_fasta_dict[species] = [samples[i] + '.fa']
                else:
                    species_fasta_dict[species].append(samples[i] + '.fa')

    for species in species_list:
        if species in species_fasta_dict.keys():
            qrys_dst_dir_path = f"{species}_qrys"
            os.makedirs(qrys_dst_dir_path, exist_ok=True)

            use_sets = []
            if os.path.exists(f'{data_dir}/allthebacteria/{species}/{species}.list'):
                with open(f'{data_dir}/allthebacteria/{species}/{species}.list', 'r', encoding='utf-8') as file:
                    for line in file:
                        line = line.strip()
                        if line:
                            parts = line.split('\t')
                            use_sets.append(parts[1].split('/')[-1])
            print(use_sets[:10])

            data = pd.read_csv(f'{data_dir}/hq_set.removed_samples.tsv', sep='\t')
            uh_list = list(data.iloc[:, 0])
            uh_sets = []
            for x in uh_list:
                uh_sets.append(x + '.fa')
            print(uh_sets[:10])

            use_uh_sets = use_sets + uh_sets

            qrys_files = species_fasta_dict[species]
            for file in qrys_files:
                if file not in use_uh_sets:
                    source_file_path = os.path.join(dustbin_path, file)
                    target_file_path = os.path.join(qrys_dst_dir_path, file)
                    shutil.copy(source_file_path, target_file_path)
            remove_no_info_sample(data_dir, qrys_dst_dir_path)

            if len(os.listdir(qrys_dst_dir_path)) > 0:
                jplace_txt = f"KSSDstrain_{species}_placement_id.txt"

                os.system(
                    f'python scripts/kssdstrain.py --species_dir {data_dir}/allthebacteria/{species} --genomes_dir {qrys_dst_dir_path} --jplace_txt {jplace_txt} --threads 30')

                species_results_dir = f'{results_dir}/{species}'
                os.makedirs(species_results_dir, exist_ok=True)

                os.system(f'mv {jplace_txt} {species_results_dir}')

                os.system(f'mv {species}.jplace {species_results_dir}')
                os.system(f'mv {species}.log {species_results_dir}')

            if os.path.exists(qrys_dst_dir_path):
                shutil.rmtree(qrys_dst_dir_path)


if __name__ == '__main__':
    data_dir = '../../data'
    dustbin_path = '../../data/dustbin'
    results_dir = 'results'
    place_dustbin(data_dir, dustbin_path, results_dir)

