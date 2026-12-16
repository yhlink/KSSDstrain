import os
import shutil
import tarfile
import lzma
import pandas as pd
import random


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


def place_mul(data_dir, mul_path, results_dir):
    filenames = []
    current_group = []
    with open(f'{data_dir}/mul.txt', 'r') as f:
        for line in f:
            line = line.strip()
            if line:
                parts = line.split()
                current_group.append(parts[0])
            else:
                filenames.append(current_group)
                current_group = []
    if current_group:
        filenames.append(current_group)

    species_list = []
    with open(f'{data_dir}/species.txt', 'r') as f:
        lines = f.readlines()
        for line in lines:
            parts = line.split()
            if len(parts) > 1:
                species_list.append(parts[0])

    for i in range(len(filenames)):
        sub_list = filenames[i]
        n = len(sub_list)
        if n > 60:
            sub_list = random.sample(sub_list, 60)
        n = len(sub_list)

        species = sub_list[0].split('__')[0]
        if species in species_list:
            if os.path.exists(f'{results_dir}/{species}/KSSDstrain_{species}_placement_id.txt'):
                continue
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

            for j in range(n):
                filename = sub_list[j]
                shutil.copy(os.path.join(mul_path, filename), './')
                print(f'{filename} tar...')
                decompress_asm_tar_xz(filename)
                os.remove(filename)

                directory = filename.split('.asm.tar.xz')[0]
                print(f'{filename} extract...')
                files = os.listdir(directory)
                for file in files:
                    if file not in use_uh_sets:
                        source_file_path = os.path.join(directory, file)
                        target_file_path = os.path.join(qrys_dst_dir_path, file)
                        shutil.copy(source_file_path, target_file_path)
                remove_no_info_sample(data_dir, qrys_dst_dir_path)
                if os.path.exists(directory):
                    shutil.rmtree(directory)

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
    mul_path = '../../data/mul'
    results_dir = 'results'
    place_mul(data_dir, mul_path, results_dir)

