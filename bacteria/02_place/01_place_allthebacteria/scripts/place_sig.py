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


def place_sig(data_dir, sig_path, results_dir):
    filenames = []
    with open(f'{data_dir}/sig.txt', 'r') as f:
        lines = f.readlines()
        for line in lines:
            parts = line.split()
            filenames.append(parts[0])

    species_list = []
    with open(f'{data_dir}/species.txt', 'r') as f:
        lines = f.readlines()
        for line in lines:
            parts = line.split()
            if len(parts) > 1:
                species_list.append(parts[0])

    for i in range(len(filenames)):
        species = filenames[i].split('__')[0]
        if species in species_list:
            shutil.copy(os.path.join(sig_path, filenames[i]), './')
            print(f'{filenames[i]} tar...')
            decompress_asm_tar_xz(filenames[i])
            os.remove(filenames[i])

            source_dir_path = filenames[i].split('.asm.tar.xz')[0]
            qrys_dst_dir_path = f"{species}_qrys"
            os.rename(source_dir_path, qrys_dst_dir_path)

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

            qrys_files = os.listdir(qrys_dst_dir_path)
            for file in qrys_files:
                if file in use_uh_sets:
                    file_path = os.path.join(qrys_dst_dir_path, file)
                    print(f'remove {file_path}...')
                    os.remove(file_path)

            remove_no_info_sample(data_dir, qrys_dst_dir_path)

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
    sig_path = '../../data/sig'
    results_dir = 'results'
    place_sig(data_dir, sig_path, results_dir)

