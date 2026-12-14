import pandas as pd
import os
import shutil
import tarfile
import lzma
import random


def decompress_asm_tar_xz(file_path):
    current_directory = os.getcwd()
    with lzma.open(file_path, 'rb') as f_in:
        with tarfile.open(fileobj=f_in, mode='r') as tar:
            tar.extractall(path=current_directory)


def extract_samples(source_folder_path, target_folder_path, samples):
    for sample in samples:
        source_file_path = os.path.join(source_folder_path, sample)
        if os.path.exists(source_file_path):
            target_file_path = os.path.join(target_folder_path, sample)
            shutil.copy(source_file_path, target_file_path)
            print(f'Extract {sample}')
        else:
            print(f'{sample} not exist!')


def construct_backbone_tree(species, threshold):
    import kssdtree
    genome_files = f'{species}__01'
    output_sketch = f'{parent_dir}/{species}/{species}_sketch'
    output_filter_genome_list = f'{parent_dir}/{species}/{species}_genome.list'
    output_filter_mtx = f'{parent_dir}/{species}/{species}_filter.mtx'
    output_filter_sketch = f'{parent_dir}/{species}/{species}_filter_sketch'
    output_phylip = f'{parent_dir}/{species}/{species}.phylip'
    output_newick = f'{parent_dir}/{species}/{species}.newick'

    species_dir = f'{parent_dir}/{species}'
    if os.path.exists(species_dir):
        shutil.rmtree(species_dir)
    if not os.path.exists(species_dir):
        os.makedirs(species_dir)

    kssdtree.sketch(shuf_file='../../data/L3K10.shuf', genome_files=genome_files, output=output_sketch, set_opt=True)
    print('Pre...')
    command = f'{kssd3_path} matrix -q {output_sketch} -d -o {output_filter_mtx} -p 32 -e 2 -g {output_filter_genome_list}'
    os.system(command)

    if os.path.exists('genome.list'):
        os.remove('genome.list')
    command = f'{kssd3_path} set -P {output_sketch} > genome.list'
    os.system(command)

    genome_count = 0
    with open("genome.list", "r", encoding="utf-8") as f:
        genome_count = sum(1 for line in f if line.strip())
    print(genome_count)

    if os.path.exists(output_filter_genome_list):
        os.remove(output_filter_genome_list)
    if os.path.exists(output_filter_mtx):
        os.remove(output_filter_mtx)

    print(f'distance threshold: {threshold}')
    print('After..')
    # Calculate distance between genomes, filter distance < 0.001 and set infinite distance to 2
    command = f'{kssd3_path} matrix -q {output_sketch} -d -o {output_filter_mtx} -c {threshold} -p 32 -e 2 -g {output_filter_genome_list}'
    os.system(command)
    # Filter infinite distance(distance=2) between genomes
    command = f'python deal_infinite_2.py -m {output_filter_mtx} -l {output_filter_genome_list}'
    os.system(command)

    if os.path.exists(output_filter_genome_list):
        all_list = []
        removed_list = []
        with open(output_filter_genome_list, 'r') as file:
            lines = file.readlines()
            for line in lines:
                elements = line.split()
                if len(elements) == 2:
                    all_list.append(elements[1])
                else:
                    removed_list.append(elements[2])
        print(len(all_list), len(removed_list))

        if len(all_list) > max_sample_size:
            sample_list = random.sample(all_list, max_sample_size)
            print(len(sample_list))

            result_lines = []
            with open(output_filter_genome_list, 'r') as file:
                lines = file.readlines()
                for line in lines:
                    elements = line.split()
                    if len(elements) == 2 and elements[1] not in sample_list:
                        new_line = "0\t\tNULL\t" + elements[-1]
                        result_lines.append(new_line)
                    else:
                        result_lines.append(line.strip())

            with open(output_filter_genome_list, 'w') as file:
                for line in result_lines:
                    file.write(line + '\n')

        command = f'{kssd3_path} set -g {output_filter_genome_list} -o {output_filter_sketch} {output_sketch}'
        os.system(command)

        command = f'{kssd3_path} dist -o {output_filter_sketch} {output_filter_sketch}'
        os.system(command)

        kssdtree.dist(genome_sketch=output_filter_sketch, output=output_phylip, flag=0)

        if os.path.exists('genome.list'):
            os.remove('genome.list')
        command = f'{kssd3_path} set -P {output_filter_sketch} > genome.list'
        os.system(command)

        genome_count = 0
        with open("genome.list", "r", encoding="utf-8") as f:
            genome_count = sum(1 for line in f if line.strip())
        print(genome_count)

        if min_sample_size <= genome_count <= max_sample_size:
            kssdtree.build(phylip=output_phylip, output=output_newick, method='nj')

            command = f'{kssd3_path} set -P {output_filter_sketch} > {parent_dir}/{species}/{species}.list'
            os.system(command)

            with open('../results/species.txt', 'a') as f:
                f.write(f'{species}\t{genome_count}\n')
        else:
            shutil.rmtree(f'{parent_dir}/{species}')
            print(f'{species}: {genome_count} distance filtered samples (minimum required: {min_sample_size})\n')
            with open('../results/error_log.txt', 'a') as f:
                f.write(f'{species}: {genome_count} distance filtered samples (minimum required: {min_sample_size})\n')
    else:
        shutil.rmtree(f'{parent_dir}/{species}')

    if os.path.exists(output_filter_mtx):
        os.remove(output_filter_mtx)
    if os.path.exists(output_filter_genome_list):
        os.remove(output_filter_genome_list)
    if os.path.exists(output_phylip):
        os.remove(output_phylip)
    if os.path.exists(output_sketch):
        shutil.rmtree(output_sketch)
    if os.path.exists(genome_files):
        shutil.rmtree(genome_files)
    if os.path.exists('distout'):
        shutil.rmtree('distout')

    if os.path.exists(output_filter_sketch + '/mco.0'):
        os.remove(output_filter_sketch + '/mco.0')
        print(f'remove {output_filter_sketch} + /mco.0')
    if os.path.exists(output_filter_sketch + '/mcofiles.stat'):
        os.remove(output_filter_sketch + '/mcofiles.stat')
        print(f'remove {output_filter_sketch} + /mcofiles.stat')
    if os.path.exists(output_filter_sketch + '/mco.index.0'):
        os.remove(output_filter_sketch + '/mco.index.0')
        print(f'remove {output_filter_sketch} + /mco.index.0')
    if os.path.exists('genome.list'):
        os.remove('genome.list')


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description="Construct backbone tree")
    parser.add_argument("--input_file", default="../../data/dustbin")
    parser.add_argument("--min_sample_size", type=int, default=30)
    parser.add_argument("--max_sample_size", type=int, default=2000)
    parser.add_argument("--distance_threshold", type=float, default=0.001)

    args = parser.parse_args()

    input_file = args.input_file
    min_sample_size = args.min_sample_size
    max_sample_size = args.max_sample_size
    threshold = args.distance_threshold

    kssd3_path = '/home/yanghang/KSSD3/bin/kssd3'

    os.makedirs('../results', exist_ok=True)

    parent_dir = f'../results/allthebacteria'
    if not os.path.exists(parent_dir):
        os.makedirs(parent_dir)

    data = pd.read_csv('../../data/sample2species2file.tsv', sep='\t')
    col_sample = data.iloc[:, 0]
    col_species = data.iloc[:, 1]
    col_file = data.iloc[:, 2]

    print(col_species.nunique())

    species_samples = {}

    for i in range(len(col_file)):
        if 'dustbin' in col_file.iloc[i]:
            species = col_species.iloc[i]
            sample = col_sample.iloc[i] + '.fa'
            species_samples.setdefault(species, []).append(sample)

    print(len(species_samples))

    data = pd.read_csv('../../data/hq_set.removed_samples.tsv', sep='\t')
    uh_sets = list(data.iloc[:, 0].astype(str) + '.fa')
    print(uh_sets[:10])

    filtered_species_samples = {}
    for species, samples in species_samples.items():
        print('QC...')
        qc_samples = [sample for sample in samples if sample not in uh_sets]

        if len(qc_samples) >= min_sample_size:
            filtered_species_samples[species] = qc_samples
        else:
            with open('../results/error_log.txt', 'a') as f:
                f.write(f'{species}: {len(qc_samples)} QC samples (minimum required: {min_sample_size})\n')

    source_folder_path = input_file
    for species, samples in filtered_species_samples.items():
        if os.path.exists(f'{parent_dir}/{species}/{species}.newick'):
            print(f'{species} exist.')
            continue

        target_folder_path = f'{species}__01'

        if os.path.exists(target_folder_path):
            shutil.rmtree(target_folder_path)
        os.makedirs(target_folder_path)

        extract_samples(source_folder_path, target_folder_path, samples)

        print(f'Construct {species} backbone tree...')
        construct_backbone_tree(species, threshold)

