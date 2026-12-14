import os
import random
import shutil
import tarfile
import lzma
import pandas as pd

def decompress_asm_tar_xz(file_path):
    current_directory = os.getcwd()
    with lzma.open(file_path, 'rb') as f_in:
        with tarfile.open(fileobj=f_in, mode='r') as tar:
            tar.extractall(path=current_directory)


def sampling(source_dir, target_dir, sample_size=50000):
    if not os.path.exists(source_dir):
        print(f"Error: Source directory {source_dir} does not exist")
        return

    all_files = [f for f in os.listdir(source_dir) if os.path.isfile(os.path.join(source_dir, f))]
    total_files = len(all_files)

    if total_files <= sample_size:
        print(f"Only {total_files} files in source, copying all to {target_dir}")
        os.rename(source_dir, target_dir)
    else:
        print(f"Sampling {sample_size} files from {total_files} available")
        files_to_copy = random.sample(all_files, sample_size)
        os.makedirs(target_dir, exist_ok=True)
        for filename in files_to_copy:
            src_path = os.path.join(source_dir, filename)
            dst_path = os.path.join(target_dir, filename)
            shutil.copy(src_path, dst_path)

        print(f"Successfully copied {len(files_to_copy)} files to {target_dir}")


def construct_backbone_tree(species, threshold):
    import kssdtree
    genome_files = f'{species}_50000'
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
    parser.add_argument("--input_file", default="../../data/mul.txt")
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

    filenames = []
    current_group = []
    with open(input_file, 'r') as f:
        lines = f.readlines()
        for line in lines:
            line = line.strip()
            if line:
                current_group.append(line)
            else:
                filenames.append(current_group)
                current_group = []
    if current_group:
        filenames.append(current_group)

    data = pd.read_csv('../../data/hq_set.removed_samples.tsv', sep='\t')
    uh_sets = list(data.iloc[:, 0].astype(str) + '.fa')
    print(uh_sets[:10])

    for i in range(len(filenames)):
        sub_list = filenames[i]
        n = len(sub_list)
        if n > 30:
            sub_list = random.sample(sub_list, 30)
        n = len(sub_list)
        species = sub_list[0].split('__')[0]
        if os.path.exists(f'{parent_dir}/{species}/{species}.newick'):
            print(f'{species} exist.')
            continue

        dst_dir_path = f"{species}_all"
        if not os.path.exists(dst_dir_path):
            os.makedirs(dst_dir_path, exist_ok=True)

        sampling_dst_dir_path = f"{species}_50000"
        for j in range(n):

            shutil.copy(f'../../data/mul/{sub_list[j]}', './')

            print(f'{sub_list[j]} tar...')
            decompress_asm_tar_xz(sub_list[j])
            os.remove(sub_list[j])

            directory = sub_list[j].split('.')[0]
            print(f'{directory} QC...')
            samples = os.listdir(directory)
            qc_samples = [sample for sample in samples if sample not in uh_sets]

            for sample in qc_samples:
                source_file_path = os.path.join(directory, sample)
                target_file_path = os.path.join(dst_dir_path, sample)
                print(f'merge {sample} from {directory} to {dst_dir_path}')
                shutil.copy(source_file_path, target_file_path)
            print(f'remove {directory}...')
            shutil.rmtree(directory)

        sampling(dst_dir_path, sampling_dst_dir_path)
        print(f'remove {dst_dir_path}...')
        if os.path.exists(dst_dir_path):
            shutil.rmtree(dst_dir_path)

        print(f'Construct {species} backbone tree...')
        construct_backbone_tree(species, threshold)

        if os.path.exists(sampling_dst_dir_path):
            shutil.rmtree(sampling_dst_dir_path)

