import os
import shutil
import zipfile
from pathlib import Path
import csv
import json

'''
wget https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/linux-amd64/datasets
chmod +x datasets
'''

kssd_path = '/home/yanghang/public_kssd/kssd'
kssd3_path = '/home/yanghang/KSSD3/bin/kssd3'


def rename_mat(mat_file):
    with open(mat_file, 'r') as f:
        lines = f.readlines()

    first_line_elements = lines[0].strip().split()
    new_first_line_elements = [element.split('/')[-1].replace('.fa', '') for element in first_line_elements]
    new_first_line = "\t" + "\t".join(new_first_line_elements) + "\n"

    new_lines = [new_first_line] + lines[1:]

    with open(mat_file, 'w', encoding='utf-8') as new_file:
        new_file.writelines(new_lines)


def place_isolate(data_dir, results_dir):
    os.makedirs(results_dir, exist_ok=True)

    accession_biosample = {}
    with open(f'{data_dir}/pathogen_isolates_cleaned.tsv', "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            accession_biosample[row['Assembly']] = row['BioSample']

    species_list = []
    with open(f'{data_dir}/species.txt', 'r') as f:
        lines = f.readlines()
        for line in lines:
            parts = line.split()
            if len(parts) > 1:
                species_list.append(parts[0])

    for accession, biosample in accession_biosample.items():
        os.makedirs(biosample, exist_ok=True)

        zip_file = f"{accession}.zip"
        extract_dir = Path(accession)

        os.system(f'./datasets download genome accession {accession} --filename {accession}.zip')

        os.makedirs(extract_dir, exist_ok=True)

        try:
            with zipfile.ZipFile(zip_file, "r") as z:
                z.extractall(extract_dir)
        except:
            if os.path.exists(zip_file):
                os.remove(zip_file)
            if os.path.exists(extract_dir):
                shutil.rmtree(extract_dir)
            if os.path.exists(biosample):
                shutil.rmtree(biosample)
            continue

        for fna_file in extract_dir.rglob("*.fna"):
            dst_path = f"{biosample}/{biosample}.fna"
            shutil.copy(fna_file, dst_path)

        if os.path.exists(zip_file):
            os.remove(zip_file)

        if os.path.exists(extract_dir):
            shutil.rmtree(extract_dir)

        if os.path.exists(f'{biosample}/{biosample}.fna'):
            # sketch
            qry_sketch = f'{biosample}_sketch'
            cmd = f'{kssd_path} dist -L {data_dir}/L3K10.shuf -o {qry_sketch} {biosample}'
            os.system(cmd)

            # search
            cmd = f'{kssd_path} dist -r {data_dir}/markerdb.gtdbr214_L3K10_sketch -o {qry_sketch}_distout -N 20 {qry_sketch}'
            os.system(cmd)
            with open(f'{qry_sketch}_distout/distance.out') as f:
                lines = f.readlines()
                if len(lines) >= 2:
                    gtdbr214_species = lines[1].strip().split('\t')[1]
                    gtdbr214_species = gtdbr214_species[gtdbr214_species.find('_') + 1:]

            if os.path.exists(f'{qry_sketch}_distout'):
                shutil.rmtree(f'{qry_sketch}_distout')

            allthebacteria_species = gtdbr214_species.lower().replace(' ', '*').replace('_', '').replace('*', '_')
            print(gtdbr214_species, allthebacteria_species)
            if allthebacteria_species in species_list:
                ref_sketch = f'../../../01_construct_backbone_tree/results/allthebacteria/{allthebacteria_species}/{allthebacteria_species}_filter_sketch'
                ref_tree = f'../../../01_construct_backbone_tree/results/allthebacteria/{allthebacteria_species}/{allthebacteria_species}.newick'

                mat_file = f"{biosample}.mat"
                cmd = f'{kssd3_path} matrix -q {ref_sketch} -r {qry_sketch} -m 0 -o {mat_file} -p 30'
                os.system(cmd)
                rename_mat(mat_file)

                save_dir = f'{results_dir}'
                os.makedirs(save_dir, exist_ok=True)
                # os.makedirs(f'{save_dir}/jplaces', exist_ok=True)
                # os.makedirs(f'{save_dir}/logs', exist_ok=True)
                # jplace_file = f"{save_dir}/jplaces/{biosample}.jplace"
                # apples_log = f"{save_dir}/logs/{biosample}.log"

                jplace_file = f"{biosample}.jplace"
                apples_log = f"{biosample}.log"

                cmd = f'run_apples.py -d {mat_file} -t {ref_tree} -T 30 -o {jplace_file} > {apples_log} 2>&1'
                os.system(cmd)

                placement_error_list = []
                with open(apples_log, 'r') as f2:
                    lines = f2.readlines()
                    if len(lines) > 1:
                        for line in lines[:-1]:
                            error_info = line.strip()
                            pos_slash = error_info.find('/')
                            pos_dot_fa = error_info.find('.fna')
                            error_sample = error_info[pos_slash + 1: pos_dot_fa]
                            placement_error_list.append(error_sample)

                if len(placement_error_list) == 1 and placement_error_list[0] == biosample:
                    if os.path.exists(biosample):
                        shutil.rmtree(biosample)
                    if os.path.exists(qry_sketch):
                        shutil.rmtree(qry_sketch)
                    if os.path.exists(mat_file):
                        os.remove(mat_file)
                    if os.path.exists(jplace_file):
                        os.remove(jplace_file)
                    if os.path.exists(apples_log):
                        os.remove(apples_log)
                    if os.path.exists(ref_sketch + '/mco.0'):
                        os.remove(ref_sketch + '/mco.0')
                        print(f'remove {ref_sketch} + /mco.0')
                    if os.path.exists(ref_sketch + '/mcofiles.stat'):
                        os.remove(ref_sketch + '/mcofiles.stat')
                        print(f'remove {ref_sketch} + /mcofiles.stat')
                    if os.path.exists(ref_sketch + '/mco.index.0'):
                        os.remove(ref_sketch + '/mco.index.0')
                        print(f'remove {ref_sketch} + /mco.index.0')
                    continue

                with open(jplace_file, 'r', encoding='utf-8') as f3:
                    content = f3.read()
                    json_placement_data = json.loads(content)
                    placement_data = json_placement_data['placements']
                    placements = placement_data[0]
                    placement_id = placements['p'][0][0]
                    likelihood = placements['p'][0][1]
                    like_weight_ratio = placements['p'][0][2]
                    distal_length = placements['p'][0][3]
                    pendant_length = placements['p'][0][4]
                    print(biosample, placement_id)
                    with open(f'{save_dir}/KSSDstrain_{allthebacteria_species}_placement_id.txt', 'a') as f4:
                        f4.write(
                            f'{biosample}\t{allthebacteria_species}\t{gtdbr214_species}\t{placement_id}\t{likelihood}\t{like_weight_ratio}\t{distal_length}\t{pendant_length}\n')

                if os.path.exists(mat_file):
                    os.remove(mat_file)
                if os.path.exists(jplace_file):
                    os.remove(jplace_file)
                if os.path.exists(apples_log):
                    os.remove(apples_log)

                if os.path.exists(ref_sketch + '/mco.0'):
                    os.remove(ref_sketch + '/mco.0')
                    print(f'remove {ref_sketch} + /mco.0')
                if os.path.exists(ref_sketch + '/mcofiles.stat'):
                    os.remove(ref_sketch + '/mcofiles.stat')
                    print(f'remove {ref_sketch} + /mcofiles.stat')
                if os.path.exists(ref_sketch + '/mco.index.0'):
                    os.remove(ref_sketch + '/mco.index.0')
                    print(f'remove {ref_sketch} + /mco.index.0')

            if os.path.exists(biosample):
                shutil.rmtree(biosample)
            if os.path.exists(qry_sketch):
                shutil.rmtree(qry_sketch)


if __name__ == '__main__':
    data_dir = '.../../../data'
    results_dir = '../results'
    place_isolate(data_dir, results_dir)
    # ./datasets download genome accession GCA_000026705.1 --filename GCA_000026705.1.zip

