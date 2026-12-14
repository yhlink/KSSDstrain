import os
import shutil
import json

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


def createMatrix(distout, filename):
    qrys = []
    refs = []
    dists = []
    with open(f'{distout}/distance.out', 'r') as file:
        lines = file.readlines()
        for line in lines:
            parts = line.split()
            if '.fq' in parts[0]:
                if '/' in parts[0]:
                    qry = parts[0].split('/')[-1].split('.fq')[0]
                else:
                    qry = parts[0].split('.fq')[0]
            elif '.fastq' in parts[0]:
                if '/' in parts[0]:
                    qry = parts[0].split('/')[-1].split('.fastq')[0]
                else:
                    qry = parts[0].split('.fastq')[0]
            elif '.fq.gz' in parts[0]:
                if '/' in parts[0]:
                    qry = parts[0].split('/')[-1].split('.fq.gz')[0]
                else:
                    qry = parts[0].split('.fq.gz')[0]
            elif '.fastq.gz' in parts[0]:
                if '/' in parts[0]:
                    qry = parts[0].split('/')[-1].split('.fastq.gz')[0]
                else:
                    qry = parts[0].split('.fastq.gz')[0]
            elif '.fa' in parts[0]:
                if '/' in parts[0]:
                    qry = parts[0].split('/')[-1].split('.fa')[0]
                else:
                    qry = parts[0].split('.fa')[0]
            elif '.fasta' in parts[0]:
                if '/' in parts[0]:
                    qry = parts[0].split('/')[-1].split('.fasta')[0]
                else:
                    qry = parts[0].split('.fasta')[0]
            else:
                qry = parts[0]

            if '.fa' in parts[1]:
                if '/' in parts[1]:
                    ref = parts[1].split('/')[-1].split('.fa')[0]
                else:
                    ref = parts[1].split('.fa')[0]
            elif '.fasta' in parts[1]:
                if '/' in parts[1]:
                    ref = parts[1].split('/')[-1].split('.fasta')[0]
                else:
                    ref = parts[1].split('.fasta')[0]
            else:
                ref = parts[1]
            dist = parts[4]
            qrys.append(qry)
            refs.append(ref)
            dists.append(dist)
    qrys = qrys[1:]
    refs = refs[1:]
    dists = dists[1:]
    qrys_set = list(set(qrys))
    refs_set = list(set(refs))
    distance_matrix = {}
    for q in qrys_set:
        distance_matrix[q] = {}
        for r in refs_set:
            distance_matrix[q][r] = None
    for q, r, d in zip(qrys, refs, dists):
        distance_matrix[q][r] = d
    if os.path.exists(filename):
        os.remove(filename)
    with open(filename, 'w') as output_file:
        output_file.write("\t".join([""] + refs_set) + "\n")
        for q in qrys_set:
            row = [q] + [distance_matrix[q][r] for r in refs_set]
            output_file.write("\t".join(map(str, row)) + "\n")


def place(species_dir, genomes_dir, jplace_txt, threads):
    species = species_dir.split('/')[-1]
    genomes = genomes_dir.split('/')[-1]
    ref_sketch = f'{species_dir}/{species}_filter_sketch'
    ref_tree = f'{species_dir}/{species}.newick'

    qry_sketch = f'{genomes}_sketch'
    mat_file = f"{genomes}.mat"

    jplace_file = f"{species}.jplace"
    apples_log = f"{species}.log"

    cmd = f'{kssd_path} dist -L ../../../data/L3K10.shuf -p {threads} -o {qry_sketch} {genomes_dir}'
    os.system(cmd)

    cmd = f'{kssd3_path} matrix -q {ref_sketch} -r {qry_sketch} -m 0 -o {mat_file} -p {threads}'
    os.system(cmd)
    rename_mat(mat_file)

    cmd = f'run_apples.py -d {mat_file} -t {ref_tree} -T {threads} -o {jplace_file} > {apples_log} 2>&1'
    os.system(cmd)

    with open(jplace_file, 'r', encoding='utf-8') as f2:
        content = f2.read()
        json_placement_data = json.loads(content)
        placements = json_placement_data['placements']
        for i in range(len(placements)):
            biosample = placements[i]['n'][0]
            placement_id = placements[i]['p'][0][0]
            likelihood = placements[i]['p'][0][1]
            like_weight_ratio = placements[i]['p'][0][2]
            distal_length = placements[i]['p'][0][3]
            pendant_length = placements[i]['p'][0][4]
            biosample = biosample.split('/')[-1].replace('.fna', '').replace('.fa', '')

            print(biosample, placement_id)
            data_field = [biosample, str(placement_id), str(likelihood), str(like_weight_ratio), str(distal_length),
                          str(pendant_length)]

            with open(jplace_txt, "a") as f3:
                f3.writelines("\t".join(data_field) + "\n")

    if os.path.exists(mat_file):
        os.remove(mat_file)
    if os.path.exists(qry_sketch):
        shutil.rmtree(qry_sketch)
    if os.path.exists(ref_sketch + '/mco.0'):
        os.remove(ref_sketch + '/mco.0')
        print(f'remove {ref_sketch} + /mco.0')
    if os.path.exists(ref_sketch + '/mcofiles.stat'):
        os.remove(ref_sketch + '/mcofiles.stat')
        print(f'remove {ref_sketch} + /mcofiles.stat')
    if os.path.exists(ref_sketch + '/mco.index.0'):
        os.remove(ref_sketch + '/mco.index.0')
        print(f'remove {ref_sketch} + /mco.index.0')

    


if __name__ == "__main__":
    '''
    python kssdstrain.py --species_dir ../../../01_construct_backbone_tree/results/allthebacteria/acinetobacter_baumannii --genomes_dir acinetobacter_baumannii_qrys --jplace_txt acinetobacter_baumannii_placement_id.txt --threads 30
    '''
    import argparse

    parser = argparse.ArgumentParser(description="")
    parser.add_argument("--species_dir", "-s", required=True, help="")
    parser.add_argument("--genomes_dir", "-g", required=True, help="")
    parser.add_argument("--jplace_txt", "-j", required=True, help="")
    parser.add_argument("--threads", "-t", required=True, help="")
    args = parser.parse_args()

    species_dir = args.species_dir
    genomes_dir = args.genomes_dir
    jplace_txt = args.jplace_txt
    threads = args.threads
    print(species_dir, genomes_dir, jplace_txt, threads)
    place(species_dir, genomes_dir, jplace_txt, threads)

