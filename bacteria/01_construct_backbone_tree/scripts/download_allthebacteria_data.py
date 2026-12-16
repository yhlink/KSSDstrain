import os
import shutil
import tarfile
import lzma


def decompress_asm_tar_xz(file_path, out_dir):
    with lzma.open(file_path, 'rb') as f_in:
        with tarfile.open(fileobj=f_in, mode='r') as tar:
            tar.extractall(path=out_dir)


def download_sig_data(input_file, out_dir):
    filenames = []
    with open(input_file, 'r') as f:
        lines = f.readlines()
        for line in lines:
            filenames.append(line.strip())
    for i in range(len(filenames)):
        url = f'https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/assembly/{filenames[i]}'
        print(f'Download {url}...')
        command = f'wget -c {url} --no-check-certificate -P {out_dir}'
        os.system(command)


def download_mul_data(input_file, out_dir):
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

    for i in range(len(filenames)):
        sub_list = filenames[i]
        n = len(sub_list)
        for j in range(n):
            url = f'https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/assembly/{sub_list[j]}'
            print(f'Download {url}...')
            command = f'wget -c {url} --no-check-certificate -P {out_dir}'
            os.system(command)


def download_tar_dustbin_data(input_file, out_dir):
    filenames = []
    with open(input_file, 'r') as f:
        lines = f.readlines()
        for line in lines:
            filenames.append(line.strip())

    for i in range(len(filenames)):
        url = f'https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/assembly/{filenames[i]}'
        print(f'Download {url}...')
        command = f'wget -c {url} --no-check-certificate -P {out_dir}'
        os.system(command)

    for i in range(1, 60):
        if i <= 9:
            source_filename = os.path.join(out_dir, f'dustbin__0{i}.asm.tar.xz')
            source_folder = os.path.join(out_dir, f'dustbin__0{i}')
        else:
            source_filename = os.path.join(out_dir, f'dustbin__{i}.asm.tar.xz')
            source_folder = os.path.join(out_dir, f'dustbin__{i}')
        print('tar...')
        decompress_asm_tar_xz(source_filename, out_dir)
        os.remove(source_filename)

        if os.path.exists(source_folder):
            for file in os.listdir(source_folder):
                source_file_path = os.path.join(source_folder, file)
                target_file_path = os.path.join(out_dir, file)
                print(f'Merge {file} from {source_folder} to {out_dir}')
                shutil.copy(source_file_path, target_file_path)

            shutil.rmtree(source_folder)
        else:
            print(f'{source_folder} does not exist!')


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description="Download AllTheBacteria assembly data")
    parser.add_argument("--sig_file", default="../data/sig.txt")
    parser.add_argument("--mul_file", default="../data/mul.txt")
    parser.add_argument("--dustbin_file", default="../data/dustbin.txt")
    parser.add_argument("--output", default="../data")
    args = parser.parse_args()

    sig_output = f'{args.output}/sig'
    mul_output = f'{args.output}/mul'
    dustbin_output = f'{args.output}/dustbin'
    os.makedirs(sig_output, exist_ok=True)
    os.makedirs(mul_output, exist_ok=True)
    os.makedirs(dustbin_output, exist_ok=True)
    download_sig_data(args.sig_file, sig_output)
    download_mul_data(args.mul_file, mul_output)
    download_tar_dustbin_data(args.dustbin_file, dustbin_output)
