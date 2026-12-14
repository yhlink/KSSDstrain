import os
import shutil
import tarfile
import lzma


def decompress_asm_tar_xz(file_path):
    current_directory = os.getcwd()
    with lzma.open(file_path, 'rb') as f_in:
        with tarfile.open(fileobj=f_in, mode='r') as tar:
            tar.extractall(path=current_directory)


def download_sig_data(input_file):
    filenames = []
    with open(input_file, 'r') as f:
        lines = f.readlines()
        for line in lines:
            filenames.append(line.strip())
    for i in range(len(filenames)):
        url = f'https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/assembly/{filenames[i]}'
        print(f'Download {url}...')
        command = f'wget -c {url} --no-check-certificate'
        os.system(command)


def download_mul_data(input_file):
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
            command = f'wget -c {url} --no-check-certificate'
            os.system(command)


def download_tar_dustbin_data(input_file):
    filenames = []
    with open(input_file, 'r') as f:
        lines = f.readlines()
        for line in lines:
            filenames.append(line.strip())

    for i in range(len(filenames)):
        url = f'https://ftp.ebi.ac.uk/pub/databases/AllTheBacteria/Releases/0.2/assembly/{filenames[i]}'
        print(f'Download {url}...')
        command = f'wget -c {url} --no-check-certificate'
        os.system(command)

    dustbin_folder = 'dustbin'
    if not os.path.exists(dustbin_folder):
        os.mkdir(dustbin_folder)

    for i in range(1, 60):
        if i <= 9:
            source_filename = f'dustbin__0{i}.asm.tar.xz'
            source_folder = f'dustbin__0{i}'
        else:
            source_filename = f'dustbin__{i}.asm.tar.xz'
            source_folder = f'dustbin__{i}'
        print('tar...')
        decompress_asm_tar_xz(source_filename)
        os.remove(source_filename)

        if os.path.exists(source_folder):
            for file in os.listdir(source_folder):
                source_file_path = os.path.join(source_folder, file)
                target_file_path = os.path.join(dustbin_folder, file)
                print(f'Merge {file} from {source_folder} to {dustbin_folder}')
                shutil.copy(source_file_path, target_file_path)
        else:
            print(f'{source_folder} is not exist!')
        shutil.rmtree(source_folder)

if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description="Download AllTheBacteria assembly data")
    parser.add_argument("--sig_file", default="sig.txt")
    parser.add_argument("--mul_file", default="mul.txt")
    parser.add_argument("--dustbin_file", default="dustbin.txt")
    args = parser.parse_args()

    download_sig_data(args.sig_file)
    download_mul_data(args.mul_file)
    download_tar_dustbin_data(args.dustbin_file)

