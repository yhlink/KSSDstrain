import argparse


def main(triangle_mtx, genome_list):
    data = []
    column_names = []
    with open(triangle_mtx, 'r') as file:
        for line in file:
            values = line.strip().split()
            column_names.append(values[0])
    print(len(column_names))
    with open(triangle_mtx, 'r') as file:
        for line in file:
            values = line.strip().split()
            data_row = [float(val) if float(val) == 2.0 else None for val in values[1:]]
            if len(data_row) < len(column_names):
                for i in range(len(column_names) - len(data_row)):
                    data_row.append(None)
            data.append(data_row)

    def count_non_zero_elements(row_or_column):
        count = 0
        for element in row_or_column:
            if element is not None:
                count += 1
        return count

    error_rows = []
    error_columns = []

    for i, row in enumerate(data):
        if count_non_zero_elements(row) >= 2:
            error_rows.append(column_names[i])

    for j in range(len(data[0])):
        column = [data[i][j] for i in range(len(data))]
        if count_non_zero_elements(column) >= 2:
            error_columns.append(column_names[j])

    print("error_rows: ", error_rows)
    print("error_columns: ", error_columns)
    errors = []
    for x in error_rows:
        errors.append(x)
    for x in error_columns:
        errors.append(x)
    lst = list(set(errors))
    print("errors: ", lst)

    result_lines = []
    with open(genome_list, 'r') as file:
        lines = file.readlines()
        for line in lines:
            elements = line.split()
            if len(elements) == 2 and elements[1] in lst:
                new_line = "0\t\tNULL\t" + elements[-1]
                result_lines.append(new_line)
            else:
                result_lines.append(line.strip())

    with open(genome_list, 'w') as file:
        for line in result_lines:
            file.write(line + '\n')


if __name__ == '__main__':
    # python deal_infinite_2.py -m test.mtx -l test.list
    parser = argparse.ArgumentParser()
    parser.add_argument('--genome_mtx', "-m", type=str, required=True, help='genome distance matrix')
    parser.add_argument('--genome_list', "-l", type=str, required=True, help='genome list')
    args = parser.parse_args()
    genome_mtx = args.genome_mtx
    genome_list = args.genome_list
    # print(genome_mtx)
    # print(genome_list)
    main(genome_mtx, genome_list)
