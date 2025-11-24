import sys
def process_line(line, file_out):
    fields = line.strip().split('\t')
    if fields[-1] == 'yes' and float(fields[-2]) <= 0.05:
        fold_change = float(fields[9])
        status = 'Up' if fold_change >= 0.58 else 'Down' if fold_change <= -0.58 else 'NS'
        file_out.write('\t'.join(fields[2:10] + fields[-3:-1] + [status]) + '\n')

def main(input_file, output_file):
    with open(output_file, 'w') as o:
        o.write('geneID\tsample1\tsample2\tvalue_1\tvalue_2\tlog2(fold_change)\tp-value\tq-value\n')
        with open(input_file) as f:
            for line in f:
                if not line.startswith('test_id'):
                    process_line(line, o)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])