# scripts/cuffdiffget.py
import sys
import math
import logging

# Setup logging to capture potential errors (Snakemake directs stderr here via log directive)
logging.basicConfig(filename=snakemake.log[0], level=logging.INFO,
                    format='%(asctime)s %(levelname)s: %(message)s')

# Get parameters from Snakemake
diff_file = snakemake.input.diff_file
output_file = snakemake.output.filtered_table
fc_thresh = abs(snakemake.params.fold_change_threshold) # Ensure positive threshold
q_thresh = snakemake.params.q_value_threshold

logging.info(f"Processing {diff_file}")
logging.info(f"Log2FC threshold: {fc_thresh}, Q-value threshold: {q_thresh}")

try:
    with open(diff_file, 'r') as infile, open(output_file, 'w') as outfile:
        outfile.write('geneID\tsample1\tsample2\tvalue_1\tvalue_2\tlog2(fold_change)\tp_value\tq_value\tStatus\n')
        header = True
        line_num = 0
        processed_count = 0
        for line in infile:
            line_num += 1
            if header:
                header = False
                continue
            line = line.strip()
            if not line:
                continue

            fields = line.split('\t')
            # Cuffdiff gene_exp.diff should have 14 columns
            if len(fields) != 14:
                logging.warning(f"Skipping malformed line {line_num}: Expected 14 fields, got {len(fields)}. Line: '{line}'")
                continue

            try:
                # Extract relevant fields (using 0-based indexing)
                gene_id = fields[2]         # gene
                sample1 = fields[4]         # sample_1
                sample2 = fields[5]         # sample_2
                val1_str = fields[7]        # value_1
                val2_str = fields[8]        # value_2
                log2fc_str = fields[9]      # log2(fold_change)
                pval_str = fields[11]       # p_value
                qval_str = fields[12]       # q_value
                significant = fields[13]   # significant (yes/no)

                # Convert numeric values, handling potential non-numeric entries
                try:
                    log2fc = float(log2fc_str) if log2fc_str not in ['inf', '-inf', 'NA', 'nan'] else (math.inf if log2fc_str == 'inf' else (-math.inf if log2fc_str == '-inf' else None))
                except ValueError:
                    log2fc = None
                    logging.warning(f"Line {line_num}: Could not convert log2fc '{log2fc_str}' to float.")

                try:
                    qval = float(qval_str) if qval_str not in ['NA', 'nan'] else None
                except ValueError:
                    qval = None
                    logging.warning(f"Line {line_num}: Could not convert qvalue '{qval_str}' to float.")

                # Determine status
                status = "Ns" # Not significant by default
                if significant == 'yes' and qval is not None and qval <= q_thresh and log2fc is not None:
                     if log2fc >= fc_thresh:
                         status = "Up"
                     elif log2fc <= -fc_thresh:
                         status = "Down"

                # Write output line
                out_line_parts = [
                    gene_id, sample1, sample2, val1_str, val2_str,
                    log2fc_str, pval_str, qval_str, status
                ]
                outfile.write('\t'.join(out_line_parts) + '\n')
                processed_count += 1

            except IndexError:
                 logging.error(f"Line {line_num}: Error parsing fields. Line: '{line}'")
            except Exception as e:
                 logging.error(f"Line {line_num}: Unexpected error processing line '{line}'. Error: {e}")

    logging.info(f"Finished processing. Wrote {processed_count} lines to {output_file}.")

except Exception as e:
     # Log any major errors (e.g., file not found)
     logging.exception(f"Fatal error processing {diff_file}: {e}")
     sys.exit(1) # Signal failure to Snakemake