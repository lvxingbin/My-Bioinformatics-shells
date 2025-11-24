import os
from goatools.obo_parser import GODag
from goatools.base import download_go_basic_obo

# --- Configuration ---
INPUT_FILE = "B:\ResearchDatas\CheQian\GO\out.emapper.annotations.GO.txt"
OUTPUT_FILE = "B:\ResearchDatas\CheQian\GO\gene_go_annotated.tsv"
OBO_FILE = "B:\ResearchDatas\go-basic.obo" # File will be downloaded if not present
# ---

# Download go-basic.obo if not present
if not os.path.exists(OBO_FILE):
    print(f"Downloading {OBO_FILE}...")
    download_go_basic_obo(OBO_FILE, loading_bar=True)
else:
    print(f"Using existing {OBO_FILE}")

# Load the Gene Ontology DAG
print("Loading GO DAG...")
try:
    go_dag = GODag(OBO_FILE)
    print(f"GO DAG loaded with {len(go_dag)} terms.")
except Exception as e:
    print(f"Error loading GO DAG from {OBO_FILE}: {e}")
    print("Please ensure the OBO file is valid or delete it to re-download.")
    exit(1)

print(f"Processing {INPUT_FILE}...")

try:
    with open(INPUT_FILE, 'r') as infile, open(OUTPUT_FILE, 'w') as outfile:
        # Write header
        outfile.write("Gene_ID\tGO_ID\tGO_Term\tGO_Namespace\n")

        processed_count = 0
        error_count = 0
        for line in infile:
            line = line.strip()
            if not line or '\t' not in line:
                if line: # Avoid printing for completely empty lines
                     print(f"Skipping malformed line: '{line}'")
                continue # Skip empty or malformed lines

            try:
                gene_id, go_id = line.split('\t', 1)
                go_id = go_id.strip() # Ensure no extra whitespace
            except ValueError:
                print(f"Skipping malformed line (no tab?): '{line}'")
                continue

            # Look up the GO ID in the DAG
            go_term_obj = go_dag.get(go_id) # Use get() for safer access

            if go_term_obj:
                term_name = go_term_obj.name
                namespace = go_term_obj.namespace
                # Write output
                outfile.write(f"{gene_id}\t{go_id}\t{term_name}\t{namespace}\n")
                processed_count += 1
            else:
                # Handle cases where GO ID is not found or is obsolete without an alt_id
                print(f"Warning: GO ID '{go_id}' not found in {OBO_FILE} (associated with {gene_id}). It might be obsolete or invalid.")
                #outfile.write(f"{gene_id}\t{go_id}\t<NotFound>\t<NotFound>\n")
                error_count +=1


except FileNotFoundError:
    print(f"Error: Input file '{INPUT_FILE}' not found.")
    exit(1)
except Exception as e:
     print(f"An unexpected error occurred during processing: {e}")
     exit(1)

print("\nProcessing complete.")
print(f"Processed {processed_count} entries successfully.")
if error_count > 0:
    print(f"Could not find GO information for {error_count} entries (marked as <NotFound>).")
print(f"Results saved to {OUTPUT_FILE}")