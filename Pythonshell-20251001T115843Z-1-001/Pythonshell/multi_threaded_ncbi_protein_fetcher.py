import sys
import time
import threading
import concurrent.futures
import os
import random # For jitter in backoff
import signal # For graceful shutdown
import logging # For better logging
from urllib.error import URLError, HTTPError # More specific error types
from http.client import RemoteDisconnected # Another potential network error
from Bio import Entrez
from Bio.Entrez.Parser import CorruptedXMLError # Specific parsing error

# --- Configuration ---
INPUT_FILE = "nrid.txt"
OUTPUT_FILE = "output_with_names_threaded.tsv"
EMAIL = "lv.xingbin@outlook.com" # REPLACE with your actual email
API_KEY = "68ce41653b22634379e65fee3f17608a1f08" # Your NCBI API key

# NCBI Rate Limits: 10 req/sec with API key
# Let's be slightly more conservative to avoid hitting hard limits
RATE_LIMIT = 9 if API_KEY else 2.5 # Slightly lower than max
TARGET_INTERVAL = 1.0 / RATE_LIMIT

MAX_WORKERS = 8 # Reduced worker count

# Retry Configuration
MAX_RETRIES = 5
INITIAL_RETRY_DELAY = 1.5 # Slightly increased initial delay
BACKOFF_FACTOR = 2
MAX_RETRY_DELAY = 60
# --- End Configuration ---

# --- Logging Setup ---
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(threadName)s - %(message)s',
    handlers=[
        logging.FileHandler("ncbi_fetch.log"), # Log to a file
        logging.StreamHandler(sys.stdout)      # Also log to console
    ]
)
# --- End Logging Setup ---


# Shared resources
request_lock = threading.Lock()
last_request_time = [time.monotonic()] # Use monotonic for intervals
write_lock = threading.Lock() # Lock for writing to the output file
shutdown_event = threading.Event() # Flag for graceful shutdown

# Always tell NCBI who you are
Entrez.email = EMAIL
if API_KEY:
    Entrez.api_key = API_KEY

def rate_limit_wait():
    """Enforces rate limit before a request."""
    with request_lock:
        current_time = time.monotonic()
        elapsed = current_time - last_request_time[0]
        wait_time = TARGET_INTERVAL - elapsed
        if wait_time > 0:
            # logging.debug(f"Rate limiting: Waiting {wait_time:.3f}s") # Optional: Verbose logging
            time.sleep(wait_time)
        last_request_time[0] = time.monotonic() # Use monotonic() for setting time too

def fetch_name(original_id, nr_id):
    """
    Fetches the protein name for a given NR ID from NCBI Protein database.
    Returns a tuple: (original_id, nr_id, protein_name)
    Handles rate limiting, retries, and errors. Checks shutdown_event.
    """
    if shutdown_event.is_set():
        logging.warning(f"Shutdown signal received before starting fetch for {nr_id} (Orig: {original_id}). Skipping.")
        return original_id, nr_id, "<Skipped:Shutdown>"

    if not nr_id:
        logging.warning(f"Empty NR ID provided for Original ID: {original_id}")
        return original_id, nr_id, "<NameNotFound: EmptyInputID>"

    protein_name = "<NameNotFound>" # Default
    current_delay = INITIAL_RETRY_DELAY

    for attempt in range(MAX_RETRIES):
        if shutdown_event.is_set():
             logging.warning(f"Shutdown signal received during retry for {nr_id} (Orig: {original_id}, Attempt {attempt+1}). Aborting fetch.")
             return original_id, nr_id, "<Aborted:Shutdown>"

        # --- Rate Limiting (applied before each attempt) ---
        rate_limit_wait()
        # --- End Rate Limiting ---

        try:
            # The actual Entrez request
            # logging.debug(f"Attempt {attempt+1}/{MAX_RETRIES}: Fetching {nr_id} (Orig: {original_id})")
            handle = Entrez.esummary(db="protein", id=nr_id, retmode="xml", rettype="docsum")
            summaries = Entrez.read(handle)
            handle.close()

            if summaries and len(summaries) > 0:
                record = summaries[0]
                if 'Title' in record and record['Title']:
                    protein_name = record['Title']
                    # logging.debug(f"Success fetching {nr_id} (Orig: {original_id})")
                    return original_id, nr_id, protein_name # Success
                else:
                    protein_name = "<NameNotFound: NoTitleField>"
                    logging.warning(f"'Title' field missing/empty for {nr_id} (Orig ID: {original_id}). Recording as such.")
                    return original_id, nr_id, protein_name # Record failure and stop retrying
            else:
                 protein_name = "<NameNotFound: NoSummaryFound>"
                 logging.warning(f"No summary found for {nr_id} (Orig ID: {original_id}). May be invalid/obsolete.")
                 return original_id, nr_id, protein_name # Record failure and stop retrying

        except HTTPError as e:
            error_message = f"HTTPError {e.code}: {e.reason}"
            logging.error(f"Error fetching {nr_id} (Orig ID: {original_id}, Attempt {attempt+1}/{MAX_RETRIES}): {error_message}")
            protein_name = f"<ErrorFetching: HTTP{e.code}>" # Simplified error code
            if e.code == 400 or "invalid uid" in str(e).lower() or "bad request" in str(e).lower():
                 logging.warning(f"Detected likely permanent ID error (HTTP {e.code}) for {nr_id}. Stopping retries.")
                 protein_name = "<ErrorFetching: InvalidID_HTTP400>"
                 return original_id, nr_id, protein_name # Stop retrying for bad requests
            # For other HTTP errors (like 5xx server errors), continue retrying

        except (URLError, RemoteDisconnected, ConnectionError, CorruptedXMLError) as e:
            error_type = type(e).__name__
            logging.error(f"Error fetching/parsing {nr_id} (Orig ID: {original_id}, Attempt {attempt+1}/{MAX_RETRIES}): {error_type} - {e}")
            protein_name = f"<ErrorFetching: {error_type}>"
            # These are usually transient, so continue retrying

        except Exception as e:
            error_type = type(e).__name__
            error_message = str(e)
            logging.exception(f"Generic error fetching/parsing {nr_id} (Orig ID: {original_id}, Attempt {attempt+1}/{MAX_RETRIES}): {error_type} - {error_message}") # Use logging.exception to include traceback
            protein_name = f"<ErrorFetching: Generic_{error_type}>"
            if "invalid uid" in error_message.lower():
                 logging.warning(f"Detected likely permanent ID error (generic exc) for {nr_id}. Stopping retries.")
                 protein_name = "<ErrorFetching: InvalidID_Generic>"
                 return original_id, nr_id, protein_name # Record specific error and stop retrying
            # Assume potentially transient otherwise and continue retrying

        # --- Apply Backoff Delay if not the last attempt and no success ---
        if attempt < MAX_RETRIES - 1:
            sleep_time = min(current_delay + random.uniform(0, 0.5), MAX_RETRY_DELAY)
            logging.info(f"Retrying {nr_id} (Orig ID: {original_id}, Attempt {attempt+1}/{MAX_RETRIES} failed). Waiting {sleep_time:.2f}s...")
            time.sleep(sleep_time)
            current_delay *= BACKOFF_FACTOR
        else:
             logging.error(f"Failed to fetch {nr_id} (Orig ID: {original_id}) after {MAX_RETRIES} attempts. Last error state: {protein_name}")


    # If loop completes after all retries failed
    return original_id, nr_id, protein_name # Return the last recorded error message

def handle_shutdown(signum, frame):
    """Signal handler for SIGINT and SIGTERM."""
    logging.warning(f"Shutdown signal ({signal.Signals(signum).name}) received. Telling threads to stop...")
    shutdown_event.set()
    # Don't exit immediately, let the main loop handle cleanup

# --- Main Execution ---
if __name__ == "__main__":
    # Register signal handlers
    signal.signal(signal.SIGINT, handle_shutdown)
    signal.signal(signal.SIGTERM, handle_shutdown)

    logging.info(f"Script starting. Processing {INPUT_FILE} -> {OUTPUT_FILE}")
    logging.info(f"Using {MAX_WORKERS} worker threads.")
    logging.info(f"NCBI Rate Limit: {RATE_LIMIT:.1f} req/sec (Interval: {TARGET_INTERVAL:.3f}s)")
    logging.info(f"Retries: {MAX_RETRIES}, Initial Delay: {INITIAL_RETRY_DELAY}s, Backoff: x{BACKOFF_FACTOR}, Max Delay: {MAX_RETRY_DELAY}s")

    processed_ids = set()
    output_needs_header = not os.path.exists(OUTPUT_FILE) or os.path.getsize(OUTPUT_FILE) == 0

    # --- Resume Logic: Read existing output file ---
    if not output_needs_header:
        logging.info(f"Output file '{OUTPUT_FILE}' found. Reading processed IDs to resume...")
        try:
            with open(OUTPUT_FILE, 'r', encoding='utf-8') as outfile_read:
                # Check header more carefully
                header_line = next(outfile_read, "").strip()
                if "Original_ID\tNR_Accession\tProtein_Name" not in header_line:
                     logging.warning(f"Output file '{OUTPUT_FILE}' exists but has missing/incorrect header. Will be treated as new/overwritten if empty, or appended to if not.")
                     # If file has content but bad header, we might append garbage.
                     # Safer option: Treat as invalid and start fresh? Or force append?
                     # Current logic will append if size > 0. Let's keep it but be aware.
                     output_needs_header = (os.path.getsize(OUTPUT_FILE) == 0) # Only add header if truly empty

                for line_num, line in enumerate(outfile_read, 2): # Start line count from 2
                    try:
                        parts = line.strip().split('\t')
                        if len(parts) >= 1 and parts[0]:
                            processed_ids.add(parts[0])
                        # else: # Avoid logging every blank/malformed line in large files
                        #    if line.strip(): logging.warning(f"Could not parse Original_ID from line {line_num} in existing output: {line.strip()}")
                    except Exception as e:
                         logging.warning(f"Error parsing line {line_num} in existing output file: {line.strip()} - {e}")

            if processed_ids:
                logging.info(f"Found {len(processed_ids)} previously processed Original_IDs (including failures). Will skip these.")
            else:
                logging.info("Existing output file found, but no processable IDs read. Will append (or write header if file was empty).")

        except Exception as e:
            logging.error(f"Error reading existing output file '{OUTPUT_FILE}': {e}. Starting fresh.", exc_info=True)
            processed_ids.clear()
            output_needs_header = True

    # --- Read Input File, Skipping Processed IDs ---
    tasks_to_process = []
    total_input_lines = 0
    skipped_count = 0
    try:
        logging.info(f"Reading input file: {INPUT_FILE}")
        with open(INPUT_FILE, 'r') as infile:
            for line_num, line in enumerate(infile, 1):
                total_input_lines += 1
                line = line.strip()
                if not line:
                    continue
                if shutdown_event.is_set():
                    logging.warning("Shutdown signal received while reading input file. Stopping input read.")
                    break

                try:
                    parts = line.split('\t', 2)
                    if len(parts) >= 2:
                        original_id, nr_id = parts[0], parts[1].strip()
                        if not original_id:
                             logging.warning(f"Skipping line {line_num} in input: Missing Original_ID. Content: {line}")
                             continue
                        if original_id in processed_ids:
                            skipped_count += 1
                            continue
                        if not nr_id:
                            logging.warning(f"Input line {line_num} has Original_ID '{original_id}' but empty NR_Accession. Adding task with empty NR_ID.")
                        tasks_to_process.append((original_id, nr_id))
                    else:
                         logging.warning(f"Skipping malformed line {line_num} in input: Needs at least two tab-separated values. Content: {line}")
                except Exception as e:
                    logging.error(f"Error processing input line {line_num}: {line} - {e}")
                    continue

    except FileNotFoundError:
        logging.error(f"Input file '{INPUT_FILE}' not found.")
        sys.exit(1)
    except Exception as e:
        logging.error(f"Error reading input file '{INPUT_FILE}': {e}", exc_info=True)
        sys.exit(1)

    logging.info(f"Read {total_input_lines} lines from input. Found {skipped_count} already processed. {len(tasks_to_process)} new tasks to run.")

    if not tasks_to_process and not shutdown_event.is_set():
        logging.info("No new tasks to process.")
        sys.exit(0)
    elif not tasks_to_process and shutdown_event.is_set():
        logging.info("No new tasks were queued before shutdown signal.")
        sys.exit(0)


    # --- Process New Tasks & Write Results Immediately ---
    processed_count = 0
    error_count = 0
    total_tasks = len(tasks_to_process)
    start_time = time.time()

    try:
        # Open output file in append mode ('a')
        with open(OUTPUT_FILE, 'a', encoding='utf-8') as outfile:
            # Write header only if needed (new file or empty existing file)
            if output_needs_header:
                logging.info(f"Writing header to new/empty file: {OUTPUT_FILE}")
                outfile.write("Original_ID\tNR_Accession\tProtein_Name\n")
                outfile.flush() # Ensure header is written immediately
                output_needs_header = False # Prevent writing header again

            logging.info(f"Starting thread pool executor with {MAX_WORKERS} workers...")
            with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS, thread_name_prefix='Fetcher') as executor:
                # Submit tasks only if shutdown hasn't been signaled yet
                if not shutdown_event.is_set():
                    future_to_task = {executor.submit(fetch_name, task[0], task[1]): task for task in tasks_to_process}
                else:
                    logging.warning("Shutdown signaled before submitting tasks to executor.")
                    future_to_task = {} # No tasks to submit


                logging.info(f"Submitted {len(future_to_task)} tasks to executor. Waiting for results...")
                for future in concurrent.futures.as_completed(future_to_task):
                    if shutdown_event.is_set():
                        # If shutdown is signaled, we might still process futures already completed,
                        # but we should try to stop waiting for new ones.
                        # Note: `as_completed` might yield remaining completed futures even after shutdown.
                        logging.info("Shutdown detected in 'as_completed' loop. Processing remaining completed tasks...")
                        # We could `future.cancel()` here, but it's unreliable for running tasks.
                        # Let's just process what finishes quickly and rely on fetch_name checking the flag.

                    task_info = future_to_task[future] # Get original input (original_id, nr_id)
                    try:
                        result_tuple = future.result() # (original_id, nr_id, protein_name)
                        res_original_id, res_nr_id, res_protein_name = result_tuple

                        # --- Write result immediately ---
                        with write_lock:
                            outfile.write(f"{res_original_id}\t{res_nr_id}\t{res_protein_name}\n")
                            outfile.flush() # Crucial for resuming!
                        # --------------------------------

                        # Add to processed set *after* successful write might be slightly safer
                        # but adding based on task submission helps skip faster on restart.
                        # Let's stick to adding in the initial read phase.

                        # Increment counters
                        processed_count += 1
                        if "<ErrorFetching" in res_protein_name or "<NameNotFound" in res_protein_name or "<Skipped" in res_protein_name or "<Aborted" in res_protein_name:
                             error_count += 1


                    except Exception as e:
                        # This catches errors *within the future processing itself* or if future.result() raises something unexpected
                        logging.error(f"Critical error processing future for task {task_info}: {e}", exc_info=True)
                        error_count += 1
                        processed_count += 1 # Count it as processed (attempted)
                        # Write failure state to file
                        with write_lock:
                           outfile.write(f"{task_info[0]}\t{task_info[1]}\t<FutureProcessingError: {type(e).__name__}>\n")
                           outfile.flush()

                    # Progress Reporting
                    if processed_count % 50 == 0 or processed_count == total_tasks:
                         elapsed_time = time.time() - start_time
                         progress_percent = (processed_count / total_tasks) * 100 if total_tasks > 0 else 0
                         logging.info(f"Progress: {processed_count}/{total_tasks} ({progress_percent:.1f}%) tasks completed. Errors/Failures so far: {error_count}. Elapsed: {elapsed_time:.2f}s")

                logging.info("All submitted tasks have been processed or loop exited.")

            # End of ThreadPoolExecutor 'with' block - waits for threads by default if not shutting down
            logging.info("ThreadPoolExecutor finished.")

    except IOError as e:
         logging.error(f"IOError interacting with output file '{OUTPUT_FILE}': {e}", exc_info=True)
         sys.exit(1)
    except KeyboardInterrupt: # Catch Ctrl+C here again just in case signal handler didn't fully stop execution flow earlier
         logging.warning("KeyboardInterrupt caught in main block. Exiting.")
         shutdown_event.set() # Ensure flag is set
    except Exception as e:
         logging.error(f"An unexpected error occurred in the main processing loop: {e}", exc_info=True)
         sys.exit(1)
    finally:
        # This block executes even if errors occur or shutdown is triggered
        end_time = time.time()
        total_time = end_time - start_time
        logging.info(f"\n--- Processing Summary ---")
        logging.info(f"Input Lines: {total_input_lines}")
        logging.info(f"Skipped (already in output): {skipped_count}")
        logging.info(f"Tasks Submitted: {total_tasks}")
        logging.info(f"Tasks Processed (Attempted): {processed_count}")
        logging.info(f"Errors/Fetch Failures Recorded: {error_count}")
        logging.info(f"Total execution time for new tasks: {total_time:.2f} seconds")
        logging.info(f"Results saved/appended to {OUTPUT_FILE}")
        if shutdown_event.is_set():
            logging.warning("Script exited due to shutdown signal.")
        else:
            logging.info("Script finished normally.")

    sys.exit(0 if not shutdown_event.is_set() else 1) # Exit code 0 on normal completion, 1 if interrupted
