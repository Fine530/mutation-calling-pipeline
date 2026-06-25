import subprocess
import os
import sys
import shutil
import glob

# ================================================= CONFIG =============================================
INPUT_DIR = ""            # The fastq file
OUTPUT_DIR = ""           # Output path

ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"                           # Depend on your adapter
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"
# ======================================================================================================

def process_all_samples():
    search_pattern = os.path.join(INPUT_DIR, "*_R1.fastq.gz")
    r1_files = glob.glob(search_pattern)

    if not r1_files:
        print(f"ERROR: No R1 files found in: {INPUT_DIR}")
        return

    print(f"--- Found {len(r1_files)} samples to process ---")

    for r1_path in sorted(r1_files):
        r2_path = r1_path.replace("_R1.fastq.gz", "_R2.fastq.gz")
        if os.path.exists(r2_path):
            run_trimming(r1_path, r2_path)
        else:
            print(f"WARNING: Skipping {os.path.basename(r1_path)} — R2 file not found.")

def run_trimming(r1_in, r2_in):
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    sample_name = os.path.basename(r1_in).replace("_R1.fastq.gz", "")
    r1_out   = os.path.join(OUTPUT_DIR, f"{sample_name}_R1_trimmed.fastq.gz")
    r2_out   = os.path.join(OUTPUT_DIR, f"{sample_name}_R2_trimmed.fastq.gz")
    log_file = os.path.join(OUTPUT_DIR, f"{sample_name}_cutadapt_report.txt")

    if os.path.exists(r1_out) and os.path.exists(r2_out):
        print(f"Skipping {sample_name} (output files already exist)")
        return

    command = [
        "cutadapt",
        "-j", "0",              # How many threads you want to use
        "-a", ADAPTER_R1,
        "-A", ADAPTER_R2,
        "-q", "20",             # Remove the low quality base
        "-m", "36",             # Remove the reads less than 36bp
        "-U", "3",              # Remove the Read2 3' end 3 bp artifact reads
        "--trim-n",
        "-o", r1_out,
        "-p", r2_out,
        r1_in, r2_in
    ]

    print(f"Processing: {sample_name}...")

    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        with open(log_file, "w") as f:
            f.write(result.stdout)
        print(f"Done: {sample_name}")

    except subprocess.CalledProcessError as e:
        print(f"ERROR for {sample_name}:\n{e.stderr}")
        for f in [r1_out, r2_out]:
            if os.path.exists(f):
                os.remove(f)

if __name__ == "__main__":
    if shutil.which("cutadapt") is None:
        print("ERROR: 'cutadapt' not found.")
        sys.exit(1)

    process_all_samples()
    print("--- All samples finished! ---")