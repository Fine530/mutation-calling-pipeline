import os
import glob
import subprocess
import sys
import shutil

# ================= Configuration =================
STAR_BIN = "STAR"
GENOME_INDEX = ""  # star reference file with gtf
GTF = ""       # human reference gene
INPUT_DIR = ""   # input of trimming file
OUTPUT_DIR = ""   # output path
THREADS = ""     # depend on your own server
# =================================================

def check_star_env():
    if shutil.which(STAR_BIN) is None:
        print("ERROR: 'STAR' command not found.")
        sys.exit(1)
    if not os.path.exists(os.path.join(GENOME_INDEX, "SAindex")):
        print(f"ERROR: No STAR index found at {GENOME_INDEX}.")
        sys.exit(1)
    print("Environment check passed.")

def run_star_2pass(r1_in, r2_in, sample_id, sample_outdir):
    os.makedirs(sample_outdir, exist_ok=True)
    out_prefix  = os.path.join(sample_outdir, f"{sample_id}.")
    temp_prefix = os.path.join(sample_outdir, f"{sample_id}.temp.")
    sj_file     = f"{temp_prefix}SJ.out.tab"
    final_bam   = f"{out_prefix}Aligned.sortedByCoord.out.bam"

    if os.path.exists(final_bam):
        print(f"Skipping {sample_id} (already aligned)")
        return

    # --- Pass 1: Junction Discovery ---
    print(f"  [Pass 1] Junction discovery: {sample_id}")
    pass1_cmd = [
        STAR_BIN,
        "--runThreadN",                     THREADS,
        "--genomeDir",                      GENOME_INDEX,
        "--sjdbGTFfile",                    GTF,
        "--readFilesIn",                    r1_in, r2_in,
        "--readFilesCommand",               "zcat",
        "--outSAMtype",                     "None",
        "--outFileNamePrefix",              temp_prefix,
        "--alignSJoverhangMin",             "8",       # Requires sufficient and reliable read support on both sides of a novel splice junction 
        "--alignSJDBoverhangMin",           "1",       # If the splice junction is already present in the annotation database, STAR can apply lower overhang require 1 bp.
        "--outFilterMismatchNoverReadLmax", "0.04",    
    ]
    subprocess.run(pass1_cmd, check=True)

    # --- Pass 2: Final Alignment ---
    print(f"  [Pass 2] Final alignment: {sample_id}")
    pass2_cmd = [
        STAR_BIN,
        "--runThreadN",                     THREADS,
        "--genomeDir",                      GENOME_INDEX,
        "--sjdbGTFfile",                    GTF,
        "--readFilesIn",                    r1_in, r2_in,
        "--readFilesCommand",               "zcat",
        "--sjdbFileChrStartEnd",            sj_file,
        "--outSAMtype",                     "BAM", "SortedByCoordinate",   # which type of file you want to get
        "--outFileNamePrefix",              out_prefix,
        "--outSAMunmapped",                 "Within",
        "--outFilterType",                  "BySJout",
        "--outFilterMismatchNoverReadLmax", "0.04",
        "--outSAMattributes",               "NH", "HI", "AS", "NM", "MD",  # Remian alignemnt tag
        "--quantMode",                      "GeneCounts",     # Read counts file 
    ]
    subprocess.run(pass2_cmd, check=True)

    # --- Cleanup Pass 1 temporary files ---
    for f in glob.glob(f"{temp_prefix}*"):
        if os.path.isdir(f):
            shutil.rmtree(f)
        else:
            os.remove(f)

def run_batch():
    check_star_env()

    r1_files = sorted(glob.glob(os.path.join(INPUT_DIR, "*_R1_trimmed.fastq.gz")))

    if not r1_files:
        print(f"ERROR: No trimmed R1 files found in {INPUT_DIR}")
        sys.exit(1)

    print(f"--- Alignment started for {len(r1_files)} samples ---")

    for r1_in in r1_files:
        r2_in = r1_in.replace("_R1_trimmed.fastq.gz", "_R2_trimmed.fastq.gz")
        if not os.path.exists(r2_in):
            print(f"WARNING: Skipping {os.path.basename(r1_in)} — R2 not found.")
            continue
        sample_id = os.path.basename(r1_in).replace("_R1_trimmed.fastq.gz", "")
        sample_outdir = os.path.join(OUTPUT_DIR, sample_id)
        run_star_2pass(r1_in, r2_in, sample_id, sample_outdir)

    print("--- All samples finished ---")

if __name__ == "__main__":
    run_batch()