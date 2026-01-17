import os
import subprocess
import sys
import pandas as pd
import shutil

# ========= CONFIG =========
DATA_DIR = "data"
REF_FASTA = os.path.join(DATA_DIR, "GRCh38_genome.fna")
GTF_ORIG = "gencode.v38.annotation.gtf"
GTF_FIXED = "gencode_refseq.gtf"
HISAT2_INDEX = os.path.join("hisat2_index", "hg38")
BAM_FILE = "aligned_sorted.bam"
COUNT_FILE = "featurecounts_output/counts.txt"
NORM_FILE = "normalization_output/normalized_counts.csv"
SIGNATURE_FILE = "signature_output/gene_signature.txt"

def run_cmd(cmd):
    print(f"\n▶️ Running command:\n   {cmd}")
    result = subprocess.run(cmd, shell=True)
    if result.returncode != 0:
        sys.exit(f"❌ Command failed: {cmd}")
    print("✅ Completed\n")

def ensure_dir(path):
    os.makedirs(path, exist_ok=True)

def rename_gtf_chromosomes():
    if os.path.exists(GTF_FIXED):
        print("🔹 Skipping GTF chromosome renaming (already done)")
        return
    print("🔁 Renaming chromosomes in GTF...")
    chr_map = {
        "chr1": "NC_000001.11", "chr2": "NC_000002.12", "chr3": "NC_000003.12",
        "chr4": "NC_000004.12", "chr5": "NC_000005.10", "chr6": "NC_000006.12",
        "chr7": "NC_000007.14", "chr8": "NC_000008.11", "chr9": "NC_000009.12",
        "chrX": "NC_000023.11", "chrY": "NC_000024.10", "chrM": "NC_012920.1"
    }
    with open(GTF_ORIG, 'r') as infile, open(GTF_FIXED, 'w') as outfile:
        for line in infile:
            for k, v in chr_map.items():
                line = line.replace(k, v)
            outfile.write(line)
    print(f"✅ Chromosomes renamed in GTF saved to: {GTF_FIXED}")

def fastqc(fq1, fq2, trimmed=False):
    tag = "fastqc_trimmed_output" if trimmed else "fastqc_output"
    ensure_dir(tag)
    fq1_report = os.path.join(tag, os.path.basename(fq1).replace(".fastq", "_fastqc.html"))
    fq2_report = os.path.join(tag, os.path.basename(fq2).replace(".fastq", "_fastqc.html"))
    if os.path.exists(fq1_report) and os.path.exists(fq2_report):
        print(f"🔹 Skipping FastQC ({'trimmed' if trimmed else 'raw'}) (already done)")
        return
    run_cmd(f"fastqc {fq1} {fq2} -o {tag}")

def trim_reads(fq1, fq2):
    if os.path.exists("trimmed_1_paired.fastq") and os.path.exists("trimmed_2_paired.fastq"):
        print("🔹 Skipping trimming (already done)")
        return
    run_cmd(
        f"trimmomatic PE -phred33 {fq1} {fq2} "
        "trimmed_1_paired.fastq trimmed_1_unpaired.fastq "
        "trimmed_2_paired.fastq trimmed_2_unpaired.fastq "
        "ILLUMINACLIP:/opt/trimmomatic/adapters/TruSeq3-PE.fa:2:30:10 "
        "LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36"
    )

def build_index():
    if all(os.path.exists(f"{HISAT2_INDEX}.{i}.ht2") for i in range(1, 9)):
        print("🔹 Skipping HISAT2 index build (already done)")
        return
    ensure_dir(os.path.dirname(HISAT2_INDEX))
    run_cmd(f"hisat2-build {REF_FASTA} {HISAT2_INDEX}")

def align():
    if os.path.exists(BAM_FILE):
        print("🔹 Skipping alignment (already done)")
        return
    run_cmd(f"hisat2 -x {HISAT2_INDEX} -1 trimmed_1_paired.fastq -2 trimmed_2_paired.fastq -S aligned.sam")
    run_cmd("samtools view -bS aligned.sam > aligned.bam")
    run_cmd("samtools sort aligned.bam -o aligned_sorted.bam")
    run_cmd("samtools index aligned_sorted.bam")
    os.remove("aligned.sam")
    os.remove("aligned.bam")

def quantify():
    ensure_dir("featurecounts_output")
    if os.path.exists(COUNT_FILE):
        print("🔹 Skipping quantification (already done)")
        return
    run_cmd(f"featureCounts -T 2 -p -a {GTF_FIXED} -g gene_id -o {COUNT_FILE} {BAM_FILE}")

def normalize():
    if os.path.exists(NORM_FILE):
        print("🔹 Skipping normalization (already done)")
        return
    ensure_dir("normalization_output")
    df = pd.read_csv(COUNT_FILE, sep='\t', comment='#', index_col=0)
    counts = df.iloc[:, 5:]
    if counts.shape[1] == 0:
        sys.exit("❌ No sample columns found in featureCounts output.")
    norm = counts.iloc[:, 0] / counts.iloc[:, 0].sum() * 1e6
    norm = norm.reset_index()
    norm.columns = ['Gene', 'TPM']
    norm.to_csv(NORM_FILE, index=False)
    print(f"✅ Normalized counts saved to {NORM_FILE}")

def gene_signature():
    if os.path.exists(SIGNATURE_FILE):
        print("🔹 Skipping signature generation (already done)")
        return SIGNATURE_FILE
    ensure_dir("signature_output")
    df = pd.read_csv(NORM_FILE)
    top = df.sort_values(by="TPM", ascending=False).head(100)
    with open(SIGNATURE_FILE, 'w') as f:
        for gene in top["Gene"]:
            f.write(f"{gene}\n")
    print(f"✅ Gene signature written to {SIGNATURE_FILE}")
    return SIGNATURE_FILE

def query_cmap(sig_file):
    print("🔍 Top genes in signature for CMap query:")
    with open(sig_file) as f:
        print("".join(f.readlines()[:10]))

def cleanup_temp_files():
    for f in [
        "trimmed_1_unpaired.fastq", "trimmed_2_unpaired.fastq",
        "featurecounts_output/counts.txt.summary"
    ]:
        if os.path.exists(f):
            os.remove(f)
            print(f"🧹 Removed {f}")
    for folder in ["fastqc_output", "fastqc_trimmed_output"]:
        if os.path.exists(folder):
            shutil.rmtree(folder)
            print(f"🧹 Removed {folder}")

def main():
    fq1 = os.path.join(DATA_DIR, "SRR8261578_1.fastq")
    fq2 = os.path.join(DATA_DIR, "SRR8261578_2.fastq")

    fastqc(fq1, fq2)
    trim_reads(fq1, fq2)
    fastqc("trimmed_1_paired.fastq", "trimmed_2_paired.fastq", trimmed=True)
    build_index()
    align()
    rename_gtf_chromosomes()
    quantify()
    normalize()
    sig_file = gene_signature()
    query_cmap(sig_file)
    cleanup_temp_files()
    print(f"\n🎉 Pipeline complete. Gene signature saved at: {sig_file}")

if __name__ == "__main__":
    main()
