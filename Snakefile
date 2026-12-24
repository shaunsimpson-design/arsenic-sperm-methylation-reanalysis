# RRBS pipeline: gestational arsenic, mouse sperm
#   experiment 1: GSE150650 / SRP261822  (samples.csv)
#   experiment 2: GSE150500 / SRP261480  (samples_exp2.csv)
# Run from the project root:
#   snakemake --cores 14                 # experiment 1
#   snakemake --cores 14 --config samples=samples_exp2.csv download=s3    # experiment 2
import csv, os

SAMPLES  = config.get("samples", "samples.csv")
DOWNLOAD = config.get("download", "sra")   # "sra" (prefetch) or "s3" (parallel HTTP)
with open(SAMPLES) as f:
    ROWS = {row["run"]: row for row in csv.DictReader(f)}
RUNS = list(ROWS)

GENOME = os.path.abspath("genome/mm10")
ALIGNED = os.path.abspath("data/aligned")
METH = os.path.abspath("data/methylation")
METH_PS = os.path.abspath("data/methylation_paperstyle")

# M-bias exclusions for the honest extraction arm. Defaults are the experiment-1
# values (C1, 151 bp reads). Experiment 2 needs ignore_3prime=3: its Read 1 ends
# sit at 98-100% methylation in SRR11785722 (83% adapter reads) and the exp-1
# two-base trim left position 99 in at 96%.
IGNORE_R2    = config.get("ignore_r2", 2)
IGNORE_3P    = config.get("ignore_3prime", 2)
IGNORE_3P_R2 = config.get("ignore_3prime_r2", 1)

rule all:
    input:
        expand("data/methylation/{run}_1_val_1_bismark_bt2_pe.bismark.cov.gz", run=RUNS),
        expand("data/methylation_paperstyle/{run}_1_val_1_bismark_bt2_pe.bismark.cov.gz", run=RUNS)

# 1. Download and convert to FASTQ (deleted after trimming)
#    default: prefetch + fasterq-dump (NCBI). experiment 2 uses download=s3.
if DOWNLOAD == "s3":
    # NCBI's public SRA bucket on AWS. prefetch throttled to ~70 KB/s and ENA
    # dropped connections; S3 sustains ~4.5 MB/s across 8 range connections
    # and is reliable, so the per-run .sra file is fetched in 16 MB ranges by
    # scripts/range_download.sh and unpacked locally by fasterq-dump.
    rule download:
        output:
            r1=temp("data/raw/{run}_1.fastq"),
            r2=temp("data/raw/{run}_2.fastq")
        params:
            url=lambda w: "https://sra-pub-run-odp.s3.amazonaws.com/sra/%s/%s" % (w.run, w.run)
        # 6: at most two samples download at once (2 x 6 <= 14), and a download
        # can overlap with one align (8 + 6 = 14).
        threads: 6
        priority: 1
        log: "logs/download/{run}.log"
        shell:
            """
            mkdir -p data/raw
            scripts/range_download.sh '{params.url}' data/raw/{wildcards.run}.sra '' 8 16 > {log} 2>&1
            fasterq-dump -e 6 -p -o data/raw/{wildcards.run} -t data/raw data/raw/{wildcards.run}.sra >> {log} 2>&1
            rm -f data/raw/{wildcards.run}.sra
            """
else:
    rule download:
        output:
            r1=temp("data/raw/{run}_1.fastq"),
            r2=temp("data/raw/{run}_2.fastq")
        threads: 14
        priority: 1
        log: "logs/download/{run}.log"
        shell:
            "mkdir -p data/raw && cd data/raw && prefetch {wildcards.run} > ../../{log} 2>&1 "
            "&& fasterq-dump {wildcards.run} >> ../../{log} 2>&1 "
            "&& rm -rf {wildcards.run}"

# 2. Trim: RRBS mode, poly-G off (HiSeq X Ten is 4-colour)
rule trim:
    input:
        r1="data/raw/{run}_1.fastq",
        r2="data/raw/{run}_2.fastq"
    output:
        r1=temp("data/trimmed/{run}_1_val_1.fq"),
        r2=temp("data/trimmed/{run}_2_val_2.fq"),
        rep1="data/trimmed/{run}_1.fastq_trimming_report.txt",
        rep2="data/trimmed/{run}_2.fastq_trimming_report.txt"
    threads: 2
    priority: 2
    log: "logs/trim/{run}.log"
    shell:
        "trim_galore --rrbs --paired --no_poly_g --fastqc -o data/trimmed "
        "{input.r1} {input.r2} > {log} 2>&1"

# 3. Align: one Bismark instance, 6 Bowtie2 threads each (fits 24 GB RAM)
rule align:
    input:
        r1="data/trimmed/{run}_1_val_1.fq",
        r2="data/trimmed/{run}_2_val_2.fq"
    output:
        bam="data/aligned/{run}_1_val_1_bismark_bt2_pe.bam",
        report="data/aligned/{run}_1_val_1_bismark_bt2_PE_report.txt"
    # 8, not 14: leaves room for the next sample's download/trim to run
    # alongside Bismark. Two aligns cannot start at once (8+8 > 14).
    threads: 8
    priority: 3
    log: "logs/align/{run}.log"
    shell:
        "cd data/trimmed && bismark -p 6 --genome {GENOME} -o {ALIGNED} "
        "-1 {wildcards.run}_1_val_1.fq -2 {wildcards.run}_2_val_2.fq "
        "> ../../{log} 2>&1"

# 4. Extract per-CpG calls, excluding M-bias positions found in C1;
#    then delete the large per-context files (only the .cov.gz is needed)
rule extract:
    input:
        "data/aligned/{run}_1_val_1_bismark_bt2_pe.bam"
    output:
        cov="data/methylation/{run}_1_val_1_bismark_bt2_pe.bismark.cov.gz",
        mbias="data/methylation/{run}_1_val_1_bismark_bt2_pe.M-bias.txt"
    threads: 2
    priority: 4
    log: "logs/extract/{run}.log"
    shell:
        "bismark_methylation_extractor -p --gzip --bedGraph "
        "--ignore_r2 {IGNORE_R2} --ignore_3prime {IGNORE_3P} --ignore_3prime_r2 {IGNORE_3P_R2} "
        "-o {METH} {input} > {log} 2>&1 "
        "&& rm -f {METH}/C??_*_{wildcards.run}_1_val_1_bismark_bt2_pe.txt.gz"

# 5. Paper-style extraction: mates counted independently (--include_overlap),
#    no M-bias exclusions. Reproduces what methylKit read.bismark() sees.
rule extract_paperstyle:
    input:
        "data/aligned/{run}_1_val_1_bismark_bt2_pe.bam"
    output:
        cov="data/methylation_paperstyle/{run}_1_val_1_bismark_bt2_pe.bismark.cov.gz",
        mbias="data/methylation_paperstyle/{run}_1_val_1_bismark_bt2_pe.M-bias.txt"
    threads: 2
    priority: 4
    log: "logs/extract_paperstyle/{run}.log"
    shell:
        "bismark_methylation_extractor -p --include_overlap --gzip --bedGraph "
        "-o {METH_PS} {input} > {log} 2>&1 "
        "&& rm -f {METH_PS}/C??_*_{wildcards.run}_1_val_1_bismark_bt2_pe.txt.gz"
