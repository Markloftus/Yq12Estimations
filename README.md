# Yq12Estimations

SRKmer and LRKmer are complementary k-mer-based tools for estimating the length and repeat composition of the human Y-chromosome heterochromatic region Yq12 directly from whole-genome sequencing data. Yq12 is a megabase-scale repetitive region composed predominantly of <i>DYZ1</i> (HSat3A6) and <i>DYZ2</i> (HSat1B), together with several minor repeat families.

Both tools use diagnostic 24-mers, Y-specific filtering, alignment-independent marker normalization (AMN-750) and weighted quantitative repeat markers. They do not require read mapping, a sample-specific genome assembly or an externally calculated sequencing-depth estimate.

> **Publication release:** This repository describes SRKmer v1.0 and LRKmer v1.0. The pre-publication implementations associated with the original bioRxiv manuscript are archived separately under [`previous_versions/`](previous_versions/).

## Tools

### SRKmer

SRKmer (Short-Read K-mer Estimator) estimates Yq12 length and repeat composition from PCR-free Illumina whole-genome sequencing data. It classifies whole reads by repeat family and combines classification-derived and quantitative marker information using a hybrid estimator. Use PCR-free sequencing libraries: PCR amplification can substantially underestimate Yq12 length.

### LRKmer

LRKmer (Long-Read K-mer Estimator) estimates Yq12 length and repeat composition from PacBio HiFi whole-genome sequencing data. Local repeat classification allows a read spanning different repeat families to contribute to estimates of multiple families.

LRKmer reports three estimates:

- **Hybrid:** standard Yq12 length and repeat composition; recommended as the primary result.
- **SC-ratio:** exploratory autosomal satellite correction that adjusts <i>DYZ1</i> and <i>DYZ2</i> composition while preserving the hybrid total Yq12 length.
- **SC-absolute:** exploratory autosomal satellite correction that adjusts <i>DYZ1</i> and <i>DYZ2</i> independently, allowing total Yq12 length to change.

Both corrections use recovery of autosomal HSat3 and HSat1B markers measured across the full read population. LRKmer performance on Oxford Nanopore data has not been established.

## Installation

Download or clone the repository, or extract the complete release ZIP for the tool you need. Keep the bundled marker libraries, models and classifier caches in their corresponding tool directories. The complete release of each tool is standalone apart from its software dependencies and input reads (and a decoding reference for CRAM when required).

Each tool supplies a Conda environment specification.

**SRKmer**

```bash
cd SRKmer
conda env create -f environment.yml
conda activate srkmer
```

**LRKmer** (from the repository root)

```bash
cd LRKmer
conda env create -f environment.yml
conda activate lrkmer

# Optional, recommended for faster processing of compressed FASTQs
python -m pip install isal
```

If ISA-L is not installed, LRKmer automatically uses standard gzip decompression. The publication released tools do not require a separately compiled Cython extension or external XDR libraries. Each release provides a SHA-256 manifest for verifying the bundled files.

## Input data

| Tool | Recommended sequencing data | Supported input |
| --- | --- | --- |
| SRKmer | PCR-free Illumina whole-genome sequencing | FASTQ, FASTQ.gz, BAM, CRAM |
| LRKmer | PacBio HiFi whole-genome sequencing | FASTQ, FASTQ.gz, BAM, CRAM |

Use the complete whole-genome read population, including unmapped primary reads when using BAM/CRAM. Do not restrict input to reads mapped to the Y chromosome or other genomic intervals. Neither estimator uses alignment coordinates or mapping quality.

For CRAM, the matching reference FASTA and its index may be needed for decoding. This is a file-format requirement, not a requirement of the estimation method.

## How to run

Run the commands from the corresponding tool directory with its Conda environment activated.

### SRKmer

```bash
# BAM
bash run_SRKmer.sh sample.bam sample --threads 8

# CRAM (when a decoding reference is required)
bash run_SRKmer.sh sample.cram sample --reference reference.fa --threads 8

# Single FASTQ
bash run_SRKmer.sh sample.fastq.gz sample --threads 8

# Paired-end FASTQ
python SRKmer.py --fastq sample_R1.fastq.gz sample_R2.fastq.gz --out sample --threads 8
```

The output argument is a prefix. SRKmer always writes both summary and full-information JSON files. See the [SRKmer README](SRKmer/README.md) for installation, parameters, methods and detailed output descriptions.

### LRKmer

```bash
# FASTQ
bash run_LRKmer.sh sample.fastq.gz sample.json --threads 8

# BAM
bash run_LRKmer.sh sample.bam sample.json --threads 8

# CRAM (when a decoding reference is required)
bash run_LRKmer.sh sample.cram sample.json --reference reference.fa --threads 8

# Include raw marker counts and detailed diagnostics
bash run_LRKmer.sh sample.fastq.gz sample.json --threads 8 --details
```

See the [LRKmer README](LRKmer/README.md) for installation, parameters, methods and detailed output descriptions.

### Common parameters

| Parameter | Tool | Description |
| --- | --- | --- |
| `--threads` | SRKmer | Total CPU budget (8 recommended). |
| `--threads` | LRKmer | Classification workers (8 recommended with 10 allocated CPUs for threaded ISA-L). |
| `--reference` | Both | Original reference FASTA for CRAM decoding when needed. |
| `--sample` | Both | Override the sample identifier. |
| `--cache-dir` | Both | Path to the validated classifier cache directory (bundled by default). |
| `--input-backend` | SRKmer | Alignment reader: pysam (default) or SAMtools. |
| `--details` | LRKmer | Include raw marker counts, classified bases and expanded diagnostics. |
| `--no-satellite-correction` | LRKmer | Disable the two satellite corrections. |
| `--fastq-backend` | LRKmer | Compressed FASTQ reader; auto uses threaded ISA-L if installed. |
| `--temp-dir` | LRKmer | Location for temporary processing files. |
| `--cutoffs` | LRKmer | Fraction of windows matching Yq12 diagnostic k-mers; defaults to 0.6. |

I would recommend you keep the default scientific settings for routine analyses. Complete command-line help:

```bash
# From SRKmer/
python SRKmer.py --help

# From LRKmer/
python LRKmer-v1.0.py --help
```

## Output

Both tools report total Yq12 length, repeat-family lengths (DYZ1, DYZ2, DYZ18, 2.7-kb and 3.1-kb repeats), approximate DYZ1 and DYZ2 copy numbers, their copy-number and length ratios, AMN-based Y-chromosome depth, and QC. Lengths are reported in base pairs.

| Tool | Output | Contents |
| --- | --- | --- |
| SRKmer | `sample_finalsize.json` | Compact recommended hybrid estimates and QC |
| SRKmer | `sample_fullInfo.json` | Full marker counts, classified bases, alternative estimates and diagnostics |
| LRKmer | `sample.json` | Hybrid, SC-ratio and SC-absolute estimates and QC |

LRKmer optionally includes raw marker counts and classified bases with `--details`, or per-read CSV with `--csv`. SRKmer excludes unclassified sequence from the total; LRKmer includes unclassified bases within retained reads in its hybrid total.

Review estimator status and QC flags before interpreting estimates. A `null` value means unavailable, not zero. For samples with multiple sequencing runs, pool the underlying read populations or raw counts and classified bases and recompute estimates rather than averaging final lengths.

## Performance

Both tools use lossless k-mer screening and optimized input processing. All potential matches are verified by exact lookup.

| Tool | Benchmark input | Median runtime | Recommended initial allocation |
| --- | --- | ---: | --- |
| SRKmer | 20 complete 1000 Genomes CRAMs | 20.61 minutes | 8 CPUs, 8 GiB RAM |
| LRKmer | 15 HGSVC HiFi FASTQs with all three estimators returning valid results | 3.84 minutes | 10 CPUs, 8 GiB RAM, eight classification workers and threaded ISA-L |

These timings were obtained on UConn's Mantis HPC and depend on sequencing depth, file compression, storage and CPU architecture. Resource allocations are conservative initial recommendations.

## Repository structure

```text
Yq12Estimations/
├── README.md
├── SRKmer/
│   ├── README.md
│   ├── environment.yml
│   ├── SRKmer.py
│   ├── SRKmer-v1.0.py
│   ├── run_SRKmer.sh
│   ├── yq12_CombinedUnion_1.0.txt
│   ├── cache/
│   ├── AMN-v1.0/
│   ├── Yq12-weighted-module/
│   └── supporting models and scripts
├── LRKmer/
│   ├── README.md
│   ├── environment.yml
│   ├── LRKmer-v1.0.py
│   ├── run_LRKmer.sh
│   ├── cache/
│   ├── AMN-v1.0/
│   ├── Yq12-weighted-module/
│   ├── satellite_panel.tsv
│   └── supporting models and scripts
└── previous_versions/
```

## Citation

If you use SRKmer or LRKmer in your research, please cite the accompanying manuscript:

*Assembly-independent measurement of human Yq12 heterochromatin reveals population-scale variation and Yq12-derived RNA in testis.*

Please also cite this repository and specify the tool and software version used.

## Contact

For questions, bug reports or feature requests, please open a [GitHub issue](https://github.com/Markloftus/Yq12Estimations/issues). When reporting a problem, include the software version, input format, command and relevant error messages. Please do not upload private or identifiable sequencing data to public issues.
