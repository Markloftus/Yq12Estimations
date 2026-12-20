# SRKmer v1.0

SRKmer (Short-Read K-mer Estimator) estimates the length and repeat composition of human Yq12 heterochromatin from PCR-free Illumina whole-genome sequencing data. It uses frequency-based whole-read repeat classification, alignment-independent marker normalization (AMN-750), and weighted quantitative repeat markers. No read mapping, sample-specific assembly or external sequencing-depth estimate is required.

**Use PCR-free whole-genome sequencing.** PCR amplification can substantially underestimate Yq12 length. Targeted sequencing and chromosome-restricted input are not supported for routine estimation.

## Installation

Extract the release and keep its directory structure intact. The 24-mer parent library, all five classifier cache files, AMN-750 panel, weighted marker models and ratio models are included. Nothing needs to be compiled or downloaded separately apart from the software dependencies.

```bash
conda env create -f environment.yml
conda activate srkmer
```

Check that all release files match the supplied checksums:

```bash
sha256sum -c SHA256SUMS
# On macOS:
shasum -a 256 -c SHA256SUMS
```

## How to run

From the SRKmer directory, with the environment activated:

```bash
# BAM
bash run_SRKmer.sh sample.bam sample --threads 8

# CRAM (provide the original reference when needed for decoding)
bash run_SRKmer.sh sample.cram sample --reference reference.fa --threads 8

# Single FASTQ (plain or gzip)
bash run_SRKmer.sh sample.fastq.gz sample --threads 8

# Paired-end FASTQ (plain or gzip)
python SRKmer.py --fastq sample_R1.fastq.gz sample_R2.fastq.gz --out sample --threads 8
```

The second argument to the wrapper is the output prefix, not a directory. Both JSON files are generated automatically. To write to another directory, use a prefix such as `results/sample`. Existing reports are not overwritten.

BAM and CRAM must contain the entire original sequencing read population, including unmapped primary reads. No alignment index, coordinate sorting or MAPQ threshold is required. CRAM may require the matching reference FASTA and its `.fai` index; these are used only for decompression. FASTQ input does not require a reference. The paired FASTQ reader checks mate identifiers and counts each mate separately. Use standard four-line, Phred+33 FASTQ records.

## Parameters

| Option | Description | Default |
| --- | --- | --- |
| `--input` | Single FASTQ, BAM or CRAM | Required, unless using another input option |
| `--fastq` | One FASTQ or paired R1 and R2 files | Alternative to `--input` |
| `--alignment` / `--bam` / `--cram` | Whole-genome alignment file | Alternative to `--input` |
| `--out` / `--out-prefix` | Output prefix; a trailing `.json` is accepted | Required |
| `--threads` | Total CPU budget (BAM/CRAM require at least 2; FASTQ at least 1) | SLURM_CPUS_PER_TASK, otherwise 8 |
| `--sample` | Sample identifier | Output prefix basename |
| `--reference` | Original FASTA for CRAM decoding, when required | None (or SRKMER_REFERENCE) |
| `--input-backend` | BAM/CRAM reader: `pysam` or `samtools` | `pysam` |
| `--samtools` | SAMtools executable for alignment integrity check and alternative decoding | `samtools` on PATH (or SAMTOOLS) |
| `--parent` | Path to the validated parent library | Bundled `yq12_CombinedUnion_1.0.txt` |
| `--cache-dir` | Directory containing the five validated cache files | Bundled `cache/` |
| `--estimator` | Research alternatives: `hybrid_optimized`, `hybrid_uncalibrated`, `classification_AMN`, `weighted` | `hybrid_optimized` |
| `--benchmark-holdout` | Select the weighted/ratio model for benchmark replay | `full` |

`--details` is accepted for compatibility; the full report is always generated. Use `python SRKmer.py --help` for the full command-line interface. `SRKmer.py` is the public entry point; `SRKmer-v1.0.py` is the internal classification engine. Users do not need to execute the engine separately.

## Output

| File | Contents |
| --- | --- |
| `sample_finalsize.json` | Compact sample-level recommended estimates and QC |
| `sample_fullInfo.json` | Full engine output, marker counts, model diagnostics, classification counts and alternative estimators |

The standard compact estimate is in `estimates.hybrid`. It contains:

- Yq12 length in base pairs (`Yq12_length_bp`).
- Repeat-family lengths (`family_length_bp`): DYZ1, DYZ2, DYZ18, Yqhet_2k7bp, Yqhet_3k1bp and Unclassified.
- Approximate DYZ1 and DYZ2 copy numbers, copy-number ratio and length ratio.
- Estimator status.

The top-level `sequencing_depth_x` is AMN apparent mean Y-chromosome depth, not whole-genome depth. The QC object reports read/base statistics, dropout and depth information. Unclassified sequence is reported for QC but **excluded from the SRKmer total Yq12 length**. Copy numbers use representative unit lengths of approximately 3,478.92 bp (DYZ1) and 2,405.61 bp (DYZ2); the copy-number ratio is not the length ratio. Review QC flags and estimator status before use. `null` denotes an unavailable estimate, not zero.

The full report includes raw primary and all-record class counts, all four AMN estimators, the 1,840 marker counts (750 AMN and 1,090 quantitative repeat markers), AMN and weighted-model diagnostics, and model/library identities. For multiple sequencing runs from the same individual, combine the equivalent underlying read populations or pool the raw counts and classified bases and recompute the estimators, rather than averaging final length estimates.

## Method

1. Candidate detection uses the parent 24-mer library (Q20).
2. Candidate reads undergo whole-read frequency-based repeat classification (Q10 informative windows), followed by Y-specific filtering of classified candidates (Q20, at least five matching windows and two distinct canonical k-mers).
3. Accepted bases are summed by repeat family.
4. Independently, all eligible primary reads contribute to AMN and quantitative marker counts without additional base-quality filtering. Secondary and supplementary records are excluded from reported estimates. Duplicate-flagged, QC-failed and unmapped primary reads with sequence and quality are retained; soft-clipped sequence is retained.
5. The hybrid uses the AMN-normalized weighted combined DYZ1 and DYZ2 length, split using a 75:25 geometric blend of classification-derived and optimized marker-derived length ratios. Minor repeat-family lengths are obtained by dividing classified bases by read-length-adjusted AMN depth. The total sums the five classified families.

The weighted quantitative counts use raw AMN depth; classified bases use apparent AMN depth. No reference-based XDR normalization or satellite correction is used. Full and haplogroup-held-out models are included; the full model is the production default.

## Performance and resource guidance

At eight CPUs, the default direct pysam reader uses six classification workers, one extra decoder thread and the main decoder, with 8,192-record batches. The alternative SAMtools backend uses five workers, two extra decoder threads and the main decoder. Lossless membership screens accelerate parent and marker lookup without dropping possible matches. SAMtools performs an input quickcheck for either alignment backend.

In a benchmark of 20 complete 1000 Genomes CRAMs on Mantis, the median runtime was approximately 21 minutes with eight allocated CPUs. A conservative initial allocation is 8 CPUs and 8 GiB RAM. Runtime and memory requirements depend on read count, compression, storage and hardware.

## Troubleshooting

- **CRAM decoding fails:** Provide the original reference FASTA and its `.fai` index.
- **Output already exists:** Choose a new output prefix or move the existing reports before rerunning.
- **Cache checksum mismatch:** Restore the original files distributed with SRKmer v1.0. Do not substitute earlier k-mer libraries or change the classifier lock.
- **Unavailable estimates or QC flags:** Check the completeness of the sequencing dataset and AMN depth. Use PCR-free whole-genome sequencing data.

## Contact

For questions, bug reports or feature requests, open a [GitHub issue](https://github.com/Markloftus/Yq12Estimations/issues). Include the software version, command, input format and relevant error message, but do not upload private sequencing data.

## Citation

If you use SRKmer in your research, please cite the accompanying manuscript:

*Assembly-independent measurement of human Yq12 heterochromatin reveals population-scale variation and Yq12-derived RNA in testis.*

Please cite the repository and report SRKmer v1.0 and any nondefault parameters.
