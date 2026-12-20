# LRKmer v1.0

LRKmer (Long-Read K-mer Estimator) estimates human Yq12 length and repeat composition from whole-genome PacBio HiFi sequencing reads. It identifies Yq12-associated reads, classifies local sequence segments, and uses alignment-independent marker normalization (AMN-750) and quantitative repeat markers. No read mapping, sample-specific assembly or external depth estimate is needed.

LRKmer reports the standard hybrid estimate and two exploratory autosomal satellite corrections by default:

- **Hybrid:** standard total Yq12 length and repeat composition.
- **SC-ratio:** adjusts DYZ1 and DYZ2 composition while preserving the hybrid total Yq12 length.
- **SC-absolute:** adjusts DYZ1 and DYZ2 independently, allowing the total to change.

The standard hybrid estimate is the recommended primary result. The satellite corrections are still 'exploratory'. Performance on Oxford Nanopore data has not been established.

## Installation

Extract the complete release and keep its directory structure intact. It includes the seven classifier files in `cache/`, AMN-750, the quantitative repeat panel and 2,614 fixed-weight autosomal satellite markers (2,033 HSat3 and 581 HSat1B).

```bash
conda env create -f environment.yml
conda activate lrkmer

# Recommended for the accelerated gzip-compressed FASTQ reader:
python -m pip install isal
```

ISA-L is optional (tested with isal 1.9.1); without it, LRKmer automatically uses the standard gzip reader. Check the release before use:

```bash
sha256sum -c SHA256SUMS
# On macOS:
shasum -a 256 -c SHA256SUMS
```

Keep the supplied cache files together; do not substitute classifier files from different releases.

## How to run

From the LRKmer directory, with the environment activated:

```bash
# FASTQ (plain or gzip)
bash run_LRKmer.sh sample.fastq.gz sample.json --threads 8

# BAM
bash run_LRKmer.sh sample.bam sample.json --threads 8

# CRAM (if a reference is required for decoding)
bash run_LRKmer.sh sample.cram sample.json --reference reference.fa --threads 8

# Detailed JSON for downstream analyses
bash run_LRKmer.sh sample.fastq.gz sample.json --threads 8 --details
```

Direct Python invocation is equivalent for the default bundled library paths:

```bash
python LRKmer-v1.0.py --input sample.fastq.gz --out sample.json --threads 8
```

Use complete whole-genome HiFi reads. BAM/CRAM must retain all original primary read sequences, including unmapped records; secondary and supplementary records are excluded, duplicates and QC-failed primary reads are retained, and no MAPQ filter is applied. Hard-clipped or missing primary sequences are rejected. A reference is needed only when SAMtools requires it for CRAM decoding. Do not filter to a particular chromosome or use mapped-only reads. For simulated Y-only input, use `--no-satellite-correction`; the program cannot infer whether all autosomes are represented. Use standard four-line FASTQ records.

## Parameters

| Option | Description | Default |
| --- | --- | --- |
| `--input` / `-i` | Single FASTQ, BAM or CRAM | Required |
| `--out` / `-o` | Output JSON path (wrapper requires `.json`) | Required |
| `--threads` / `-t` | Classification workers, not total CPUs | Up to 8, subject to CPU budget |
| `--reference` | Original FASTA for CRAM decoding when needed | None |
| `--sample` | Override sample identifier | Input filename without its recognized sequencing-file extension |
| `--details` | Add raw counts and expanded diagnostics to JSON | Off |
| `--no-satellite-correction` | Disable both exploratory corrections | Off (corrections enabled) |
| `--temp-dir` | Parent directory for temporary SQLite database | System temporary directory |
| `--fastq-backend` | `auto`, `isal_threaded`, `isal`, or `gzip` (compressed FASTQ) | `auto` |
| `--no-fast-screen` | Use original exact scanner for comparison | Off |
| `--batch-size` | Reads per worker task | 512 |
| `--cutoffs` | Minimum fraction of matching Yq12 windows; accepts multiple thresholds | 0.6 |
| `--cache-dir` | Directory containing the seven verified cache files | Bundled `cache/` |
| `--input-format` | `auto`, `fastq`, `bam`, or `cram` | `auto` |
| `--samtools` | SAMtools executable for BAM/CRAM | `samtools` on PATH |
| `--csv` | Write full per-read CSV in addition to JSON | Off |
| `--eligible-only-csv` | Write CSV for reads meeting the smallest requested cutoff | Off |
| `--weighted-model` | Research-only model selection, e.g. `holdout_<group>` | `full` |

Keep the default scientific settings for routine analysis. Advanced classification, specificity, unit-length, cache-path and sensitivity-analysis parameters are listed in `python LRKmer-v1.0.py --help`. For multiple cutoffs, 0.6 remains the primary cutoff if it is requested; other cutoffs are sensitivity analyses.

## Output

One JSON file is written by default. It includes:

| JSON object | Interpretation |
| --- | --- |
| `estimates.hybrid` | Standard hybrid estimate |
| `estimates.SC-ratio` | Satellite-corrected composition with unchanged total |
| `estimates.SC-absolute` | Satellite-corrected composition and total |
| `qc` | Quality-control and depth/marker recovery information |

Each estimate reports status, total Yq12 length and repeat-family lengths (bp), approximate DYZ1 and DYZ2 copy numbers, their copy-number ratio and length ratio. The five classified repeat families are DYZ1, DYZ2, DYZ18, Yqhet_2k7bp and Yqhet_3k1bp. **Unclassified bases within retained reads are included in the LRKmer hybrid total.** Representative unit lengths are 3,478.92 bp and 2,405.61 bp. AMN depth is Y-chromosome depth, not whole-genome sequencing depth.

Review estimator status and QC flags. `null` means unavailable, not zero. Do not use estimates with non-OK hybrid status or duplicate read headers. The corrections are withheld if the hybrid is invalid, AMN QC flags are present, or the required satellite/classification signals are nonpositive. Positive satellite recovery does not guarantee complete genome coverage or correction validity.

`--details` adds raw family bases, the exact per-marker counts (4,454 with satellite correction enabled; 1,840 without), full AMN QC, classification-only estimates and provenance in the same JSON. For multiple sequencing runs, pool underlying classified bases and marker counts, recompute depth using the pooled read-length factor and rerun the estimators rather than averaging final lengths. No separate pooling command is included. Training assembly identifiers and counts are not repeated in the output; the validated classifier cache retains its construction metadata and the detailed JSON retains the library checksums.

`--csv` and `--eligible-only-csv` give optional per-read classification output, not satellite-corrected per-read estimates. `--no-satellite-correction` reports both correction statuses as disabled. No CSV or NPZ is written by default. Existing output files are not overwritten.

## Method

1. Detect candidate reads using diagnostic 24-mers; retain reads meeting the default 0.6 matching-window fraction and the Y-specific gate.
2. Classify local segments using frequency-based repeat classification with 500-bp context and 50-bp steps. Sum retained bases and repeat-family classified bases.
3. Independently count AMN and quantitative repeat markers on all eligible reads, including reads that fail Yq12 candidate selection. Count autosomal satellite markers on these same reads when corrections are enabled.
4. The hybrid total is retained bases divided by apparent AMN depth. DYZ1 is estimated from weighted quantitative markers using raw AMN depth. DYZ2 is the AMN-normalized classified DYZ1 + DYZ2 combined length minus the weighted DYZ1 length. Minor repeat-family lengths are based on classified bases.
5. The two exploratory corrections use fixed-weight autosomal HSat3 and HSat1B recovery signals to adjust DYZ1/DYZ2 composition (SC-ratio) or composition and total (SC-absolute).

No alignment-coordinate or XDR normalization is utilized like the pre-publication versions.

## Performance and resource guidance

Lossless bitset screening is enabled by default and potential matches are verified by exact lookup. For compressed FASTQ, auto mode uses threaded ISA-L (one decompression thread) with a 1 MiB buffered binary parser if installed, otherwise the standard gzip reader. With eight classification workers, allocate 10 total CPUs for threaded ISA-L (one decompression thread and main-process capacity) and initially 8 GiB RAM. Automatic worker selection considers SLURM_CPUS_PER_TASK and process affinity. Explicit worker counts override this selection. The standard batch size is 512 reads.

A disposable SQLite database is used during classification and cleaned up at completion. Use `--temp-dir` to direct temporary files to fast local storage. Resource and timing requirements depend on the dataset, hardware and storage.

In a benchmark of HGSVC HiFi FASTQ files on UConn's Mantis HPC, the median runtime for the 15 inputs with all three estimators returning valid results was approximately 4 minutes with eight classification workers and threaded ISA-L. Runtime varies with processor architecture, read count, compression and storage.

## Troubleshooting

- **CRAM decoding fails:** Provide the original reference FASTA and its index if needed.
- **Output already exists:** Specify a different output JSON path or move the existing output before rerunning.
- **Cache checksum mismatch:** Restore the original files distributed with LRKmer v1.0. Do not substitute earlier k-mer libraries or change the classifier lock.
- **ISA-L unavailable:** Use the default automatic gzip fallback, or select `--fastq-backend gzip`.
- **Unavailable estimates or QC flags:** Check AMN depth, the completeness of the sequencing dataset, read-header uniqueness and sequencing technology.

## Contact

For questions, bug reports or feature requests, open a [GitHub issue](https://github.com/Markloftus/Yq12Estimations/issues). Include the software version, command, input format and relevant error message, but do not upload private sequencing data.

## Citation

If you use LRKmer in your research, please cite the accompanying manuscript:

*Assembly-independent measurement of human Yq12 heterochromatin reveals population-scale variation and Yq12-derived RNA in testis.*

Please cite the repository and report LRKmer v1.0 and any nondefault parameters.
