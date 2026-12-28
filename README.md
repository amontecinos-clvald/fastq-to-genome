# FASTQ to Genome (P04)

## Demonstrated results

QC on the known synthetic input FASTA: 40,000 bp, N50 40,000 bp, GC 49.9825%; this is NOT an assembled genome.

**[Browse actual demonstration outputs](evidence/README.md)** · [Technical validation](docs/VALIDATION.md) · [Source code and examples](#quick-start)


> **Development preview — v0.1.0.** Server validation: 23/23 unit tests passed. FASTA QC and planning demo passed. SPAdes and Flye assembly integrations were not run; completeness and contamination are not assessed. See [validation evidence](docs/VALIDATION.md).


Development preview v0.1.0. Reference-free genome assembly from already quality-assessed genomic DNA FASTQ reads, with reproducible commands, SHA-256 manifests and descriptive assembly statistics. Intended for research, not clinical diagnostics.

## Quick start

Python 3.10+ (standard library) for QC and planning. For real assemblies, install SPAdes and/or Flye; an example pinned Conda environment is provided. Its dependency resolution is not yet tested. Run `conda env create -f environment.yml` then `conda activate fastq-to-genome`. Alternatively use existing compatible tools on PATH. Run `python3 -m unittest discover -s tests -v`.

```bash
# Deterministic Illumina synthetic integration demo (requires SPAdes)
bash scripts/run_demo.sh /path/to/new_demo_directory
# QC + planning only (no external tools)
bash scripts/run_demo.sh /path/to/new_qc_demo --qc-only
# Short-read, high-coverage isolate assembly (one paired library)
bash scripts/fastq-to-genome assemble --mode illumina --r1 R1.fastq.gz --r2 R2.fastq.gz --threads 8 --memory-gb 16 --out new_assembly
# High-quality ONT reads (one FASTQ, no reference)
bash scripts/fastq-to-genome assemble --mode nano-hq --reads reads.fastq.gz --threads 8 --expected-size 5000000 --out new_ont_assembly
# PacBio HiFi: substitute --mode pacbio-hifi; CLR: pacbio-raw; older noisy ONT: nano-raw.
# Existing FASTA evaluation, no assembler needed
bash scripts/fastq-to-genome qc --fasta assembly.fasta --out new_qc
```

Add `--plan` to an assembly command to validate input, compute hashes and print the exact planned command without running the assembler. The output directory must be new. The assembler uses a private subdirectory and the original reads are not edited. FASTQ validation assumes four-line records and checks paired read names/order, nucleotide alphabet and quality lengths; it does not establish biological quality. Validate and trim reads as appropriate beforehand. The SPAdes mode uses `--isolate` and should not be used blindly for complex heterozygous eukaryotes or mixed organisms. Flye modes are selected according to sequencing technology; expected size is an integer in bp, and the SPAdes memory option is not an OS cap or a Flye limit. Run under an appropriate scheduler or allocation. Large FASTQs are read twice (validation and hashing); assess disk/I/O and temporary storage before running.

## Outputs

`assembly.fasta` (SPAdes contigs, or Flye final assembly), `assembler/` (native outputs), `assembler.log`, `summary.json` (inputs, hashes, command, tool version, status and metrics), `report.html`. QC-only produces summary and report. Exit 0 = computational success; 2 = detected failure. Input validation errors may be reported before an output directory is created.

Metrics: sequence count, total length, largest sequence, N50/L50, N90/L90, GC% among ACGT bases, N%, other ambiguous bases, sequences >=1 kb; NG50/LG50 and size ratio if expected size is supplied. No length threshold is applied to the other continuity metrics. N50 is not a measure of biological completeness or assembly accuracy. QUAST, BUSCO (appropriate lineage/database), contamination checks, read mapping and reference/orthogonal validation are not implemented in this release. No claims of chromosome-scale assembly, phasing, polishing beyond assembler defaults, hybrid assembly, or production readiness.

## Validation status

23 local tests cover input validation, metrics, command construction, output protection, and simulated subprocess success/failure. The QC-only demo runs locally and its 40 kb reference has known metrics. This is **not an assembly**. Real SPAdes and Flye execution remains untested here. The real Illumina demo generates perfect reads from a deterministic linear random sequence; `verify_demo.py` requires at least 90% union coverage by exact contig matches (either strand) and no unmatched contig bases. That narrow toy acceptance test is not a general assembly benchmark. The long-read modes need a separate real integration test.

## References

- SPAdes documentation: https://ablab.github.io/spades/running.html
- Flye usage: https://github.com/mikolmogorov/Flye/blob/flye/docs/USAGE.md

## Authorship and licensing

See `CONTRIBUTORS.md` and `docs/PROVENANCE.md`. No public distribution license assigned; confirm permissions before publication. Do not commit raw reads, personal paths, private research results or third-party generated scripts.
