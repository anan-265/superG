# superG

> **A species-aware, end-to-end short-read genomics pipeline built with Nextflow (DSL2) and Conda.**
> Raw FASTQ → quality control → adaptive trimming → alignment → germline and somatic/low-frequency variants → annotation → structural variants → copy-number calls, all from a single command.

![Nextflow DSL2](https://img.shields.io/badge/nextflow-DSL2-23aa62.svg)
![Environments: Conda](https://img.shields.io/badge/environments-conda-3eb049.svg)
![Platform: linux-64](https://img.shields.io/badge/platform-linux--64-lightgrey.svg)

> This documentation describes the pipeline as of commit `9a137d0` (2025-12-13) on `main`.

---

## Table of contents

- [Overview](#overview)
- [Pipeline at a glance](#pipeline-at-a-glance)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Input data](#input-data)
  - [What superG needs](#what-superg-needs)
  - [Read files](#read-files)
  - [Naming and pairing rules](#naming-and-pairing-rules)
  - [Sample IDs](#sample-ids)
  - [Valid and invalid layouts](#valid-and-invalid-layouts)
  - [Species](#species)
- [Parameters](#parameters)
  - [Parameter summary](#parameter-summary)
  - [Required parameters](#required-parameters)
  - [Optional parameters](#optional-parameters)
  - [Reserved parameters](#reserved-parameters)
  - [Short and long names](#short-and-long-names)
  - [Where each parameter takes effect](#where-each-parameter-takes-effect)
  - [Nextflow runtime options](#nextflow-runtime-options)
- [Usage examples](#usage-examples)
- [Pipeline steps in detail](#pipeline-steps-in-detail)
  - [1. Reading and classifying the input](#1-reading-and-classifying-the-input)
  - [2. Reference retrieval and organism type](#2-reference-retrieval-and-organism-type)
  - [3. Raw read QC](#3-raw-read-qc)
  - [4. Adaptive trimming](#4-adaptive-trimming)
  - [5. Post-trimming QC](#5-post-trimming-qc)
  - [6. Reference indexing](#6-reference-indexing)
  - [7. Alignment](#7-alignment)
  - [8. Sorting, duplicate marking and statistics](#8-sorting-duplicate-marking-and-statistics)
  - [9. Variant calling](#9-variant-calling)
  - [10. Variant annotation](#10-variant-annotation)
  - [11. Structural variants](#11-structural-variants)
  - [12. Copy-number variation](#12-copy-number-variation)
  - [13. MultiQC](#13-multiqc)
- [Output](#output)
  - [Directory structure](#directory-structure)
  - [File reference](#file-reference)
  - [Files that stay in the work directory](#files-that-stay-in-the-work-directory)
  - [Symlinks versus copies](#symlinks-versus-copies)
  - [Reading the main results](#reading-the-main-results)
- [Tools and versions](#tools-and-versions)
- [Performance and resources](#performance-and-resources)
- [Troubleshooting](#troubleshooting)
- [Known limitations](#known-limitations)
- [Repository layout and developer notes](#repository-layout-and-developer-notes)
- [Project history](#project-history)
- [Citations](#citations)
- [License, contributing and contact](#license-contributing-and-contact)

---

## Overview

superG is a [Nextflow](https://www.nextflow.io) DSL2 pipeline that turns a folder of raw short-read FASTQ files into a complete set of genomic results. You tell it **where the reads are**, **where to write the results** and **which organism was sequenced**; superG does the rest:

1. Downloads the matching **RefSeq reference genome and GFF3 annotation** from NCBI and decides whether the organism is handled as a prokaryote/virus or as a eukaryote.
2. Runs **FastQC** on the raw reads and uses the FastQC metrics to choose **per-sample fastp trimming parameters** automatically.
3. Aligns the trimmed reads with **bwa-mem2**, sorts them, marks duplicates and collects alignment statistics.
4. Calls **germline variants** (FreeBayes) and **low-frequency / somatic variants** (LoFreq for prokaryotes and viruses, GATK Mutect2 for eukaryotes).
5. **Annotates** every call set with SnpEff, using a database built on the fly from the downloaded reference.
6. Calls **structural variants** (Delly, paired-end samples) and produces a BED file and a circos plot.
7. Calls **copy-number variants** (Control-FREEC) with automatic fallback to coarser windows.
8. Optionally compiles a **MultiQC** report covering raw-read QC, trimmed-read QC and alignment statistics.

### Key features

- **One command, whole workflow.** No separate reference preparation, index building or annotation-database construction.
- **Species-driven.** The reference genome, the annotation and the choice of low-frequency/somatic caller all follow from `--species`.
- **Data-driven trimming.** Instead of fixed trimming settings, each sample's own FastQC report determines the fastp quality cut-off, 5′ clip length, deduplication, adapter handling and minimum read quality. Paired-end samples are handled pair-aware.
- **Mixed layouts.** Single-end and paired-end samples can sit in the same input folder. A read file whose mate is missing is ignored rather than analysed as a broken pair.
- **Robust copy-number calling.** Control-FREEC is retried at 1,000, 10,000 and 50,000 bp windows, and the attempts are recorded in a human-readable summary.
- **Reproducible and resumable.** Every process runs in its own Conda environment, and Nextflow's `-resume` re-uses finished work.

---

## Pipeline at a glance

```mermaid
flowchart TD
    FQ["FASTQ folder<br/>--in"] --> CLS["Classify reads<br/>single-end / paired-end"]
    SP["Species name or TaxID<br/>--s"] --> REF["get_reference<br/>RefSeq FASTA + GFF3<br/>prokaryote / eukaryote"]

    CLS --> RQC["Raw QC<br/>FastQC"]
    RQC --> TRIM["Adaptive trimming<br/>fastp, parameters from FastQC"]
    TRIM --> TQC["Post-trim QC<br/>FastQC"]

    REF --> IDX["Index reference<br/>bwa-mem2, samtools faidx, Picard dict"]
    TRIM --> ALN["Align<br/>bwa-mem2 + samtools view"]
    IDX --> ALN
    ALN --> SORT["Sort, mark duplicates, index, stats<br/>samtools + Picard"]

    SORT --> GERM["Germline variants<br/>FreeBayes"]
    SORT --> ROUTE{"Reference type"}
    REF --> ROUTE
    ROUTE -->|prokaryote or virus| LOF["Low-frequency variants<br/>LoFreq"]
    ROUTE -->|eukaryote| MUT["Somatic variants<br/>GATK Mutect2"]

    REF --> DB["Build SnpEff database"]
    GERM --> ANN["Annotate<br/>SnpEff"]
    LOF --> ANN
    MUT --> ANN
    DB --> ANN

    SORT --> SV["Structural variants<br/>Delly, paired-end only"]
    SV --> VIZ["BED + circos plot<br/>bcftools, R circlize"]
    SORT --> CNV["Copy-number variants<br/>Control-FREEC"]

    RQC -.-> MQC["MultiQC<br/>optional, --mqc"]
    TQC -.-> MQC
    SORT -.-> MQC
```

| # | Stage | Module | Workflow / process | Tools | Runs for |
|---|-------|--------|--------------------|-------|----------|
| 1 | Reference retrieval | `modules/reference.nf` | `get_species` → `get_reference` | NCBI Datasets CLI, jq, awk | once per run |
| 2 | Raw-read QC | `modules/qc.nf` | `QC` (imported as `rawQC`) → `singleQC`, `pairQC` | FastQC | every sample |
| 3 | Adaptive trimming | `modules/trimming.nf` | `trimming` → `seTrimming`, `peTrimming` | fastp, awk (FastQC parsing) | every sample |
| 4 | Post-trimming QC | `modules/qc.nf` | `QC` (imported as `trimmedQC`) | FastQC | every sample |
| 5 | Reference indexing | `modules/alignment.nf` | `align` → `indexing` | bwa-mem2, samtools faidx, Picard | once per run |
| 6 | Alignment | `modules/alignment.nf` | `alignment` | bwa-mem2, samtools | every sample |
| 7 | Sort, mark duplicates, statistics | `modules/alignment.nf` | `sort_bam` | samtools, Picard | every sample |
| 8 | Germline variants | `modules/snp.nf` | `variant_calling` → `freebayes` | FreeBayes | every sample |
| 9 | Low-frequency / somatic variants | `modules/snp.nf` | `lofreq` or `mutect2` | LoFreq (prokaryote/virus), Mutect2 (eukaryote) | every sample |
| 10 | Annotation | `modules/snp.nf` | `snpeff_db`, `annotateVariants` | SnpEff | every call set |
| 11 | Structural variants | `modules/structureVariants.nf` | `get_structure_variants` → `call_sv`, `visualise_sv` | Delly, bcftools, R/circlize | paired-end samples only |
| 12 | Copy-number variants | `modules/cnv.nf` | `cnv` → `cnv_call` | Control-FREEC | every sample |
| 13 | MultiQC (optional) | `modules/qc.nf` | `multiQC` | MultiQC | once per run, with `--mqc` |

All stages always run (there are no switches to skip them); only MultiQC is opt-in.

---

## Requirements

### System

| Component | Requirement |
|-----------|-------------|
| Operating system | Linux, x86-64. Several Bioconda packages used here (bwa-mem2, Delly, Control-FREEC) are Linux-oriented; on macOS or Windows run superG inside a Linux VM, container or WSL2. |
| CPU | x86-64 with SSE4.1 or newer (needed by bwa-mem2). More cores shorten trimming, alignment and sorting (see `--threads`). |
| Memory | Bacterial and viral genomes run comfortably on a typical workstation. Large eukaryotic genomes need tens of GB of RAM; bwa-mem2 indexing, SnpEff database construction and Mutect2 are the most demanding steps. |
| Disk | Intermediate files are kept in the Nextflow `work/` directory (trimmed reads, unsorted/temporary/sorted BAMs, indexes, SnpEff database). Plan for several times the compressed size of your FASTQ input. |

### Software

| Software | Version | Notes |
|----------|---------|-------|
| [Nextflow](https://www.nextflow.io) | 24.04 or newer recommended | DSL2 is mandatory; every script sets `nextflow.enable.dsl=2`. |
| Java | 17 or newer | Required by Nextflow. |
| [Conda](https://docs.conda.io) | Conda, Miniconda, Miniforge or Micromamba | Nextflow builds one environment per process from the `conda` directives. Mamba/Micromamba can be enabled in Nextflow to speed environment creation. |
| Host utilities | `bash`, `awk`, `sort`, `head`, `tail`, `find`, `ls`, `realpath`, `unzip` | The trimming logic and the FastQC/NCBI handling use them directly. They must exist on the host (GNU coreutils; `unzip` is **not** supplied by the Conda environments). |
| Git | any | To clone the repository. |

All bioinformatics tools (FastQC, fastp, bwa-mem2, samtools, Picard, FreeBayes, GATK, LoFreq, SnpEff, Delly, bcftools, Control-FREEC, R/circlize, MultiQC, NCBI Datasets CLI, jq) are installed automatically by Nextflow on first use; see [Tools and versions](#tools-and-versions).

> [!NOTE]
> The pipeline uses the classic Nextflow script syntax (for example `params.*` assignments in `main.nf`). If a very recent Nextflow release rejects the syntax, pin a release that accepts it, e.g. `NXF_VER=24.10.0 nextflow run main.nf ...`.

### Network access

- **Conda channels** (`bioconda`, `conda-forge`) must be reachable the first time each environment is built.
- **NCBI** must be reachable from the machine running the `get_reference` task: it queries the NCBI taxonomy and downloads the reference genome and annotation.
- **No sequencing reads leave your machine.** Only the species query is sent to NCBI.

---

## Installation

1. **Install Nextflow** (needs Java 17+):

   ```bash
   curl -s https://get.nextflow.io | bash
   chmod +x nextflow
   mv nextflow ~/.local/bin/      # or any directory on your PATH
   nextflow -version
   ```

   Nextflow is also available from Bioconda (`conda install -c bioconda nextflow`).

2. **Install Conda** (Miniconda or Miniforge) if you do not already have it, and make sure the `conda` command is on your `PATH`.

3. **Clone the repository**:

   ```bash
   git clone https://github.com/anan-265/superG.git
   cd superG
   ```

   If the repository is private, authenticate first (SSH key or personal access token).

4. **Check that `unzip` is installed** (`unzip -v`); install it with your system package manager if not.

5. **Run the pipeline.** No further installation step is needed. The first run creates the Conda environments, which can take several minutes. The bundled `nextflow.config` enables Conda and caches all environments in `~/.nextflow/conda`, so later runs start immediately.

> [!TIP]
> If you supply your own configuration with `-c`, keep Conda enabled (`conda.enabled = true`) or add `-with-conda` to the command line.

---

## Quick start

```bash
nextflow run main.nf \
    --in  /path/to/fastq_folder \
    --out /path/to/results \
    --s   "Escherichia coli" \
    --p   1 \
    --t   8
```

- `--in` is a folder containing your `.fastq`/`.fastq.gz` files (single-end, paired-end, or both).
- `--out` is where results are published (created if needed).
- `--s` is the organism: a scientific name or an NCBI Taxonomy ID.
- `--p` is the ploidy (1 for haploid organisms such as most bacteria; default 2).
- `--t` is the number of threads each task may use (default 1).

Add `-resume` to continue an interrupted run, `--mqc` for a MultiQC report and `--qc all` to keep every FastQC artefact. See [Parameters](#parameters) for everything else and [Output](#output) for what you get back.

---

## Input data

### What superG needs

| Input | How it is given | Required |
|-------|-----------------|----------|
| Sequencing reads | A folder of FASTQ files (`--in`) | Yes |
| Organism | Scientific name, common name or NCBI Taxonomy ID (`--s`) | Yes |
| Output location | A folder (`--out`) | Yes |

There is **no sample sheet**: samples are discovered from the file names in the input folder. There is currently **no way to supply your own reference genome or annotation**; they are downloaded for the species you name (see [Species](#species)).

### Read files

| Property | Supported |
|----------|-----------|
| Read type | Short reads (Illumina-style; other short-read platforms via `--platform`). Long reads are not supported. |
| Layout | Single-end, paired-end, or a mixture in the same folder |
| Format | FASTQ (Phred+33), uncompressed or gzip-compressed |
| Paired-end extensions | `.fastq` or `.fastq.gz` only (anything starting `.fastq…` after the `_R1`/`_R2`, `_F`/`_R` or `_1`/`_2` suffix). **`.fq`/`.fq.gz` pairs are not recognised.** |
| Single-end extensions | `.fastq`, `.fastq.gz`, `.fq`, `.fq.gz` |
| Location | Files directly inside `--in`. Sub-folders are **not** searched. |

BAM/CRAM input is not supported; the pipeline starts from FASTQ.

### Naming and pairing rules

Pairs are recognised by three suffix conventions (evaluated together):

| Convention | Mate 1 | Mate 2 | Glob used |
|------------|--------|--------|-----------|
| `R1`/`R2` | `<id>_R1.fastq[.gz]` | `<id>_R2.fastq[.gz]` | `*_{R1,R2}.fastq*` |
| `F`/`R` | `<id>_F.fastq[.gz]` | `<id>_R.fastq[.gz]` | `*_{F,R}.fastq*` |
| `1`/`2` | `<id>_1.fastq[.gz]` | `<id>_2.fastq[.gz]` | `*_{1,2}.fastq*` |

Everything else in the folder is considered for single-end analysis:

- A file is treated as **single-end** if its name contains `fastq` or `fq` **and** it does not look like one mate of a pair (a name matching `…(_R1|_R2|_F|_R|_1|_2).(fastq|fq)…`).
- A file that **looks like a mate but has no partner** (for example `S6_R1.fastq.gz` without `S6_R2.fastq.gz`) is **ignored entirely**. It is neither analysed as single-end nor as a broken pair, so artefacts cannot enter downstream results. This edge case was tested explicitly (commit `6d1537d`).
- Files whose names contain neither `fastq` nor `fq` are ignored.

### Sample IDs

| Layout | Sample ID |
|--------|-----------|
| Paired-end | The part of the name before the suffix group, e.g. `S1` for `S1_R1.fastq.gz` / `S1_R2.fastq.gz` |
| Single-end | The file name up to the **first `.`**, e.g. `S4` for `S4.fastq.gz` |

The sample ID names every downstream file (BAMs, VCFs, reports) and the read group (`ID` and `SM`). Therefore:

- **IDs must be unique across the whole folder**, including between single-end and paired-end samples (a single-end `S1.fastq.gz` and a pair `S1_R1`/`S1_R2` would collide).
- **Avoid `.` (dots), spaces and special characters in sample names.** The FastQC step expects the FastQC archive name to equal `<id>_fastqc.zip`; a name such as `my.sample_R1.fastq.gz` breaks that assumption and the QC task fails.

### Valid and invalid layouts

| Files in the input folder | How superG treats them | Sample ID(s) |
|---------------------------|------------------------|--------------|
| `S1_R1.fastq.gz`, `S1_R2.fastq.gz` | Paired-end | `S1` |
| `S2_1.fastq`, `S2_2.fastq` | Paired-end | `S2` |
| `S3_F.fastq.gz`, `S3_R.fastq.gz` | Paired-end | `S3` |
| `S4.fastq.gz` | Single-end | `S4` |
| `S5.fq.gz` | Single-end | `S5` |
| `S6_R1.fastq.gz` (no `S6_R2`) | Ignored (mate missing) | none |
| `S7_R1.fq.gz`, `S7_R2.fq.gz` | **Ignored** (pairs must use `.fastq`) | none |
| `S8_S1_L001_R1_001.fastq.gz`, `S8_S1_L001_R2_001.fastq.gz` (typical Illumina bcl2fastq names) | **Not recognised as a pair**: processed as two separate single-end samples. Rename to `S8_R1.fastq.gz` / `S8_R2.fastq.gz`. | `S8_S1_L001_R1_001`, `S8_S1_L001_R2_001` |
| `my.sample.fastq.gz` | Single-end, ID `my`, but the QC step fails because of the dot. Rename. | `my` |
| `S1_R1.fastq.gz.md5` next to a real pair | Ignored as a read file, but because it also matches the pair glob it can prevent that pair from forming. Keep the folder clean. | none |
| `notes.txt` | Ignored | none |

### Species

`--s` / `--species` accepts whatever the [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) CLI accepts as a taxon: a **scientific name**, a **common name** or a **numeric NCBI Taxonomy ID**. Quote names that contain spaces.

```bash
--s "Escherichia coli"
--s "Saccharomyces cerevisiae"
--s 562                      # NCBI Taxonomy ID for Escherichia coli
```

From that single input superG derives two things:

**1. The reference genome and annotation.** The pipeline asks NCBI for the RefSeq *reference genome* assemblies of the taxon, sorts them by accession, and uses the **lowest accession** (typically the oldest). It downloads that assembly's genomic FASTA and GFF3. The accession chosen is printed to the console after the heading `Accession ID chosen:`.

**2. The organism type.** The first row of the NCBI taxonomy summary is read and its domain field decides the route:

| Domain value | Pipeline classification | Low-frequency / somatic caller | Raw VCF directory |
|--------------|------------------------|--------------------------------|-------------------|
| `Bacteria`, `Archaea` or `Virus` | `prokaryote` | LoFreq | `variants/somatic_microbe/` |
| anything else | `eukaryote` | GATK Mutect2 | `variants/somatic_eukaryote/` |

The task log of `get_reference` prints `Detected Domain: …` and `Pipeline Classification: …`; check these lines if the caller that ran is not the one you expected.

> [!IMPORTANT]
> Use a **species-level** (or strain-level) taxon that has a RefSeq reference genome. A higher rank (genus, family) matches many assemblies and the lowest-accession rule then picks one for you, which may not be the organism you sequenced. A taxon without a RefSeq reference genome makes `get_reference` fail.

---

## Parameters

Parameters are given on the command line with a **double dash** (`--in`). Single-dash options (`-resume`, `-c`, `-w`) belong to Nextflow itself and are listed under [Nextflow runtime options](#nextflow-runtime-options). superG has no `--help` flag and does not validate parameters up front, so a missing required parameter shows up as a confusing failure later and a misspelt parameter is silently ignored.

### Parameter summary

| Short | Long | Type | Default | Required | Purpose |
|-------|------|------|---------|----------|---------|
| `--in` | `--inputFolder` | path | `''` | **Yes** | Folder containing the FASTQ files |
| `--out` | `--outputFolder` | path | `''` | **Yes** | Folder where results are published |
| `--s` | `--species` | string or integer | `''` | **Yes** | Organism name or NCBI Taxonomy ID |
| `--t` | `--threads` | integer | `1` | No | Threads passed to multi-threaded tools in each task |
| `--p` | `--ploidy` | integer | `2` | No | Ploidy of the sample (FreeBayes, Control-FREEC) |
| none | `--platform` | string | `ILLUMINA` | No | Sequencing platform: read-group `PL` tag and CNV mate orientation |
| `--mqc` | `--multiQC` | boolean | `false` | No | Produce a combined MultiQC report |
| `--qc` | `--QCData` | string | `none` | No | Which FastQC artefacts to keep: `none`, `html`, `data` or `all` |
| none | `--amplicon` | boolean | `false` | No | Amplicon data: never deduplicate reads |
| `--ref` | `--reference` | path | `''` | No | **Reserved, currently unused** |
| `--a` | `--assembled` | boolean | `false` | No | **Reserved, currently unused** |

### Required parameters

**`--in` / `--inputFolder`** — Path to the folder holding the FASTQ files. The folder is read non-recursively. See [Input data](#input-data) for naming rules. Example: `--in /data/run42/fastq`.

**`--out` / `--outputFolder`** — Path of the results folder. Each stage publishes into its own sub-folder (see [Output](#output)). Example: `--out /data/run42/results`.

**`--s` / `--species`** — Organism name or numeric NCBI Taxonomy ID, used to fetch the reference genome and annotation and to classify the organism as prokaryote/virus or eukaryote (see [Species](#species)).

### Optional parameters

**`--t` / `--threads`** (integer, default `1`) — Number of threads handed to the multi-threaded tools in every task (see [Where each parameter takes effect](#where-each-parameter-takes-effect)). Note that tasks of different samples also run in parallel, so total CPU use can exceed this value (see [Performance and resources](#performance-and-resources)).

**`--p` / `--ploidy`** (integer, default `2`) — Ploidy of the sample. Use `1` for haploid organisms (most bacteria, many viruses) and `2` for typical diploid eukaryotes; higher values for polyploids. Used by FreeBayes (`-p`) and Control-FREEC (`ploidy`). LoFreq, Mutect2 and Delly do not use it.

**`--platform`** (string, default `ILLUMINA`) — Sequencing platform. It is written into every read group as `@RG ID:<sample> SM:<sample> PL:<platform>`. The value is not validated; use a valid SAM-specification platform name in upper case (for example `ILLUMINA`). It also affects copy-number calling for paired-end samples: `SOLID` selects mate orientation `FF`, any other value selects `FR`.

**`--mqc` / `--multiQC`** (boolean, default `false`) — Run MultiQC over the raw-read FastQC reports, the trimmed-read FastQC reports and the alignment statistics. Turning it on also keeps the FastQC `.zip` archives (they are MultiQC's input) and therefore publishes them. Use as a flag (`--mqc`) or with a value (`--mqc true`).

**`--qc` / `--QCData`** (string, default `none`) — Controls which FastQC artefacts are kept in `qc/`:

| Value | FastQC `.zip` archive kept | FastQC `.html` report kept |
|-------|----------------------------|----------------------------|
| `none` (default) | only if `--mqc` is set | no |
| `html` | only if `--mqc` is set | yes |
| `data` | yes | no |
| `all` | yes | yes |
| any other value | only if `--mqc` is set | no (a warning is printed and the HTML is deleted) |

The parsed `fastqc_data.txt` file is **always** kept and published, whatever the value, because the trimming step reads it.

**`--amplicon`** (boolean, default `false`) — Declares amplicon (PCR-product) data. In amplicon libraries most reads are legitimately identical, so when this flag is set superG never adds fastp's `--dedup`, even if FastQC flags duplication as `fail`.

### Reserved parameters

**`--ref` / `--reference`** — Originally the path to a user-supplied reference genome (added in commit `60addd3`). Since the introduction of species-based retrieval (commits `d9833e9`, `845a552`, `1d20f0f`) the pipeline no longer reads it; the reference always comes from `--species`. It is declared in `main.nf` but has no effect.

**`--a` / `--assembled`** — Declared in `main.nf` (default `false`) but not used by any module. Passing it has no effect.

### Short and long names

Every user-facing option except `--platform` and `--amplicon` has a short alias and a long name that mean exactly the same thing, e.g. `--in` ≡ `--inputFolder`. Internally the pipeline reads the long names. Pass **one or the other** for a given option, not both.

### Where each parameter takes effect

| Parameter | Used by |
|-----------|---------|
| `--in` | Input discovery in `main.nf` (pair and single-end globbing) |
| `--out` | Every `publishDir` directive |
| `--s` | `get_reference`: taxonomy lookup, accession selection, genome and GFF3 download, organism-type classification |
| `--t` | FastQC `--threads`; fastp `-w`; bwa-mem2 `-t`; samtools sort `-@`; LoFreq `--pp-threads`. Not passed to FreeBayes, Mutect2, Delly, SnpEff, Control-FREEC, bcftools or R. |
| `--p` | FreeBayes `-p`; Control-FREEC `ploidy` |
| `--platform` | bwa-mem2 read group (`PL`); Control-FREEC `mateOrientation` for paired-end samples |
| `--mqc` | Retention of FastQC archives; execution of `multiQC` |
| `--qc` | Retention of FastQC archives and HTML reports |
| `--amplicon` | Deduplication decision in `seTrimming` / `peTrimming` |

### Nextflow runtime options

These start with a single dash and are handled by Nextflow, not by superG.

| Option | Purpose |
|--------|---------|
| `-resume` | Re-use cached results from a previous run (including the reference download and index builds). |
| `-work-dir <dir>` (`-w`) | Location of the work directory (default `./work`). Put it on a fast disk with plenty of space. |
| `-c <file>` | Add your own configuration (executor, queue, memory, CPUs, Conda settings). |
| `-params-file <file>` | Read superG parameters from a YAML or JSON file. |
| `-with-report`, `-with-timeline`, `-with-trace`, `-with-dag` | Write execution report, timeline, trace and DAG files. |
| `-bg` | Run in the background (redirect stdout to a log file). |
| `-ansi-log false` | Plain, line-by-line console output (best for log files and CI). |
| `-with-conda` | Only needed if Conda is not already enabled by the configuration. |

---

## Usage examples

### Minimal run

```bash
nextflow run main.nf --in reads --out results --s "Escherichia coli" --p 1 --t 4
```

### Bacterial isolate with full QC output

```bash
nextflow run main.nf \
    --in  /data/isolate_run/fastq \
    --out /data/isolate_run/results \
    --s   "Staphylococcus aureus" \
    --p   1 \
    --t   16 \
    --mqc \
    --qc  all \
    -resume
```

Keeps every FastQC artefact (`.zip`, `.html`, parsed data) and writes `multiQC/multiqc_report.html`.

### Using an NCBI Taxonomy ID

```bash
nextflow run main.nf --in reads --out results --s 562 --p 1 --t 8
```

### Diploid eukaryote

```bash
nextflow run main.nf \
    --in  /data/plant/fastq \
    --out /data/plant/results \
    --s   "Arabidopsis thaliana" \
    --p   2 \
    --t   32
```

The organism is classified as a eukaryote, so Mutect2 runs for somatic calling. Expect much larger memory and run-time demands than for bacteria.

### Amplicon data

```bash
nextflow run main.nf --in amplicons --out results --s "Escherichia coli" --p 1 --t 8 --amplicon
```

fastp deduplication is suppressed for all samples.

### Parameters file

```yaml
# params.yaml
in: /data/fastq
out: /data/results
s: Escherichia coli
p: 1
t: 8
mqc: true
qc: all
```

```bash
nextflow run main.nf -params-file params.yaml -resume
```

### Background execution and run reports

```bash
nextflow run main.nf --in reads --out results --s "Escherichia coli" --p 1 --t 8 \
    -ansi-log false \
    -with-report report.html -with-timeline timeline.html -with-trace trace.txt \
    -bg > superG.log
```

### Cluster execution

superG does not ship scheduler profiles. Supply your own configuration:

```groovy
// cluster.config
conda.enabled  = true
conda.cacheDir = '/shared/path/conda_envs'   // shared by all nodes

process {
    executor = 'slurm'
    queue    = 'normal'
    withName: 'alignment|sort_bam|seTrimming|peTrimming|lofreq' {
        cpus   = 8        // match --t 8
        memory = '16 GB'
        time   = '12h'
    }
}
```

```bash
nextflow run main.nf -c cluster.config --in reads --out results --s "Escherichia coli" --p 1 --t 8
```

---

## Pipeline steps in detail

### 1. Reading and classifying the input

`main.nf` builds three paired-end channels with `fromFilePairs` (`*_{R1,R2}.fastq*`, `*_{F,R}.fastq*`, `*_{1,2}.fastq*`) and mixes them into one channel of `[id, [mate1, mate2]]`. All files in the folder are then scanned: those that do not match a paired-end suffix (`_R1`, `_R2`, `_F`, `_R`, `_1`, `_2` followed by `.fastq` or `.fq`) and whose name contains `fastq` or `fq` become single-end samples `[id, [file]]`, with the ID taken from `simpleName` (everything before the first dot). See [Naming and pairing rules](#naming-and-pairing-rules).

### 2. Reference retrieval and organism type

Workflow `get_species` runs process `get_reference` once, with the value of `--species`. Environment: `ncbi-datasets-cli` and `jq`.

1. `datasets download taxonomy taxon "<species>"` fetches the taxonomy summary; the second line of `taxonomy_summary.tsv` (the first result) is read and its domain field (column 11) is stored.
2. `Bacteria`, `Archaea` and `Virus` → `prokaryote`; any other value → `eukaryote`. This is exported as the `type` output.
3. `datasets summary genome taxon "<species>" --reference --assembly-source RefSeq` lists RefSeq reference genomes; `jq` sorts them by accession and keeps the first (`ACCESSION`).
4. `datasets download genome accession <ACCESSION> --include genome,gff3,cds,protein` downloads the assembly. The genomic FASTA (excluding CDS/RNA FASTA files) is saved as `reference.fasta` and the GFF3 as `annotation.gff`. The CDS and protein files are downloaded but not used downstream.

Outputs: `ref_seq` (`reference.fasta`), `ref_gff` (`annotation.gff`), `type` (`prokaryote`/`eukaryote`) and `accession`. This step is not published to `--out`; the files live in the task's work directory (see [Files that stay in the work directory](#files-that-stay-in-the-work-directory)). The chosen accession is printed on the console.

### 3. Raw read QC

Workflow `QC` (imported as `rawQC`) runs `singleQC` for single-end and `pairQC` for paired-end samples. Environment: `fastqc`.

- FastQC runs on each read file with `--threads <--t>`.
- `fastqc_data.txt` is extracted from the FastQC archive (`unzip -p`) and saved as `<id>.fastqc_data.txt` (single-end) or `<id>.1.fastqc_data.txt` / `<id>.2.fastqc_data.txt` (paired-end). These text files drive the adaptive trimming.
- The `.zip` archive and `.html` report are kept or deleted according to `--qc` and `--mqc` (see [Optional parameters](#optional-parameters)).

Each raw QC text file is then joined back to its reads by sample ID and passed to trimming.

### 4. Adaptive trimming

Workflow `trimming` runs `seTrimming` for single-end and `peTrimming` for paired-end samples. Environment: `fastp`. Rather than fixed settings, a bash/awk block inside each process parses the sample's own `fastqc_data.txt` and builds the fastp command.

#### FastQC metrics parsed

| Metric | FastQC module | Summary computed |
|--------|---------------|------------------|
| Basic statistics | Basic Statistics | Total sequences, total bases, sequence length and %GC are printed to the task log; they do not influence trimming. |
| Lower quartile | Per base sequence quality | The *Lower Quartile* column averaged over all positions; its floor is `FLOOR_AVG_Q1`. (Mean, median, upper quartile and 10th/90th percentile averages are computed too but not used.) |
| Mean read quality | Per sequence quality scores | Count-weighted mean of the per-read quality scores. |
| Composition deviation | Per base sequence content | For each position, the Euclidean distance of the %G, %A, %T and %C values from 25 %. |
| N threshold | Per base N content | The 95th percentile of the per-position N percentage. |
| Duplication status | Sequence Duplication Levels | Module status: `pass`, `warn` or `fail`. |
| Adapter status | Adapter Content | Module status: `pass`, `warn` or `fail`. |

#### Decision rules

| Aspect | Rule | fastp argument |
|--------|------|----------------|
| Quality trimming | `FLOOR_AVG_Q1`, **capped at 30** (fastp's limit for the mean-quality threshold), is used for both the window mean-quality and the qualified-base threshold. Trimming is from the 3′ end (`--cut_right`). | `--cut_right -M <Q> -q <Q>` |
| Minimum read quality | If the mean read quality is **above 27**, reads with mean quality below 20 are discarded. Otherwise no filter is added. | `--average_qual 20` |
| 5′ clip, base composition | First position from which **three consecutive windows of three bases** all have mean deviation ≤ 10; the clip is that position − 1. If no such stable region exists, clip up to the **last position whose deviation exceeds 10**. | part of `--trim_front1` / `--trim_front2` |
| 5′ clip, N content | Scanning from the 5′ end, every position with N % above the 95th-percentile threshold records its position as the clip length and resets a counter; once **three consecutive positions** are at or below the threshold, that clip length is final (0 if none exceeded it). | part of `--trim_front1` / `--trim_front2` |
| Final 5′ clip | The **larger** of the composition clip and the N clip. | `--trim_front1 <N>` (read 1), `--trim_front2 <N>` (read 2) |
| Deduplication | If Sequence Duplication Levels is `fail` **and** `--amplicon` is not set. | `--dedup` |
| Adapters | If Adapter Content is `pass`, adapter trimming is switched off; otherwise fastp's default adapter handling stays on. | `--disable_adapter_trimming` |
| Threads | `--threads` | `-w <threads>` |

All other fastp settings stay at fastp's defaults.

#### Paired-end specifics

Each mate's `fastqc_data.txt` is analysed separately and the results are combined:

- `-M`/`-q`: the **lower** of the two mates' `FLOOR_AVG_Q1` values, then capped at 30.
- `--average_qual`: the **lower** of the two mates' mean read qualities is compared with 27.
- 5′ clip: computed **independently per mate** (`--trim_front1` from mate 1, `--trim_front2` from mate 2).
- `--dedup`: added if **either** mate fails duplication (and `--amplicon` is off).
- Adapter trimming is disabled **only if both** mates pass the adapter check.

#### Resulting commands

Single-end:

```bash
fastp -i <reads> -o <id>_trimmed.fastq.gz \
      [--dedup] [--disable_adapter_trimming] \
      --cut_right -M <Q> -q <Q> [--average_qual 20] \
      --trim_front1 <N> -w <threads>
```

Paired-end:

```bash
fastp --in1 <R1> --in2 <R2> \
      --out1 <id>_trimmed_1.fastq.gz --out2 <id>_trimmed_2.fastq.gz \
      -h <id>.fastp_report.html -j <id>.fastp_report.json \
      [--dedup] [--disable_adapter_trimming] \
      --cut_right -M <Q> -q <Q> [--average_qual 20] \
      --trim_front1 <N1> --trim_front2 <N2> -w <threads>
```

*Illustration:* if the lower quartile averages 33.6 across positions, `FLOOR_AVG_Q1` is 33, which is capped to 30 → `-M 30 -q 30`; if it averages 24.2, the command uses `-M 24 -q 24`.

The task log (`.command.log` in the task's work directory) prints the extracted values, the derived flags and the exact fastp command, which is the quickest way to see why a sample was trimmed the way it was. fastp's own HTML/JSON reports are written to the task directory and are not published.

### 5. Post-trimming QC

The same `QC` workflow, imported a second time as `trimmedQC`, runs FastQC on the trimmed reads. Sample IDs get the suffix `_trimmed` (e.g. `S1_trimmed.1.fastqc_data.txt`), so raw and trimmed results sit side by side in `qc/`. Retention of archives and HTML follows `--qc` / `--mqc` exactly as for raw QC.

### 6. Reference indexing

Process `indexing` (once per run) prepares the downloaded reference for everything downstream. Environment: `bwa-mem2` 2.2.1, `samtools` 1.16.1, `picard` 2.27.5.

```bash
bwa-mem2 index reference.fasta                 # .0123 .amb .ann .bwt.2bit.64 .pac
samtools faidx reference.fasta                 # reference.fasta.fai
picard CreateSequenceDictionary R=reference.fasta O=reference.dict
```

### 7. Alignment

Process `alignment` aligns the **trimmed** reads of every sample, single-end or paired-end. Environment: `bwa-mem2` 2.2.1, `samtools` 1.16.1.

```bash
RG="@RG\tID:<id>\tSM:<id>\tPL:<--platform>"
bwa-mem2 mem -t <--t> -R "$RG" reference.fasta <reads> | samtools view -bS - > <id>.bam
```

SAM output is piped straight into `samtools view`, so only a compressed BAM is written. The read group (`ID` and `SM` = sample ID, `PL` = `--platform`) is what GATK Mutect2 needs.

### 8. Sorting, duplicate marking and statistics

Process `sort_bam`. Environment: `samtools` 1.16.1, `picard` 2.27.5.

```bash
samtools sort -@ <--t> -o <id>.temp.bam <id>.bam
picard MarkDuplicates I=<id>.temp.bam O=<id>.sorted.bam M=<id>.dup_metrics.txt \
       ASSUME_SORTED=true REMOVE_DUPLICATES=false
samtools index <id>.sorted.bam
samtools stats <id>.sorted.bam > <id>.stats.txt
```

Duplicates are **marked, not removed**. The outputs are `<id>.sorted.bam` with `<id>.sorted.bam.bai` (used by all variant, SV and CNV steps) and `<id>.stats.txt` / `<id>.dup_metrics.txt` (used by MultiQC). None of these are published to `--out`.

### 9. Variant calling

Workflow `variant_calling` runs three callers on every sorted BAM, always with default settings.

| Caller | Runs for | Command (simplified) | Raw VCF |
|--------|----------|----------------------|---------|
| **FreeBayes** 1.3.6 (germline) | every sample | `freebayes -f <ref> -p <--p> <bam>` | `<id>.germline.vcf` |
| **LoFreq** 2.1.5 (low-frequency) | prokaryote/virus references | `lofreq call-parallel --pp-threads <--t> -f <ref> -o <vcf> <bam>` | `<id>.somatic.prokaryote.vcf` |
| **GATK Mutect2** 4.4.0.0 (somatic) | eukaryote references | `gatk Mutect2 -R <ref> -I <bam> -O <vcf>` | `<id>.somatic.eukaryote.vcf` |

The routing uses the `type` produced in step 2: the sorted-BAM channel is combined with the type and branched, so exactly one of LoFreq or Mutect2 runs per sample.

> [!NOTE]
> These are **raw call sets**. FreeBayes output is unfiltered. LoFreq runs with its defaults (SNVs; indel calling is not switched on). Mutect2 runs in tumour-only mode without `FilterMutectCalls`, a panel of normals or a germline resource. Apply your own filtering before interpreting the calls.

### 10. Variant annotation

Environment: `snpeff` 5.3.

- **`snpeff_db`** (once per run) builds a custom SnpEff database from the downloaded FASTA and GFF3 (arranged as `data/custom_genome/sequences.fa` and `genes.gff`, with a minimal `snpeff.config`): `snpEff build -gff3 -noCheckCds -noCheckProtein -c snpeff.config -v custom_genome`.
- **`annotateVariants`** annotates every call set (germline plus the LoFreq or Mutect2 set), tagging each as `germline` or `somatic`:

  ```bash
  snpEff ann -c snpeff.config -v custom_genome <vcf> > <id>.<type>.annotated.vcf \
             -s <id>.<type>.snpeff.html
  ```

Annotated VCFs and the SnpEff summary reports are published to `variants/germline/` and `variants/somatic/`.

### 11. Structural variants

Workflow `get_structure_variants`, **paired-end samples only** (Delly needs paired-end reads; single-end samples are filtered out before this step).

1. **`call_sv`** (Delly 1.7.2, bcftools 1.22):

   ```bash
   delly call -g <reference> -q 20 -o <id>.bcf <id>.sorted.bam
   bcftools view <id>.bcf > <id>.sv.vcf
   ```

   `-q 20` sets the minimum paired-end mapping quality. `<id>.sv.vcf` contains all Delly calls (types DEL, DUP, INV, INS and BND), including those that are not `PASS`.

2. **`visualise_sv`** (bcftools 1.16, R 4.2, circlize 0.4.15):
   - `bcftools query` keeps only `PASS` calls and writes `<id>.sv.bed` (chromosome, start, end, SV type).
   - The first two columns of the FASTA index become the genome layout.
   - If the BED file is empty, `<id>.circos.svg` contains the message "No Structural Variants Found".
   - Otherwise a circos plot is drawn with each sequence as an ideogram and one track of SV intervals, coloured red for deletions (`DEL`), green for duplications (`DUP`), blue for inversions (`INV`) and **orange for every other type**, which the legend labels "Insertion" (this colour also covers translocation/BND calls).

### 12. Copy-number variation

Workflow `cnv` and process `cnv_call` (Control-FREEC 11.6, samtools 1.16, R 4.2) run for **every sample, single-end and paired-end**, without a matched control.

**Mate orientation.** Paired-end samples get `FR` (or `FF` when `--platform SOLID`); single-end samples get `0`.

**Preparation.** The reference FASTA is split into one file per sequence in a `chromosomes/` directory, named after the first word of each header (e.g. `NC_000913.3.fa`).

**Configuration.** A Control-FREEC `config.txt` is generated by a shell function that takes the window size:

| Option | Value |
|--------|-------|
| `chrLenFile` | The reference FASTA index (`.fai`) |
| `ploidy` | `--ploidy` |
| `window` | `1000`, then `10000`, then `50000` (see below) |
| `printNA` | `FALSE` |
| `chrFiles` | `chromosomes/` |
| `outputDir` | `.` |
| `mateFile` | The sorted BAM |
| `inputFormat` | `BAM` |
| `mateOrientation` | `0` (single-end), `FR` or `FF` (paired-end) |

**Automatic resolution fallback.** FREEC is run with a 1,000 bp window. If it fails, it is rerun at 10,000 bp, and if that fails at 50,000 bp. Each attempt is recorded in `<id>_summary.txt`, for example:

```text
Attempt 1 Failed. Retrying with lower resolution of 10000
Attempt 2 Success.
```

If all three attempts fail, the file ends with `Attempt 3 Failed. Exiting.`, the CNV and ratio outputs are absent, and **the pipeline still continues** (the process does not fail). Always check `<id>_summary.txt`.

### 13. MultiQC

Runs only with `--mqc`. The process receives, once, every raw-read FastQC archive, every trimmed-read FastQC archive and every sample's `stats` and `dup_metrics` files, and runs `multiqc .`. The result is a single HTML report in `multiQC/`. fastp's own reports are not part of it.

---

## Output

All paths are relative to `--out`. A sample `S1` is paired-end (`S1_R1.fastq.gz`, `S1_R2.fastq.gz`), `S2` is single-end (`S2.fastq.gz`), the organism is a prokaryote, and the run used `--qc all --mqc`.

### Directory structure

```text
results/
├── qc/
│   ├── pairEnd/
│   │   ├── S1.1.fastqc_data.txt            S1.2.fastqc_data.txt
│   │   ├── S1.1_fastqc.zip                 S1.2_fastqc.zip
│   │   ├── S1.1.fastqc.html                S1.2.fastqc.html
│   │   └── S1_trimmed.{1,2}.fastqc_data.txt / _fastqc.zip / .fastqc.html   (after trimming)
│   └── singleEnd/
│       ├── S2.fastqc_data.txt
│       ├── S2_fastqc.zip
│       ├── S2.fastqc.html
│       └── S2_trimmed.fastqc_data.txt / _fastqc.zip / .fastqc.html          (after trimming)
├── trimming/
│   ├── pe/
│   │   ├── S1_trimmed_1.fastq.gz
│   │   └── S1_trimmed_2.fastq.gz
│   └── se/
│       └── S2_trimmed.fastq.gz
├── variants/
│   ├── germline/
│   │   ├── S1.germline.vcf                 S2.germline.vcf
│   │   ├── S1.germline.annotated.vcf       S2.germline.annotated.vcf
│   │   └── S1.germline.snpeff.html         S2.germline.snpeff.html
│   ├── somatic/
│   │   ├── S1.somatic.annotated.vcf        S2.somatic.annotated.vcf
│   │   └── S1.somatic.snpeff.html          S2.somatic.snpeff.html
│   └── somatic_microbe/                    (prokaryote/virus; eukaryotes: somatic_eukaryote/)
│       ├── S1.somatic.prokaryote.vcf
│       └── S2.somatic.prokaryote.vcf
├── structural_variants/                    (paired-end samples only)
│   ├── S1.sv.vcf
│   ├── S1.sv.bed
│   └── S1.circos.svg
├── cnv_calls/
│   ├── S1_CNVs     S1.ratio.txt     S1_summary.txt
│   └── S2_CNVs     S2.ratio.txt     S2_summary.txt
└── multiQC/
    └── multiqc_report.html                 (only with --mqc)
```

### File reference

| Location | File | Content | When |
|----------|------|---------|------|
| `qc/singleEnd/` | `<id>.fastqc_data.txt` | Parsed FastQC data (input to trimming) | always |
| `qc/singleEnd/` | `<id>_fastqc.zip` | FastQC archive | `--mqc`, or `--qc data` / `all` |
| `qc/singleEnd/` | `<id>.fastqc.html` | FastQC report | `--qc html` / `all` |
| `qc/pairEnd/` | `<id>.1.fastqc_data.txt`, `<id>.2.fastqc_data.txt` | Parsed FastQC data per mate | always |
| `qc/pairEnd/` | `<id>.1_fastqc.zip`, `<id>.2_fastqc.zip` | FastQC archives per mate | `--mqc`, or `--qc data` / `all` |
| `qc/pairEnd/` | `<id>.1.fastqc.html`, `<id>.2.fastqc.html` | FastQC reports per mate | `--qc html` / `all` |
| `qc/…` | the same files with `<id>_trimmed` in place of `<id>` | Post-trimming QC | same conditions |
| `trimming/se/` | `<id>_trimmed.fastq.gz` | Trimmed single-end reads | always |
| `trimming/pe/` | `<id>_trimmed_1.fastq.gz`, `<id>_trimmed_2.fastq.gz` | Trimmed paired-end reads | always |
| `variants/germline/` | `<id>.germline.vcf` | Raw FreeBayes calls | always |
| `variants/germline/` | `<id>.germline.annotated.vcf`, `<id>.germline.snpeff.html` | SnpEff-annotated germline calls and summary | always |
| `variants/somatic_microbe/` | `<id>.somatic.prokaryote.vcf` | Raw LoFreq calls | prokaryote/virus |
| `variants/somatic_eukaryote/` | `<id>.somatic.eukaryote.vcf` | Raw Mutect2 calls | eukaryote |
| `variants/somatic/` | `<id>.somatic.annotated.vcf`, `<id>.somatic.snpeff.html` | SnpEff-annotated LoFreq/Mutect2 calls and summary | always |
| `structural_variants/` | `<id>.sv.vcf` | All Delly calls | paired-end samples |
| `structural_variants/` | `<id>.sv.bed` | `PASS` SV intervals (chromosome, start, end, type); loadable in IGV | paired-end samples |
| `structural_variants/` | `<id>.circos.svg` | Circos plot of `PASS` SVs | paired-end samples |
| `cnv_calls/` | `<id>_CNVs` | Control-FREEC copy-number segments | if FREEC succeeded |
| `cnv_calls/` | `<id>.ratio.txt` | Control-FREEC per-window ratio profile | if FREEC succeeded |
| `cnv_calls/` | `<id>_summary.txt` | Which window size was used and which attempts failed | always |
| `multiQC/` | `multiqc_report.html` | Combined QC report | `--mqc` |

### Files that stay in the work directory

The following are **not** published to `--out`. They remain in the Nextflow `work/` directory (find them with, for example, `find work -name "*.sorted.bam"`):

- The downloaded `reference.fasta` and `annotation.gff` (the chosen accession is shown on the console only; capture the console output if you need to record it)
- The bwa-mem2 index, the `.fai` and the Picard `.dict`
- The SnpEff database directory (`data/`)
- `<id>.bam`, `<id>.temp.bam`, `<id>.sorted.bam`, `<id>.sorted.bam.bai`
- `<id>.stats.txt` (samtools stats) and `<id>.dup_metrics.txt` (Picard MarkDuplicates)
- fastp HTML and JSON reports
- Delly's `<id>.bcf`
- Other Control-FREEC outputs (e.g. read-count profiles, run information)
- SnpEff gene summaries, Mutect2 `.stats` and index files

If you need the BAMs or the reference as results, copy them out of `work/` after the run or add `publishDir` directives to `modules/alignment.nf` and `modules/reference.nf`.

### Symlinks versus copies

- **Copies** (`mode: 'copy'`): QC files, annotated VCFs and SnpEff reports, structural-variant files, CNV files, MultiQC report.
- **Symbolic links** (Nextflow's default): trimmed FASTQ files in `trimming/se/` and `trimming/pe/`, and the raw VCFs in `variants/germline/`, `variants/somatic_microbe/` and `variants/somatic_eukaryote/`.

The links point into `work/`. If you delete or clean `work/` (including `nextflow clean`), those files become dangling. Materialise them first, e.g. `cp -rL results/trimming results_final/` or `rsync -aL`.

### Reading the main results

- **Trimmed FASTQ** — standard gzip FASTQ ready for any downstream tool.
- **VCFs** — standard VCF; the `annotated` versions add SnpEff `ANN` fields from the species' RefSeq annotation. Raw call sets are unfiltered.
- **`<id>.sv.vcf` / `.sv.bed`** — Delly structural variants. The BED file contains only `PASS` records.
- **`<id>.circos.svg`** — one ring per genome sequence with SV intervals coloured by type (see [step 11](#11-structural-variants)).
- **`<id>_CNVs`** — predicted copy-number segments with gain/loss calls. **`<id>.ratio.txt`** — per-window ratio profile. Read **`<id>_summary.txt`** first to learn which window size produced the result.

---

## Tools and versions

All tools are installed through the `conda` directive of the process that uses them. "Unpinned" means the newest compatible build is resolved when the environment is first created and then cached.

| Tool | Conda package | Version | Process(es) | Purpose |
|------|---------------|---------|-------------|---------|
| NCBI Datasets CLI | `conda-forge::ncbi-datasets-cli` | unpinned | `get_reference` | Taxonomy lookup, genome and GFF3 download |
| jq | `conda-forge::jq` | unpinned | `get_reference` | Select the reference accession from JSON |
| FastQC | `bioconda::fastqc` | unpinned | `singleQC`, `pairQC` | Read QC |
| MultiQC | `bioconda::multiqc` | unpinned | `multiQC` | Aggregated QC report |
| fastp | `bioconda::fastp` | unpinned | `seTrimming`, `peTrimming` | Read trimming and filtering |
| BWA-MEM2 | `bioconda::bwa-mem2` | 2.2.1 | `indexing`, `alignment` | Indexing and alignment |
| SAMtools | `bioconda::samtools` | 1.16.1 (alignment module), 1.16 (CNV) | `indexing`, `alignment`, `sort_bam`, `cnv_call` | FASTA index, BAM conversion, sorting, indexing, statistics |
| Picard | `bioconda::picard` | 2.27.5 | `indexing`, `sort_bam` | Sequence dictionary, duplicate marking |
| FreeBayes | `bioconda::freebayes` | 1.3.6 | `freebayes` | Germline variant calling |
| GATK4 | `bioconda::gatk4` | 4.4.0.0 | `mutect2` | Somatic variant calling (eukaryotes) |
| LoFreq | `bioconda::lofreq` | 2.1.5 | `lofreq` | Low-frequency variant calling (prokaryotes/viruses) |
| SnpEff | `bioconda::snpeff` | 5.3 | `snpeff_db`, `annotateVariants` | Variant annotation |
| Delly | `bioconda::delly` | 1.7.2 | `call_sv` | Structural variant calling |
| BCFtools | `bioconda::bcftools` | 1.22 (`call_sv`), 1.16 (`visualise_sv`) | `call_sv`, `visualise_sv` | BCF to VCF, SV filtering |
| R | `conda-forge::r-base` | 4.2 | `visualise_sv`, `cnv_call` | Plotting; required by Control-FREEC |
| circlize | `conda-forge::r-circlize` | 0.4.15 | `visualise_sv` | Circos plot |
| Control-FREEC | `bioconda::control-freec` | 11.6 | `cnv_call` | Copy-number calling |

> For strict reproducibility, pin the unpinned tools (FastQC, MultiQC, fastp, NCBI Datasets CLI, jq) by editing the `conda` directives in the modules, and record the NCBI accession that `get_reference` selected, since NCBI's reference set can change over time.

---

## Performance and resources

- **Threads.** `--t` is handed to FastQC, fastp, bwa-mem2, samtools sort and LoFreq (see [Where each parameter takes effect](#where-each-parameter-takes-effect)). FastQC is invoked on one file at a time, so extra threads give it no speed-up. FreeBayes, Mutect2, Delly, SnpEff, Control-FREEC and bcftools run single-threaded here.
- **No resource directives.** The modules declare no `cpus`, `memory` or `time`. Nextflow therefore schedules every task as a one-CPU task, whatever `--t` says. On a single machine many samples can run at once, each using `--t` threads, which can oversubscribe the CPUs. Choose a modest `--t`, or limit concurrency in your own configuration (`executor.queueSize`, `process.maxForks`). On a cluster, set `cpus`/`memory`/`time` yourself (see [Cluster execution](#cluster-execution)).
- **Heavy steps.** bwa-mem2 indexing and alignment, SnpEff database construction, Mutect2 and (for large genomes) Control-FREEC dominate run time and memory for eukaryotes. Bacterial and viral genomes are light.
- **First run.** Creating the Conda environments is the slowest part of a first run. Environments are cached (the bundled configuration uses `~/.nextflow/conda`); on shared systems point `conda.cacheDir` at a shared location.
- **Resuming.** `-resume` re-uses the reference download, indexes and the SnpEff database as long as `--s` and the code are unchanged.
- **Disk.** Every sample leaves a trimmed FASTQ copy, an unsorted BAM, a temporary sorted BAM and the final marked BAM in `work/`.

---

## Troubleshooting

### Common problems

| Symptom | Likely cause | Fix |
|---------|--------------|-----|
| Run finishes almost immediately; only the reference download runs | `--in` is wrong, or no file matches the naming rules | Check the path, the extensions and [Naming and pairing rules](#naming-and-pairing-rules). |
| A paired-end sample is analysed as two single-end samples | Illumina-style names such as `S_L001_R1_001.fastq.gz` | Rename to `<id>_R1.fastq.gz` / `<id>_R2.fastq.gz`. |
| Paired files are silently skipped | `.fq` / `.fq.gz` pair, a missing mate, or a stray sidecar file matching the pair pattern (e.g. `.md5`) | Use `.fastq` for pairs, check both mates exist, keep the folder clean. |
| `unzip` cannot find `<id>_fastqc.zip` in a QC task | A dot in the sample name | Remove dots from file names. |
| `get_reference` fails | No internet access from the task, misspelt taxon, taxon has no RefSeq reference genome (the accession comes back empty), or the assembly has no GFF3 | Check connectivity and spelling, use a species-level taxon with a RefSeq reference genome. |
| The wrong somatic caller ran | The domain value did not match `Bacteria`, `Archaea` or `Virus` exactly | Read `Detected Domain` and `Pipeline Classification` in the `get_reference` task log. |
| Conda environment creation is slow or fails | Channel access, solver conflicts, full disk, offline compute node | Check `bioconda`/`conda-forge` access, enable Mamba or Micromamba in Nextflow, free disk space, build on a node with internet access. |
| A task is killed (out of memory) | Large eukaryotic genome; no memory directive is set | Raise memory per process in your own `-c` configuration. |
| Trimmed FASTQ or raw VCF links are broken | `work/` was deleted or cleaned | Copy results with `cp -L` / `rsync -L` before cleaning. |
| No BAM files or reference in `--out` | They are not published | Look in `work/` (see [Files that stay in the work directory](#files-that-stay-in-the-work-directory)). |
| No MultiQC report | `--mqc` was not given | Add `--mqc` (double dash). |
| A parameter seems ignored | Single dash used, typo, or both short and long form given | Use `--name`; check the spelling against [Parameter summary](#parameter-summary). |
| No structural-variant files for a sample | The sample is single-end | Delly needs paired-end reads. |
| `S1.circos.svg` says "No Structural Variants Found" | No `PASS` structural variants for that sample | Inspect `<id>.sv.vcf` for filtered calls. |
| CNV files are missing for a sample | All three FREEC attempts failed | Read `<id>_summary.txt` and the task's `.command.log`. |

### Diagnosing a failed run

1. The error message names the failing process and its work directory (`work/ab/cdef12…`).
2. In that directory, read `.command.log` (combined output), `.command.err` and `.command.sh` (the exact script). `bash .command.run` re-executes the task.
3. For trimming problems, the log lists the extracted FastQC values and the fastp command that was built.
4. `.nextflow.log` in the launch directory has the full Nextflow trace.

### Reproducibility checklist

- Keep `nextflow -version`, the full command line (or `-params-file`) and `.nextflow.log`.
- Capture the console output (`| tee run.log` with `-ansi-log false`): it contains the `Accession ID chosen:` line.
- Keep `-with-report` / `-with-trace` outputs.
- Pin the unpinned Conda packages (see [Tools and versions](#tools-and-versions)).

---

## Known limitations

These describe the current behaviour of the code.

1. **Reference is automatic.** It always comes from `--species`; `--reference` is not wired in. Selection uses the lowest RefSeq reference-genome accession, so ambiguous or higher-rank taxa give an arbitrary choice, and taxa without a RefSeq reference genome (or without a GFF3) fail.
2. **Organism type is a string match.** Only the exact values `Bacteria`, `Archaea` and `Virus` are treated as prokaryote; everything else, including unexpected labels, is a eukaryote.
3. **Strict file-name conventions.** Pairs need `_R1/_R2`, `_F/_R` or `_1/_2` before `.fastq`; `.fq` pairs and `_001`-style names are not recognised; sample IDs must not contain dots.
4. **Single-end samples get no structural-variant calls**; they do get CNV calls.
5. **Raw, unfiltered variant calls.** No filtering, panel of normals or germline resource; LoFreq reports SNVs only (default settings); Mutect2 runs tumour-only.
6. **CNV without a matched control**, with fixed window fall-backs (1,000, 10,000, 50,000 bp). Failure does not stop the pipeline.
7. **Circos legend.** Any SV type other than DEL, DUP or INV is drawn in orange and labelled "Insertion".
8. **Intermediate files are not published** (BAMs, reference, indexes, SnpEff database, fastp reports); trimmed FASTQ files and raw VCFs are symlinks.
9. **No parameter validation, no `--help`, no stage switches.** Required parameters are not checked; all stages always run.
10. **Reserved parameters.** `--reference` and `--assembled` have no effect.
11. **Conda only.** There are no container profiles, and several tool versions are unpinned.
12. **fastp reports are not included in MultiQC.**
13. **No retry logic.** The modules define no `errorStrategy`, so Nextflow's default behaviour (stop on the first failed task) applies unless you configure otherwise. The CNV step is the exception: it records failures instead of failing.

---

## Repository layout and developer notes

### Layout

```text
superG/
├── main.nf                      # parameters, input discovery, workflow wiring
├── nextflow.config              # enables Conda; caches environments in ~/.nextflow/conda
└── modules/
    ├── qc.nf                    # singleQC, pairQC, multiQC, workflow QC
    ├── trimming.nf              # seTrimming, peTrimming, workflow trimming
    ├── alignment.nf             # indexing, alignment, sort_bam, workflow align
    ├── reference.nf             # get_reference, workflow get_species
    ├── snp.nf                   # freebayes, mutect2, lofreq, snpeff_db, annotateVariants, workflow variant_calling
    ├── structureVariants.nf     # call_sv, visualise_sv, workflow get_structure_variants
    └── cnv.nf                   # cnv_call, workflow cnv
```

### Modules, workflows and processes

| Module | Workflow | `take` | `emit` | Processes |
|--------|----------|--------|--------|-----------|
| `qc.nf` | `QC` | `singles`, `pairs` | `qc_text`, `qc_textPE`, `qc_zip`, `qc_zipPE` | `singleQC`, `pairQC` (plus standalone `multiQC`) |
| `trimming.nf` | `trimming` | `ch_for_trim_se`, `ch_for_trim_pe` | `ch_for_alignment`, `ch_se_trimmed_for_qc`, `ch_pe_trimmed_for_qc`, `ch_pe_ids` | `seTrimming`, `peTrimming` |
| `alignment.nf` | `align` | `refSeq`, `ch_for_alignment` | `alignmentStats`, `samtools_faidx`, `align_sorted`, `picard_dict` | `indexing`, `alignment`, `sort_bam` |
| `reference.nf` | `get_species` | none (reads `params.species`) | `ref_seq`, `ref_gff`, `type` | `get_reference` (outputs `ref_seq`, `ref_gff`, `type`, `accession`) |
| `snp.nf` | `variant_calling` | `ch_bams`, `ch_faidx`, `ch_picard_dict`, `type`, `ref_seq`, `ref_gff` | `germVariants`, `somaticVariants` | `freebayes`, `mutect2`, `lofreq`, `snpeff_db`, `annotateVariants` |
| `structureVariants.nf` | `get_structure_variants` | `bam`, `faidx`, `picard_dict`, `ch_pe_ids` | `sv` | `call_sv`, `visualise_sv` |
| `cnv.nf` | `cnv` | `bam`, `reference`, `picard_dict`, `ploidy`, `ch_pe_ids`, `platform` | none | `cnv_call` |

`main.nf` imports `QC` twice (`QC as rawQC`, `QC as trimmedQC`) and `multiQC` once.

### Channel shapes

| Channel | Shape |
|---------|-------|
| Raw single-end reads | `[id, [file]]` |
| Raw paired-end reads | `[id, [mate1, mate2]]` |
| FastQC text, single-end | `[id, fastqc_data.txt]` |
| FastQC text, paired-end | `[id, [data_1, data_2]]` |
| Trimming input, single-end | `[id, reads, qc_file]` |
| Trimming input, paired-end | `[id, reads1, reads2, qc_file1, qc_file2]` |
| Trimmed reads for alignment | `[id, [reads…]]` |
| Sorted BAM | `[id, sorted.bam, sorted.bam.bai]` |
| Reference plus index | `[reference, index files]` (bwa-mem2), `[reference, fai]` (samtools) |
| Variants | `[id, vcf, type]` with `type` = `germline` or `somatic` |
| Paired-end IDs | `[id]` (used to select samples for SV and to set CNV mate orientation) |

### Conventions

- **Parameter aliases:** `params.t = 1` followed by `params.threads = params.t`. The long name is what the code reads; a value given on the command line wins over the in-script default.
- **One Conda environment per process**, declared with the `conda` directive.
- **Output naming:** `<id>.<what>.<ext>`; trimmed read sets are `<id>_trimmed…`.
- **`publishDir` policy:** copies for reports and end results, Nextflow's default symlinks for trimmed FASTQ and raw VCFs, nothing for intermediate data.

### Extending the pipeline

1. Add a module under `modules/` with its processes and a workflow that declares `take:` and `emit:`.
2. Import it in `main.nf` and call it with the existing channels (for example `ALIGN.align_sorted`).
3. Declare any new parameter with a short alias, `params.x = default` then `params.longName = params.x`, and read the long name in the module.
4. Pin the tool in a `conda` directive and add a `publishDir` for end results.
5. Update this README (parameters, outputs, tools).

---

## Project history

The history covers all 70 commits on `main` between 2025-11-08 and 2025-12-13 (latest: `9a137d0`).

| Period | Milestone |
|--------|-----------|
| 2025-11-08 / 2025-11-09 | Project skeleton and core parameters; single- and paired-end QC; MultiQC; `nextflow.config`; input segregation |
| 2025-11-10 to 2025-11-16 | Single-end adaptive trimming: FastQC parsing functions and the fastp command builder |
| 2025-11-23 | Paired-end trimming, amplicon mode, alignment, sorting, modularisation into `modules/`, expanded MultiQC, FreeBayes and Mutect2 |
| 2025-12-07 | LoFreq; species-based reference retrieval; organism-type routing; SnpEff annotation; structural variants and circos plot; first CNV workflow |
| 2025-12-13 | CNV configuration refactor and automatic window fall-back |

<details>
<summary><strong>Full commit list (70 commits, oldest first)</strong></summary>

**2025-11-08**

| Commit | Title | What changed |
|--------|-------|--------------|
| `f956a0e` | Initial commit | Repository created |
| `4e1ea8c` | Skeleton | Pipeline organisation and module structure |
| `ef7f159` | Declared core parameters | Input/output folders, threads and boolean flags |
| `3b1a244` | Single end QC | FastQC process for single-end reads; `nextflow.enable.dsl=2` |
| `48a235a` | Segregation | Logic to separate single-end and paired-end inputs |
| `75a215a` | Refined QC process | Single-end QC process finished |

**2025-11-09**

| Commit | Title | What changed |
|--------|-------|--------------|
| `033b8f1` | Conditional outputs for QC | FastQC HTML and zip outputs controlled by `--qc` / `--QCData`; zip also kept by `--mqc` / `--multiQC` |
| `b3a5b99` | Added QC process for paired end reads | Input/output declarations for paired-end QC |
| `b2c27ab` | Paired end QC | `pairQC` process completed |
| `6d1537d` | pairQC execution | `pairQC` imported and called; outputs remapped; edge case tested: a read file without its mate is ignored, neither run as single-end nor as a broken pair |
| `d1febee` | multiQC | `multiQC` process added; FastQC zips named `*_fastqc.zip` so MultiQC compiles them |
| `aa6e66a` | Added nextflow.config | Defaults for the pipeline; Conda enabled; environments cached in `~/.nextflow/conda` |
| `e820739` | multiQC Execution | MultiQC made conditional on `--multiQC` / `--mqc` |
| `ce52075` | Output files | `mode: 'copy'` for QC reports instead of symbolic links |
| `40ecfba` | singleQC Output | Output declaration now includes sample IDs |
| `387dc32` | QC-Raw data merge | QC text data joined with the raw reads for later trimming; MultiQC inputs adjusted to take files only |

**2025-11-10**

| Commit | Title | What changed |
|--------|-------|--------------|
| `fad63d0` | seTrimming | `seTrimming` process (QC parsing in bash plus fastp) for single-end data |
| `8a66c84` | QC Parsing - Basic Stats | `basic_stats()`; output tuple declaration fixed |
| `fdf5ebe` | QC Parsing - Per Base Sequence Quality | `per_base_sequence_quality()`; `seTrimming` wired into `main.nf`; `ch_for_trim_pe` typo fixed; `basic_stats()` made local |
| `13636c4` | QC Parsing - Per Sequence Quality Scores | `per_sequence_quality_scores()`: mean read count and count-weighted mean quality |

**2025-11-11**

| Commit | Title | What changed |
|--------|-------|--------------|
| `f0b925a` | QC Parsing - Per Base Sequence Content | `per_base_sequence_content()`: Euclidean deviation from 25 % per record, reduced to upper position bounds in `DEV_TABLE` |

**2025-11-16**

| Commit | Title | What changed |
|--------|-------|--------------|
| `93ff44c` | QC Parsing - Per Base N Content | `per_base_n_content()`: 95th percentile of N values stored as `N_THRESHOLD` |
| `14462c2` | QC Parsing - Sequence Duplication Levels | `get_duplication_flag()` returns `--dedup` on `fail` |
| `ced675d` | QC Parsing - Adapter Content | `get_adapter_trim_flag()` returns `--disable_adapter_trimming` on `pass` |
| `5c0f4fc` | Code documentation and readability | Function declaration separated from execution; commented structure |
| `6b80cf0` | Trimming - I | Floor of mean Q1 for `-M` / `-q`; `--average_qual 20` when mean read quality is above 27; sliding window (size 3, threshold 10) over the deviation table with "last bad position" fall-back |
| `19e841e` | Trimming - II | `get_n_clip_length()`; maximum of deviation and N clip lengths used for `--trim_front1`; all parameters assembled into the fastp command |
| `7c80221` | Minor bug fix | Corrected fastp flags (`-M`, `-q` instead of `--M`, `--q`) |

**2025-11-23**

| Commit | Title | What changed |
|--------|-------|--------------|
| `f7f31ff` | Amplicon Sequencing | `--amplicon` flag prevents deduplication; `-M` capped at 30 (fastp limit); `seTrimming` tested |
| `e5e2bff` | peTrimming | `peTrimming` process added |
| `63ba025` | QC Parsing | Single-end parsing functions reused for both mates; `peTrimming` added to `main.nf` |
| `748bc7a` | peTrimming - I | Input declarations corrected; per-mate function execution; `main.nf` typo fixed (`seTrimming` was called instead of `peTrimming`) |
| `dcd0806` | peTrimming - II | Pair-aware logic: minimum `-M` (cap 30), lower mean quality for `--average_qual`, independent `--trim_front1/2`, `--dedup` if either mate fails, adapter trimming disabled only if both pass; fastp `-w` set from `--threads` |
| `f4dbbe3` | Channelisation of trimmed reads | Single- and paired-end trimming outputs mixed as `[id, [reads]]`; fastp Conda directive |
| `60addd3` | Indexing | `indexing` process (bwa-mem2); `--ref` / `--reference` added |
| `97587d1` | Alignment | `alignment` process: bwa-mem2 piped into samtools to write BAM directly; Conda for bwa-mem2 and samtools |
| `10e216e` | Sorting the BAM file | `sort_bam`: sorted BAM, index and statistics |
| `8c2dfef` | Filename pattern - Trimming outputs | `{id}_trimmed.fastq.gz` (single-end) and `{id}_trimmed.{1,2}.fastq.gz` (paired-end) |
| `e9c59aa` | Filename pattern - Trimming outputs (Minor correction) | Paired-end outputs renamed `{id}_trimmed_{1,2}.fastq.gz` |
| `fdc2081` | Sorted bam output | `sort_bam` emits `align_sorted` and `align_stats` |
| `5c61741` | Multi QC Expansion - I | `multiQC` accepts FastQC and samtools stats files |
| `4d7de03` | Multi QC Expansion - II | Trimmed-read QC added (IDs suffixed `_trimmed`); alignment statistics and all QC outputs passed to one MultiQC run |
| `1318623` | Conda for QC | Conda directive for FastQC |
| `499c55c` | QC Workflow | `QC` workflow created in `modules/qc.nf` |
| `723556c` | Trimming Workflow | `trimming` workflow in `modules/trimming.nf`; `QC` imported as `rawQC` and `trimmedQC` |
| `cdb9478` | Alignment Workflow | `align` workflow in `modules/alignment.nf` |
| `f97b3f2` | Post Trim QC | Post-trimming QC refactored to call `trimmedQC` |
| `d568601` | Samtools index | `samtools faidx` added to `indexing` (`samtools_faidx` output) |
| `4f73a90` | Variant Calling - FreeBayes - I | `freebayes` process and `variant_calling` workflow |
| `13cda53` | Variant Calling - FreeBayes - II | `--ploidy` / `--p` (default 2); `variant_calling` imported into `main.nf` |
| `0c660a4` | Picard Dictionary | Sequence dictionary created in `indexing` and emitted as `picard_dict` |
| `2ee91a1` | Variant Calling - Mutect2 - I | `mutect2` process; `ch_picard_dict` input |
| `e41bb32` | Variant Calling - Mutect2 - II | `gatk Mutect2` invocation; dictionary path input |
| `7fa5abf` | Variant Calling - Mutect2 - III | `indexing` emits only the dictionary path; read group built from the platform (default ILLUMINA) |
| `0e31f21` | Variant Calling - Mutect2 - IV | `--platform` added; dictionary fed to `variant_calling`; Mutect2 tested |

**2025-12-07**

| Commit | Title | What changed |
|--------|-------|--------------|
| `4e2ae81` | Variant Calling - Lofreq | `lofreq` process for low-frequency variants in prokaryotes |
| `d9833e9` | Species identification | `modules/reference.nf`: `get_reference` fetches the reference FASTA and annotation from NCBI RefSeq and classifies prokaryote/eukaryote; `get_species` workflow |
| `845a552` | Species Identification - II | `--species` / `--s` parameter; `get_species` imported; outputs fed to `align` |
| `1d20f0f` | Minor changes | `align` takes the reference as `refSeq`; indexing fed from it instead of `params.reference` |
| `687fd63` | Conditional Somatic/low-frequency Variant Calling | LoFreq for prokaryotes, Mutect2 for eukaryotes, chosen by reference type |
| `9b5343c` | Variant Annotation - I | GFF3 instead of GTF; lowest (oldest) RefSeq accession selected; `snpeff_db` builds the SnpEff database |
| `1e915a2` | Variant Annotation - II | `annotateVariants`: SnpEff annotation of germline and somatic calls (VCF and HTML) |
| `c87fd88` | Structural Variants | `call_sv` (Delly); MarkDuplicates in `sort_bam`; paired-end IDs emitted by `trimming`; single-end samples filtered out for Delly |
| `68005ab` | Visualising Structural Variants - I | `visualise_sv`: `PASS` calls to BED with bcftools; genome lengths from the `.fai`; R/circlize; empty-input message |
| `fbecf81` | Visualising Structural Variants - II | R reads genome lengths and the BED file to set up the circular layout |
| `7ad525d` | Visualising Structural Variants - III | Circos plot (SVG) and BED emitted; plotting verified |
| `4b98099` | Copy Number Variation - I | `cnv_call` skeleton with input and output declarations |
| `f2d3476` | Copy Number Variants - II | `cnv` workflow with single-/paired-end flag logic; Control-FREEC config generation; wired into `main.nf` |

**2025-12-13**

| Commit | Title | What changed |
|--------|-------|--------------|
| `2f70635` | Copy Number Variants - III | Config generation refactored into a function taking the window size |
| `9a137d0` | Copy Number Variants - IV | Per-sequence FASTA files in `chromosomes/`; 1,000 → 10,000 → 50,000 bp window fall-back; optional CNV and ratio outputs; human-readable summary of attempts |

</details>

---

## Citations

superG orchestrates third-party software. If you publish results produced with it, please cite the tools you used:

- **Nextflow** — Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol* 2017;35:316–319.
- **Bioconda** — Grüning B, et al. Bioconda: sustainable and comprehensive software distribution for the life sciences. *Nat Methods* 2018;15:475–476.
- **NCBI Datasets** — O'Leary NA, et al. Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Sci Data* 2024;11:732.
- **FastQC** — Andrews S. FastQC: a quality control tool for high throughput sequence data. 2010. <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>
- **MultiQC** — Ewels P, et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 2016;32:3047–3048.
- **fastp** — Chen S, et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 2018;34:i884–i890.
- **BWA-MEM2** — Vasimuddin M, et al. Efficient architecture-aware acceleration of BWA-MEM for multicore systems. *IEEE IPDPS* 2019.
- **SAMtools and BCFtools** — Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience* 2021;10:giab008.
- **Picard** — Broad Institute. Picard Toolkit. <https://broadinstitute.github.io/picard/>
- **FreeBayes** — Garrison E, Marth G. Haplotype-based variant detection from short-read sequencing. *arXiv* 1207.3907 (2012).
- **GATK / Mutect2** — McKenna A, et al. The Genome Analysis Toolkit. *Genome Res* 2010;20:1297–1303; Benjamin D, et al. Calling somatic SNVs and indels with Mutect2. *bioRxiv* 2019, doi:10.1101/861054.
- **LoFreq** — Wilm A, et al. LoFreq: a sequence-quality aware, ultra-sensitive variant caller for uncovering cell-population heterogeneity from high-throughput sequencing datasets. *Nucleic Acids Res* 2012;40:11189–11201.
- **SnpEff** — Cingolani P, et al. A program for annotating and predicting the effects of single nucleotide polymorphisms, SnpEff. *Fly* 2012;6:80–92.
- **Delly** — Rausch T, et al. DELLY: structural variant discovery by integrated paired-end and split-read analysis. *Bioinformatics* 2012;28:i333–i339.
- **Control-FREEC** — Boeva V, et al. Control-FREEC: a tool for assessing copy number and allelic content using next-generation sequencing data. *Bioinformatics* 2012;28:423–425.
- **circlize** — Gu Z, et al. circlize implements and enhances circular visualization in R. *Bioinformatics* 2014;30:2811–2812.

---

## License, contributing and contact

- **License:** _to be specified by the repository owner._ Add a `LICENSE` file at the repository root and update this section.
- **Contributing:** open an issue to report a bug or propose a change, or submit a pull request. Follow the conventions under [Repository layout and developer notes](#repository-layout-and-developer-notes) and update this README when parameters, outputs or tools change.
- **Maintainer:** [@anan-265](https://github.com/anan-265)

## Credit
- This README is generated using Anthropic's Claude LLM, and verified by anan-265.

## Halt in development
- The author (anan-265) has other commitments and cannot continue in the development of this project.