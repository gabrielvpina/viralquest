<div align="center">
  <img src="viralquest/components/assets/logo-bg-text.png" width="380">
  <br><br>
  <strong>A pipeline for viral diversity analysis from assembled contigs</strong>
  <br><br>
  <img src="https://img.shields.io/badge/version-3.1.0-brightgreen">
  <img src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS-8A2BE2">
  <img src="https://img.shields.io/badge/python-3.12-blue">
  <br><br>
  <a href="https://link.springer.com/article/10.1186/s12859-026-06391-6">Paper</a> ·
  <a href="https://github.com/gabrielvpina/viralquest/wiki">Wiki</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#the-html-report">HTML report</a> ·
  <a href="#multi-sample-report-viralquest-report">Multi-sample report</a>
</div>

---

## Overview

ViralQuest detects and characterizes viral sequences in assembled metagenomic or transcriptomic contigs, and writes the results to a self-contained interactive HTML report, a results workbook, a SQLite database and a JSON file.

![Pipeline Workflow](data/screenshots/vq-readme.png)

What a run does:

- **Detection**: ORF prediction, Diamond BLASTx against viral RefSeq, HMM search (RVDB, Vfam, EggNOG, Pfam) and optional Diamond BLASTx against NR.
- **Annotation**: BLASTn (local or online) with hit taxonomy, novelty tiers (known → highly divergent) and intra-sample clustering.
- **Synteny**: the contigs are aligned to the genome of their best viral BLASTn reference and coloured by reference gene or mature peptide.
- **Reads** (optional): read coverage with sense/antisense split and base quality (minimap2), and Salmon quantification against housekeeping genes.
- **Sequence quality**: low-complexity regions, internal repeats and a dot plot for each confirmed sequence.
- **Scoring**: a deterministic heuristic score for every sequence, plus an optional LLM score (Ollama, OpenAI, Anthropic, Google).
- **Multi-sample**: `viralquest-report` merges many runs into one report with cross-sample clusters, general synteny and RNA quantification.

---

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Arguments](#arguments)
- [Output](#output)
- [The HTML report](#the-html-report)
- [Read-based analysis](#read-based-analysis)
- [Scoring](#scoring)
- [Multi-sample report (`viralquest-report`)](#multi-sample-report-viralquest-report)
- [External databases](#external-databases-user-provided)
- [Exploring the results with SQLite](#exploring-the-results-with-sqlite)

---

## Installation

**1. Create a conda environment**

```bash
conda create -n viralquest python
conda activate viralquest
```

**2. Clone the repository and install the package**

```bash
git clone https://github.com/gabrielvpina/viralquest.git
cd viralquest
pip install -e .
```

`pip install -e .` installs the Python package and registers the CLI entry points (`viralquest`, `viralquest-report`, `viralquest-setup`, `viralquest-download`).

**3. Install the tools and databases**

```bash
viralquest-setup
```

`viralquest-setup` does the whole first-time setup in one command:

1. Checks that pixi is available and installs it if it is not.
2. Runs `pixi install` if the environment is not built yet (Diamond, BLAST+, pyhmmer, Salmon, minimap2, samtools, jellyfish …).
3. Downloads the reference databases from Zenodo into `data/`: HMM profiles (RVDB, Vfam, EggNOG, Pfam) and the viral Diamond filter database.

To update or re-download the databases on their own:

```bash
viralquest-download           # skips files already present
viralquest-download --force   # re-downloads all files
```

The NR and nt databases are not downloaded automatically; see [External databases](#external-databases-user-provided).

---

## Quick start

Minimal run (no NR, no BLASTn database, no reads):

```bash
viralquest -in SAMPLE.fasta -out SAMPLE_output -cpu 8
```

Run without any local NCBI database, using BLASTn online and the reads:

```bash
viralquest \
  -in  SAMPLE.fasta \
  -out SAMPLE_output \
  -cpu 8 \
  --blastn-online your@email.org \
  --reads R1.fastq.gz R2.fastq.gz --read-type sr
```

Full run with NR, local BLASTn, a host transcriptome for Salmon and a local LLM:

```bash
viralquest \
  -in            SAMPLE.fasta \
  -out           SAMPLE_output \
  -nr            /path/to/nr.dmnd \
  -n             /path/to/nt \
  --transcriptome host_transcriptome.fasta \
  --reads         R1.fastq R2.fastq \
  --read-type     sr \
  --hk-genes      housekeeping_ids.txt \
  --model-type    ollama \
  --model-name    qwen3:4b \
  --llm-tokens    low \
  -cpu            8 \
  --live
```

Then open `SAMPLE_output/SAMPLE_viralquest.html` in a browser.

---

## Arguments

### Required

| Argument | Description |
|---|---|
| `-in` / `--input` | Input FASTA (assembled contigs) |
| `-out` / `--outdir` | Output directory (created if absent) |

### Pipeline tuning

| Argument | Description |
|---|---|
| `-cpu` | CPU threads for Diamond, HMMsearch, BLASTn and Salmon (default: 2) |
| `--cap3` | Run CAP3 assembly before the pipeline |
| `--min-identity` | Minimum % identity for intra-cluster BLASTn alignment (default: 90.0) |
| `--min-coverage` | Minimum query coverage (%) for a sequence to join a cluster (default: 50.0); clusters with fewer than 2 qualifying members are dropped |
| `--no-synteny` | Skip the synteny step (NCBI GenBank of the best viral BLASTn hit + DIAMOND blastp) |
| `--force` | Export all sequences, ignoring the viral confirmation filters |

### Databases

| Argument | Description |
|---|---|
| `-nr` / `--nr-db` | Diamond-format NR database (optional) |
| `--nr-block-size` | GB of RAM per Diamond database pass (default: Diamond built-in, ~2.0) |
| `--nr-index-chunks` | Diamond seed-index chunks; lower = fewer disk passes, more RAM (default: 4) |
| `--nr-tmpdir` | Directory for Diamond temporary files (e.g. `/dev/shm` for a RAM disk) |
| `--db-dir` | Flat directory with all five binary database files; overrides the bundled `data/` layout |

### BLASTn (choose one)

| Argument | Description |
|---|---|
| `-n` / `--blastn-local` | Path to a local BLAST nucleotide database |
| `--blastn-online` | NCBI e-mail for qblast (no local database needed) |
| `--blastn-online-db` | NCBI database for online BLASTn (default: `nt`) |
| `--blastn-online-batch` | Sequences per NCBI search (default: 20) |
| `--blastn-online-timeout` | Minutes one NCBI search may take before it is resubmitted (default: 15) |
| `--blastn-online-retries` | Resubmissions of a timed-out search before the batch is split (default: 2) |

### Reads (Salmon + coverage)

`--reads` turns on two modules: **Salmon quantification** (short reads only) and **read-coverage profiling** (minimap2, every read type). `--read-type` is required whenever `--reads` is used.

| Argument | Description |
|---|---|
| `--reads` | FASTQ file(s): one = single-end, two = paired-end |
| `--read-type` | `sr` (Illumina), `ont` (Nanopore), `pb` (PacBio CLR), `hifi` (PacBio HiFi). Salmon runs for `sr` only; with long reads only the minimap2 coverage is produced |
| `--transcriptome` | Host transcriptome FASTA; turns on the Salmon reference pathway |
| `--hk-genes` | Text file of reference housekeeping gene IDs (one per line) for normalization; requires `--transcriptome` |
| `--low-memory` | Low-RAM Salmon index (`-k 21`; in de-novo mode also drops background contigs < 500 bp). Use it when `salmon index` runs out of memory |
| `--skip-salmon` | Skip Salmon but still run read coverage (incl. sense/antisense) and sequence quality |

### Sequence quality (always on)

| Argument | Description |
|---|---|
| `--kmer` | k-mer size for the jellyfish repetitiveness score (default: 15) |
| `--skip-seq-quality` | Skip the module (saves the self-BLASTn / dot-plot time on runs with many or very long contigs) |

### EVE detection (optional)

| Argument | Description |
|---|---|
| `--host-genome` | Host genome FASTA (plain or `.gz`). Confirmed viral sequences are searched against it with BLASTn to flag endogenous viral elements (EVEs); host matches lower the score |

### LLM scoring (optional)

| Argument | Description |
|---|---|
| `--model-type` | Provider: `ollama`, `openai`, `anthropic`, `google` |
| `--model-name` | Model identifier (e.g. `qwen3:4b`, `gpt-4o`, `gemini-2.5-pro`) |
| `--llm-tokens` | Prompt mode: `high` (all hits, full details) or `low` (best hits only, compact) |
| `--api-key` | API key for cloud providers (not needed for Ollama) |

### Output / misc

| Argument | Description |
|---|---|
| `--live` | Live terminal display: banner, scrolling log and step progress bar |
| `-v` / `--version` | Print the version and exit |
| `-h` / `--help` | Show the formatted help and exit |

---

## Output

```
SAMPLE_output/
├── features/                        # every alignment / analysis table
│   ├── diamond/
│   │   ├── refseq.tsv               #   Diamond BLASTx vs viral RefSeq filter
│   │   └── nr.tsv                   #   Diamond BLASTx vs NR (if --nr-db)
│   ├── hmm/                         #   RVDB.tsv · Vfam.tsv · EggNOG.tsv · Pfam.tsv
│   ├── blastn/
│   │   └── blastn.tsv               #   BLASTn hits (local or online)
│   ├── synteny/                     #   vs each best viral BLASTn reference (unless --no-synteny)
│   │   ├── refs/<accession>.gb      #     cached GenBank records
│   │   └── synteny.tsv              #     ORF ↔ reference CDS blastp hits
│   ├── seq_quality/                 #   unless --skip-seq-quality
│   │   ├── <seq_id>.tsv             #     per feature: low-complexity + self-repeats
│   │   └── summary.tsv              #     per sequence (low-cx fraction, k-mer score …)
│   └── cap3/                        #   CAP3 assembly (if --cap3)
├── reads/                           # read-based data (if --reads)
│   ├── coverage/<seq_id>.tsv        #   bin · position · mean/sense/antisense depth
│   ├── mapping/
│   │   ├── viral_mapped.bam(.bai)   #   reads aligned to the confirmed viral sequences
│   │   └── mapped_R1/R2.fastq.gz    #   reads that mapped (mapped.fastq.gz for single files)
│   ├── salmon/                      #   Salmon index and quant output (short reads)
│   ├── coverage_summary.tsv         #   depth, breadth, uniformity per sequence
│   ├── quantification.tsv           #   every Salmon target (viral, reference HK, conserved HK, host)
│   └── host_viral_hits.tsv          #   host transcripts similar to viral sequences (reference pathway)
├── fastas/
│   ├── SAMPLE_viral_contigs.fasta   #   every confirmed viral sequence
│   └── SAMPLE_<tier>.fasta          #   one per novelty tier present: known, variant,
│                                    #   novel-species, divergent, highly-divergent
├── SAMPLE_viralquest.html           # self-contained interactive HTML report
├── SAMPLE_viralquest.json           # full structured report
├── SAMPLE_viralquest.xlsx           # results workbook, one sheet per table
├── SAMPLE_viralquest.sqlite         # the same tables as a SQLite database
└── viralquest.log                   # full pipeline log
```

The **results workbook** (`SAMPLE_viralquest.xlsx`) has one sheet per table: *Sequences* (taxonomy, domains, best BLASTn / BLASTx hit), *Classification* (heuristic / LLM scores, novelty tier, cluster), *Taxonomy*, *ORFs*, *Domains*, *BLASTx hits*, *BLASTn hits*, *Clusters*, *Synteny*, *Contig quality*, *Genome coverage*, *Quantification* and *Host-viral hits*. Accessions link to their NCBI record.

The **SQLite file** uses the schema of the multi-sample report's database (`sequences`, `blastx_hits`, `blastn_hits`, `blastn_taxonomy`, `orfs`, `domains`, `clusters`, `cluster_members`, `coverage`, `seq_quality`, `synteny_hits`, `quantification`, `host_viral_hits`) without the dataset and sample tables and columns: rows are keyed by `seq_id`. See [Exploring the results with SQLite](#exploring-the-results-with-sqlite).

---

## The HTML report

`SAMPLE_viralquest.html` is a single file with no external dependencies: it opens offline and can be shared by e-mail. The screenshots below come from a mock *Aedes aegypti* pool (dengue virus 2, cell fusing agent virus, Phasi Charoen-like virus …) run with BLASTn online and paired-end reads; the Salmon tab comes from a public SRA library run with NR and a host transcriptome.

### Pipeline & QC

Pipeline workflow (status and time per step, run options), the detection funnel, HMM hits per database, and the heuristic / LLM scoring summary.

![Pipeline & QC - pipeline workflow, detection funnel and scoring](data/screenshots/stats.png)

### Virome

Detected viruses per contig with their novelty tier and match quality, and summaries by family, genome type and classification.

![Virome - detected viruses, novelty tiers and taxonomy summaries](data/screenshots/virome.png)

### Cluster analysis

Sequences of the same virus grouped around a representative, with the identity and coverage of each member.

![Cluster analysis - representative sequences and member alignments](data/screenshots/clusters.png)

### Sequence viewer

One card per sequence: genome map with ORFs packed by frame (+1/+2/+3/−1/−2/−3) and HMM domains, a two-sided read-coverage track (sense up, antisense down, coloured by base quality), sequence quality (low-complexity bands and repeat dot plot), top BLASTx / BLASTn hits with taxonomy, BLAST hit tables, LLM analysis and FASTA / TSV / XLSX export.

![Sequence Viewer - read coverage, ORF frames, HMM domains, top hits and FASTA](data/screenshots/seq.png)

### Synteny

The contigs drawn against their best viral BLASTn reference: ORFs coloured by reference gene (or mature peptide), blastp links between the reference and the contigs and between contigs. Segmented viruses are grouped by organism and large genomes are zoomed to the covered region. *Hide links* keeps only the gene colours, with the tracks aligned to the reference.

![Synteny - contigs against their reference genome, coloured by gene](data/screenshots/synteny.png)

### Taxonomy

A taxonomy atlas: a Sankey of genome class → family → genus → species (rows grouped by cluster, species, genus, family or contig), the best VQ-score of each row and the ORF / gene architecture of its best contig. Filters by genome class, family, score and contig length; export as SVG, PNG or CSV.

![Taxonomy - Sankey classification and ORF architecture of each species](data/screenshots/taxonomy.png)

### Salmon quantification

Viral expression grouped by cluster, housekeeping genes per kingdom used as the normalization baseline, and the host–viral similarity table (EVE candidates) in the reference pathway.

![Salmon quantification - viral TPM and housekeeping genes](data/screenshots/salmon.png)

---

## Read-based analysis

With `--reads`, two modules run on the confirmed viral sequences besides the assembly-based analysis: read coverage and Salmon quantification. Both use the same reads; `--read-type` picks the sequencing technology.

### Read coverage

The confirmed viral sequences are used as a small reference and the reads are aligned with **minimap2**, with a preset for each `--read-type` (`sr` → short read, `ont` → `map-ont`, `pb` → `map-pb`, `hifi` → `map-hifi`). One `samtools mpileup` pass gives, per base:

- **total depth** and a **sense / antisense split** (forward- vs reverse-mapping reads);
- **mean base quality** (Phred), which colours the coverage track (green ≥ Q30, amber Q20–29, red < Q20).

A roughly even profile points to a well-assembled contig; a sharp drop inside a contig can mark a chimeric or mis-assembled junction. Per-sequence depth is written to `reads/coverage/<seq_id>.tsv` and the alignment to `reads/mapping/` (BAM plus the mapped reads as FASTQ). Coverage runs for **every** read type, so it is the read signal left when Salmon is skipped for long reads or with `--skip-salmon`.

### Sequence quality

Structural checks on the confirmed viral contigs, written to `features/seq_quality/`. They use only the assembled sequences, so the module **runs in every execution, with or without `--reads`** (turn it off with `--skip-seq-quality`):

- **dustmasker**: low-complexity regions (bands in the viewer);
- **self-BLASTn**: internal direct and inverted repeats, drawn as a dot plot (slope +1 direct, −1 inverted);
- **jellyfish**: a k-mer repetitiveness score (`--kmer`, default 15).

They flag assembly artefacts and repeats that could inflate or distort the interpretation. A missing binary drops only its own signal.

### Salmon quantification

Two pathways, depending on whether a host transcriptome is given:

- **Reference pathway** (`--transcriptome` + `--reads`): one Salmon index of the viral sequences, the bundled multi-kingdom housekeeping genes and the host transcriptome. A BLASTn of the transcriptome against the viral sequences finds possible endogenous viral elements (EVEs).
- **De-novo pathway** (`--reads` only): the bundled housekeeping genes are searched in the assembled contigs with BLASTn to find normalization anchors, and the whole contig set is quantified.

The bundled housekeeping genes cover seven kingdoms: mammals, arthropods, plants, fish, fungi, bacteria and nematodes.

---

## Scoring

Every run gives each exported sequence a **heuristic score**, and can add an **LLM score**.

### Heuristic score (always on)

A deterministic, rule-based scorer runs at the end of every pipeline: **no LLM, no NR database and no API key needed**. It scores the same set of sequences the report exports, so `vq_score` is present even in fully offline runs. It has no options.

### LLM score (optional)

Runs on the same confirmed sequences: NR-confirmed sequences with `--nr-db`, RefSeq/HMM-confirmed (`is_viral`) sequences without NR, and every sequence under `--force`. The Google backend uses the [`google-genai`](https://googleapis.github.io/python-genai/) package (`google-genai>=1.0.0`).

```bash
# Local (Ollama); smallest recommended model: qwen3:4b
--model-type ollama --model-name qwen3:4b --llm-tokens low

# Cloud API
--model-type google    --model-name gemini-2.5-flash  --api-key YOUR_KEY --llm-tokens low
--model-type openai    --model-name gpt-4o            --api-key YOUR_KEY --llm-tokens high
--model-type anthropic --model-name claude-sonnet-4-6 --api-key YOUR_KEY --llm-tokens high
```

Output per sequence: `vq_score` (0–100), `classification` (`viral-known` / `viral-unknown` / `non-viral`) and a short analysis paragraph.

Setup guide: [wiki/Setup-AI-Summary-resource](https://github.com/gabrielvpina/viralquest/wiki/Setup-AI-Summary-resource)

---

## Multi-sample report (`viralquest-report`)

`viralquest-report` merges several ViralQuest runs into **one interactive HTML report** and clusters the confirmed viral sequences across samples. Point it at a directory with one subdirectory per run (each holding its `*_viralquest.json`):

```bash
viralquest-report \
  -in   results_dir/ \
  -out  consolidated_report/ \
  -n    PRJNA123456
```

Each report is a named **dataset** (`-n`: a BioProject, a host species, a study …). The output directory holds:

| File | Content |
|---|---|
| `viralquest_report.html` | Self-contained interactive report |
| `<name>.viralquest.json` | Full report data: dataset name, schema version, per-sample summaries, every sequence record, cross-sample clusters |
| `<name>.viralquest.sqlite` | The same data as tables: `dataset_info`, `samples`, `sequences`, `blastx_hits`, `blastn_hits`, `blastn_taxonomy`, `orfs`, `domains`, `clusters`, `cluster_members`, `coverage`, `seq_quality`, `synteny_hits`, `quantification`, `host_viral_hits` |
| `<name>.viralquest.xlsx` | The single-run workbook over every sample (a *Sample* column on each sheet), plus *Samples*, *General clusters* (cross-sample; per-sample ones are in *Sample clusters*) and *General synteny* |
| `fastas/` | `<name>_viral_contigs.fasta` with every sequence (headers `sample::seq_id`), one `<name>_<tier>.fasta` per novelty tier, and `clusters/<VQR_CLU_####>.fasta` |
| `reads/` | `coverage_summary.tsv`, `quantification.tsv` and `host_viral_hits.tsv` over every sample, and `clusters/<VQR_CLU_####>.tsv` (per-cluster quantification) |
| `features/blastn/general_blastn.tsv` | Member ↔ representative BLASTn of the cross-sample clusters |
| `features/synteny/` | General synteny: the pooled reference GenBank records, reference ↔ reference and ORF ↔ reference DIAMOND blastp, `synteny.tsv` |

**General synteny.** The reference genomes picked by each sample's synteny step are pooled and compared with each other (DIAMOND blastp of all their proteins). References of one virus (strains, isolates, partial records) form a group (≥ 80 % aa identity over ≥ 50 % of a proteome by default). Every sequence of a group, from any sample, is aligned again to the group's anchor reference (the one most sequences used), with contig ↔ contig links across samples. The *General Synteny* tab draws each group like a single run's Synteny tab, labelling the sample of each track.

Every SQLite row carries the `dataset` column and every primary key starts with it, so datasets can be combined later without id clashes (sample, contig and cluster ids are only unique within one dataset):

```sql
-- merge dataset B into a copy of dataset A
ATTACH 'B.viralquest.sqlite' AS b;
INSERT INTO dataset_info SELECT * FROM b.dataset_info;
INSERT INTO samples      SELECT * FROM b.samples;
INSERT INTO sequences    SELECT * FROM b.sequences;
-- … same for the other tables (quantification / host_viral_hits are keyed by dataset + sample)
```

### Arguments

| Argument | Description |
|---|---|
| `-in` / `--input` | Directory of ViralQuest result directories (each with a `*_viralquest.json`) |
| `-out` / `--outdir` | Output directory for the consolidated report |
| `-n` / `--name` | **Required.** Dataset name (1–64 letters, digits, `.`, `_`, `-`); names the JSON / SQLite exports and tags every row |
| `--min-identity` | BLASTn identity floor for cross-sample clusters |
| `--min-coverage` | BLASTn coverage floor for cross-sample clusters |
| `--blastn-bin` | `blastn` binary to use (default: `blastn`) |
| `--no-clusters` | Skip cross-sample clustering (Overview + Viewer only) |
| `--no-synteny` | Skip the general synteny |
| `--synteny-identity` / `--synteny-coverage` | aa identity / proteome coverage for two references to share a group (defaults 80 / 50; `--synteny-identity 70` groups at about genus level) |
| `-cpu` / `--cpu` | DIAMOND threads for the general synteny (default: 2) |
| `--email` | E-mail sent to NCBI if a reference GenBank record is not in any sample folder |
| `--version` | Print the version and exit |

### Screenshots

The screenshots below show six mock samples (mosquito pools, human plasma and nasal swab, sewage, freshwater); the RNA quantification tab shows nine public SRA libraries run with Salmon.

**Overview**: the pipeline workflow, step times and run options of every sample in one view.

![Overview - pipeline workflow of every sample in one report](data/screenshots/report-stats.png)

**General clusters**: viral clusters shared across samples.

![General clusters - viral clusters shared across samples](data/screenshots/report-clusters.png)

**General synteny**: sequences from different samples aligned to one reference genome.

![General synteny - sequences from several samples against one reference](data/screenshots/report-synteny.png)

**RNA quantification**: sequencing depth and viral load per library, an abundance heatmap of every virus in every sample, and each virus against the host housekeeping baseline.

![RNA quantification - viral load per sample against the host baseline](data/screenshots/report-quant.png)

---

## External databases (user-provided)

Optional, but needed for full runs.

| Database | Purpose | Approx. size |
|---|---|---|
| `nr.dmnd` | Diamond BLASTx NR confirmation | ~346 GB |
| BLAST `nt` | Local BLASTn search | ~1 TB |
| `clustered_nr.dmnd` *(compact alternative to NR)* | Diamond BLASTx NR confirmation | ~263 GB BLAST db (~194 GB download) |
| BLAST `core_nt` *(compact alternative to nt)* | Local BLASTn search | ~301 GB (~256 GB download) |

Build the NR Diamond database:

```bash
wget https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz
gunzip nr.gz
diamond makedb --in nr --db nr.dmnd
```

BLASTn can also run online (`--blastn-online`), and the NR step is optional.

### Compact alternatives: ClusteredNR and core_nt

When disk space or search time is a constraint, NCBI publishes two smaller databases that can replace NR and nt:

- **ClusteredNR (`clustered_nr`)**: NR with near-identical proteins clustered together (~546 million representatives instead of ~1.16 billion sequences). Each hit is the cluster's representative, so the reported subject/species may be a close relative of the sequence that would hit in the full NR.
- **core_nt**: nt without most of the large eukaryotic genome-assembly records that make up the bulk of nt (~301 GB instead of ~1.2 TB).

Both are distributed as pre-formatted BLAST databases and downloaded with `update_blastdb.pl` (part of BLAST+, installed by `viralquest-setup`). ClusteredNR has to be exported to FASTA before building the Diamond database:

```bash
# ClusteredNR → Diamond database for -nr / --nr-db
update_blastdb.pl --decompress clustered_nr
blastdbcmd -db clustered_nr -entry all -out clustered_nr.fasta
diamond makedb --in clustered_nr.fasta --db clustered_nr.dmnd

# core_nt → used directly by -n / --blastn-local (pass the database prefix)
update_blastdb.pl --decompress core_nt
```

```bash
viralquest -in SAMPLE.fasta -out SAMPLE_output \
  --nr-db clustered_nr.dmnd \
  --blastn-local /path/to/core_nt
```

---

## Exploring the results with SQLite

The `.sqlite` file is a small database: each table works like a spreadsheet tab, and you ask questions with **SQL** queries instead of filtering by hand. Tables are linked by `seq_id` (the contig name), so information from different tables can be combined.

**Open it.** No server needed, only the `sqlite3` command (bundled with macOS and most Linux distributions; on conda: `conda install sqlite`). For a point-and-click view, [DB Browser for SQLite](https://sqlitebrowser.org/) opens the same file.

```bash
sqlite3 -header -column SAMPLE_viralquest.sqlite
```

At the prompt, `.tables` lists the tables, `.schema sequences` shows a table's columns, and `.quit` exits. Every query ends with `;`.

**Example questions:**

```sql
-- The five highest-scoring sequences
SELECT seq_id, family, species, novelty, heuristic_score
FROM sequences
ORDER BY heuristic_score DESC
LIMIT 5;

-- How many sequences per viral family
SELECT family, COUNT(*) AS n_sequences
FROM sequences
GROUP BY family
ORDER BY n_sequences DESC;

-- Best BLASTx hit of each sequence (JOIN combines two tables through seq_id)
SELECT s.seq_id, s.species, b.subject_title, b.pct_identity
FROM sequences AS s
JOIN blastx_hits AS b ON b.seq_id = s.seq_id
WHERE b.rank = 1 AND b.source = 'refseq';

-- Putative new viruses and how well the reads cover them
SELECT s.seq_id, s.novelty, c.mean_depth, ROUND(c.breadth_1x * 100, 1) AS breadth_pct
FROM sequences AS s
JOIN coverage AS c ON c.seq_id = s.seq_id
WHERE s.novelty IN ('novel-species', 'divergent', 'highly-divergent')
ORDER BY c.mean_depth DESC;

-- Strongest Pfam domains
SELECT seq_id, orf, target, e_value
FROM domains
WHERE database = 'Pfam'
ORDER BY e_value
LIMIT 10;
```

To save a result as a CSV file, run `.mode csv` and `.output families.csv` before the query (`.output` alone switches back to the screen).

**From Python or R** the same queries return a data frame:

```python
import sqlite3, pandas as pd
con = sqlite3.connect("SAMPLE_viralquest.sqlite")
families = pd.read_sql("SELECT family, COUNT(*) AS n FROM sequences GROUP BY family", con)
```

```r
library(DBI)
con <- dbConnect(RSQLite::SQLite(), "SAMPLE_viralquest.sqlite")
families <- dbGetQuery(con, "SELECT family, COUNT(*) AS n FROM sequences GROUP BY family")
```

The multi-sample database has the same tables plus `samples` and a `sample` column, so the questions can be asked across samples (there, tables are linked by `gid`, written `sample::seq_id`):

```sql
-- Viruses found in more than one sample, with their total abundance (reads per million)
SELECT species, COUNT(DISTINCT sample) AS n_samples, ROUND(SUM(rpm), 1) AS total_rpm
FROM sequences
GROUP BY species
ORDER BY n_samples DESC, total_rpm DESC;
```
