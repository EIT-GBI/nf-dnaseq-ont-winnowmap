# nf-dnaseq-ont-winnowmap

A Nextflow pipeline for Oxford Nanopore (ONT) long-read DNA-seq: optional GPU re-basecalling with **modified-base calling**, adapter trimming, Winnowmap alignment, read filtering, and QC. It runs locally with Conda or on a SLURM cluster with Apptainer containers.

Because basecalling is done with Dorado, the pipeline can call **5mC / 6mA directly from the raw signal** and carry those calls through alignment as `MM`/`ML` tags — no bisulfite, no special library prep.

---

## What the pipeline does

```mermaid
flowchart TD
    A[samplesheet.csv<br/><i>one row per sample+barcode</i>] --> B2[group rows into samples]
    B2 --> C{basecalling.redo}

    C -->|true| D[DORADO_BASECALLER<br/><i>GPU, optional --modified-bases</i>]
    C -->|false| E[reads used as-is]

    D --> F{trim.enabled}
    E --> F

    F -->|true| G[DORADO_TRIM<br/><i>adapters/primers, MM/ML preserved</i>]
    F -->|false| H[untrimmed]

    G --> A1{alignment.tool}
    H --> A1
    A1 -->|winnowmap or minimap2| FQ[SAMTOOLS_FASTQ<br/><i>-n -T MM,ML</i>]
    FQ --> A2{alignment.tool}
    A2 -->|winnowmap| W[WINNOWMAP_WINNOWMAP<br/><i>-y -Y, sorted + indexed</i>]
    A2 -->|minimap2| MM[MINIMAP2_ALIGN<br/><i>-y, sorted + indexed</i>]
    A1 -->|dorado| DA[DORADO_ALIGNER<br/><i>sorted + indexed</i>]
    REF[distinct reference FASTAs] --> MC[MERYL_COUNT<br/><i>k=15</i>]
    MC --> MP[MERYL_PRINT_GREATER_THAN_DISTINCT<br/><i>distinct=0.9998</i>]
    MP -->|matching reference and k-mer list| W
    W --> I[aligned BAM + index]
    MM --> I
    DA --> I

    I --> J{filter.enabled}
    J -->|true| K[SAMTOOLS_FILTER<br/><i>read length / mean quality</i>]
    J -->|false| L[aligned BAM]

    K --> M1[per-barcode BAM + index]
    L --> M1

    M1 --> M2{more than one row<br/>for this sample?}
    M2 -->|yes| M3[SAMTOOLS_MERGE<br/><i>parts _1.._N into one BAM, MM/ML kept</i>]
    M2 -->|no| M[BAM + index]
    M3 --> M

    M --> N[SAMTOOLS_FLAGSTAT<br/><i>alignment metrics</i>]
    M --> N2[BEDTOOLS_BIGWIG<br/><i>coverage track for IGV/UCSC</i>]
    M --> CO[SAMTOOLS_CONSENSUS<br/><i>when consensus.enabled</i>]
    M --> P{methylation.enabled}
    P -->|when requested or needed for motifs| Q[MODKIT_PILEUP<br/><i>unrestricted bedMethyl</i>]
    P -->|true| T[MODKIT_PILEUP aliases<br/><i>CpG and genome-wide 6mA</i>]
    T --> PT[MODKIT_PREPARE_METHYLATION_TRACKS]
    PT --> BW[MODKIT_BEDMETHYL_BIGWIG<br/><i>methylation tracks for IGV/UCSC</i>]
    Q --> R{methylation.motif_search}
    R -->|true| S[MODKIT_MOTIF_SEARCH<br/><i>de novo motif discovery</i>]
```

**Stages at a glance:**

| Stage | Tool | Runs on | Optional? |
|---|---|---|---|
| Basecalling | `dorado basecaller` | GPU | yes — `basecalling.redo` |
| Trimming | `dorado trim` | GPU queue | yes — `trim.enabled` |
| BAM to FASTQ | `samtools fastq -n -T MM,ML` + gzip | CPU | for Winnowmap and minimap2 |
| Reference k-mers | `meryl count` and `meryl print greater-than distinct` | CPU | for Winnowmap, once per distinct reference |
| Alignment | Winnowmap by default, or Dorado / minimap2 | CPU for Winnowmap / minimap2, GPU queue for Dorado | required |
| Filtering | `samtools view -e` | CPU | yes — `filter.enabled` |
| Part merge | `samtools merge` | CPU | automatic — only for samples with >1 row |
| QC | `samtools flagstat` | CPU | always |
| Consensus | `samtools consensus` | CPU | yes — `consensus.enabled` |
| Coverage track | `bedtools genomecov` + `bedGraphToBigWig` | CPU | yes — `bigwig.enabled` (on by default) |
| Per-site methylation | `modkit pileup` and `modkit bedmethyl tobigwig` | CPU | yes — `methylation.enabled` |
| Motif discovery | `modkit motif search` | CPU | yes — `methylation.motif_search` |

> **Note:** re-basecalling is by far the most expensive step — expect **6–20 hours per barcode** on one GPU with a `sup` model plus a modification model. If your reads are already basecalled with the mods you want, set `basecalling.redo: false` and start from the BAM.

---

## TLDR: Run it on the cluster

You do **not** need to clone the repo to run the pipeline. Nextflow can pull it straight from GitHub, so a run is four steps: make a working directory, fetch the params file, edit it, submit.

### 1. Go to the folder where you want your results

Nextflow writes `work/` (large, temporary) and your `outdir` relative to wherever you launch it, so start in that directory. For example, if your dataset is called `my-ont-run`:

```bash
# !! Change this to your dataset name !!
dataset_name=my-ont-run
```

```bash
mkdir -p /mnt/lustre/users/$USER/data/$dataset_name
cd /mnt/lustre/users/$USER/data/$dataset_name
```

### 2. Fetch the params file

```bash
curl -O https://raw.githubusercontent.com/EIT-GBI/nf-dnaseq-ont-winnowmap/main/params.cluster.yaml
```

### 3. Edit it for your data

```bash
nano params.cluster.yaml     # or vim, or edit it in your interactive session.
```

Set `samplesheet` to your CSV and `outdir` to your results directory. If you
have BAM or POD5 folders, you can [generate the samplesheet](#1-use-the-samplesheet-helper).
Set `reference_dir` if your reference paths are relative to a separate directory.
For re-basecalling, also check `basecalling.model` and
`basecalling.modified_bases`. See [Key parameters](#key-parameters).

### 4. Submit the run

```bash
module load nextflow
sbatch -J nf-driver -p cpu -t 5-00:00:00 \
  --wrap="nextflow run https://github.com/EIT-GBI/nf-dnaseq-ont-winnowmap.git -latest \
    -params-file params.cluster.yaml -profile cluster -resume"
```

Then watch it with `squeue -u $USER`, and read the driver's log with `tail -f slurm-<jobid>.out`.

Load Nextflow before submitting: `sbatch` passes your current environment (including `PATH` and `NXF_WORK`) on to the job, so the job finds Nextflow and the work directory from your session. If `module load nextflow` fails, check `module avail nextflow` on the login node. If it lists nothing, the module is not available yet, so ask the platform team.

### What each part does

| Part | What it does |
|---|---|
| `module load nextflow` | Puts Nextflow on your path. The job inherits it from your session when you submit. |
| `sbatch` | Submits the job to SLURM and returns immediately. The job survives you logging out. |
| `-J nf-driver` | Job **name**. This job is only the Nextflow *driver* — it submits and babysits the real work; the actual tools run in their own separate jobs. |
| `-p cpu` | **Partition** (queue) for the driver. The driver itself is tiny, so `cpu` is right even though basecalling is GPU — the Dorado steps request the `gpu` partition themselves. |
| `-t 5-00:00:00` | Walltime for the **driver**. It must outlive the whole pipeline. ONT runs are long, and a 24-hour default will kill it mid-run. |
| `--wrap="..."` | Runs this command instead of you writing a `#SBATCH` script file. Everything inside the quotes is what actually executes on the node. |
| `nextflow run <url>` | Pulls the pipeline from GitHub and runs it. No clone needed — Nextflow caches it under `~/.nextflow/assets/`. |
| `-latest` | Re-pull the newest commit on the default branch. Without this, Nextflow silently reuses whatever it cached the first time, so you'd miss bug fixes. |
| `-params-file params.cluster.yaml` | Your inputs and settings (the file you edited in step 3). |
| `-profile cluster` | SLURM executor + Apptainer containers. |
| `-resume` | Reuse cached results from previous runs. Always safe to include. |

> **If the driver hits its walltime, every running task is orphaned and its work is lost** — those tasks are never cached, so `-resume` restarts them from scratch. Be generous with `-t`.

### Why `sbatch` and not just running it in the terminal

The cluster is still under active development, and `tmux` sessions and login pods have been getting killed unpredictably. If the Nextflow driver dies mid-run, the jobs it already submitted are orphaned and you have to clean up and `-resume`. With basecalling taking many hours per sample, that is expensive. Handing the driver to SLURM avoids it entirely.

### Alternative: run it in a tmux session

If your run is small, you want to watch the progress bars live, and you don't mind the risk of being disconnected:

```bash
tmux new -s nf              # start a named session
module load nextflow
nextflow run https://github.com/EIT-GBI/nf-dnaseq-ont-winnowmap.git -latest \
  -params-file params.cluster.yaml -profile cluster -resume
```

Detach with `Ctrl-b` then `d`, and come back later with `tmux attach -t nf`. If the session does get killed, re-run the same command with `-resume` — completed tasks are cached.

---

## Run locally with Conda

From the pipeline checkout, create and activate a Conda environment with the pipeline tools:

```bash
conda create -n ont-winnowmap --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda \
  nextflow=26.04.6 openjdk=21 'samtools>=1.23.1' \
  winnowmap=2.03 meryl=1.4.2 minimap2=2.28 \
  bedtools=2.31.1 ucsc-bedgraphtobigwig=482 ont-modkit=0.6.4
conda activate ont-winnowmap
```

For a first run, use a small samplesheet with a basecalled BAM and a reference FASTA. The pipeline builds the FASTA index if needed. See [Preparing your inputs](#preparing-your-inputs) for the samplesheet format.

```bash
nextflow run . -profile local \
  --samplesheet /path/to/samplesheet.csv \
  --reference_dir /path/to/references \
  -output-dir results-local
```

The default run uses Winnowmap and publishes the aligned BAM and index, flagstat, and a bigWig coverage track when reads map. The local profile uses the active Conda environment for tasks and caps task requests at 4 CPUs and 4 GB for small tests.

If you enable re-basecalling or trimming, or select Dorado alignment, install [Dorado 0.8.3](https://software-docs.nanoporetech.com/dorado/0.8.3/) separately and add its `bin` directory to `PATH` before launching Nextflow. For local re-basecalling, set `basecalling.model` to your local model directory or a Dorado model name.

---

## Preparing your inputs

The pipeline reads its inputs from the CSV you set as `samplesheet` in your
params file. You can prepare that CSV in two ways.

1. [Use the samplesheet helper](#1-use-the-samplesheet-helper) to generate it from BAM or POD5 folders.
2. [Prepare the samplesheet manually](#2-prepare-the-samplesheet-manually) using the template or the full column names.

### 1. Use the samplesheet helper

Start with the [BAM example](assets/bam_directories.example.csv) or the
[POD5 example](assets/pod5_directories.example.csv). Fill in
`sample,data_directory,reference` and save the CSV as `data_directories.csv`
in your cluster run directory. From there, run the helper directly from GitHub:

```bash
set -o pipefail
pipeline_ref=main
curl -fsSL "https://raw.githubusercontent.com/EIT-GBI/nf-dnaseq-ont-winnowmap/$pipeline_ref/bin/prepare_samplesheet.py" |
  python3 - data_directories.csv --output-dir run_inputs
```

List each barcode folder on its own row, repeating the sample ID for barcodes
from the same sample. The helper scans only the files directly inside each
listed folder and reports how many BAM or POD5 files it found. It writes one
row per BAM or one row per POD5 folder, sorted by sample ID and path. Each
samplesheet uses a single input format. Relative paths resolve from the input
CSV directory. The helper rejects empty input folders and duplicate files.

In your params file, set `samplesheet: run_inputs/samplesheet.csv`. Set
`basecalling.redo` to `false` for BAMs or `true` for POD5s, then use the
[usual cluster submission](#4-submit-the-run).

#### Optional 6mA subtraction

Use `compare.csv` for pairwise 6mA subtraction with Modkit DMR. Pass
`--compare CONTROL EXPERIMENTAL`, with the control sample ID first. This
example uses `Rabbit_IgG` as the control for **mCENP-A − Rabbit_IgG**.

To generate both CSVs, replace the last line of the command above with:

```bash
  python3 - data_directories.csv --output-dir run_inputs --compare Rabbit_IgG mCENP-A
```

Replace `Rabbit_IgG` and `mCENP-A` with sample IDs from your input CSV. Repeat
`--compare CONTROL EXPERIMENTAL` for more pairs. To use the generated
`run_inputs/compare.csv`, add this to your params file:

```yaml
dmr:
  enabled: true
  comparisons: run_inputs/compare.csv
```

See [Pairwise differential 6mA](#pairwise-differential-6ma) for how to read the
difference and specify an optional regions BED.

### 2. Prepare the samplesheet manually

For a manually prepared sheet, use the
[samplesheet template](assets/samplesheet_template.csv) or the full column names:

```csv
id,name,ont_r,fasta,fai
RMC,RMC methylation,/abs/path/pod5_pass/barcode41,misc/simon_methylation/RMC.fa,misc/simon_methylation/RMC.fa.fai
wt,wild type,/abs/path/pod5_pass/barcode42,misc/simon_methylation/wt.fa,misc/simon_methylation/wt.fa.fai
```

| Full name | Template alias | Required | Meaning |
|---|---|---|---|
| `id` | `id` | yes | Unique sample identifier |
| `name` | `sample` | no | Human-readable sample name. Defaults to `id` |
| `ont_r` | `reads` | yes | Basecalled BAM, or a POD5 file or directory when re-basecalling |
| `fasta` | `reference` | yes | Reference FASTA |
| `fai` | — | no | Path to an existing FASTA index. Defaults to `<fasta>.fai` |

Relative read paths resolve from the samplesheet directory. Relative FASTA
paths resolve from `reference_dir` when set, or from the samplesheet directory
otherwise.

The shared schema also carries `il_r1`/`il_r2`, `av_r1`/`av_r2` and `pb_r` for
the other platforms; this pipeline is ONT-only and ignores them.

> A sheet with no `id` column at all is read the old way, with `sample` as the
> identifier — so existing `sample,reads,reference` samplesheets keep working.


Each sample can use a different reference — useful when comparing engineered strains.

#### One sample, several barcodes

**One row is one (sample, barcode) pair.** To declare a sample sequenced across
several barcodes, give it one row per barcode, repeating the same
`id`/`sample`/`reference` on each:

```csv
id,sample,reads,reference
RMC,RMC methylation,/abs/path/pod5_pass/barcode41,refs/RMC.fa
RMC,RMC methylation,/abs/path/pod5_pass/barcode42,refs/RMC.fa
```

Whether a sample needs merging is decided up front, from the number of rows it
has. If it has more than one, basecalling, trimming, alignment and filtering run
**once per row**, in parallel, and every file they produce is suffixed `_1`,
`_2` … in order of the read path, so the numbering is stable across runs. `SAMTOOLS_MERGE` joins them straight after
filtering, and the merged BAM takes the **plain sample name**. A two-barcode
`RMC` with filtering on publishes:

```
filtered/   RMC.bam   RMC.bam.bai
```

Downstream tasks use one BAM per sample. The pipeline publishes the final
BAM and index in `filtered/` when filtering is enabled and in `aligned/`
otherwise. A sample with a single row skips merging and publishes its final
single-part BAM and index.

> Rows of the same `id` that disagree on the name, reference or platform are a
> hard error — it almost always means two different samples were given the same `id`.

> Entirely blank rows (trailing `,,` lines, common in exported CSVs) are skipped automatically. A row with *some* fields filled and `reads` empty still fails loudly, which is intended.

### Reference genome layout

References live under `reference_dir`, and each `reference` column entry is the path **relative** to it (an absolute path or a URL is used as-is). For example, with:

```yaml
reference_dir: "/mnt/gbi-shared/.../references/"
```

and a samplesheet entry of `misc/simon_methylation/wt.fa`, the pipeline resolves
`/mnt/gbi-shared/.../references/misc/simon_methylation/wt.fa`.

For an uncompressed FASTA, the pipeline uses the index from the `fai` column when supplied and looks for `<fasta>.fai` otherwise. If that file is missing, it runs `samtools faidx` once per reference and reuses the generated index across samples and barcodes that need it.

For a gzip- or BGZF-compressed FASTA (`.gz`, `.gzip`, `.bgz`, or `.bgzf`), the pipeline decompresses the reference once and builds a new index for the uncompressed copy. The copy and generated indexes stay in Nextflow's `work/` directory and can be reused with `-resume` when the tasks are cached.

For Winnowmap, the pipeline creates the Meryl count database and repetitive k-mer list automatically. It deduplicates references by full path, so samples and barcodes sharing a reference reuse its list. References with the same filename in different directories are processed separately. The database and list stay in Nextflow's `work/` directory and can be reused with `-resume` when the tasks are cached.

Avoid `(`, `)`, spaces and non-ASCII characters in reference filenames — they are interpolated unquoted into shell commands.

---

## Key parameters

These live in `params.cluster.yaml`:

| Parameter | Meaning |
|---|---|
| `samplesheet` | Path to the samplesheet CSV (**required**) |
| `reference_dir` | Root directory holding reference genomes + `.fai` indexes |
| `outdir` | Where published results go |
| `keep_intermediate_bams` | Keep per-part aligned and filtered BAMs and indexes in work for resume (default: `true`) |
| `basecalling.redo` | `true` → reads are raw POD5 and get re-basecalled on GPU; `false` → reads are already basecalled |
| `basecalling.model` | Path to a model baked into the container, or a bare model name (Dorado downloads it — needs internet on the node) |
| `basecalling.modified_bases` | Space-separated Dorado modification model codes, e.g. `'4mC_5mC 6mA'`. Applies when `basecalling.redo` is true. Leave empty for canonical-only calling with a simplex model |
| `alignment.tool` | `winnowmap` (default), `dorado`, or `minimap2` |
| `alignment.kmer_size` | K-mer size shared by Meryl counting and Winnowmap `-k`; default `15`, accepted range `3`–`64` |
| `alignment.distinct` | Fraction used by Meryl's `greater-than distinct=` filter; default `0.9998`, accepted range `0`–`1` |
| `trim.enabled` | Run `dorado trim` before alignment |
| `filter.enabled` | Apply the read-level filter after alignment |
| `filter.min_read_length` | Minimum read length (bp) |
| `filter.min_read_quality` | Minimum mean base quality |
| `methylation.enabled` | Produce per-site bedMethyl and methylation bigWig tracks when modification tags are available (default: `true`) |
| `methylation.modifications` | Space-separated track selection from `5mC 5hmC 6mA` (default: all three) |
| `methylation.motif_search` | Additionally run `modkit motif search` on the unrestricted pileup (default: `false`) |
| `methylation.unrestricted_pileup` | Generate a general bedMethyl for all available marks (default: `false`; motif search also enables it) |
| `methylation.strand_specific` | Produce separate plus- and minus-strand tracks (default: `false`) |
| `methylation.signed_nonoverlap` | Produce the signed 6mA track for nonoverlapping positions (default: `false`) |
| `dmr.enabled` | Run pairwise differential 6mA analysis (default: `false`) |
| `dmr.comparisons` | CSV listing the comparisons to run, required when DMR is enabled |
| `dmr.regions_bed` | Optional BED of regions to score, with per-site scoring when omitted |
| `bigwig.enabled` | Build a per-sample `.bw` coverage track after the merge (**default `true`**) |
| `ucsc_dir` | Only for a **container-less local** run: directory holding `bedGraphToBigWig`. The bedtools image already bakes it in, so leave it `null` otherwise |

### Models bundled with Dorado

The pipeline image `ghcr.io/eit-gbi/nf-mod-dorado:v1.0.0` runs Dorado 0.8.3. It bundles the simplex model `/opt/models/dna_r10.4.1_e8.2_400bps_sup@v5.0.0` and the following compatible modification models:

| Code | Bundled model version |
|---|---|
| `4mC_5mC` | `v2` |
| `5mCG_5hmCG` | `v2.0.1` |
| `6mA` | `v2` |

For models under `/opt/models/`, the pipeline tells Dorado to look there for the bundled modification weights. Other models, including HAC and the compatible SUP `5mC_5hmC` model, need to be supplied separately or downloaded to a writable model directory. See the [Dorado 0.8.3 model list](https://software-docs.nanoporetech.com/dorado/0.8.3/models/list/).

---

## Modified bases

When `basecalling.redo: true`, put the requested model codes in `basecalling.modified_bases` and Dorado records the calls in SAM tags. With `basecalling.redo: false`, methylation analysis uses the tags already present in the input BAM.

| Tag | Contents |
|---|---|
| `MM:Z` | *Which* bases were called — e.g. `A+a?,12,45,3,...` (`A` = adenine, `a` = 6mA; the numbers are skip counts, not coordinates) |
| `ML:B:C` | *How confident* each call is — one `uint8` per called position; probability ≈ `(value + 0.5) / 256` |

The default Winnowmap path uses these steps to carry modification calls through alignment.

1. `samtools fastq -n -T MM,ML` preserves read names and copies the `MM` and `ML` tags into FASTQ comments. The FASTQ is gzip-compressed.
2. Meryl counts reference k-mers with `k=15` and exports those passing `greater-than distinct=0.9998`.
3. Winnowmap uses `-ax map-ont -y -Y -k 15 -W <list>`. `-y` copies FASTQ comments into SAM tags, while `-Y` uses soft clipping for supplementary alignments to retain the full read sequence.
4. Samtools sorts and indexes the aligned BAM. Optional BAM filtering and barcode merging follow.

`alignment.kmer_size` changes both counting and alignment, keeping them consistent. `alignment.distinct` controls the repetitive k-mer filter. The existing Dorado alignment path accepts BAM directly, and the minimap2 path also uses FASTQ comments with `-y`.

Check the published primary alignments for modification tags.

```bash
samtools view -F 0x900 results/aligned/SAMPLE.sorted.bam | head -1 \
  | tr '\t' '\n' | grep -E '^(MM|ML):'
```

> `-F 0x900` selects primary alignments for this inspection. Inspect a read known to have modification calls; a single read without tags does not establish that tags were lost.
>
> Tag preservation requires both `-T MM,ML` during BAM-to-FASTQ conversion and `-y` during Winnowmap alignment. The pipeline configures both.

### From per-read tags to per-site calls

A single read is one noisy observation. `MODKIT_PILEUP` stacks every read covering each reference position and reports the **fraction of reads methylated** there, as a bedMethyl file:

| Column | Contents |
|---|---|
| 1–3 | chrom, start (0-based), end |
| 4 | modification code (`a` = 6mA, `m` = 5mC) |
| 6 | strand — **keep strands separate for 6mA**; it is not symmetric like CpG |
| 10 | valid coverage |
| 11 | percent modified |

### Methylation bigWigs

Set `methylation.modifications` to the marks you want to view, for example `'5mC 5hmC'` for a CpG run. An existing run can reuse basecalling and alignment with `-resume`. Use a new `-output-dir` in the same launch directory to keep earlier tracks separate. Set `methylation.unrestricted_pileup: true` to also write a general `methylation/<sample>.bedmethyl.bed.gz`. Motif search generates this pileup automatically.

Winnowmap prepares the strand and modification records for each track. The shared Modkit `MODKIT_BEDMETHYL_BIGWIG` process then converts each prepared bedMethyl file to one BigWig.

| Folder under `methylation/` | Default track | Optional strand-specific tracks |
|---|---|---|
| `CpG_5mC/` | `<sample>.CpG_5mC.combined.bw` | `strand_specific/<sample>.CpG_5mC.{plus,minus}.bw` |
| `CpG_5hmC/` | `<sample>.CpG_5hmC.combined.bw` | `strand_specific/<sample>.CpG_5hmC.{plus,minus}.bw` |
| `6mA/` | `<sample>.6mA.unstranded.bw` | `strand_specific/<sample>.6mA.{plus,minus}.bw` |

The CpG main tracks use Modkit 0.6.4's `--cpg --combine-strands`. Modkit sums
valid read counts for the CpG dyad before calculating percent modified (0–100).
5mC and 5hmC have separate BigWigs and compressed combined bedMethyl files.
The separate CpG pileup and strand-specific track preparation run only when
`methylation.strand_specific: true`.

The unstranded 6mA BigWig shows unsigned 0–100 percentages from both strands
at their individual coordinates. The genome-wide
`<sample>.6mA.genome_wide.bedmethyl.bed.gz` preserves all original records
and strand annotations. If two records have the same coordinate, the
pipeline lists those coordinates in
`<sample>.6mA.duplicate_coordinates.tsv.gz` and skips the unstranded
BigWig and any differences that depend on it. Set
`methylation.signed_nonoverlap: true` for the optional legacy signed track.

The `<sample>.methylation_status.tsv` report gives a status and count per
track, including missing modification tags and missing valid coverage.

#### Pileup confidence cutoff

**By default, Modkit calculates the cutoff automatically.** For the 6mA
pileup, it estimates the cutoff for each sample from the 10th percentile of
sampled call confidence, so the numerical value can vary between samples.
Check the cutoff used in the `MODKIT_PILEUP_6MA` task's work directory:

```bash
grep -i threshold /path/to/pileup-task/SAMPLE.modkit_pileup.log
```

For an optional fixed cutoff, the following example sets the 6mA pileup to
`0.8`. Save it in a separate Nextflow config such as `pileup-threshold.config`
and add `-c pileup-threshold.config` to your Nextflow command.

```groovy
process {
    withName: 'MODKIT_PILEUP_6MA' {
        ext.pileup_args = '--filter-threshold 0.8'
    }
}
```

### Pairwise differential 6mA

**Generate the comparison CSV with the samplesheet helper.** Add
`--compare CONTROL EXPERIMENTAL` to `prepare_samplesheet.py` as shown in
[Optional 6mA subtraction](#optional-6ma-subtraction) above. The helper writes
`run_inputs/compare.csv` alongside `run_inputs/samplesheet.csv`.

Point `dmr.comparisons` at that generated file in your params file:

```yaml
dmr:
  enabled: true
  comparisons: run_inputs/compare.csv
  regions_bed: null
```

If you prepare the comparison CSV by hand, use one row per pair and set
`dmr.comparisons` to the path to your file.

```csv
comparison,sample_a,sample_b
Rabbit_IgG_vs_mCENP-A,Rabbit_IgG,mCENP-A
```

Use the final samplesheet IDs, including for samples with several barcode rows. Each pair must have two distinct IDs that use the same reference FASTA path. The comparison name must be unique and start with a letter or number. The rest can contain letters, numbers, dots, underscores, or hyphens. The helper writes the control as `sample_a` and the experimental sample as `sample_b`.

For **mCENP-A − Rabbit_IgG**, subtract column 13 (`a_pct_modified`, control)
from column 14 (`b_pct_modified`, experimental) in the output BED. For
example, 60% in mCENP-A and 20% in Rabbit_IgG gives **+40 percentage points**.
This calculation works for both sites and regions. Modkit 0.6.4's
`effect_size` uses control minus experimental at individual sites and
experimental minus control when a regions BED is supplied.

Winnowmap uses the genome-wide 6mA pileup, compresses and indexes it once per selected sample, and calls `modkit dmr pair` with `--base A --single-code a`. A sample needs 6mA tags and 6mA records with valid coverage. DMR can run with standard methylation outputs disabled or with 6mA omitted from the BigWig selection.

The default result is per-site. Set `dmr.regions_bed` to a tab-delimited BED with at least chromosome, start, and end columns to get region-level scores. BED and CSV paths are relative to the run directory. On the cluster, place the BED on a filesystem shared with the workers.

Each comparison with usable 6mA pileups writes its Modkit statistical scores
to `methylation/dmr/<comparison>/<comparison>.dmr.bed.gz`. The companion
`<comparison>.6mA.difference.bw` directly reports experimental minus control
in percentage points at identical positions with valid calls in both samples,
even when a regions BED is used for the statistical analysis. Missing values
leave gaps. The `<comparison>.6mA.difference_status.tsv` records skipped
outputs, including duplicate coordinates, missing 6mA tags, and comparisons
with no shared usable positions. Duplicate coordinates suppress only the
dependent tracks, so the strand-aware input still feeds the statistical DMR.

To add comparisons to an existing run, use `-resume` from the same launch
directory with the same inputs and work directory. Nextflow can reuse the
dedicated 6mA pileups when they were already run.

### Motif discovery

`MODKIT_MOTIF_SEARCH` takes the bedMethyl plus the reference and asks which sequence pattern is enriched among highly-methylated positions relative to assessed-but-unmethylated ones. Output is one TSV per sample:

```
mod_code  motif           offset  frac_mod  high_count  low_count  mid_count
a         GAAYNNNNNNRTTC  2       1         428         0          0
```

`offset` is the 0-based position of the methylated base within the motif; `frac_mod` is the fraction of matched occurrences that are methylated. Motifs use IUPAC codes (`R` = A/G, `Y` = C/T, `N` = any). A bipartite motif with a fixed `N` spacer — as above — is the signature of a Type I restriction–modification system.

**Interpretation needs a control.** Basecalling models have sequence-context biases, so a spurious motif appears in *every* sample. A genuine enzymatic signal disappears when the enzyme is deleted — compare a knockout against its parent.

---

## Overriding parameters

A parameter can be set in three places. They form **layers**, and higher layers win:

```mermaid
flowchart TD
    C["<b>Command line --flags</b><br/><i>highest priority — always wins</i>"]
    B["<b>-params-file params.cluster.yaml</b><br/>your run's settings"]
    A["<b>nextflow.config</b><br/>defaults & profiles<br/><i>lowest priority</i>"]

    C -->|overrides| B
    B -->|overrides| A

    style C fill:#f7e6d0,stroke:#c98a3a
    style B fill:#dbeadb,stroke:#4a8a4a
    style A fill:#e8eef7,stroke:#4a6fa5
```

> **config  <  params-file  <  command line**

### Examples

Skip re-basecalling for one run (reads are already basecalled):

```bash
nextflow run main.nf -params-file params.cluster.yaml -profile cluster \
  --basecalling.redo false -resume
```

Re-basecall POD5 reads with the bundled 5mCG/5hmCG and 6mA models:

```bash
nextflow run main.nf -params-file params.cluster.yaml -profile cluster \
  --basecalling.redo true --basecalling.modified_bases '5mCG_5hmCG 6mA' -resume
```

Loosen the read filter:

```bash
nextflow run main.nf -params-file params.cluster.yaml -profile cluster \
  --filter.min_read_length 500 --filter.min_read_quality 8 -resume
```

**Gotchas:**
- Nested params use dotted notation: `--basecalling.redo false`.
- Values with spaces must be quoted: `--basecalling.modified_bases '5mCG_5hmCG 6mA'`.
- The examples are written as `nextflow run main.nf` for brevity, i.e. from a clone. Running from GitHub, swap that for `nextflow run https://github.com/EIT-GBI/nf-dnaseq-ont-winnowmap.git -latest` and submit it with `module load nextflow` then `sbatch --wrap="..."` as above.

---

## Outputs

Results are published under `outdir`:

```
outdir/
├── aligned/             # final sample BAM and index when filtering is off
├── filtered/            # final sample BAM and index when filtering is on
├── consensus/            # consensus FASTA when consensus.enabled
├── bigwig/               # per-sample coverage track (.bw) for IGV / UCSC
├── methylation/         # optional unrestricted bedMethyl (.bed.gz)
│   ├── CpG_5mC/         # compressed combined bedMethyl and BigWig
│   ├── CpG_5hmC/        # compressed combined bedMethyl and BigWig
│   ├── 6mA/             # compressed genome-wide bedMethyl and unstranded BigWig
│   ├── dmr/             # compressed pairwise scores, difference BigWigs, and reports
│   ├── *.methylation_status.tsv
│   └── motifs/           # de novo motif TSVs
└── qc/
    └── flagstat/         # samtools flagstat metrics
```

**Always verify published BAMs after a run.** If a run is aborted mid-publish, the copy can be left truncated while its index still looks complete:

```bash
samtools quickcheck -v $outdir/*/*.bam
```

Anything listed is truncated; the intact copy is still in that task's `work/` directory.

### Storage and resume

The pipeline keeps per-part aligned and filtered BAMs and their indexes in
`work/` by default. Set `keep_intermediate_bams: false` to remove those
files for multi-part samples after their merged BAM and index pass validation.
Cleanup also removes matching symbolic links in the current output directory
from earlier runs. Subsequent `-resume` runs can regenerate deleted parts.
Original inputs and final sample BAMs and indexes are kept.

Allow space for basecalled and trimmed BAMs, FASTQs, reference indexes, Meryl
files, and per-part BAMs while processing and merging are in flight. The
DMR task streams its results into gzip and verifies the archive before
publishing it. Nextflow can reuse that compressed output with `-resume`.
BigWig conversion and sorting can still use temporary disk space.

From the launch directory, start this monitor before submitting a full run
and stop it after the run finishes. Substitute your actual work and results
directories if they differ.

```bash
mkdir -p work results
while true; do
  total_kib=$(du -sk -- work results | awk '{total += $1} END {print total}')
  printf '%s\t%s\n' "$(date -Iseconds)" "$total_kib"
  sleep 60
done | tee storage.tsv
```

Report the largest sampled total in GiB:

```bash
awk '$2 > peak {peak = $2} END {printf "%.1f GiB\n", peak / 1048576}' storage.tsv
```

The sampled peak can miss short-lived spikes. Include any task scratch,
input staging, or container cache on other filesystems when measuring against
a storage quota. The full-run peak depends on the data and task concurrency.

---

## Alignment resources and GPU notes

Winnowmap requests 8 CPUs, 32 GB memory and 24 hours per task. Each Meryl process requests 4 CPUs, 16 GB memory and 12 hours. These use the CPU queue in the cluster profile. Override them with `withName: WINNOWMAP_WINNOWMAP`, `withName: MERYL_COUNT`, or `withName: MERYL_PRINT_GREATER_THAN_DISTINCT` in a Nextflow config supplied with `-c`.

The configured images are `ghcr.io/eit-gbi/nf-mod-meryl:latest` and `ghcr.io/eit-gbi/nf-mod-winnowmap:latest`. They must be built and accessible from the cluster. The existing `test` profile selects Dorado to preserve its regression snapshots. NanoPlot is currently disabled in the workflow.

The `cluster` profile puts all Dorado steps on the GPU queue:

```groovy
withName: 'DORADO_BASECALLER' {
    cpus             = 8
    memory           = '96 GB'
    accelerator      = 1
    clusterOptions   = '--gres=gpu:1'   // keep count == accelerator
    queue            = 'gpu'
    containerOptions = '--nv'           // exposes host GPUs to the container
    errorStrategy    = 'retry'
    maxRetries       = 2
    time             = '48 h'
}
```

Keep the **GPU count consistent** between `--gres` and `accelerator`.

`time = '48 h'` matters: without it, jobs inherit a 24-hour default that silently kills long basecalls near the finish line. `memory = '96 GB'` likewise — a `sup` + mod model run can sit against a 48 GB ceiling for a full day and never complete.

`dorado trim` and `dorado aligner` are CPU-only tools but currently also request a GPU; that is wasteful and on the TODO list.

---

## Troubleshooting

| Symptom | Likely cause / fix |
|---|---|
| `Samplesheet needs the columns id,name,ont_r,fasta,fai ...` | A row missing the id, reads or reference. Fully blank rows are skipped automatically; this means a partially-filled one |
| `Samplesheet rows for sample '<id>' disagree on ...` | Two rows share an `id` but give a different name, reference or platform. Either they are the same sample (make the values match) or they are two samples that need distinct `id`s |
| `Failed to pull singularity image … 403 Forbidden` | Private GHCR package with no registry auth on the node → `apptainer remote login --username <user> docker://ghcr.io`, then pre-pull into `apptainer.cacheDir` |
| `No POD5 or FAST5 data found in path: <dir>` | The reads path is not bound into the container → add the mount to `apptainer.runOptions` (e.g. `-B /mnt/instrument-data`) |
| `Failed to get read N signal: null output parameter passed to C API` | POD5 data not fully readable — truncated files, or a network/object-storage mount serving partial reads. Verify with `du -sh` vs `du -sh --apparent-size`, and stage the data to local/fast storage |
| Job killed at exactly 24 h with exit 140 | Default walltime → set `time` on the process **and** `-t` on the driver |
| `samtools quickcheck` flags a published BAM | Publish copy interrupted by an aborted run → recover from the task's `work/` directory |
| `nextflow: command not found` | Nextflow is not loaded → `module load nextflow` before running `sbatch` |
| `Invalid include source: .../modules/...` | Submodules not checked out → `git submodule update --init --recursive` |
| Dorado: `'<model path>' is not a supported modification` | `--modified-bases` swallowed the positional args. It takes a variable-length list, so it must come **after** the model and reads |

---

## TODO list
- [x] Wire `MODKIT_PILEUP` and `MODKIT_MOTIF_SEARCH` into `main.nf` for per-site methylation and motif discovery.
- [ ] Add a targeted motif-scoring process (score named motifs per sample, all candidate offsets).
- [x] Reuse existing reference indexes and build missing ones with Samtools.
- [ ] Chunk basecalling by POD5 group so a failure costs minutes rather than a whole barcode.
- [ ] Move `dorado trim` / `dorado aligner` off the GPU queue.
- [x] Add Winnowmap and minimap2 CPU alignment paths, with automatic Meryl reference preparation for Winnowmap.
- [ ] Include `conf/base.config` (currently never loaded) and add MultiQC + coverage (mosdepth) to QC.
- [x] Add sbatch and tmux instructions for cluster runs.
