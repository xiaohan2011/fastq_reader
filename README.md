# FASTQ reader

**De novo assembly:** see [ASSEMBLY.md](ASSEMBLY.md) and open
`run_denovo_assembly.py` for a local PyCharm workflow that assembles reads with
Flye, checks read-back coverage, and optionally compares to a SnapGene/FASTA reference.

Analyze Nanopore FASTQ files with a length-sorted CSV and read-length histogram,
and optionally align reads to a reference with minimap2 and samtools.
Use [the batch notebook](batch_fastq_reader.ipynb) for folders or single files.
The [original single-file notebook](archive/1_fastq_reader.ipynb) is archived for
reference. The interactive shell helper (`run_minimap2_ont.sh`) remains available.

## Batch processing

`batch_fastq_reader.py` scans **only files directly inside the selected folders**.
It accepts `.fastq`, `.fq`, `.fastq.gz`, and `.fq.gz` files (case insensitive).
Reference formats are `.fa`, `.fasta`, `.fna`, `.fas`, and binary SnapGene `.dna`.

References match by the **sample ID**, either a complete leading number or the
third field in a `RUN_BARCODE_ID` FASTQ filename:

| FASTQ | Reference | Match |
| --- | --- | --- |
| `1132.fastq.gz` | `1132 LPPC EE R-S.dna` | Yes |
| `1133.fastq.gz` | `1133 LPPC EE R-T.fa` | Yes |
| `1132.fastq.gz` | `11320 plasmid.fa` | No |
| `9M53XY_1_1108-G1.fastq` | `1108 plasmid.dna` | Yes |
| `HSYQJH_1_1039-3.fastq` | `1039 reference.dna` | Yes |
| `J792H6_1_1147-F2-2.fastq` | `1147 reference.dna` | Yes |

For `9M53XY_1_1108-G1.fastq`, `9M53XY` is the sequencing-run token, `1` is the
barcode, and **`1108` is the sample ID**. Numeric or `barcode01`-style barcode
fields are supported. A sample ID ends at a separator; digits inside an
alphanumeric run token are not used as IDs. Multiple run/barcode files with ID
`1108` automatically share its reference and combined IGV session. Output prefixes
and track labels retain the complete FASTQ stem to distinguish those read files.
Numeric suffixes such as `-3` and alphanumeric suffixes such as `-G1` are both
supported and do not form part of the reference ID.

Plasmidsaurus filenames are interpreted as
`ORDER_ID_SAMPLE_NUMBER_PLASMID_ID` (three underscore-separated fields).
For `J792H6_1_1147-F2-2.fastq`, the order token is `J792H6`, the sample
number is `1`, and the plasmid ID is **1147**; all following hyphenated
labels are ignored for matching. Order tokens may mix letters and numbers
and may contain hyphens. Purely numeric leading filenames retain their
leading ID. Each batch prints `Sample ID parser: plasmidsaurus-v2` to help
confirm the installed code is current.

Numbers are compared as written (`001132` and `1132` are different IDs). Every
FASTQ gets its own outputs, including files sharing a sample ID. Missing
references or filenames without a recognized sample ID still get QC. Multiple matching
references produce QC and an `ambiguous_reference` result; alignment is skipped
until the reference folder has exactly one match for that ID.

### Installation

From a fresh checkout, install [uv](https://docs.astral.sh/uv/getting-started/installation/)
and run:

```bash
uv python install 3.12
uv sync --locked --group notebook
```

This creates the local `.venv` from `uv.lock` and adds Jupyter support. Omit
`--group notebook` for script use. If the checkout already has a working
`.venv`, set `UV_PROJECT_ENVIRONMENT` to a separate environment path before
syncing to preserve it. Run the commands below with the synced interpreter or
prefix them with `uv run --locked`.

Alignment additionally requires `minimap2` and `samtools` on `PATH`. For example,
install them with `brew install minimap2 samtools` on macOS, or
`sudo apt-get install minimap2 samtools` on Debian/Ubuntu. QC alone does not
require those tools. SnapGene extraction uses Biopython and does not require the
SnapGene application.

In the prepared cloud environment, dependencies are already installed:

```bash
source /workspace/fastq-reader-local/activate.sh
cd /workspace/fastq_reader
```

### Per-laptop data and tool paths

Keep the checkout outside Dropbox and configure data paths in
`.fastq-reader.local.json` in the checkout. Git ignores this file. For example:

```json
{
  "tool_dirs": ["/path/to/native/tools/bin"],
  "batch": {"fastq_dir": "~/Dropbox/FASTQ", "output_dir": "~/Dropbox/FASTQ results"},
  "notebook": {"fastq_dir": "~/Dropbox/FASTQ"},
  "assembly": {"fastq_file": "~/Dropbox/FASTQ/sample.fastq.gz"}
}
```

Use the actual Dropbox path on each laptop. Windows accepts paths such as
`C:/Users/yourname/Dropbox/FASTQ`; within WSL use Linux paths such as
`/mnt/c/Users/yourname/Dropbox/FASTQ`. Relative paths are based on the
checkout. Optional settings include `reference_dir`, `reference_file`, and
`output_dir` where the corresponding launcher supports them.

The Python workflow looks for native tools on `PATH` and then in `tool_dirs`.
On Windows, FASTQ QC runs without external tools. For alignment, use native
`minimap2.exe` and `samtools.exe` where available, or run Python and the tools
together inside WSL2. Flye and the optional Bash helper use macOS, Linux, or WSL2.

### Command line

```bash
python batch_fastq_reader.py "/path/to/fastq folder" \
  --reference-dir "/path/to/reference folder" \
  --output-dir "/path/to/results"
```

Omit `--reference-dir` to search the FASTQ folder for references. Use `--qc-only`
to disable reference search and alignment entirely. Other options:

```bash
python batch_fastq_reader.py --help
# --overwrite     Rebuild outputs, including previously completed samples
# --threads 4     Alignment threads per sample (samples run sequentially)
# --bin-size 2000 Histogram bin size in base pairs
# --log-y         Logarithmic histogram y axis
```

### Notebook

Sync with `uv sync --locked --group notebook`, then open `2_batch_fastq_reader.ipynb` from the repository folder. Set
`FASTQ_DIR`, `REFERENCE_DIR`, and `OUTPUT_DIR` in the settings cell and run the
notebook. It calls the same implementation as the command line.
The processing cell reloads the Python module each time and prints its file path,
so updated matching code is used without relying on a kernel restart. Keep the
notebook, `batch_fastq_reader.py`, and `local_settings.py` in the same checkout. Missing-reference messages show the detected ID and searched folder;
check `REFERENCE_DIR` if the ID is correct. To rebuild older QC-only results,
use `OVERWRITE = True` once, then restore it to `False`.

### PyCharm: editable settings and a normal Run button

Open **`run_fastq_reader.py`** together with `batch_fastq_reader.py` in the same
project. Edit the Settings section, select the synced interpreter
(`.venv/bin/python` on macOS or `.venv\Scripts\python.exe` on Windows for
a default sync), then right-click `run_fastq_reader.py` and
choose **Run**. No command-line arguments or Jupyter installation are required.
The launcher supports both folder matching and explicit FASTQ/reference pairing.
`OUTPUT_DIR = None` automatically creates a nested `results` folder. Minimap2
and samtools must still be installed and visible to the selected interpreter.

If PyCharm shows `{ "cells": [...] }`, `"source"`, or `"outputs"`, it is showing
**notebook JSON**, not normal rendered cells. This can mean the file opened as
text, or that a whole notebook was accidentally stored inside one raw/markdown
cell. In the latter case, changing editors alone will not repair it: download
the corrected `2_batch_fastq_reader.ipynb` from this branch. A regression check
now verifies that it contains separate, executable settings and processing cells.
Do not paste notebook JSON into a Python or markdown cell or rename it to `.py`.
A notebook source file must retain
its `.ipynb` extension and open in PyCharm's Jupyter notebook editor (when available),
or in JupyterLab. For an `.ipynb` opened as text, check **Open With** / file-type
association and select the notebook editor; exact menu wording depends on the
PyCharm version. The regular `.py` launcher above avoids this editor requirement.
Copy your existing path settings into the launcher's Settings section; keep your
original customized notebook as a backup.

### Align a specific FASTQ with a specific reference

In the notebook settings, select both files:

```python
FASTQ_FILE = Path("/path/to/selected_reads.fastq.gz")
REFERENCE_FILE = Path("/path/to/selected_reference.dna")  # or .fa/.fasta
QC_ONLY = False
OUTPUT_DIR = FASTQ_FILE.parent / "results"
```

Run the settings and processing cells. Only the selected FASTQ is processed;
`FASTQ_DIR` and ID-based reference matching are bypassed. The outputs include
the same CSV, histogram, alignment BAM/index, reference FASTA/index, and IGV
session as the batch workflow. Names/IDs of the two files do not need to match.
Use `OVERWRITE = True` when changing the reference for existing outputs.

Command-line equivalent (no positional folder required):

```bash
python batch_fastq_reader.py \
  --fastq-file "/path/to/selected_reads.fastq.gz" \
  --reference-file "/path/to/selected_reference.dna" \
  --output-dir "/path/to/results"
```

`FASTQ_FILE`/`--fastq-file` can also select a single file for automatic reference
matching or QC-only processing. When switching back to automatic folder matching,
set both `FASTQ_FILE = None` and `REFERENCE_FILE = None`.

### Outputs and reruns

All generated results are written **directly into one separate output folder**:

```text
results/
  1132_summary.csv
  1132_length_hist.png
  1132_reference.fasta
  1132_reference.fasta.fai
  1132_sorted.bam
  1132_sorted.bam.bai
  1132_alignment.log
  1132_igv.xml
  1133_summary.csv
  1133_length_hist.png
  batch_report.csv
  .1132_complete.json
  .1133_complete.json
```

QC columns match the original notebook: `Sequence`, `Average Quality` (mean
Phred+33 score), and `Length`, sorted by descending read length. Reference FASTA,
BAM, BAM index, and alignment log are created for aligned samples. SnapGene
sequences are extracted into FASTA; annotations and circular topology are not
used by the `map-ont` alignment, matching the original linear FASTA workflow.

Output prefixes normally use the FASTQ stem. If both `1132.fastq` and
`1132.fastq.gz` are present, their full filenames are used as prefixes, such as
`1132.fastq.gz_summary.csv`. Keep input filenames stable across reruns.

Completion manifests track input/reference paths, sizes, modification times,
settings, and expected outputs. A rerun skips a completed sample when these
match and its artifacts still exist and are nonempty. This is a practical
resume check, not a content-hash or BAM integrity check on every rerun.
Incomplete outputs, changed inputs/settings, or new reference matches require
`--overwrite`. Overwrite replaces only the selected samples' known generated
files; unrelated files remain. Do not run multiple batches concurrently into
the same output folder.

Failures are reported per file and do not stop the other samples. If alignment
fails, successful CSV/histogram outputs and any alignment log are kept. Empty,
truncated, or malformed four-line FASTQ records are errors rather than silently
discarded reads. `batch_report.csv` is replaced with the latest run's report;
its `action` column distinguishes processed from skipped samples. The CLI exits
with status 1 for failures or ambiguous references, 0 for a successful batch
(including missing-reference QC), and 2 for invalid arguments/folders.

Like the original notebook, one FASTQ's sequences are held in memory for sorting
and CSV export. Samples run one at a time; very large individual FASTQs need
enough RAM for their sequences and dataframe.

Batches also create an **IGV desktop session** for every successfully aligned
sample. For `1132.fastq.gz`, open `1132_igv.xml` in IGV with **File → Open Session**.
The session loads the exact generated reference FASTA used for alignment and
the sorted BAM, with its BAM index. It opens at the first reference sequence.
There is no need to separately choose a genome, load a BAM, or save an initial
session. You can adjust the view in IGV and use **File → Save Session** afterward.

If the alignment reference is a SnapGene `.dna` file with annotations, the
individual and combined sessions also load a **SnapGene features** track.
Keep the generated `*_reference.features.bed` alongside the session, FASTA,
and BAM files. Multipart features appear as separate BED intervals with the
same label. The de novo read-back session uses assembly coordinates.
BED6 coordinates are zero-based and end-exclusive, with the same contig ID as
the alignment FASTA. Strands are `+`, `-`, or `.` and scores are `0`. Circular
features crossing the origin are split into valid intervals. Export checks that
the SnapGene sequence exactly matches the alignment FASTA before writing.
The `feature_bed` column in the batch/session report gives the annotation path.
References without annotations produce no BED track. References with different
annotations are kept in separate combined sessions even if their sequences match.

### IGV sessions for existing results

To create sessions for BAMs you already generated, without rerunning QC or alignment:

```bash
python batch_fastq_reader.py "/path/to/fastq_folder" \
  --output-dir "/path/to/fastq_folder/results" --igv-only
```

Or in a notebook cell:

```python
from batch_fastq_reader import create_igv_sessions
igv_report = create_igv_sessions(OUTPUT_DIR)
display(igv_report)
```

This scans the output folder for `*_sorted.bam`, uses each corresponding
`*_reference.fasta`, checks that the `.bam.bai` exists, creates a FASTA index
with `samtools faidx` if needed, and writes `*_igv.xml`. `igv_session_report.csv`
lists successes and failures. Existing sessions keep their settings unless
`--overwrite` (or `overwrite=True`) is supplied. The session generator adds a
missing SnapGene track when the original reference recorded in the batch metadata
is accessible or the BED track is already present.
Deleted BED tracks are regenerated from accessible original SnapGene files on
matching cached batch runs, without re-aligning reads. Sequence-mismatched
SnapGene files are rejected. If annotations were deliberately edited, use
`--igv-only` / `create_igv_sessions(OUTPUT_DIR)` to refresh the annotation export
without rebuilding the alignments. Keep the original SnapGene file available
when exporting/regenerating features. Absolute paths in customized sessions are
recognized as well as generated relative paths, preventing duplicate tracks.

Sessions use paths relative to the XML file, so keep the XML, reference FASTA,
`.fasta.fai`, BAM, and `.bam.bai` together when moving/downloading the results
folder. IGV must have access to those files on the machine where it runs. Session
generation does not require IGV to be installed or running and does not click or
open the desktop application automatically. Missing-reference QC samples do not
get an IGV session.

Completed older batch outputs are upgraded with sessions on the next matching
batch run, without rerunning alignment; deleted sessions or FASTA indexes are
also regenerated. Existing customized sessions are preserved on skipped runs.

### One shared reference, multiple FASTQs

**Automatic matching is the default:** FASTQs sharing the same detected sample
ID use the reference with that ID. For example, `1183_2-3.fastq.gz`,
`1183_4-6.fastq.gz`, `1183_12-17.fastq.gz`, and `1183_19-21.fastq.gz` all use
`1183 ref.dna` (or an `1183` FASTA). The suffix ranges label read files and are
ignored when choosing the reference. `11830` is a different ID and will not
match `1183`. Multiple matching references remain ambiguous.

Put the reference in the FASTQ folder or select its folder with `REFERENCE_DIR` /
`--reference-dir`. Leave `REFERENCE_FILE = None`; there is no need to select a
shared file. The batch reports the detected shared-reference groups and creates
one `1183 ref_all_reads_igv.xml` with four separately labeled BAM tracks, in
addition to the individual sessions. Multiple sample IDs in one folder are
grouped independently.

**Optional override for different IDs:**
Use `--reference-file` to align every FASTQ to a single reference instead of
matching references by sample ID:

```bash
python batch_fastq_reader.py "/path/to/fastq_folder" \
  --reference-file "/path/to/plasmid.dna" \
  --output-dir "/path/to/fastq_folder/results"
```

In the notebook, set `REFERENCE_FILE = Path("/path/to/plasmid.dna")`; FASTA files
also work. `REFERENCE_FILE` overrides `REFERENCE_DIR` and ID-based matching.
Each FASTQ still produces its own QC outputs and BAM. The shared reference uses
the same sequence identifiers across BAMs, including when converted from SnapGene.

The code creates **`plasmid_all_reads_igv.xml`**, containing every BAM aligned to
that reference as a separately labeled track (`1132`, `1133`, etc.), as well as
the individual sample sessions. Open the combined session in IGV to compare the
samples together. Combined sessions are also created when normal folder matching
maps several FASTQs to an identical generated reference, and by `--igv-only` for
compatible existing results. References with different sequence IDs/content are
kept separate so BAMs are not displayed against an incompatible genome.

Combined sessions are regenerated to include the current batch's successful
alignments on each run. Save customized overview sessions under another filename
to retain your layout. `combined_igv_session` in the batch/session report points
to the relevant combined file. If older SnapGene BAMs used differing sample IDs
as their reference sequence names, rebuild with `--reference-file` and
`--overwrite` to get compatible contig names before combining them.

### Validation

```bash
uv run --locked python -m pytest -ra
```

Tests cover compressed/plain FASTQ QC, leading-number matching, top-level-only
scanning, missing/ambiguous references, failures, output collisions, resume and
overwrite, and binary SnapGene extraction plus real alignment. The alignment
test is skipped if minimap2 or samtools is absent.

