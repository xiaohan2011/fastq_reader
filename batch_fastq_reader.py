#!/usr/bin/env python3
"""Batch FASTQ QC and optional ONT reference alignment (top-level folders only)."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from local_settings import find_tool

FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
REFERENCE_EXTENSIONS = (".fasta", ".fa", ".fna", ".fas", ".dna")
WORKFLOW_VERSION = 1
ID_PARSER_VERSION = "plasmidsaurus-v2"
REPORT_FIELDS = (
    "sample_id", "fastq", "reference", "action", "status", "reads",
    "summary_csv", "histogram_png", "bam", "bai", "alignment_log", "feature_bed", "igv_session", "combined_igv_session", "message",
)


def sample_id(path: Path) -> str:
    """Read a leading plasmid ID or ORDER_SAMPLE_PLASMID Plasmidsaurus name."""
    # Split the vendor fields explicitly. Hyphenated labels after the plasmid
    # ID (e.g. 1147-F2-2) never change that ID. Require a letter in the order
    # token so ordinary numeric filenames like 1183_2_3 retain their leading ID.
    fields = path.name.split("_", 2)
    if (len(fields) == 3
            and re.fullmatch(r"[A-Za-z0-9-]+", fields[0])
            and re.search(r"[A-Za-z]", fields[0])
            and re.fullmatch(r"(?:barcode)?\d+", fields[1], re.IGNORECASE)):
        plasmid = re.match(r"^(\d+)(?=$|[_.\s-])", fields[2])
        return plasmid.group(1) if plasmid else ""
    # A leading numeric token: 1183_2-3.fastq.gz or 1108 reference.dna.
    match = re.match(r"^(\d+)(?=$|[_.\s-])", path.name)
    return match.group(1) if match else ""


def fastq_stem(path: Path) -> str:
    for extension in FASTQ_EXTENSIONS:
        if path.name.lower().endswith(extension):
            return path.name[:-len(extension)]
    raise ValueError(f"Not a supported FASTQ filename: {path}")


def discover(folder: Path, extensions: tuple[str, ...]) -> list[Path]:
    return sorted(
        (p for p in folder.iterdir() if p.is_file() and p.name.lower().endswith(extensions)),
        key=lambda p: p.name,
    )


def read_fastq(path: Path) -> pd.DataFrame:
    """Read strict four-line FASTQ records, including compressed input."""
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    rows = []
    with opener(path, "rt", encoding="ascii") as handle:
        record = 0
        while True:
            header = handle.readline()
            if not header:
                break
            record += 1
            sequence, plus, quality = (handle.readline() for _ in range(3))
            if not sequence or not plus or not quality:
                raise ValueError(f"Incomplete FASTQ record {record} in {path.name}")
            sequence = sequence.rstrip("\r\n")
            quality = quality.rstrip("\r\n")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Invalid FASTQ header/separator at record {record}")
            if not sequence or len(sequence) != len(quality):
                raise ValueError(f"Sequence/quality length mismatch at record {record}")
            if any(ord(c) < 33 or ord(c) > 126 for c in quality):
                raise ValueError(f"Invalid quality character at record {record}")
            rows.append((sequence, sum(ord(c) - 33 for c in quality) / len(quality), len(sequence)))
    if not rows:
        raise ValueError(f"No FASTQ records found in {path.name}")
    return pd.DataFrame(rows, columns=["Sequence", "Average Quality", "Length"]).sort_values(
        "Length", ascending=False, kind="stable",
    )


def write_qc(df: pd.DataFrame, summary: Path, histogram: Path, bin_size: int, log_y: bool) -> None:
    df.to_csv(summary, index=False)
    max_length = int(df["Length"].max())
    # Always include an upper edge beyond the longest read.
    edges = range(0, (max_length // bin_size + 1) * bin_size + 1, bin_size)
    fig, ax = plt.subplots()
    try:
        ax.hist(df["Length"] / 1000, bins=[edge / 1000 for edge in edges])
        ax.set(xlabel="Read length (kb)", ylabel="Number of reads",
               title=f"Read-length distribution (bin = {bin_size / 1000:g} kb)")
        if log_y:
            ax.set_yscale("log")
        fig.tight_layout()
        fig.savefig(histogram, dpi=300)
    finally:
        plt.close(fig)


def prepare_reference(source: Path, destination: Path, identifier: str) -> None:
    """Validate FASTA or extract the DNA sequence from a binary SnapGene file."""
    from Bio import SeqIO

    if source.suffix.lower() == ".dna":
        with source.open("rb") as handle:
            record = SeqIO.read(handle, "snapgene")
        # Use the reference's name, not the read sample ID: BAMs aligned to one
        # shared SnapGene reference must have identical contig names in IGV.
        record.id = re.sub(r"\s+", "_", source.stem)
        record.name = record.id
        record.description = "sequence extracted from SnapGene"
        records = [record]
    else:
        with source.open("r") as handle:
            records = list(SeqIO.parse(handle, "fasta"))
    if not records or any(not len(record.seq) for record in records):
        raise ValueError(f"Reference contains no usable sequence: {source.name}")
    if len({record.id for record in records}) != len(records):
        raise ValueError(f"Reference has duplicate sequence IDs: {source.name}")
    SeqIO.write(records, destination, "fasta")


def align(reference: Path, fastq: Path, bam: Path, log: Path, threads: int, preset: str = "map-ont") -> None:
    minimap2, samtools = (find_tool(name) for name in ("minimap2", "samtools"))
    if not minimap2 or not samtools:
        missing = "minimap2" if not minimap2 else "samtools"
        raise RuntimeError(f"{missing} is missing from PATH or local tool_dirs; install it to enable alignment")
    with log.open("w") as errors:
        # Write stderr directly to disk to avoid a blocked stderr pipe on large jobs.
        mapper = subprocess.Popen(
            [minimap2, "-t", str(threads), "-ax", preset, str(reference), str(fastq)],
            stdout=subprocess.PIPE, stderr=errors,
        )
        try:
            sorter = subprocess.Popen(
                [samtools, "sort", "-@", str(max(1, threads - 1)), "-o", str(bam)],
                stdin=mapper.stdout, stderr=errors,
            )
            mapper.stdout.close()
            sort_code = sorter.wait()
            map_code = mapper.wait()
        finally:
            if mapper.stdout:
                mapper.stdout.close()
            if mapper.poll() is None:
                mapper.terminate()
                mapper.wait()
        if map_code or sort_code:
            raise RuntimeError(f"Alignment failed (minimap2={map_code}, samtools={sort_code}); see {log.name}")
        subprocess.run([samtools, "index", str(bam)], stderr=errors, check=True)
        subprocess.run([samtools, "quickcheck", str(bam)], stderr=errors, check=True)


def fingerprint(path: Path) -> dict:
    stat = path.stat()
    return {"path": str(path.resolve()), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def igv_resource_path(path: Path, session_dir: Path) -> str:
    try:
        return Path(os.path.relpath(path, session_dir)).as_posix()
    except ValueError:
        # Windows cannot make a relative path across drive letters or shares.
        return path.as_posix() if path.is_absolute() else path.absolute().as_posix()


def snapgene_feature_track(reference: Path, source: Path | None) -> Path | None:
    """Write annotations in the exact coordinate system of the alignment FASTA."""
    bed = reference.with_suffix(".features.bed")
    if source is None or source.suffix.lower() != ".dna" or not source.is_file():
        return bed if bed.is_file() and bed.stat().st_size else None

    from Bio import SeqIO

    with source.open("rb") as handle:
        record = SeqIO.read(handle, "snapgene")
    with reference.open() as handle:
        contig = SeqIO.read(handle, "fasta")
    if record.seq != contig.seq:
        raise ValueError(f"SnapGene sequence no longer matches the alignment reference: {source}")

    rows = []
    for feature in record.features:
        if feature.location is None:
            continue
        label = feature.qualifiers.get("label") or [feature.type]
        label = label if isinstance(label, str) else label[0]
        name = " ".join(str(label).split()) or feature.type
        for part in feature.location.parts:
            start, end = int(part.start), int(part.end)
            if not 0 <= start < end <= len(contig):
                raise ValueError(f"Feature {name!r} is outside the reference: {source}")
            strand = {1: "+", -1: "-"}.get(part.strand, ".")
            rows.append((start, end, name, strand))
    if not rows:
        bed.unlink(missing_ok=True)
        return None

    content = "".join(f"{contig.id}\t{start}\t{end}\t{name}\t0\t{strand}\n"
                      for start, end, name, strand in sorted(rows))
    if not bed.is_file() or bed.read_text(encoding="utf-8") != content:
        with tempfile.NamedTemporaryFile(dir=bed.parent, delete=False) as handle:
            temporary = Path(handle.name)
            try:
                handle.write(content.encode("utf-8"))
                handle.close()
                temporary.replace(bed)
            finally:
                temporary.unlink(missing_ok=True)
    return bed


def write_igv_session(reference: Path, bam: Path | list[Path], session: Path, *,
                      overwrite: bool = False, feature_source: Path | None = None) -> Path:
    """Create an IGV desktop XML session with paths relative to the session file."""
    bams = [bam] if isinstance(bam, Path) else bam
    if not bams:
        raise ValueError("An IGV session needs at least one BAM")
    for path in [reference, *(p for b in bams for p in (b, Path(str(b) + ".bai")))]:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Missing or empty IGV input: {path}")
    fasta_index = Path(str(reference) + ".fai")
    if not fasta_index.is_file() or fasta_index.stat().st_size == 0:
        samtools = find_tool("samtools")
        if not samtools:
            raise RuntimeError("samtools is required to index the IGV reference FASTA")
        subprocess.run([samtools, "faidx", str(reference)], check=True)
    track = reference.with_suffix(".features.bed")
    bed = snapgene_feature_track(reference, feature_source)
    bed_path = igv_resource_path(track, session.parent)

    def is_feature_path(value):
        if not value:
            return False
        resource = Path(value)
        if not resource.is_absolute():
            resource = session.parent / resource
        return os.path.normcase(str(resource.resolve())) == os.path.normcase(str(track.resolve()))

    if session.is_file() and session.stat().st_size > 0 and not overwrite:
        root = ET.parse(session).getroot()
        resources = root.find("Resources")
        if resources is None:
            resources = ET.SubElement(root, "Resources")
        existing = [item for item in resources if is_feature_path(item.get("path"))]
        if (bool(existing) == bool(bed)) and len(existing) <= 1:
            return session
        for item in existing:
            resources.remove(item)
        if not bed:
            # Remove only tracks backed by this deleted annotation resource;
            # leave the user's other panels and view settings intact.
            for panel in root.findall(".//Panel"):
                for item in list(panel):
                    if item.tag == "Track" and is_feature_path(item.get("id")):
                        panel.remove(item)
    else:
        with fasta_index.open() as handle:
            first_contig = handle.readline().rstrip("\n").split("\t")
        if len(first_contig) < 2 or int(first_contig[1]) < 1:
            raise ValueError(f"Invalid FASTA index: {fasta_index}")
        root = ET.Element("Session", {
            "genome": igv_resource_path(reference, session.parent),
            "locus": f"{first_contig[0]}:1-{first_contig[1]}",
            "version": "8",
        })
        resources = ET.SubElement(root, "Resources")
        for alignment in bams:
            ET.SubElement(resources, "Resource", {
                "path": igv_resource_path(alignment, session.parent),
                "name": alignment.name.removesuffix("_sorted.bam"),
            })
    if bed:
        ET.SubElement(resources, "Resource", {"path": bed_path, "name": "SnapGene features"})
    ET.indent(root, space="  ")
    temporary = session.with_name(session.name + ".tmp")
    ET.ElementTree(root).write(temporary, encoding="utf-8", xml_declaration=True)
    temporary.replace(session)
    return session


def combined_igv_sessions(output: Path, rows: list[dict], *, overwrite: bool = False) -> dict[str, str]:
    """Group compatible references and write one session with separate BAM tracks."""
    groups = defaultdict(list)
    for row in rows:
        if not row.get("bam") or not row.get("igv_session"):
            continue
        bam = Path(row["bam"])
        reference = output / (bam.name.removesuffix("_sorted.bam") + "_reference.fasta")
        with reference.open("rb") as handle:
            digest = hashlib.sha256()
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        bed = reference.with_suffix(".features.bed")
        if bed.is_file():
            digest.update(b"\0")
            digest.update(bed.read_bytes())
        groups[digest.hexdigest()].append((row, reference, bam))
    sessions = {}
    labels = Counter()
    for digest, group in groups.items():
        if len(group) < 2:
            continue
        # Prefer the original reference filename recorded by the batch.
        label = Path(group[0][0].get("reference") or group[0][1]).stem
        label = label.removesuffix("_reference")
        labels[label] += 1
        if labels[label] > 1:
            label += "_" + digest[:8]
        session = output / f"{label}_all_reads_igv.xml"
        try:
            # Rebuild the overview as inputs are added/removed; individual
            # sessions retain user customization unless overwrite is requested.
            write_igv_session(group[0][1], [entry[2] for entry in group], session, overwrite=True)
            for row, _, bam in group:
                sessions[str(bam)] = str(session)
            print(f"Combined IGV session: {session.name} ({len(group)} BAM tracks)")
        except Exception as error:
            # A session export error should be visible without discarding valid alignments.
            for row, _, _ in group:
                row["status"] = "failed"
                row["message"] = f"Combined IGV session failed: {error}"
    return sessions


def create_igv_sessions(output_dir: str | Path, *, overwrite: bool = False) -> pd.DataFrame:
    """Make sessions from existing batch outputs, without rerunning QC/alignment."""
    output = Path(output_dir).expanduser().resolve()
    if not output.is_dir():
        raise ValueError(f"Results folder does not exist: {output}")
    bams = sorted(output.glob("*_sorted.bam"))
    if not bams:
        raise ValueError(f"No batch *_sorted.bam files found in {output}")
    results = []
    for bam in bams:
        prefix = bam.name[:-len("_sorted.bam")]
        reference = output / f"{prefix}_reference.fasta"
        session = output / f"{prefix}_igv.xml"
        row = {"sample_id": sample_id(bam), "bam": str(bam), "reference": "", "feature_bed": "", "igv_session": "", "status": "failed", "message": ""}
        marker = output / f".{prefix}_complete.json"
        if marker.is_file():
            try:
                row["reference"] = json.loads(marker.read_text())["result"].get("reference", "")
            except (ValueError, KeyError, TypeError):
                pass
        try:
            write_igv_session(reference, bam, session, overwrite=overwrite,
                              feature_source=Path(row["reference"]) if row["reference"] else None)
            bed = reference.with_suffix(".features.bed")
            if bed.is_file() and bed.stat().st_size:
                row["feature_bed"] = str(bed)
            row.update(status="ready", igv_session=str(session))
        except Exception as error:
            row["message"] = f"{type(error).__name__}: {error}"
        results.append(row)
        print(f"[{row['status']}] {session.name}" + (f": {row['message']}" if row['message'] else ""))
    combined = combined_igv_sessions(output, results, overwrite=overwrite)
    for row in results:
        row["combined_igv_session"] = combined.get(row["bam"], "")
    report = pd.DataFrame(results)
    temporary = output / ".igv_session_report.csv.tmp"
    report.to_csv(temporary, index=False)
    temporary.replace(output / "igv_session_report.csv")
    return report


def atomic_json(path: Path, value: dict) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def process_sample(
    fastq: Path, candidates: list[Path], output: Path, prefix: str, *,
    bin_size: int, log_y: bool, threads: int, overwrite: bool, qc_only: bool,
) -> dict:
    identifier = sample_id(fastq)
    reference = candidates[0] if len(candidates) == 1 else None
    row = dict.fromkeys(REPORT_FIELDS, "")
    row.update(sample_id=identifier, fastq=str(fastq), reference=str(reference) if reference else "",
               action="processed", status="failed")
    names = {
        "summary_csv": f"{prefix}_summary.csv",
        "histogram_png": f"{prefix}_length_hist.png",
        "reference_fasta": f"{prefix}_reference.fasta",
        "bam": f"{prefix}_sorted.bam",
        "bai": f"{prefix}_sorted.bam.bai",
        "alignment_log": f"{prefix}_alignment.log",
        "fasta_index": f"{prefix}_reference.fasta.fai",
        "feature_bed": f"{prefix}_reference.features.bed",
        "igv_session": f"{prefix}_igv.xml",
    }
    marker = output / f".{prefix}_complete.json"
    signature = {
        "version": WORKFLOW_VERSION, "fastq": fingerprint(fastq),
        "references": [fingerprint(p) for p in candidates],
        "bin_size": bin_size, "log_y": log_y, "threads": threads, "qc_only": qc_only,
    }
    if not overwrite:
        if marker.is_file():
            try:
                saved = json.loads(marker.read_text())
                valid = all((output / name).is_file() and (output / name).stat().st_size > 0
                            for name in saved["artifacts"]
                            if name not in (names["igv_session"], names["fasta_index"], names["feature_bed"]))
                if saved["signature"] == signature and valid and saved["result"].get("sample_id") == identifier:
                    # Upgrade completed older runs without redoing their alignments.
                    if saved["result"]["status"] == "aligned":
                        write_igv_session(output / names["reference_fasta"], output / names["bam"],
                                          output / names["igv_session"], feature_source=reference)
                        saved["result"]["igv_session"] = str(output / names["igv_session"])
                        for key in ("igv_session", "fasta_index"):
                            if names[key] not in saved["artifacts"]:
                                saved["artifacts"].append(names[key])
                        bed = output / names["feature_bed"]
                        saved["result"]["feature_bed"] = str(bed) if bed.is_file() and bed.stat().st_size else ""
                        if saved["result"]["feature_bed"]:
                            if names["feature_bed"] not in saved["artifacts"]:
                                saved["artifacts"].append(names["feature_bed"])
                        elif names["feature_bed"] in saved["artifacts"]:
                            saved["artifacts"].remove(names["feature_bed"])
                        atomic_json(marker, saved)
                    return dict(saved["result"], action="skipped", igv_session=saved["result"].get("igv_session", ""))
            except (json.JSONDecodeError, KeyError, TypeError):
                pass
        if marker.exists() or any((output / name).exists() for name in names.values()):
            row["message"] = "Existing outputs are incomplete or inputs/settings changed; use --overwrite to rebuild"
            return row
    # Keep each sample's work isolated until an artifact is complete.
    with tempfile.TemporaryDirectory(prefix=".fastq-work-", dir=output) as temporary:
        work = Path(temporary)
        artifacts = []

        def publish(key: str) -> None:
            name = names[key]
            (work / name).replace(output / name)
            artifacts.append(name)
            if key in row:
                row[key] = str(output / name)

        if overwrite:
            marker.unlink(missing_ok=True)
            # Remove only this sample's known generated files, never a directory tree.
            for name in names.values():
                (output / name).unlink(missing_ok=True)
        try:
            df = read_fastq(fastq)
            row["reads"] = len(df)
            write_qc(df, work / names["summary_csv"], work / names["histogram_png"], bin_size, log_y)
            publish("summary_csv")
            publish("histogram_png")
            if qc_only:
                row.update(status="qc_only", message="Alignment disabled")
            elif not identifier and reference is None:
                row.update(status="qc_only_no_sample_id", message="Filename has no recognized sample ID; no reference matched")
            elif len(candidates) > 1:
                row.update(status="ambiguous_reference", message="QC complete; alignment skipped. Matches: " +
                           "; ".join(p.name for p in candidates))
            elif reference is None:
                row.update(status="qc_only_missing_reference", message="No matching reference; QC complete")
            else:
                prepare_reference(reference, work / names["reference_fasta"], identifier)
                align(work / names["reference_fasta"], fastq, work / names["bam"],
                      work / names["alignment_log"], threads)
                for key in ("reference_fasta", "bam", "bai", "alignment_log"):
                    publish(key)
                write_igv_session(output / names["reference_fasta"], output / names["bam"],
                                  output / names["igv_session"], feature_source=reference)
                row["igv_session"] = str(output / names["igv_session"])
                artifacts.extend([names["igv_session"], names["fasta_index"]])
                bed = output / names["feature_bed"]
                if bed.is_file() and bed.stat().st_size:
                    row["feature_bed"] = str(bed)
                    artifacts.append(names["feature_bed"])
                row.update(status="aligned", message="QC, alignment and IGV session complete")
        except Exception as error:
            row.update(status="failed", message=f"{type(error).__name__}: {error}")
            # Preserve diagnostics and successful QC even when alignment fails.
            if (work / names["alignment_log"]).exists():
                publish("alignment_log")
            return row
        atomic_json(marker, {"signature": signature, "artifacts": artifacts, "result": row})
    return row


def run_batch(
    fastq_dir: str | Path | None, output_dir: str | Path, reference_dir: str | Path | None = None,
    *, overwrite: bool = False, qc_only: bool = False, bin_size: int = 2000,
    log_y: bool = False, threads: int = 4, reference_file: str | Path | None = None,
    fastq_file: str | Path | None = None,
) -> pd.DataFrame:
    """Process a folder or one selected FASTQ; explicit reference_file overrides ID matching."""
    selected_fastq = Path(fastq_file).expanduser().resolve() if fastq_file is not None else None
    if selected_fastq is not None:
        if not selected_fastq.is_file() or not selected_fastq.name.lower().endswith(FASTQ_EXTENSIONS):
            raise ValueError(f"Selected FASTQ must be an existing .fastq/.fq file (optionally .gz): {selected_fastq}")
        fastq_dir = selected_fastq.parent
    elif fastq_dir is not None:
        fastq_dir = Path(fastq_dir).expanduser().resolve()
    else:
        raise ValueError("Provide a FASTQ folder or select fastq_file")
    output = Path(output_dir).expanduser().resolve()
    reference_dir = Path(reference_dir).expanduser().resolve() if reference_dir else fastq_dir
    shared_reference = Path(reference_file).expanduser().resolve() if reference_file else None
    if not fastq_dir.is_dir():
        raise ValueError(f"FASTQ folder does not exist: {fastq_dir}")
    if not qc_only and shared_reference is None and not reference_dir.is_dir():
        raise ValueError(f"Reference folder does not exist: {reference_dir}")
    if not qc_only and shared_reference is not None:
        if not shared_reference.is_file() or shared_reference.suffix.lower() not in REFERENCE_EXTENSIONS:
            raise ValueError(f"Shared reference must be a supported FASTA or SnapGene file: {shared_reference}")
        if output == shared_reference.parent:
            raise ValueError("Use a separate output folder, not the shared reference folder")
    if output == fastq_dir or (not qc_only and output == reference_dir):
        raise ValueError("Use a separate output folder, not an input/reference folder")
    if bin_size < 1 or threads < 1:
        raise ValueError("bin_size and threads must be positive integers")
    folder_fastqs = discover(fastq_dir, FASTQ_EXTENSIONS)
    fastqs = [selected_fastq] if selected_fastq is not None else folder_fastqs
    if not fastqs:
        raise ValueError(f"No supported FASTQ files in {fastq_dir} (subfolders are not scanned)")
    references = defaultdict(list)
    if not qc_only and shared_reference is None:
        for path in discover(reference_dir, REFERENCE_EXTENSIONS):
            if sample_id(path):
                references[sample_id(path)].append(path)
    fastqs_by_id = defaultdict(list)
    for path in fastqs:
        fastqs_by_id[sample_id(path)].append(path)
    # Resolve one reference choice per sample ID, shared by every read file
    # bearing that ID. Suffix ranges are read-file labels, not reference IDs.
    candidates_by_id = {}
    for identifier, read_files in fastqs_by_id.items():
        if qc_only:
            candidates = []
        elif shared_reference is not None:
            candidates = [shared_reference]
        else:
            candidates = references[identifier]
        candidates_by_id[identifier] = candidates
        if len(read_files) > 1 and len(candidates) == 1:
            print(f"[shared reference] ID {identifier or '(no numeric ID)'}: "
                  f"{len(read_files)} FASTQs → {candidates[0].name}")
    # Keep prefixes consistent between single-file and whole-folder runs.
    stems = Counter(fastq_stem(path) for path in folder_fastqs)
    # Distinguish same-stem inputs such as 1132.fastq and 1132.fastq.gz.
    prefixes = [fastq_stem(path) if stems[fastq_stem(path)] == 1 else path.name for path in fastqs]
    if len(set(prefixes)) != len(prefixes):
        raise ValueError("FASTQ filenames cause output name collisions; rename the conflicting inputs")
    output.mkdir(parents=True, exist_ok=True)
    print(f"Sample ID parser: {ID_PARSER_VERSION}")
    results = []
    for path, prefix in zip(fastqs, prefixes):
        try:
            result = process_sample(
                path, candidates_by_id[sample_id(path)], output, prefix, bin_size=bin_size,
                log_y=log_y, threads=threads, overwrite=overwrite, qc_only=qc_only,
            )
        except Exception as error:
            result = dict.fromkeys(REPORT_FIELDS, "")
            result.update(sample_id=sample_id(path), fastq=str(path), action="processed", status="failed",
                          message=f"{type(error).__name__}: {error}")
        if result["status"] == "qc_only_missing_reference":
            result["message"] = (f"No matching reference for ID {sample_id(path)} in {reference_dir}; "
                                 "QC complete. Check REFERENCE_DIR and the reference filename.")
        results.append(result)
        print(f"[{result['action']}] {path.name} (ID {sample_id(path) or 'unrecognized'}): "
              f"{result['status']} — {result['message']}")
    combined = combined_igv_sessions(output, [row for row in results if row["status"] == "aligned"], overwrite=overwrite)
    for row in results:
        row["combined_igv_session"] = combined.get(row["bam"], "")
    report = pd.DataFrame(results, columns=REPORT_FIELDS)
    temporary_report = output / ".batch_report.csv.tmp"
    report.to_csv(temporary_report, index=False, quoting=csv.QUOTE_MINIMAL)
    temporary_report.replace(output / "batch_report.csv")
    print(f"Batch report: {output / 'batch_report.csv'}")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq_dir", type=Path, nargs="?", help="FASTQ folder (optional with --fastq-file or --igv-only)")
    parser.add_argument("--fastq-file", type=Path, help="Process only this FASTQ; pair with --reference-file to bypass ID matching")
    parser.add_argument("--reference-dir", type=Path, help="FASTA/SnapGene folder (default: FASTQ folder)")
    parser.add_argument("--reference-file", type=Path, help="One shared FASTA/SnapGene reference for every FASTQ; overrides folder matching")
    parser.add_argument("--output-dir", type=Path, required=True, help="Separate folder for all generated files")
    parser.add_argument("--overwrite", action="store_true", help="Rebuild this batch's outputs")
    parser.add_argument("--qc-only", action="store_true", help="Skip reference search and alignment")
    parser.add_argument("--igv-only", action="store_true", help="Create IGV sessions from existing output BAMs; no QC/alignment")
    parser.add_argument("--bin-size", type=int, default=2000, help="Histogram bin size in bp (default: 2000)")
    parser.add_argument("--log-y", action="store_true", help="Use a logarithmic histogram y axis")
    parser.add_argument("--threads", type=int, default=min(4, os.cpu_count() or 1), help="Alignment threads per sample")
    args = parser.parse_args(argv)
    if args.igv_only and args.qc_only:
        parser.error("--igv-only and --qc-only cannot be combined")
    if args.igv_only and args.fastq_file:
        parser.error("--igv-only and --fastq-file cannot be combined")
    if not args.igv_only and args.fastq_dir is None and args.fastq_file is None:
        parser.error("provide a FASTQ folder or --fastq-file")
    try:
        if args.igv_only:
            report = create_igv_sessions(args.output_dir, overwrite=args.overwrite)
            return int(report["status"].eq("failed").any())
        report = run_batch(args.fastq_dir, args.output_dir, args.reference_dir,
                           overwrite=args.overwrite, qc_only=args.qc_only, bin_size=args.bin_size,
                           log_y=args.log_y, threads=args.threads, reference_file=args.reference_file,
                           fastq_file=args.fastq_file)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    return int(report["status"].isin(["failed", "ambiguous_reference"]).any())


if __name__ == "__main__":
    raise SystemExit(main())
