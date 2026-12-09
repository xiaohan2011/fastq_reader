"""Functional checks using deterministic FASTQ, FASTA and SnapGene fixtures."""

import gzip
import json
import os
from pathlib import Path, PureWindowsPath
import ntpath
import random
import shutil
import struct
import subprocess
import tempfile
import unittest
import xml.etree.ElementTree as ET
from unittest.mock import patch

import pandas as pd
from PIL import Image

from batch_fastq_reader import (create_igv_sessions, igv_resource_path, main, prepare_reference, run_batch,
                               sample_id, snapgene_feature_track, write_igv_session)


class BatchTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        self.reads = self.root / "reads"
        self.refs = self.root / "references"
        self.output = self.root / "output"
        self.reads.mkdir()
        self.refs.mkdir()
        rng = random.Random(42)
        self.sequence = "".join(rng.choices("ACGT", k=15000))

    def fastq(self, name, lengths=(1000, 12000, 5000)):
        path = self.reads / name
        text = "".join(f"@read{i}\n{self.sequence[:length]}\n+\n{'I' * length}\n"
                       for i, length in enumerate(lengths))
        if name.lower().endswith(".gz"):
            with gzip.open(path, "wt") as handle:
                handle.write(text)
        else:
            path.write_text(text)
        return path

    def fasta(self, name):
        path = self.refs / name
        path.write_text(">plasmid\n" + self.sequence + "\n")
        return path

    def snapgene(self, name, features=b''):
        def packet(kind, data):
            return struct.pack(">BI", kind, len(data)) + data
        path = self.refs / name
        path.write_bytes(packet(9, struct.pack(">8sHHH", b"SnapGene", 1, 1, 1)) +
                         packet(0, b"\x01" + self.sequence.encode("ascii")) +
                         (packet(10, features) if features else b""))
        return path

    def run_batch(self, **kwargs):
        return run_batch(self.reads, self.output, self.refs, threads=2, **kwargs)

    def test_snapgene_features_in_individual_combined_and_regenerated_sessions(self):
        reference = self.snapgene("shared plasmid.dna", b"""
            <Features>
              <Feature name="Marker" directionality="2"><Segment range="4-10"/></Feature>
              <Feature name="Split" directionality="1">
                <Segment range="1-2"/><Segment range="14999-15000"/>
              </Feature>
            </Features>
        """)
        self.fastq("1132.fastq")
        self.fastq("1133.fastq")

        def align_stub(reference_fasta, fastq, bam, log, threads):
            bam.write_bytes(b"bam")
            Path(str(bam) + ".bai").write_bytes(b"index")
            log.write_text("alignment log")

        def index_stub(command, **kwargs):
            self.assertEqual(command[:2], ["samtools", "faidx"])
            Path(command[2] + ".fai").write_text("shared_plasmid\t15000\t0\t60\t61\n")

        with patch("batch_fastq_reader.align", side_effect=align_stub), \
             patch("batch_fastq_reader.shutil.which", return_value="samtools"), \
             patch("batch_fastq_reader.subprocess.run", side_effect=index_stub):
            result = self.run_batch(reference_file=reference)
        self.assertEqual(result["status"].tolist(), ["aligned", "aligned"])
        bed = self.output / "1132_reference.features.bed"
        expected = (
            "shared_plasmid\t0\t2\tSplit\t0\t+\n"
            "shared_plasmid\t3\t10\tMarker\t0\t-\n"
            "shared_plasmid\t14998\t15000\tSplit\t0\t+\n"
        )
        self.assertEqual(bed.read_text(), expected)
        session = self.output / "1132_igv.xml"
        combined = self.output / "shared plasmid_all_reads_igv.xml"
        for path in (session, combined):
            resources = ET.parse(path).findall("./Resources/Resource")
            self.assertEqual([item.get("path") for item in resources if item.get("path").endswith(".bed")],
                             [bed.name])

        # Upgrade an old session in place and keep its customized locus.
        old = ET.parse(session)
        resources = old.find("./Resources")
        resources.remove(resources[-1])
        old.getroot().set("locus", "shared_plasmid:4-10")
        old.write(session, encoding="utf-8")
        bed.unlink()
        self.assertTrue(create_igv_sessions(self.output)["status"].eq("ready").all())
        self.assertEqual(bed.read_text(), expected)
        self.assertEqual(ET.parse(session).getroot().get("locus"), "shared_plasmid:4-10")
        self.assertEqual(ET.parse(session).find("./Resources/Resource[@name='SnapGene features']").get("path"),
                         bed.name)

    def test_feature_bed_wraparound_and_sequence_identity(self):
        reference = self.snapgene("1183 annotated.dna", b"""
            <Features>
              <Feature name="Across origin" directionality="1"><Segment range="14999-2"/></Feature>
              <Feature name="Reverse &amp; marker" directionality="2"><Segment range="20-30"/></Feature>
            </Features>
        """)
        fasta = self.root / "alignment.fasta"
        prepare_reference(reference, fasta, "1183")
        bed = snapgene_feature_track(fasta, reference)
        rows = [line.split("\t") for line in bed.read_text().splitlines()]
        self.assertTrue(all(len(row) == 6 for row in rows))
        self.assertEqual([(r[1], r[2], r[3], r[5]) for r in rows],
                         [("0", "2", "Across origin", "+"),
                          ("19", "30", "Reverse & marker", "-"),
                          ("14998", "15000", "Across origin", "+")])
        before = bed.stat().st_mtime_ns
        snapgene_feature_track(fasta, reference)
        self.assertEqual(bed.stat().st_mtime_ns, before)
        self.assertEqual(snapgene_feature_track(fasta, self.root / "missing.dna"), bed)
        fasta.write_text(">different_contig\nACGT\n")
        with self.assertRaisesRegex(ValueError, "no longer matches"):
            snapgene_feature_track(fasta, reference)
        self.assertEqual(bed.stat().st_mtime_ns, before)

    def test_existing_session_keeps_layout_and_removes_stale_annotation_track(self):
        reference = self.snapgene("1183 reference.dna", b"""
            <Features><Feature name="Label" directionality="1"><Segment range="1-10"/></Feature></Features>
        """)
        fasta = self.root / "alignment.fasta"
        prepare_reference(reference, fasta, "1183")
        Path(str(fasta) + ".fai").write_text("1183_reference\t15000\t0\t60\t61\n")
        bam = self.root / "reads.bam"
        bam.write_bytes(b"bam")
        Path(str(bam) + ".bai").write_bytes(b"index")
        session = self.root / "view.xml"
        write_igv_session(fasta, bam, session, feature_source=reference)
        bed = fasta.with_suffix(".features.bed")
        tree = ET.parse(session)
        tree.getroot().set("locus", "1183_reference:10-40")
        feature = tree.find("Resources/Resource[@name='SnapGene features']")
        feature.set("path", str(bed.resolve()))
        panel = ET.SubElement(tree.getroot(), "Panel", {"name": "Custom panel"})
        ET.SubElement(panel, "Track", {"id": str(bed.resolve()), "name": "My annotation style"})
        tree.write(session)
        before = session.read_bytes()
        write_igv_session(fasta, bam, session, feature_source=reference)
        self.assertEqual(session.read_bytes(), before)
        # Same sequence, now no annotations: no dangling resource/panel remains.
        self.snapgene(reference.name)
        write_igv_session(fasta, bam, session, feature_source=reference)
        self.assertFalse(bed.exists())
        tree = ET.parse(session)
        self.assertIsNone(tree.find("Resources/Resource[@name='SnapGene features']"))
        self.assertEqual(tree.getroot().get("locus"), "1183_reference:10-40")
        self.assertEqual(tree.find("Panel").get("name"), "Custom panel")
        self.assertEqual(tree.findall("Panel/Track"), [])

    def test_feature_session_uses_configured_tool_and_cross_drive_paths(self):
        source = self.snapgene("1183 reference.dna", b"""
            <Features><Feature name="Marker" directionality="1"><Segment range="1-20"/></Feature></Features>
        """)
        fasta = self.root / "alignment.fasta"
        prepare_reference(source, fasta, "1183")
        bam = self.root / "reads.bam"
        bam.write_bytes(b"bam")
        Path(str(bam) + ".bai").write_bytes(b"index")
        configured_tool = str(self.root / "local tools" / "samtools.exe")

        def index_stub(command, **kwargs):
            self.assertEqual(command[:2], [configured_tool, "faidx"])
            Path(command[2] + ".fai").write_text("1183_reference\t15000\t0\t60\t61\n")

        session = self.root / "session.xml"
        with patch("batch_fastq_reader.find_tool", return_value=configured_tool), \
             patch("batch_fastq_reader.subprocess.run", side_effect=index_stub), \
             patch("batch_fastq_reader.os.path.relpath", side_effect=ValueError("different Windows drives")):
            write_igv_session(fasta, bam, session, feature_source=source)
        root = ET.parse(session).getroot()
        self.assertEqual(root.get("genome"), fasta.as_posix())
        resources = root.findall("Resources/Resource")
        self.assertEqual(resources[0].get("path"), bam.as_posix())
        self.assertEqual(resources[1].get("path"), fasta.with_suffix(".features.bed").as_posix())

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_real_alignment_bed_session_and_cache_regeneration(self):
        self.fastq("1183_2-3.fastq.gz")
        self.fastq("1183_4-6.fastq")
        self.snapgene("1183 annotated.dna", b"""
            <Features><Feature name="Marker" directionality="1"><Segment range="1-100"/></Feature></Features>
        """)
        result = self.run_batch()
        self.assertTrue(result["status"].eq("aligned").all())
        bed = self.output / "1183_2-3_reference.features.bed"
        self.assertEqual(Path(result.iloc[0]["feature_bed"]), bed)
        marker = self.output / ".1183_2-3_complete.json"
        self.assertIn(bed.name, json.loads(marker.read_text())["artifacts"])
        bam = self.output / "1183_2-3_sorted.bam"
        before = bam.stat().st_mtime_ns
        bed.unlink()
        result = self.run_batch()
        self.assertTrue(result["action"].eq("skipped").all())
        self.assertTrue(bed.is_file())
        self.assertEqual(bam.stat().st_mtime_ns, before)
        combined = self.output / "1183 annotated_all_reads_igv.xml"
        resource = ET.parse(combined).find("Resources/Resource[@name='SnapGene features']")
        self.assertEqual(resource.get("path"), bed.name)
        fasta = self.output / "1183_2-3_reference.fasta"
        fasta.write_text(">different_reference\nACGT\n")
        failed = self.run_batch()
        row = failed[failed["fastq"].str.endswith("1183_2-3.fastq.gz")].iloc[0]
        self.assertEqual(row["status"], "failed")
        self.assertIn("SnapGene sequence no longer matches", row["message"])
        self.run_batch(qc_only=True, overwrite=True)
        self.assertFalse(bed.exists())

    def test_igv_paths_across_windows_drives(self):
        reference = PureWindowsPath("D:/Dropbox/data/reference.fa")
        session_dir = PureWindowsPath("C:/local/results")
        with patch("batch_fastq_reader.os.path.relpath", wraps=ntpath.relpath):
            self.assertEqual(igv_resource_path(reference, session_dir), reference.as_posix())

    def test_missing_reference_gzip_qc_and_skip(self):
        self.fastq("1132.fastq.gz")
        first = self.run_batch()
        self.assertEqual(first.iloc[0]["status"], "qc_only_missing_reference")
        df = pd.read_csv(self.output / "1132_summary.csv")
        self.assertEqual(df["Length"].tolist(), [12000, 5000, 1000])
        self.assertEqual(df["Average Quality"].tolist(), [40, 40, 40])
        with Image.open(self.output / "1132_length_hist.png") as image:
            image.verify()
        before = (self.output / "1132_summary.csv").stat().st_mtime_ns
        second = self.run_batch()
        self.assertEqual(second.iloc[0]["action"], "skipped")
        self.assertEqual((self.output / "1132_summary.csv").stat().st_mtime_ns, before)
        self.assertTrue((self.output / "batch_report.csv").is_file())
        self.assertFalse(any(path.is_dir() for path in self.output.iterdir()))

    def test_matching_is_exact_and_search_is_top_level(self):
        self.fastq("1132.fastq")
        self.fasta("11320 other.fa")
        nested = self.refs / "nested"
        nested.mkdir()
        (nested / "1132.fa").write_text(">hidden\nACGT\n")
        nested_reads = self.reads / "nested"
        nested_reads.mkdir()
        (nested_reads / "999.fastq").write_text("bad")
        result = self.run_batch()
        self.assertEqual(len(result), 1)
        self.assertEqual(result.iloc[0]["status"], "qc_only_missing_reference")
        self.assertEqual(sample_id(Path("1132 LPPC EE R-S.dna")), "1132")

    def test_ambiguous_references_get_qc_and_error_exit(self):
        self.fastq("1132.fastq")
        self.fasta("1132 A.fa")
        self.snapgene("1132 B.dna")
        result = self.run_batch()
        self.assertEqual(result.iloc[0]["status"], "ambiguous_reference")
        self.assertTrue((self.output / "1132_summary.csv").is_file())
        self.assertFalse((self.output / "1132_sorted.bam").exists())
        self.assertEqual(main([str(self.reads), "--reference-dir", str(self.refs),
                               "--output-dir", str(self.output), "--threads", "2"]), 1)

    def test_malformed_sample_does_not_stop_batch(self):
        (self.reads / "1132.fastq").write_text("@broken\nACGT\n+\nI\n")
        self.fastq("1133.FQ.GZ")
        result = self.run_batch()
        self.assertEqual(result["status"].tolist(), ["failed", "qc_only_missing_reference"])
        self.assertIn("length mismatch", result.iloc[0]["message"])
        self.assertTrue((self.output / "1133_summary.csv").is_file())

    def test_empty_fastq_and_incomplete_record_are_failures(self):
        (self.reads / "1.fastq").write_text("")
        (self.reads / "2.fastq").write_text("@r\nACGT\n+\n")
        result = self.run_batch()
        self.assertEqual(result["status"].tolist(), ["failed", "failed"])
        self.assertIn("No FASTQ records", result.iloc[0]["message"])
        self.assertIn("Incomplete", result.iloc[1]["message"])

    def test_changed_input_and_missing_artifact_require_overwrite(self):
        path = self.fastq("1132.fastq")
        self.run_batch()
        path.write_text(path.read_text() + "@new\nACGT\n+\nIIII\n")
        result = self.run_batch()
        self.assertEqual(result.iloc[0]["status"], "failed")
        self.assertIn("--overwrite", result.iloc[0]["message"])
        self.assertEqual(self.run_batch(overwrite=True).iloc[0]["reads"], 4)
        (self.output / "1132_length_hist.png").unlink()
        self.assertEqual(self.run_batch().iloc[0]["status"], "failed")
        self.assertEqual(self.run_batch(overwrite=True).iloc[0]["status"], "qc_only_missing_reference")

    def test_new_reference_requires_explicit_rebuild(self):
        self.fastq("1132.fastq")
        self.run_batch()
        self.fasta("1132.fa")
        self.assertEqual(self.run_batch().iloc[0]["status"], "failed")

    def test_duplicate_sample_id_and_same_stem_do_not_clobber(self):
        for name in ("1132.fastq", "1132.fastq.gz", "1132 extra.fq"):
            self.fastq(name)
        self.assertEqual(len(self.run_batch()), 3)
        for name in ("1132.fastq_summary.csv", "1132.fastq.gz_summary.csv", "1132 extra_summary.csv"):
            self.assertTrue((self.output / name).is_file())
        self.assertTrue(self.run_batch()["action"].eq("skipped").all())

    def test_qc_only_and_filename_without_id(self):
        self.fastq("sample.fastq")
        self.assertEqual(self.run_batch().iloc[0]["status"], "qc_only_no_sample_id")
        self.assertEqual(self.run_batch(qc_only=True, overwrite=True).iloc[0]["status"], "qc_only")

    def test_invalid_reference_preserves_qc(self):
        self.fastq("1132.fastq")
        (self.refs / "1132.dna").write_bytes(b"not a SnapGene file")
        result = self.run_batch()
        self.assertEqual(result.iloc[0]["status"], "failed")
        self.assertTrue((self.output / "1132_summary.csv").is_file())
        self.assertFalse((self.output / ".1132_complete.json").exists())

    def test_missing_tools_reports_failure_after_qc(self):
        self.fastq("1132.fastq")
        self.fasta("1132.fa")
        with patch("batch_fastq_reader.shutil.which", return_value=None):
            result = self.run_batch()
        self.assertIn("minimap2 is missing", result.iloc[0]["message"])
        self.assertTrue((self.output / "1132_summary.csv").is_file())

    @unittest.skipIf(os.name == "nt", "Uses a POSIX shell script as the fake mapper")
    @unittest.skipUnless(shutil.which("samtools"), "samtools not installed")
    def test_mapper_failure_keeps_diagnostics_and_continues(self):
        self.fastq("1132.fastq")
        self.fastq("1133.fastq")
        self.fasta("1132.fa")
        tools = self.root / "tools"
        tools.mkdir()
        mapper = tools / "minimap2"
        mapper.write_text("#!/bin/sh\necho 'deliberate mapper failure' >&2\nexit 23\n")
        mapper.chmod(0o755)
        with patch.dict(os.environ, PATH=str(tools) + os.pathsep + os.environ["PATH"]):
            result = self.run_batch()
        self.assertEqual(result["status"].tolist(), ["failed", "qc_only_missing_reference"])
        self.assertIn("minimap2=23", result.iloc[0]["message"])
        self.assertIn("deliberate mapper failure", (self.output / "1132_alignment.log").read_text())
        self.assertTrue((self.output / "1132_summary.csv").is_file())
        self.assertFalse((self.output / "1132_sorted.bam").exists())
        self.assertFalse((self.output / ".1132_complete.json").exists())

    def test_invalid_folders_and_settings(self):
        with self.assertRaisesRegex(ValueError, "No supported FASTQ"):
            self.run_batch()
        self.fastq("1132.fastq")
        with self.assertRaisesRegex(ValueError, "separate output"):
            run_batch(self.reads, self.reads)
        with self.assertRaisesRegex(ValueError, "positive"):
            self.run_batch(bin_size=0)

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_fasta_snapgene_alignment_and_overwrite(self):
        for identifier in ("1132", "1133"):
            self.fastq(identifier + ".fastq.gz")
        self.fasta("1132 LPPC EE R-S.fa")
        self.snapgene("1133 LPPC EE R-T.dna")
        result = self.run_batch()
        self.assertEqual(result["status"].tolist(), ["aligned", "aligned"])
        for identifier in ("1132", "1133"):
            bam = self.output / f"{identifier}_sorted.bam"
            subprocess.run(["samtools", "quickcheck", str(bam)], check=True)
            count = subprocess.check_output(["samtools", "view", "-c", "-F", "4", str(bam)])
            self.assertEqual(int(count), 3)
            self.assertTrue(Path(str(bam) + ".bai").is_file())
            session = ET.parse(self.output / f"{identifier}_igv.xml").getroot()
            self.assertEqual(session.tag, "Session")
            self.assertEqual(session.get("genome"), f"{identifier}_reference.fasta")
            self.assertEqual(session.find("Resources/Resource").get("path"), bam.name)
            self.assertTrue((self.output / f"{identifier}_reference.fasta.fai").is_file())
        converted = (self.output / "1133_reference.fasta").read_text()
        self.assertEqual("".join(converted.splitlines()[1:]), self.sequence)
        self.assertTrue(self.run_batch()["action"].eq("skipped").all())
        (self.output / "unrelated.txt").write_text("keep me")
        rerun = self.run_batch(overwrite=True, qc_only=True)
        self.assertTrue(rerun["status"].eq("qc_only").all())
        self.assertFalse((self.output / "1132_sorted.bam").exists())
        self.assertFalse((self.output / "1132_igv.xml").exists())
        self.assertFalse((self.output / "1132_reference.fasta.fai").exists())
        self.assertEqual((self.output / "unrelated.txt").read_text(), "keep me")

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_igv_sessions_upgrade_old_results_and_move_with_folder(self):
        self.fastq("1132 & sample.fastq")
        self.fasta("1132 reference.fa")
        self.run_batch()
        bam = self.output / "1132 & sample_sorted.bam"
        before = bam.stat().st_mtime_ns
        session = self.output / "1132 & sample_igv.xml"
        marker = self.output / ".1132 & sample_complete.json"
        old = json.loads(marker.read_text())
        old["artifacts"] = [name for name in old["artifacts"] if not name.endswith(("_igv.xml", ".fai"))]
        old["result"].pop("igv_session")
        marker.write_text(json.dumps(old))
        session.unlink()
        (self.output / "1132 & sample_reference.fasta.fai").unlink()
        self.assertEqual(self.run_batch().iloc[0]["action"], "skipped")
        self.assertEqual(bam.stat().st_mtime_ns, before)
        self.assertTrue(session.is_file())
        self.assertIn("igv_session", json.loads(marker.read_text())["result"])
        moved = self.root / "moved results"
        shutil.move(self.output, moved)
        root = ET.parse(moved / session.name).getroot()
        self.assertTrue((moved / root.get("genome")).is_file())
        self.assertTrue((moved / root.find("Resources/Resource").get("path")).is_file())
        (moved / session.name).unlink()
        report = create_igv_sessions(moved)
        self.assertEqual(report.iloc[0]["status"], "ready")
        self.assertEqual((moved / bam.name).stat().st_mtime_ns, before)
        saved = (moved / session.name).read_bytes()
        self.assertEqual(create_igv_sessions(moved).iloc[0]["status"], "ready")
        self.assertEqual((moved / session.name).read_bytes(), saved)
        self.assertTrue((moved / "igv_session_report.csv").is_file())

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_igv_only_continues_after_missing_index_and_cli(self):
        for identifier in ("1132", "1133"):
            self.fastq(identifier + ".fastq")
            self.fasta(identifier + ".fa")
        self.run_batch()
        for identifier in ("1132", "1133"):
            (self.output / f"{identifier}_igv.xml").unlink()
        (self.output / "1132_sorted.bam.bai").unlink()
        result = create_igv_sessions(self.output)
        self.assertEqual(result["status"].tolist(), ["failed", "ready"])
        self.assertFalse((self.output / "1132_igv.xml").exists())
        self.assertEqual(main([str(self.reads), "--output-dir", str(self.output), "--igv-only"]), 1)

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_shared_snapgene_reference_combines_all_reads(self):
        self.output = self.reads / "results"
        for name in ("1132.fastq.gz", "1133.fastq", "replicate.fq"):
            self.fastq(name)
        reference = self.snapgene("shared plasmid & construct.dna")
        result = self.run_batch(reference_file=reference)
        self.assertTrue(result["status"].eq("aligned").all())
        session = self.output / "shared plasmid & construct_all_reads_igv.xml"
        self.assertTrue(result["combined_igv_session"].eq(str(session)).all())
        root = ET.parse(session).getroot()
        tracks = root.findall("Resources/Resource")
        self.assertEqual(len(tracks), 3)
        self.assertEqual({track.get("name") for track in tracks}, {"1132", "1133", "replicate"})
        reference_path = self.output / root.get("genome")
        self.assertTrue(reference_path.is_file())
        for track in tracks:
            bam = self.output / track.get("path")
            header = subprocess.check_output(["samtools", "view", "-H", str(bam)], text=True)
            self.assertIn("SN:shared_plasmid_&_construct", header)
        before = {path.name: path.stat().st_mtime_ns for path in self.output.glob("*_sorted.bam")}
        self.assertTrue(self.run_batch(reference_file=reference)["action"].eq("skipped").all())
        self.assertEqual(before, {path.name: path.stat().st_mtime_ns for path in self.output.glob("*_sorted.bam")})
        session.unlink()
        self.assertTrue(create_igv_sessions(self.output)["combined_igv_session"].eq(str(session)).all())

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_shared_fasta_combined_session_includes_new_fastq(self):
        reference = self.fasta("shared.fa")
        for name in ("1132.fastq", "1133.fastq"):
            self.fastq(name)
        self.run_batch(reference_file=reference)
        session = self.output / "shared_all_reads_igv.xml"
        self.assertEqual(len(ET.parse(session).findall("Resources/Resource")), 2)
        self.fastq("1134.fastq")
        self.run_batch(reference_file=reference)
        self.assertEqual(len(ET.parse(session).findall("Resources/Resource")), 3)
        self.assertEqual(main([str(self.reads), "--output-dir", str(self.output),
                               "--reference-file", str(reference), "--threads", "2"]), 0)

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_same_fastq_id_infers_shared_reference_without_reference_file(self):
        for name in ("1132_run1.fastq", "1132_run2.fastq.gz"):
            self.fastq(name)
        reference = self.snapgene("1132 plasmid.dna")
        result = self.run_batch()
        self.assertTrue(result["status"].eq("aligned").all())
        self.assertTrue(result["reference"].eq(str(reference)).all())
        session = self.output / "1132 plasmid_all_reads_igv.xml"
        tracks = ET.parse(session).findall("Resources/Resource")
        self.assertEqual({track.get("name") for track in tracks}, {"1132_run1", "1132_run2"})

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_range_suffixes_automatically_share_1183_reference(self):
        names = [f"1183_{suffix}.fastq.gz" for suffix in ("2-3", "4-6", "12-17", "19-21")]
        for name in names:
            self.fastq(name)
            self.assertEqual(sample_id(Path(name)), "1183")
        self.fastq("11830_2-3.fastq.gz")
        reference = self.snapgene("1183 ref.dna")
        self.output = self.reads / "results"
        result = self.run_batch()
        matched = result[result["sample_id"] == "1183"]
        self.assertEqual(len(matched), 4)
        self.assertTrue(matched["status"].eq("aligned").all())
        self.assertTrue(matched["reference"].eq(str(reference)).all())
        self.assertEqual(result[result["sample_id"] == "11830"].iloc[0]["status"], "qc_only_missing_reference")
        session = self.output / "1183 ref_all_reads_igv.xml"
        resources = ET.parse(session).findall("Resources/Resource")
        self.assertEqual({track.get("name") for track in resources},
                         {name.removesuffix(".fastq.gz") for name in names})
        self.assertTrue(matched["combined_igv_session"].eq(str(session)).all())
        self.assertTrue(self.run_batch()["action"].eq("skipped").all())

    def test_sample_id_with_sequencing_run_prefix(self):
        cases = {
            "9M53XY_1_1108-G1.fastq": "1108",
            "HSYQJH_1_1039-3.fastq": "1039",
            "HSYQJH_1_1039-3.fastq.gz": "1039",
            "J792H6_1_1147-F2-2": "1147",
            "J792H6_1_1147-F2-2.fastq": "1147",
            "J792H6_1_1147-F2-2.fastq.gz": "1147",
            "7J92H6_12_1147-F2-2.fastq.gz": "1147",
            "J792-H6_12_1147-F2-2.fastq.gz": "1147",
            "1183_2_3.fastq": "1183",
            "9M53XY_2_1108-G2.fastq.gz": "1108",
            "9M53XY_barcode01_1108-G1.fq.gz": "1108",
            "9M53XY_1_1108_2-3.fastq": "1108",
            "9M53XY_1_11080-G1.fastq": "11080",
            "9M53XY_1_001108-G1.fastq": "001108",
            "1108 reference.dna": "1108",
            "1183_12-17.fastq.gz": "1183",
            "9M53XY.fastq": "",
            "9M53XY_1.fastq": "",
            "9M53XY_1_1108A-G1.fastq": "",
        }
        for name, expected in cases.items():
            with self.subTest(name=name):
                self.assertEqual(sample_id(Path(name)), expected)

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_run_prefixed_fastqs_match_reference_and_share_igv_session(self):
        names = ["9M53XY_1_1108-G1.fastq", "9M53XY_2_1108-G2.fastq.gz"]
        for name in names:
            self.fastq(name)
        reference = self.snapgene("1108 plasmid.dna")
        result = self.run_batch()
        self.assertTrue(result["sample_id"].eq("1108").all())
        self.assertTrue(result["reference"].eq(str(reference)).all())
        self.assertTrue(result["status"].eq("aligned").all())
        session = self.output / "1108 plasmid_all_reads_igv.xml"
        resources = ET.parse(session).findall("Resources/Resource")
        self.assertEqual({r.get("name") for r in resources},
                         {"9M53XY_1_1108-G1", "9M53XY_2_1108-G2"})
        self.assertTrue(result["combined_igv_session"].eq(str(session)).all())

    def test_run_prefix_and_barcode_cannot_match_wrong_reference(self):
        self.fastq("9M53XY_1_1108-G1.fastq")
        self.fasta("9 flowcell.fa")
        self.fasta("1 barcode.fa")
        self.fasta("11080 unrelated.fa")
        result = self.run_batch()
        self.assertEqual(result.iloc[0]["sample_id"], "1108")
        self.assertEqual(result.iloc[0]["status"], "qc_only_missing_reference")

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_1039_numeric_suffix_matches_and_aligns(self):
        self.fastq("HSYQJH_1_1039-3.fastq")
        reference = self.snapgene("1039 reference.dna")
        result = self.run_batch()
        self.assertEqual(result.iloc[0]["sample_id"], "1039")
        self.assertEqual(result.iloc[0]["reference"], str(reference))
        self.assertEqual(result.iloc[0]["status"], "aligned")
        self.assertTrue(Path(result.iloc[0]["bam"]).is_file())
        self.assertTrue(Path(result.iloc[0]["igv_session"]).is_file())

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_plasmidsaurus_order_sample_plasmid_with_multiple_suffixes(self):
        for name in ("J792H6_1_1147-F2-2.fastq", "J792H6_2_1147-F3-1.fastq.gz"):
            self.fastq(name)
        reference = self.snapgene("1147 reference.dna")
        result = self.run_batch()
        self.assertTrue(result["sample_id"].eq("1147").all())
        self.assertTrue(result["status"].eq("aligned").all())
        self.assertTrue(result["reference"].eq(str(reference)).all())
        session = self.output / "1147 reference_all_reads_igv.xml"
        self.assertEqual(len(ET.parse(session).findall("Resources/Resource")), 2)

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "Alignment tools not installed")
    def test_selected_fastq_with_explicit_reference_bypasses_ids(self):
        selected = self.fastq("my selected reads.fastq.gz")
        (self.reads / "unselected.fastq").write_text("malformed input that must not be processed")
        for reference in (self.fasta("999 unrelated ID.fa"), self.snapgene("unrelated plasmid.dna")):
            with self.subTest(reference=reference.name):
                result = run_batch(None, self.output, fastq_file=selected, reference_file=reference,
                                   overwrite=True, threads=2)
                self.assertEqual(len(result), 1)
                self.assertEqual(result.iloc[0]["fastq"], str(selected))
                self.assertEqual(result.iloc[0]["reference"], str(reference))
                self.assertEqual(result.iloc[0]["status"], "aligned")
                self.assertTrue(Path(result.iloc[0]["igv_session"]).is_file())
        self.assertFalse((self.output / "unselected_summary.csv").exists())
        self.assertEqual(main(["--fastq-file", str(selected), "--reference-file", str(reference),
                               "--output-dir", str(self.output), "--threads", "2"]), 0)

    def test_selected_fastq_validates_file_and_supports_qc(self):
        selected = self.fastq("1132.fastq")
        result = run_batch("/nonexistent/ignored/folder", self.output, fastq_file=selected, qc_only=True)
        self.assertEqual(len(result), 1)
        self.assertEqual(result.iloc[0]["status"], "qc_only")
        for bad in (self.reads / "missing.fastq", self.fasta("wrong extension.fa"), self.reads):
            with self.subTest(path=bad):
                with self.assertRaisesRegex(ValueError, "Selected FASTQ"):
                    run_batch(None, self.output, fastq_file=bad)
        with self.assertRaisesRegex(ValueError, "Provide a FASTQ folder"):
            run_batch(None, self.output)

    def test_single_file_prefix_matches_folder_run_for_duplicate_stems(self):
        selected = self.fastq("1132.fastq.gz")
        self.fastq("1132.fastq")
        result = run_batch(None, self.output, fastq_file=selected, qc_only=True, threads=2)
        self.assertEqual(Path(result.iloc[0]["summary_csv"]).name, "1132.fastq.gz_summary.csv")
        folder = self.run_batch(qc_only=True)
        selected_row = folder[folder["fastq"] == str(selected)].iloc[0]
        self.assertEqual(selected_row["action"], "skipped")


if __name__ == "__main__":
    unittest.main()
