import csv
import os
import random
import stat
import tempfile
import threading
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.pipeline import run_batch
from hiv_assemble.runtime import Toolchain

FAKE_CAP3 = Path(__file__).resolve().parent / "fakes" / "fake_cap3.py"
FAKE_FASTP = Path(__file__).resolve().parent / "fakes" / "fake_fastp.py"
FLASH = Path("/Users/yfan/Desktop/bio-apple/HIV/tools/flash")
if not FLASH.exists():
    FLASH = Path("/tmp/hiv-tools/FLASH-1.2.11/flash")
CDHIT = Path("/Users/yfan/Desktop/bio-apple/HIV/tools/cd-hit-est")
CUTADAPT = Path("/Users/yfan/Desktop/bio-apple/HIV/tools/cutadapt")


def _revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _fragment(length: int = 520) -> str:
    rng = random.Random(520)
    return "".join(rng.choice("ACGT") for _ in range(length))


def write_pair(folder: Path, sample: str, overlap: bool = True, copies: int = 2) -> None:
    # 520 bp reads covering the same fragment, so FLASH can merge to >= 500 bp.
    fragment = _fragment()
    write_fragments(folder, sample, [fragment] * copies, overlap=overlap)


def write_fragments(folder: Path, sample: str, fragments: list[str], overlap: bool = True) -> None:
    r1_chunks = []
    r2_chunks = []
    for index, fragment in enumerate(fragments, start=1):
        left = fragment
        right = _revcomp(fragment) if overlap else _fragment()
        r1_chunks.append(f"@{sample}{index}/1\n{left}\n+\n{'I'*len(left)}\n")
        r2_chunks.append(f"@{sample}{index}/2\n{right}\n+\n{'I'*len(right)}\n")
    (folder / f"{sample}_R1.fastq").write_text("".join(r1_chunks), encoding="ascii")
    (folder / f"{sample}_R2.fastq").write_text("".join(r2_chunks), encoding="ascii")


@unittest.skipUnless(FLASH.exists() and CDHIT.exists(), "local FLASH and cd-hit-est are required")
class PipelineTests(unittest.TestCase):
    def setUp(self):
        FAKE_CAP3.chmod(FAKE_CAP3.stat().st_mode | stat.S_IEXEC)
        FAKE_FASTP.chmod(FAKE_FASTP.stat().st_mode | stat.S_IEXEC)

    def toolchain(self) -> Toolchain:
        return Toolchain(
            flash=FLASH,
            cap3_mode="local",
            cap3_label="fake",
            cap3_command=["python3", str(FAKE_CAP3)],
            fastp_mode="local",
            fastp_label="fake",
            fastp_command=["python3", str(FAKE_FASTP)],
            cdhit_command=[str(CDHIT)],
            cdhit_label="local",
            cdhit_version="4.8.1",
            cutadapt_command=[str(CUTADAPT)] if CUTADAPT.exists() else None,
            cutadapt_label="local",
            cutadapt_version="5.2",
        )

    def test_success_and_continue_after_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "B_ok")
            write_pair(inp, "A_bad", overlap=False)
            (inp / "lonely_R1.fastq").write_text("@x\nACGT\n+\nIIII\n", encoding="ascii")

            summary = run_batch(
                inp, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1)
            )
            self.assertTrue((out / "B_ok" / "B_ok.contigs.fasta").exists())
            parameters = (out / "B_ok" / "parameters.txt").read_text(encoding="utf-8")
            self.assertIn("cluster 最小计数: 1", parameters)
            self.assertIn("引物: 跳过去引物", parameters)
            self.assertTrue((out / "A_bad" / "parameters.txt").exists())
            self.assertTrue((out / "B_ok" / "cd-hit-est.fasta").exists())
            self.assertTrue((out / "B_ok" / "cap3_input.fasta").exists())
            contig_header = (out / "B_ok" / "B_ok.contigs.fasta").read_text(encoding="ascii").splitlines()[0]
            self.assertRegex(contig_header, r"^>Contig1_count\d+_len\d+$")
            self.assertFalse((out / "B_ok" / "derep.fasta").exists())
            self.assertTrue((out / "B_ok" / "B_ok.clean_R1.fastq.gz").exists())
            self.assertTrue((out / "B_ok" / "B_ok.fastp.json").exists())
            self.assertTrue((out / "B_ok" / "B_ok.fastp2.json").exists())
            self.assertIn("--cut_front_window_size 4", (out / "B_ok" / "fastp.log").read_text(encoding="utf-8"))
            self.assertIn("--cut_tail_window_size 1", (out / "B_ok" / "fastp2.log").read_text(encoding="utf-8"))
            self.assertTrue((out / "B_ok" / "flash.extendedFrags.fastq").exists())
            self.assertIn("过滤前 reads", summary)
            self.assertIn("成功:", summary)
            self.assertIn("B_ok", summary)
            self.assertIn("A_bad", summary)
            self.assertIn("lonely_R1.fastq", summary)
            self.assertTrue((out / "batch_summary.txt").exists())
            log = (out / "batch.log").read_text(encoding="utf-8")
            self.assertIn("[INFO] 开始批次", log)
            self.assertIn("FLASH 1.2.11", log)
            self.assertIn("fastp 1.3.3", log)
            self.assertIn("[INFO] 批次结束", log)

    def test_selected_files_ignore_unselected_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "Keep")
            write_pair(inp, "Skip")
            summary = run_batch(
                None,
                out,
                toolchain=self.toolchain(),
                options=AnalysisOptions(min_cluster_count=1),
                input_files=[inp / "Keep_R1.fastq", inp / "Keep_R2.fastq"],
            )
            self.assertIn("Keep", summary)
            self.assertNotIn("Skip", summary)
            self.assertTrue((out / "Keep").is_dir())
            self.assertFalse((out / "Skip").exists())

    def test_empty_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            inp.mkdir()
            with self.assertRaises(BatchError):
                run_batch(
                    inp, root / "out", toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1)
                )

    def test_skip_without_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "S1")
            run_batch(inp, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1))
            marker = out / "S1" / "parameters.txt"
            marker.write_text("上一轮参数\n", encoding="utf-8")
            summary = run_batch(
                inp,
                out,
                overwrite=False,
                toolchain=self.toolchain(),
                options=AnalysisOptions(min_cluster_count=10),
            )
            self.assertIn("跳过:", summary)
            self.assertIn("S1", summary)
            self.assertEqual(marker.read_text(encoding="utf-8"), "上一轮参数\n")
            run_batch(
                inp,
                out,
                overwrite=True,
                toolchain=self.toolchain(),
                options=AnalysisOptions(min_cluster_count=10),
            )
            self.assertIn("cluster 最小计数: 10", marker.read_text(encoding="utf-8"))

    def test_count_mismatch_logs_and_continues(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "Good")
            (inp / "Sample1_R1.fastq").write_text(
                "@Sample1/1\nACGT\n+\nIIII\n@Sample1b/1\nACGT\n+\nIIII\n",
                encoding="ascii",
            )
            (inp / "Sample1_R2.fastq").write_text("@Sample1/2\nACGT\n+\nIIII\n", encoding="ascii")
            summary = run_batch(
                inp, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1)
            )
            self.assertIn("Sample1", summary)
            self.assertTrue((out / "Good" / "Good.contigs.fasta").exists())
            log = (out / "batch.log").read_text(encoding="utf-8")
            self.assertIn(
                "[ERROR] 样本 Sample1 的 R1 和 R2 reads 数量不一致",
                log,
            )

    def test_multi_lane_pairs_are_checked_before_concatenation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "Good")
            (inp / "Lanes_L001_R1.fastq").write_text(
                "@L1a/1\nACGT\n+\nIIII\n@L1b/1\nACGT\n+\nIIII\n",
                encoding="ascii",
            )
            (inp / "Lanes_L001_R2.fastq").write_text("@L1a/2\nACGT\n+\nIIII\n", encoding="ascii")
            (inp / "Lanes_L002_R1.fastq").write_text("@L2a/1\nACGT\n+\nIIII\n", encoding="ascii")
            (inp / "Lanes_L002_R2.fastq").write_text(
                "@L2a/2\nACGT\n+\nIIII\n@L2b/2\nACGT\n+\nIIII\n",
                encoding="ascii",
            )
            summary = run_batch(
                inp, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1)
            )
            self.assertIn("Lanes", summary)
            self.assertTrue((out / "Good" / "Good.contigs.fasta").exists())
            log = (out / "batch.log").read_text(encoding="utf-8")
            self.assertIn("Lanes_L001_R1.fastq 有 2 条", log)
            self.assertIn("Lanes_L001_R2.fastq 有 1 条", log)

    def test_chinese_and_long_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            chinese = root / "中文输入"
            chinese.mkdir()
            write_pair(chinese, "CN1")
            out = root / "中文输出"
            summary = run_batch(
                chinese, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1)
            )
            self.assertTrue((out / "CN1" / "CN1.contigs.fasta").exists())
            self.assertIn("CN1", summary)

            long_root = root
            while len(str(long_root)) < 200:
                long_root = long_root / ("segment_" + "x" * 20)
            long_in = long_root / "in"
            long_out = long_root / "out"
            long_in.mkdir(parents=True)
            write_pair(long_in, "LONG1")
            summary = run_batch(
                long_in, long_out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1)
            )
            self.assertTrue((long_out / "LONG1" / "LONG1.contigs.fasta").exists())
            self.assertIn("LONG1", summary)

    @unittest.skipUnless(CUTADAPT.exists(), "local cutadapt is required")
    def test_primer_trim_before_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            forward = "GGAAGCTTCC"
            reverse = "CCTTAATTGG"
            insert = _fragment()
            left = forward + insert
            right = reverse + _revcomp(insert)
            (inp / "P1_R1.fastq").write_text(
                f"@P1/1\n{left}\n+\n{'I'*len(left)}\n@P1b/1\n{insert}\n+\n{'I'*len(insert)}\n",
                encoding="ascii",
            )
            (inp / "P1_R2.fastq").write_text(
                f"@P1/2\n{right}\n+\n{'I'*len(right)}\n@P1b/2\n{right}\n+\n{'I'*len(right)}\n",
                encoding="ascii",
            )
            summary = run_batch(
                inp,
                out,
                toolchain=self.toolchain(),
                options=AnalysisOptions(
                    primer_pairs=[(forward, reverse, "CAP")], min_cluster_count=1
                ),
            )
            primer_r1 = out / "P1" / "P1.primer_R1.fastq.gz"
            self.assertTrue(primer_r1.exists())
            self.assertTrue((out / "P1" / "primer.log").exists())
            self.assertTrue((out / "P1" / "cutadapt.log").exists())
            self.assertTrue((out / "P1" / "P1.cutadapt.json").exists())
            self.assertIn("去引物后 CAP read pairs 1", summary)
            primer_row = _read_csv(out / "P1" / "sample_summary.csv")[0]
            self.assertEqual(primer_row["cap_primer_kept_pairs"], "1")
            self.assertEqual(primer_row["ncap_primer_kept_pairs"], "0")
            self.assertEqual(primer_row["status"], "success")
            log = (out / "P1" / "primer.log").read_text(encoding="utf-8")
            self.assertIn("tool cutadapt", log)
            self.assertIn("cap_kept_pairs 1", log)
            self.assertIn("ncap_kept_pairs 0", log)
            self.assertIn("dropped_pairs 1", log)

    @unittest.skipUnless(CUTADAPT.exists(), "local cutadapt is required")
    def test_ncap_primers_skip_cap3(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            forward = "GGAAGCTTCC"
            reverse = "CCTTAATTGG"
            insert = _fragment()
            left = forward + insert
            right = reverse + _revcomp(insert)
            (inp / "N1_R1.fastq").write_text(
                f"@N1/1\n{left}\n+\n{'I'*len(left)}\n",
                encoding="ascii",
            )
            (inp / "N1_R2.fastq").write_text(
                f"@N1/2\n{right}\n+\n{'I'*len(right)}\n",
                encoding="ascii",
            )
            run_batch(
                inp,
                out,
                toolchain=self.toolchain(),
                options=AnalysisOptions(
                    primer_pairs=[(forward, reverse, "NCAP")], min_cluster_count=1
                ),
            )
            sample_dir = out / "N1"
            self.assertTrue((sample_dir / "N1.ncap.fasta").exists())
            self.assertTrue((sample_dir / "N1.ncap.primer_R1.fastq.gz").exists())
            self.assertFalse((sample_dir / "N1.contigs.fasta").exists())
            row = _read_csv(sample_dir / "sample_summary.csv")[0]
            self.assertEqual(row["ncap_primer_kept_pairs"], "1")
            self.assertEqual(row["contigs"], "")
            self.assertEqual(row["status"], "success")

    def test_default_count_filter_fails_when_no_cluster_reaches_ten(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "LOW")
            summary = run_batch(inp, out, toolchain=self.toolchain())
            self.assertIn("失败:", summary)
            self.assertIn("没有代表序列达到 cluster 最小计数 10", summary)
            self.assertFalse((out / "LOW" / "LOW.contigs.fasta").exists())

    def test_max_unique_applies_after_count_filter(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            first = _fragment()
            second = "".join("ACGT"[i % 4] for i in range(520))
            write_fragments(inp, "LIM", [first] * 10 + [second] * 10 + [first[:500] + "GGGGGGGGGGGGGGGGGGGG"])
            summary = run_batch(
                inp,
                out,
                toolchain=self.toolchain(),
                options=AnalysisOptions(min_cluster_count=10, max_unique=1),
            )
            self.assertIn("失败:", summary)
            self.assertIn("筛选后序列条数为 2，超过上限 1", summary)
            rows = _read_csv(out / "LIM" / "sample_summary.csv")
            self.assertEqual(rows[0]["filtered_sequences"], "2")
            self.assertEqual(rows[0]["contigs"], "")
            self.assertEqual(rows[0]["status"], "failed")

    def test_qc_summaries_for_success_failure_and_skip(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "B_ok")
            write_pair(inp, "A_bad", overlap=False)
            (inp / "Sample1_R1.fastq").write_text(
                "@Sample1/1\nACGT\n+\nIIII\n@Sample1b/1\nACGT\n+\nIIII\n",
                encoding="ascii",
            )
            (inp / "Sample1_R2.fastq").write_text("@Sample1/2\nACGT\n+\nIIII\n", encoding="ascii")

            run_batch(inp, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1))
            batch_path = out / "batch_summary.csv"
            self.assertTrue(batch_path.read_bytes().startswith(b"\xef\xbb\xbf"))
            batch_rows = {row["sample"]: row for row in _read_csv(batch_path)}
            ok = batch_rows["B_ok"]
            self.assertEqual(ok["raw_read_pairs"], "2")
            self.assertEqual(ok["clean_reads"], "4")
            self.assertEqual(ok["primer_kept_pairs"], "")
            self.assertEqual(ok["merged_reads"], "2")
            self.assertEqual(ok["unique_sequences"], "1")
            self.assertEqual(ok["filtered_sequences"], "1")
            self.assertEqual(ok["contigs"], "1")
            self.assertEqual(ok["status"], "success")
            self.assertEqual(ok["note"], "")
            self.assertEqual(_read_csv(out / "B_ok" / "sample_summary.csv")[0], ok)

            bad = batch_rows["A_bad"]
            self.assertEqual(bad["raw_read_pairs"], "2")
            self.assertEqual(bad["clean_reads"], "4")
            self.assertEqual(bad["merged_reads"], "0")
            self.assertEqual(bad["unique_sequences"], "")
            self.assertEqual(bad["status"], "failed")
            self.assertIn("FLASH 没有合并出任何 reads", bad["note"])

            failed = batch_rows["Sample1"]
            self.assertEqual(failed["raw_read_pairs"], "")
            self.assertEqual(failed["clean_reads"], "")
            self.assertEqual(failed["status"], "failed")
            self.assertIn("reads 数量不一致", failed["note"])
            self.assertTrue((out / "Sample1" / "sample_summary.csv").exists())

            run_batch(
                inp,
                out,
                overwrite=False,
                toolchain=self.toolchain(),
                options=AnalysisOptions(min_cluster_count=1),
            )
            skipped = {row["sample"]: row for row in _read_csv(out / "batch_summary.csv")}
            self.assertEqual(skipped["B_ok"]["status"], "skipped")
            self.assertEqual(skipped["B_ok"]["raw_read_pairs"], "")
            self.assertEqual(skipped["B_ok"]["note"], "result directory already exists, not overwritten")
            self.assertEqual(_read_csv(out / "B_ok" / "sample_summary.csv")[0]["status"], "success")

    def test_default_count_filter_writes_zero_filtered(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "LOW")
            run_batch(inp, out, toolchain=self.toolchain())
            row = _read_csv(out / "LOW" / "sample_summary.csv")[0]
            self.assertEqual(row["unique_sequences"], "1")
            self.assertEqual(row["filtered_sequences"], "0")
            self.assertEqual(row["contigs"], "")
            self.assertEqual(row["status"], "failed")

    def test_header_warning_goes_to_note(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            fragment = _fragment()
            right = _revcomp(fragment)
            (inp / "WARN_R1.fastq").write_text(
                f"@WARN1\n{fragment}\n+\n{'I'*len(fragment)}\n@WARN2\n{fragment}\n+\n{'I'*len(fragment)}\n",
                encoding="ascii",
            )
            (inp / "WARN_R2.fastq").write_text(
                f"@WARN1\n{right}\n+\n{'I'*len(right)}\n@WARN2\n{right}\n+\n{'I'*len(right)}\n",
                encoding="ascii",
            )
            run_batch(inp, out, toolchain=self.toolchain(), options=AnalysisOptions(min_cluster_count=1))
            row = _read_csv(out / "WARN" / "sample_summary.csv")[0]
            self.assertEqual(row["status"], "success")
            self.assertIn("无法确认 R1/R2 方向", row["note"])

    def test_odd_raw_reads_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "ODD")
            fake = root / "odd_fastp.py"
            fake.write_text(
                "#!/usr/bin/env python3\n"
                "import json, sys\n"
                "from pathlib import Path\n"
                "args = sys.argv[1:]\n"
                "values = {}\n"
                "i = 0\n"
                "while i < len(args):\n"
                "    if args[i] in {'-i','-I','-o','-O','-h','-j'} and i + 1 < len(args):\n"
                "        values[args[i]] = args[i+1]; i += 2; continue\n"
                "    i += 1\n"
                "Path(values['-o']).write_bytes(Path(values['-i']).read_bytes())\n"
                "Path(values['-O']).write_bytes(Path(values['-I']).read_bytes())\n"
                "Path(values['-h']).write_text('ok\\n', encoding='utf-8')\n"
                "Path(values['-j']).write_text(json.dumps({'summary': {'before_filtering': {'total_reads': 3}, 'after_filtering': {'total_reads': 4}}}), encoding='utf-8')\n",
                encoding="utf-8",
            )
            fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
            tools = self.toolchain()
            tools.fastp_command = ["python3", str(fake)]
            run_batch(inp, out, toolchain=tools, options=AnalysisOptions(min_cluster_count=1))
            row = _read_csv(out / "ODD" / "sample_summary.csv")[0]
            self.assertEqual(row["raw_read_pairs"], "")
            self.assertEqual(row["clean_reads"], "4")
            self.assertEqual(row["status"], "failed")
            self.assertIn("不是偶数", row["note"])

    def test_cancel_writes_partial_and_pending_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "A_ok")
            write_pair(inp, "B_stop")
            write_pair(inp, "C_wait")
            cancel = threading.Event()

            def progress(sample, step, index, total, runtime):
                if sample == "B_stop" and step == "准备":
                    cancel.set()

            run_batch(
                inp,
                out,
                toolchain=self.toolchain(),
                options=AnalysisOptions(min_cluster_count=1),
                progress=progress,
                cancel_event=cancel,
            )
            rows = {row["sample"]: row for row in _read_csv(out / "batch_summary.csv")}
            self.assertEqual(rows["A_ok"]["status"], "success")
            self.assertEqual(rows["B_stop"]["status"], "failed")
            self.assertEqual(rows["B_stop"]["note"], "用户取消")
            self.assertEqual(rows["B_stop"]["raw_read_pairs"], "")
            self.assertTrue((out / "B_stop" / "sample_summary.csv").exists())
            self.assertEqual(rows["C_wait"]["status"], "not_run")
            self.assertEqual(rows["C_wait"]["note"], "not run")
            self.assertFalse((out / "C_wait").exists())


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


if __name__ == "__main__":
    unittest.main()
