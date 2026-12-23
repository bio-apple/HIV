from __future__ import annotations

import os
import threading
import time
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

try:
    from tkinterdnd2 import DND_FILES, TkinterDnD
except ImportError:  # pragma: no cover - optional GUI extra
    DND_FILES = None
    TkinterDnD = None

from hiv_assemble import APP_NAME, __version__
from hiv_assemble.errors import BatchError, SampleError
from hiv_assemble.fastq.pairing import apply_manual_pair, scan_fastq_folder
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.paths import prepare_output_dir, require_input_dir
from hiv_assemble.pipeline import run_batch
from hiv_assemble.reads import validate_pair
from hiv_assemble.runtime import detect_toolchain
from hiv_assemble.summary import QC_COLUMNS, read_qc_table
from hiv_assemble.primer_config import ensure_primer_config, load_primer_config, save_primer_config
from hiv_assemble.settings import load_settings, save_settings
from hiv_assemble.versions import (
    CAP3_IDENTITY,
    CAP3_OVERLAP,
    CAP3_VERSION,
    DEFAULT_MAX_UNIQUE,
    DEFAULT_MIN_CLUSTER_COUNT,
    FASTP_VERSION,
    FLASH_MAX_MISMATCH,
    FLASH_MIN_OVERLAP,
    FLASH_VERSION,
)


ABOUT_TEXT = f"""HIVAmpliconAssemble

用途：对 HIV 扩增子 Illumina 双端读段依次做 fastp 质控、cutadapt 引物切除、FLASH 双端合并、cd-hit-est 去冗余和 CAP3 组装，输出 contig FASTA。
默认只把 cluster 计数达到 10 的代表序列交给 CAP3。CAP3 默认重叠长度下限为 40，重叠一致性为 90。

FLASH {FLASH_VERSION}
出处：https://ccb.jhu.edu/software/FLASH/
许可：GPL

fastp {FASTP_VERSION}
出处：https://github.com/OpenGene/fastp
许可：MIT

cutadapt 5.2
出处：https://cutadapt.readthedocs.io/
许可：MIT

cd-hit-est 4.8.1
出处：https://github.com/weizhongli/cdhit
许可：GPL

CAP3 {CAP3_VERSION}
出处：https://faculty.sites.iastate.edu/xqhuang/cap3-assembly-program
许可：非营利机构可免费使用；商业使用需另行授权。本程序按非营利科研自用分发官网程序，不得用于商业再分发。

Cygwin：用于在 Windows 上运行官网 32 位 Cygwin 版 CAP3。
WSL / Ubuntu 24.04 LTS：用于优先运行官网 64 位 Linux 版 CAP3 和 fastp。
Windows fastp.exe：WSL 不可用时的 fastp 回退程序。
"""

_BaseTk = TkinterDnD.Tk if TkinterDnD is not None else tk.Tk


def split_drop_paths(data: str) -> list[str]:
    text = data.strip()
    if not text:
        return []
    paths: list[str] = []
    current: list[str] = []
    in_brace = False
    for char in text:
        if char == "{":
            in_brace = True
            current = []
        elif char == "}":
            in_brace = False
            paths.append("".join(current))
            current = []
        elif char == " " and not in_brace:
            if current:
                paths.append("".join(current))
                current = []
        else:
            current.append(char)
    if current:
        paths.append("".join(current))
    return paths


def format_elapsed(seconds: float) -> str:
    total = max(0, int(seconds))
    minutes, secs = divmod(total, 60)
    return f"{minutes:02d}:{secs:02d}"


class App(_BaseTk):
    def __init__(self) -> None:
        super().__init__()
        self.title(APP_NAME)
        self.geometry("1180x980")
        self.cancel_event = threading.Event()
        self.worker: threading.Thread | None = None
        settings = load_settings()
        self.primer_pairs: list[tuple[str, str]] = []
        forward_primer = settings.get("forward_primer", "")
        reverse_primer = settings.get("reverse_primer", "")
        try:
            ensure_primer_config()
            self.primer_pairs = load_primer_config()
            if self.primer_pairs:
                forward_primer, reverse_primer = self.primer_pairs[0]
            else:
                forward_primer, reverse_primer = "", ""
        except BatchError:
            pass

        self.input_var = tk.StringVar(value=settings.get("input_dir", ""))
        self.output_var = tk.StringVar(value=settings.get("output_dir", ""))
        self.max_unique_var = tk.StringVar(value=str(settings.get("max_unique", DEFAULT_MAX_UNIQUE)))
        self.min_cluster_count_var = tk.StringVar(
            value=str(settings.get("min_cluster_count", DEFAULT_MIN_CLUSTER_COUNT))
        )
        self.flash_min_var = tk.StringVar(value=str(settings.get("flash_min_overlap", FLASH_MIN_OVERLAP)))
        self.flash_mismatch_var = tk.StringVar(value=str(settings.get("flash_max_mismatch", FLASH_MAX_MISMATCH)))
        self.cap3_overlap_var = tk.StringVar(value=str(settings.get("cap3_overlap", CAP3_OVERLAP)))
        self.cap3_identity_var = tk.StringVar(value=str(settings.get("cap3_identity", CAP3_IDENTITY)))
        self.forward_primer_var = tk.StringVar(value=forward_primer)
        self.reverse_primer_var = tk.StringVar(value=reverse_primer)
        self.runtime_var = tk.StringVar(value="运行环境：尚未检测")
        self.status_var = tk.StringVar(value="就绪")
        self.pair_summary_var = tk.StringVar(value="配对摘要：尚未扫描")
        self.folder_scan = None
        self.manual_pairs: list[tuple[str, Path, Path]] = []
        self._batch_running = False
        self._status_base = "就绪"
        self._batch_started_at: float | None = None
        self._sample_started_at: float | None = None
        self._current_sample = ""
        self._timer_job: str | None = None
        self._output_dir = ""

        self._build()
        self._refresh_runtime()
        self._enable_drag_drop()

    def _build(self) -> None:
        pad = {"padx": 10, "pady": 4}
        frm = ttk.Frame(self)
        frm.pack(fill="both", expand=True)

        self.input_label = ttk.Label(frm, text="输入文件夹")
        self.input_label.grid(row=0, column=0, sticky="w", **pad)
        self.input_entry = ttk.Entry(frm, textvariable=self.input_var, width=70)
        self.input_entry.grid(row=0, column=1, sticky="ew", **pad)
        ttk.Button(frm, text="浏览", command=self._choose_input).grid(row=0, column=2, **pad)

        ttk.Label(frm, text="输出目录").grid(row=1, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.output_var, width=70).grid(row=1, column=1, sticky="ew", **pad)
        ttk.Button(frm, text="浏览", command=self._choose_output).grid(row=1, column=2, **pad)

        advanced = ttk.LabelFrame(frm, text="高级设置")
        advanced.grid(row=2, column=0, columnspan=3, sticky="ew", padx=10, pady=6)

        flash = ttk.LabelFrame(advanced, text="FLASH")
        flash.grid(row=0, column=0, sticky="ew", padx=8, pady=4)
        ttk.Label(flash, text="最小重叠 -m").grid(row=0, column=0, sticky="w", padx=8, pady=4)
        ttk.Entry(flash, textvariable=self.flash_min_var, width=10).grid(row=0, column=1, sticky="w", padx=8)
        ttk.Label(flash, text="最大错配比例 -x").grid(row=0, column=2, sticky="w", padx=8)
        ttk.Entry(flash, textvariable=self.flash_mismatch_var, width=10).grid(row=0, column=3, sticky="w", padx=8)

        cap3 = ttk.LabelFrame(advanced, text="CAP3")
        cap3.grid(row=1, column=0, sticky="ew", padx=8, pady=4)
        ttk.Label(cap3, text="重叠长度 -o").grid(row=0, column=0, sticky="w", padx=8, pady=4)
        ttk.Entry(cap3, textvariable=self.cap3_overlap_var, width=10).grid(row=0, column=1, sticky="w", padx=8)
        ttk.Label(cap3, text="重叠一致性 -p").grid(row=0, column=2, sticky="w", padx=8)
        ttk.Entry(cap3, textvariable=self.cap3_identity_var, width=10).grid(row=0, column=3, sticky="w", padx=8)

        filters = ttk.LabelFrame(advanced, text="筛选与上限")
        filters.grid(row=2, column=0, sticky="ew", padx=8, pady=4)
        ttk.Label(filters, text="cluster 最小计数").grid(row=0, column=0, sticky="w", padx=8, pady=4)
        ttk.Entry(filters, textvariable=self.min_cluster_count_var, width=10).grid(row=0, column=1, sticky="w", padx=8)
        ttk.Label(filters, text="组装前序列上限").grid(row=0, column=2, sticky="w", padx=8)
        ttk.Entry(filters, textvariable=self.max_unique_var, width=10).grid(row=0, column=3, sticky="w", padx=8)
        ttk.Label(
            filters,
            text="超过上限会失败，建议先检查扩增子多样性或过滤低质量读段",
            wraplength=720,
        ).grid(row=1, column=0, columnspan=4, sticky="w", padx=8, pady=4)

        primers = ttk.LabelFrame(advanced, text="引物")
        primers.grid(row=3, column=0, sticky="ew", padx=8, pady=4)
        ttk.Label(primers, text="正向引物").grid(row=0, column=0, sticky="w", padx=8, pady=4)
        self.forward_primer_entry = ttk.Entry(primers, textvariable=self.forward_primer_var, width=28)
        self.forward_primer_entry.grid(row=0, column=1, sticky="w", padx=8)
        ttk.Label(primers, text="反向引物").grid(row=0, column=2, sticky="w", padx=8)
        self.reverse_primer_entry = ttk.Entry(primers, textvariable=self.reverse_primer_var, width=28)
        self.reverse_primer_entry.grid(row=0, column=3, sticky="w", padx=8)
        self.primer_hint_var = tk.StringVar(value=self._primer_hint())
        ttk.Label(
            primers,
            textvariable=self.primer_hint_var,
            wraplength=720,
        ).grid(row=1, column=0, columnspan=4, sticky="w", padx=8, pady=4)
        advanced.columnconfigure(0, weight=1)
        if len(self.primer_pairs) > 1:
            self.forward_primer_entry.configure(state="disabled")
            self.reverse_primer_entry.configure(state="disabled")

        ttk.Label(frm, textvariable=self.pair_summary_var, wraplength=760).grid(
            row=3, column=0, columnspan=3, sticky="w", **pad
        )
        columns = ("sample", "lanes", "r1", "r2", "status")
        self.pair_table = ttk.Treeview(frm, columns=columns, show="headings", height=6)
        self.pair_table.heading("sample", text="样本")
        self.pair_table.heading("lanes", text="泳道数")
        self.pair_table.heading("r1", text="R1 文件")
        self.pair_table.heading("r2", text="R2 文件")
        self.pair_table.heading("status", text="状态")
        self.pair_table.grid(row=4, column=0, columnspan=3, sticky="ew", padx=10, pady=4)
        ttk.Button(frm, text="手动配对", command=self._manual_pair).grid(row=5, column=0, sticky="w", **pad)

        ttk.Label(frm, textvariable=self.runtime_var).grid(row=6, column=0, columnspan=3, sticky="w", **pad)
        ttk.Label(frm, textvariable=self.status_var).grid(row=7, column=0, columnspan=3, sticky="w", **pad)

        btns = ttk.Frame(frm)
        btns.grid(row=8, column=0, columnspan=3, sticky="w", **pad)
        self.start_btn = ttk.Button(btns, text="开始", command=self._start)
        self.start_btn.pack(side="left", padx=4)
        self.cancel_btn = ttk.Button(btns, text="取消", command=self._cancel, state="disabled")
        self.cancel_btn.pack(side="left", padx=4)
        ttk.Button(btns, text="打开输出目录", command=self._open_output).pack(side="left", padx=4)
        ttk.Button(btns, text="关于", command=self._about).pack(side="left", padx=4)

        ttk.Label(frm, text="批次清单").grid(row=9, column=0, sticky="w", **pad)
        self.summary = tk.Text(frm, height=8, wrap="word")
        self.summary.grid(row=10, column=0, columnspan=3, sticky="nsew", padx=10, pady=6)
        ttk.Label(frm, text="批次质控汇总").grid(row=11, column=0, sticky="w", **pad)
        qc_frame = ttk.Frame(frm)
        qc_frame.grid(row=12, column=0, columnspan=3, sticky="nsew", padx=10, pady=6)
        qc_columns = tuple(key for key, _title in QC_COLUMNS)
        self.qc_table = ttk.Treeview(qc_frame, columns=qc_columns, show="headings", height=6)
        qc_widths = {
            "sample": 110,
            "raw_pairs": 120,
            "clean_reads": 100,
            "primer_pairs": 140,
            "merged": 110,
            "unique": 140,
            "filtered": 140,
            "contigs": 80,
            "status_text": 80,
            "note": 260,
        }
        for key, title in QC_COLUMNS:
            self.qc_table.heading(key, text=title)
            self.qc_table.column(key, width=qc_widths[key], stretch=False)
        qc_scroll = ttk.Scrollbar(qc_frame, orient="horizontal", command=self.qc_table.xview)
        self.qc_table.configure(xscrollcommand=qc_scroll.set)
        self.qc_table.grid(row=0, column=0, sticky="nsew")
        qc_scroll.grid(row=1, column=0, sticky="ew")
        qc_frame.columnconfigure(0, weight=1)
        qc_frame.rowconfigure(0, weight=1)
        frm.columnconfigure(1, weight=1)
        frm.rowconfigure(10, weight=1)
        frm.rowconfigure(12, weight=1)
        if self.input_var.get().strip():
            self._refresh_pairing()

    def _choose_input(self) -> None:
        path = filedialog.askdirectory(title="选择输入文件夹")
        if path:
            self._set_input_dir(path)

    def _set_input_dir(self, path: str) -> None:
        self.input_var.set(path)
        self.manual_pairs = []
        self._refresh_pairing()

    def _enable_drag_drop(self) -> None:
        if DND_FILES is None:
            return
        for widget in (self, self.input_label, self.input_entry):
            widget.drop_target_register(DND_FILES)
            widget.dnd_bind("<<Drop>>", self._on_drop)

    def _on_drop(self, event) -> None:
        if self._batch_running:
            messagebox.showinfo(APP_NAME, "当前批次尚未结束")
            return
        paths = split_drop_paths(event.data)
        target_ok = event.widget in {self.input_label, self.input_entry}
        if not target_ok or len(paths) != 1 or not Path(paths[0]).is_dir():
            messagebox.showinfo(APP_NAME, "请拖入一个输入文件夹")
            return
        self._set_input_dir(paths[0])

    def _choose_output(self) -> None:
        path = filedialog.askdirectory(title="选择输出目录")
        if path:
            self.output_var.set(path)

    def _refresh_runtime(self) -> None:
        try:
            tools = detect_toolchain()
            self.runtime_var.set(
                f"运行环境：{tools.host_arch or '未知'}；FLASH {tools.flash_version}；"
                f"fastp {tools.fastp_version}（{tools.fastp_label}）；"
                f"cutadapt {tools.cutadapt_version}；"
                f"cd-hit-est {tools.cdhit_version}；"
                f"CAP3 {tools.cap3_version}（{tools.cap3_label}）"
            )
        except BatchError as exc:
            self.runtime_var.set(f"运行环境：{exc}")

    def _read_options(self) -> AnalysisOptions | None:
        try:
            options = AnalysisOptions(
                max_unique=int(self.max_unique_var.get().strip()),
                min_cluster_count=int(self.min_cluster_count_var.get().strip()),
                flash_min_overlap=int(self.flash_min_var.get().strip()),
                flash_max_mismatch=float(self.flash_mismatch_var.get().strip()),
                cap3_overlap=int(self.cap3_overlap_var.get().strip()),
                cap3_identity=int(self.cap3_identity_var.get().strip()),
                forward_primer=self.forward_primer_var.get(),
                reverse_primer=self.reverse_primer_var.get(),
                primer_pairs=list(self.primer_pairs) if len(self.primer_pairs) > 1 else [],
            )
            options.validate()
        except ValueError:
            messagebox.showerror(APP_NAME, "高级设置、序列上限和 cluster 最小计数必须是数字")
            return None
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return None
        return options

    def _start(self) -> None:
        input_dir = self.input_var.get().strip()
        output_dir = self.output_var.get().strip()
        options = self._read_options()
        if options is None:
            return
        if not input_dir or not output_dir:
            messagebox.showerror(APP_NAME, "请选择输入文件夹和输出目录")
            return
        try:
            input_dir = str(require_input_dir(input_dir))
            output_dir = str(prepare_output_dir(output_dir))
            detect_toolchain()
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return

        self.cancel_event.clear()
        self.start_btn.configure(state="disabled")
        self.cancel_btn.configure(state="normal")
        self.summary.delete("1.0", "end")
        self._clear_qc_table()
        self._output_dir = output_dir
        self._batch_running = True
        self._batch_started_at = time.monotonic()
        self._sample_started_at = None
        self._current_sample = ""
        self._set_status("开始")
        self._tick_timer()
        self.worker = threading.Thread(
            target=self._run,
            args=(input_dir, output_dir, options),
            daemon=True,
        )
        self.worker.start()

    def _run(self, input_dir: str, output_dir: str, options: AnalysisOptions) -> None:
        def progress(sample, step, index, total, runtime):
            text = f"{step}"
            if sample:
                text = f"样本 {sample}（{index + 1}/{total}）：{step}"
            self.after(0, lambda s=sample, t=text: self._update_progress(s, t))

        def confirm_overwrite(sample_name: str) -> bool:
            result = {"ok": False}
            done = threading.Event()

            def ask():
                result["ok"] = messagebox.askyesno(APP_NAME, f"样本 {sample_name} 的结果目录已存在，是否覆盖？")
                done.set()

            self.after(0, ask)
            done.wait()
            return result["ok"]

        try:
            summary = run_batch(
                Path(input_dir),
                Path(output_dir),
                confirm_overwrite=confirm_overwrite,
                progress=progress,
                cancel_event=self.cancel_event,
                options=options,
                manual_pairs=list(self.manual_pairs),
            )
            save_settings(input_dir, output_dir, options)
            if len(options.primer_pairs) <= 1:
                save_primer_config(options.primer_pairs)
            self.after(0, lambda: self._finish(summary, None))
        except BatchError as exc:
            self.after(0, lambda: self._finish("", str(exc)))
        except Exception as exc:  # noqa: BLE001
            self.after(0, lambda: self._finish("", f"未预期错误: {exc}"))

    def _update_progress(self, sample: str, text: str) -> None:
        if sample and sample != self._current_sample:
            self._current_sample = sample
            self._sample_started_at = time.monotonic()
        self._set_status(text)

    def _set_status(self, text: str) -> None:
        self._status_base = text
        self._render_status()

    def _render_status(self) -> None:
        if not self._batch_running or self._batch_started_at is None:
            self.status_var.set(self._status_base)
            return
        batch = format_elapsed(time.monotonic() - self._batch_started_at)
        if self._sample_started_at is None:
            self.status_var.set(f"{self._status_base}；批次 {batch}")
            return
        sample = format_elapsed(time.monotonic() - self._sample_started_at)
        self.status_var.set(f"{self._status_base}；批次 {batch}，本样本 {sample}")

    def _tick_timer(self) -> None:
        if not self._batch_running:
            self._timer_job = None
            return
        self._render_status()
        self._timer_job = self.after(1000, self._tick_timer)

    def _stop_timer(self) -> None:
        self._batch_running = False
        if self._timer_job is not None:
            self.after_cancel(self._timer_job)
            self._timer_job = None

    def _finish(self, summary: str, error: str | None) -> None:
        self._stop_timer()
        self.start_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        if error:
            self.status_var.set("未开始")
            messagebox.showerror(APP_NAME, error)
            return
        self.status_var.set("完成")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", summary)
        self._show_qc_table()

    def _clear_qc_table(self) -> None:
        for row in self.qc_table.get_children():
            self.qc_table.delete(row)

    def _show_qc_table(self) -> None:
        self._clear_qc_table()
        path = Path(getattr(self, "_output_dir", "")) / "batch_summary.tsv"
        if not path.is_file():
            return
        rows = read_qc_table(path)
        for row in rows[1:]:
            self.qc_table.insert("", "end", values=row)

    def _primer_hint(self) -> str:
        if len(self.primer_pairs) > 1:
            details = "；".join(
                f"第{index}对 {forward} / {reverse}"
                for index, (forward, reverse) in enumerate(self.primer_pairs, start=1)
            )
            return f"已从 primers.ini 读取 {len(self.primer_pairs)} 对引物。读段对匹配其中一对即保留。兼并碱基按 IUPAC 含义匹配。{details}"
        return "两条引物必须同时填写；都不填则跳过去引物。可使用兼并碱基，例如 Y、R、K。多对引物请写在程序目录的 primers.ini 中。"

    def _cancel(self) -> None:
        self.cancel_event.set()
        self._set_status("正在取消…")

    def _open_output(self) -> None:
        path = self.output_var.get().strip()
        if not path:
            messagebox.showinfo(APP_NAME, "请先选择输出目录")
            return
        folder = Path(path)
        folder.mkdir(parents=True, exist_ok=True)
        if os.name == "nt":
            os.startfile(folder)  # type: ignore[attr-defined]
        else:
            os.system(f'open "{folder}"')

    def _refresh_pairing(self) -> None:
        folder = Path(self.input_var.get().strip())
        for row in self.pair_table.get_children():
            self.pair_table.delete(row)
        if not folder.is_dir():
            self.pair_summary_var.set("配对摘要：输入文件夹不存在")
            return
        scan = scan_fastq_folder(folder)
        for sample_name, r1, r2 in self.manual_pairs:
            apply_manual_pair(scan, sample_name, r1, r2)
        self.folder_scan = scan
        lanes = set()
        chunks = set()
        libraries = 0
        for sample in scan.samples:
            sample_lanes = {pair.lane for pair in sample.pairs if pair.lane}
            lanes.update((sample.sample, lane) for lane in sample_lanes)
            chunks.update((sample.sample, pair.lane, pair.chunk) for pair in sample.pairs if pair.chunk)
            libraries += len(sample.pairs)
            self.pair_table.insert(
                "",
                "end",
                values=(
                    sample.sample,
                    len(sample_lanes) or (1 if sample.pairs else 0),
                    len(sample.r1_files),
                    len(sample.r2_files),
                    sample.status,
                ),
            )
        missing = sum(1 for sample in scan.samples for text in sample.errors if "缺少" in text)
        duplicates = sum(1 for sample in scan.samples for text in sample.errors if "多个" in text)
        self.pair_summary_var.set(
            f"配对摘要：样本 {len(scan.samples)}，双端文库 {libraries}，泳道 {len(lanes)}，"
            f"分块 {len(chunks)}，缺少配对 {missing}，重复文件 {duplicates}，"
            f"无法配对 {len(scan.unpaired_files)}，歧义 {len(scan.ambiguous_files)}"
        )
        self._validate_headers_async(scan)

    def _validate_headers_async(self, scan) -> None:
        def work():
            notes = []
            for sample in scan.samples:
                if sample.status == "ERROR" or not sample.pairs:
                    continue
                try:
                    for pair in sample.pairs:
                        _count, warnings = validate_pair(pair.r1, pair.r2, sample_name=sample.sample, mode="basic")
                        notes.extend(warnings)
                    notes.append(f"样本 {sample.sample}: 标题校验通过")
                except SampleError as exc:
                    sample.status = "ERROR"
                    notes.append(str(exc))
            text = "；".join(notes[:6]) if notes else "没有可校验的双端文件"

            def show():
                if self.folder_scan is scan:
                    self.pair_summary_var.set(self.pair_summary_var.get() + "。标题校验：" + text)
                    for item, sample in zip(self.pair_table.get_children(), scan.samples):
                        values = list(self.pair_table.item(item, "values"))
                        values[-1] = sample.status
                        self.pair_table.item(item, values=values)

            self.after(0, show)

        threading.Thread(target=work, daemon=True).start()

    def _manual_pair(self) -> None:
        folder = Path(self.input_var.get().strip())
        if not folder.is_dir():
            messagebox.showerror(APP_NAME, "请先选择输入文件夹")
            return
        dialog = tk.Toplevel(self)
        dialog.title("手动配对")
        sample_var = tk.StringVar()
        r1_var = tk.StringVar()
        r2_var = tk.StringVar()
        files = sorted(path.name for path in folder.iterdir() if path.is_file())
        ttk.Label(dialog, text="样本名").grid(row=0, column=0, padx=8, pady=4)
        ttk.Entry(dialog, textvariable=sample_var, width=40).grid(row=0, column=1, padx=8, pady=4)
        ttk.Label(dialog, text="R1 文件").grid(row=1, column=0, padx=8, pady=4)
        ttk.Combobox(dialog, textvariable=r1_var, values=files, width=38).grid(row=1, column=1, padx=8, pady=4)
        ttk.Label(dialog, text="R2 文件").grid(row=2, column=0, padx=8, pady=4)
        ttk.Combobox(dialog, textvariable=r2_var, values=files, width=38).grid(row=2, column=1, padx=8, pady=4)

        def confirm():
            sample = sample_var.get().strip()
            r1 = folder / r1_var.get().strip()
            r2 = folder / r2_var.get().strip()
            if not sample or not r1.is_file() or not r2.is_file():
                messagebox.showerror(APP_NAME, "请填写样本名并选择 R1 和 R2 文件")
                return
            try:
                validate_pair(r1, r2, sample_name=sample, mode="strict")
            except SampleError as exc:
                messagebox.showerror(APP_NAME, str(exc))
                return
            self.manual_pairs.append((sample, r1, r2))
            dialog.destroy()
            self._refresh_pairing()

        ttk.Button(dialog, text="确认", command=confirm).grid(row=3, column=1, sticky="e", padx=8, pady=8)

    def _about(self) -> None:
        messagebox.showinfo("关于", ABOUT_TEXT + f"\n版本 {__version__}")


def run_gui() -> None:
    app = App()
    app.mainloop()
