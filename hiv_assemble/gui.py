from __future__ import annotations

import os
import sys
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
from hiv_assemble.fastq.filename_parser import FASTQ_EXTENSIONS
from hiv_assemble.fastq.pairing import apply_manual_pair, scan_fastq_files, scan_fastq_folder
from hiv_assemble.input_selection import (
    DROP_REJECT,
    DROP_TARGET,
    INVALID_INPUT,
    MISSING_FILES,
    RESTORE_MISSING,
    DELETE_CONFIRM,
    DELETE_FOLDER_MODE,
    DELETE_NEED_SELECTION,
    classify_drop,
    classify_typed_input,
    file_summary,
    keep_manual_pairs,
    merge_selected_files,
    missing_files,
    remove_selected_samples,
    unique_paths,
)
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.paths import prepare_output_dir, require_input_dir
from hiv_assemble.pipeline import run_batch
from hiv_assemble.reads import validate_pair
from hiv_assemble.runtime import detect_toolchain
from hiv_assemble.summary import QC_COLUMNS, format_qc_display_row, read_qc_table
from hiv_assemble.primer_config import ensure_primer_config, load_primer_config, save_primer_config
from hiv_assemble.primers import validate_primer_pairs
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

用途：对 HIV 扩增子 Illumina 双端 reads 依次做 fastp 质控、cutadapt 引物切除、FLASH 双端合并、cd-hit-est 去冗余和 CAP3 组装，输出 contig FASTA。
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

SPACE_XS = 4
SPACE_SM = 8
SPACE_MD = 12
SPACE_LG = 16
SPACE_XL = 24

COLOR_BG = "#F4F6F8"
COLOR_SURFACE = "#FFFFFF"
COLOR_TEXT = "#1B242C"
COLOR_MUTED = "#3E4C59"
COLOR_LINE = "#C5CED6"
COLOR_ACCENT = "#1F4E79"
COLOR_ACCENT_ACTIVE = "#163A5A"
COLOR_DANGER = "#9B2C2C"
COLOR_DANGER_ACTIVE = "#7A2222"
COLOR_OK = "#1B5E20"
COLOR_WARN = "#8A5A00"
COLOR_ERROR_BG = "#F8E8E8"
COLOR_FOCUS = "#0B2540"

PAIR_EMPTY_IDLE = "选择输入文件夹或 FASTQ 文件后，这里显示样本配对。"
PAIR_EMPTY_NONE = "没有识别到可配对的 FASTQ 样本。"
SUMMARY_EMPTY = "批次尚未运行。完成后这里显示成功、失败和跳过的样本。"
QC_EMPTY_IDLE = "批次尚未运行。完成后这里显示质控汇总。"
QC_EMPTY_MISSING = "没有找到批次质控汇总文件。可打开输出目录核对 batch_summary.csv。"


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


def format_runtime_summary(tools) -> str:
    modes = {"local": "本机", "wsl": "WSL", "windows": "Windows", "cygwin": "Cygwin"}
    fastp_mode = modes.get(tools.fastp_mode, tools.fastp_mode)
    cap3_mode = modes.get(tools.cap3_mode, tools.cap3_mode)
    return (
        f"运行环境：{tools.host_arch or '未知'}；FLASH {tools.flash_version}；"
        f"fastp {tools.fastp_version}（{fastp_mode}）；"
        f"cutadapt {tools.cutadapt_version}；"
        f"cd-hit-est {tools.cdhit_version}；"
        f"CAP3 {tools.cap3_version}（{cap3_mode}）"
    )


def fastq_filetypes() -> list[tuple[str, str]]:
    # Tk on macOS maps each pattern through UTType.typeWithFilenameExtension:.
    # Compound suffixes such as fastq.gz become nil and abort the process.
    if sys.platform == "darwin":
        return [
            ("FASTQ", "*.fastq"),
            ("FQ", "*.fq"),
            ("gzip", "*.gz"),
        ]
    return [
        ("FASTQ", " ".join(f"*{ext}" for ext in FASTQ_EXTENSIONS)),
        ("所有文件", "*.*"),
    ]


class App(_BaseTk):
    def __init__(self) -> None:
        super().__init__()
        self.title(APP_NAME)
        self.geometry("1120x820")
        self.minsize(960, 680)
        self.configure(bg=COLOR_BG)
        self.cancel_event = threading.Event()
        self.worker: threading.Thread | None = None
        settings = load_settings()
        self._settings = settings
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
        self._primer_rows: list[dict] = []
        self._primer_widgets: list[tk.Widget] = []
        self.runtime_var = tk.StringVar(value="运行环境：尚未检测")
        self.status_var = tk.StringVar(value="就绪")
        self.pair_summary_var = tk.StringVar(value="配对摘要：尚未扫描")
        self.pair_empty_var = tk.StringVar(value=PAIR_EMPTY_IDLE)
        self.qc_empty_var = tk.StringVar(value=QC_EMPTY_IDLE)
        self.folder_scan = None
        self.manual_pairs: list[tuple[str, Path, Path]] = []
        self.input_mode = "folder"
        self.selected_files: list[Path] = []
        self._syncing_input = False
        self._restore_note = ""
        self._batch_running = False
        self._status_base = "就绪"
        self._status_kind = "idle"
        self._batch_started_at: float | None = None
        self._sample_started_at: float | None = None
        self._current_sample = ""
        self._timer_job: str | None = None
        self._output_dir = ""
        self._summary_is_placeholder = True
        self._run_widgets: list[tk.Widget] = []

        self._ui_family = self._choose_ui_family()
        self._apply_style()
        self._build()
        self._refresh_runtime()
        self._enable_drag_drop()
        self.after(0, self.input_entry.focus_set)

    def _choose_ui_family(self) -> str:
        available = set(self.tk.call("font", "families"))
        candidates = (
            ("Microsoft YaHei UI", "Microsoft YaHei", "Segoe UI")
            if os.name == "nt"
            else ("PingFang SC", "Hiragino Sans GB", "Songti SC")
        )
        for family in candidates:
            if family in available:
                return family
        return "TkDefaultFont"

    def _font(self, size: int = 12, weight: str = "normal") -> tuple:
        if weight == "normal":
            return (self._ui_family, size)
        return (self._ui_family, size, weight)

    def _apply_style(self) -> None:
        style = ttk.Style(self)
        available = set(style.theme_names())
        if os.name == "nt" and "vista" in available:
            style.theme_use("vista")
        elif "aqua" in available:
            style.theme_use("aqua")
        elif "clam" in available:
            style.theme_use("clam")
        self.option_add("*Font", self._font(12))
        self.option_add("*TCombobox*Listbox.Font", self._font(12))
        style.configure(".", font=self._font(12), foreground=COLOR_TEXT)
        style.configure("TFrame", background=COLOR_BG)
        style.configure("Surface.TFrame", background=COLOR_SURFACE)
        style.configure("TLabel", background=COLOR_BG, foreground=COLOR_TEXT, font=self._font(12))
        style.configure("Muted.TLabel", background=COLOR_BG, foreground=COLOR_MUTED, font=self._font(11))
        style.configure("Hint.TLabel", background=COLOR_SURFACE, foreground=COLOR_MUTED, font=self._font(11))
        style.configure("Surface.TLabel", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(12))
        style.configure("Title.TLabel", background=COLOR_BG, foreground=COLOR_TEXT, font=self._font(16, "bold"))
        style.configure("Section.TLabel", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(13, "bold"))
        style.configure("Status.TLabel", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(12, "bold"))
        style.configure("Error.TLabel", background=COLOR_SURFACE, foreground=COLOR_DANGER, font=self._font(12, "bold"))
        style.configure("Ok.TLabel", background=COLOR_SURFACE, foreground=COLOR_OK, font=self._font(12, "bold"))
        style.configure("TLabelframe", background=COLOR_SURFACE, foreground=COLOR_TEXT, bordercolor=COLOR_LINE)
        style.configure("TLabelframe.Label", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(12, "bold"))
        style.configure("TButton", font=self._font(12), padding=(SPACE_MD, SPACE_SM))
        style.configure("Primary.TButton", font=self._font(12, "bold"), padding=(SPACE_LG, SPACE_SM))
        style.configure("Danger.TButton", font=self._font(12), padding=(SPACE_MD, SPACE_SM), foreground=COLOR_DANGER)
        style.map("Danger.TButton", foreground=[("disabled", COLOR_MUTED), ("active", COLOR_DANGER_ACTIVE)])
        style.configure("TEntry", font=self._font(12), padding=SPACE_XS)
        style.configure("TCombobox", font=self._font(12), padding=SPACE_XS)
        style.configure("Treeview", font=self._font(11), rowheight=26, background=COLOR_SURFACE, fieldbackground=COLOR_SURFACE)
        style.configure("Treeview.Heading", font=self._font(11, "bold"))
        style.configure("Horizontal.TProgressbar", troughcolor=COLOR_LINE, background=COLOR_ACCENT)
        style.map("Treeview", background=[("selected", COLOR_ACCENT)], foreground=[("selected", "#FFFFFF")])

    def _build(self) -> None:
        shell = ttk.Frame(self)
        shell.pack(fill="both", expand=True)
        body = ttk.Frame(shell)
        body.pack(fill="both", expand=True)
        self.canvas = tk.Canvas(body, highlightthickness=0, bg=COLOR_BG, bd=0)
        page_scroll = ttk.Scrollbar(body, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(yscrollcommand=page_scroll.set)
        page_scroll.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)

        frm = ttk.Frame(self.canvas, padding=(SPACE_LG, SPACE_MD, SPACE_LG, SPACE_LG))
        self._page = frm
        self._page_window = self.canvas.create_window((0, 0), window=frm, anchor="nw")
        frm.bind("<Configure>", self._on_page_configure)
        self.canvas.bind("<Configure>", self._on_canvas_configure)
        self.canvas.bind("<Enter>", lambda _event: self.canvas.bind_all("<MouseWheel>", self._on_mousewheel))
        self.canvas.bind("<Leave>", lambda _event: self.canvas.unbind_all("<MouseWheel>"))

        header = ttk.Frame(frm)
        header.grid(row=0, column=0, sticky="ew", pady=(0, SPACE_MD))
        ttk.Label(header, text=APP_NAME, style="Title.TLabel").pack(side="left")
        ttk.Label(header, text=f"版本 {__version__}", style="Muted.TLabel").pack(side="left", padx=(SPACE_MD, 0), pady=(6, 0))
        ttk.Button(header, text="关于", command=self._about).pack(side="right")

        paths = ttk.LabelFrame(frm, text="输入与输出", padding=SPACE_MD)
        paths.grid(row=1, column=0, sticky="ew", pady=(0, SPACE_MD))
        ttk.Label(paths, text="输入", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.input_entry = ttk.Entry(paths, textvariable=self.input_var)
        self.input_entry.grid(row=0, column=1, sticky="ew", pady=SPACE_XS)
        self.input_browse_btn = ttk.Button(paths, text="浏览", command=self._choose_input)
        self.input_browse_btn.grid(row=0, column=2, padx=(SPACE_SM, 0), pady=SPACE_XS)
        self.input_files_btn = ttk.Button(paths, text="选择文件", command=self._choose_input_files)
        self.input_files_btn.grid(row=0, column=3, padx=(SPACE_SM, 0), pady=SPACE_XS)
        self.input_clear_btn = ttk.Button(paths, text="清空输入", command=self._clear_input)
        self.input_clear_btn.grid(row=0, column=4, padx=(SPACE_SM, 0), pady=SPACE_XS)
        self.input_label = ttk.Label(
            paths,
            text="可拖入一个输入文件夹，或一组 FASTQ 文件。已选文件时，再次选择或拖入 FASTQ 会追加。",
            style="Hint.TLabel",
        )
        self.input_label.grid(row=1, column=1, columnspan=4, sticky="w", pady=(0, SPACE_SM))
        self.input_entry.bind("<FocusOut>", self._on_input_edited)
        self.input_entry.bind("<Return>", self._on_input_edited)
        ttk.Label(paths, text="输出目录", style="Surface.TLabel").grid(row=2, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.output_entry = ttk.Entry(paths, textvariable=self.output_var)
        self.output_entry.grid(row=2, column=1, sticky="ew", pady=SPACE_XS)
        self.output_browse_btn = ttk.Button(paths, text="浏览", command=self._choose_output)
        self.output_browse_btn.grid(row=2, column=2, padx=(SPACE_SM, 0), pady=SPACE_XS)
        paths.columnconfigure(1, weight=1)

        pairing = ttk.LabelFrame(frm, text="样本配对", padding=SPACE_MD)
        pairing.grid(row=2, column=0, sticky="ew", pady=(0, SPACE_MD))
        self.pair_summary_label = ttk.Label(
            pairing,
            textvariable=self.pair_summary_var,
            style="Surface.TLabel",
            wraplength=980,
        )
        self.pair_summary_label.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, SPACE_SM))
        columns = ("sample", "lanes", "r1", "r2", "status")
        pair_wrap = ttk.Frame(pairing, style="Surface.TFrame")
        pair_wrap.grid(row=1, column=0, columnspan=2, sticky="ew")
        self.pair_table = ttk.Treeview(pair_wrap, columns=columns, show="headings", height=4)
        self.pair_table.heading("sample", text="样本", anchor="w")
        self.pair_table.heading("lanes", text="泳道数", anchor="center")
        self.pair_table.heading("r1", text="R1 文件", anchor="center")
        self.pair_table.heading("r2", text="R2 文件", anchor="center")
        self.pair_table.heading("status", text="状态", anchor="center")
        self.pair_table.column("sample", width=280, stretch=True, anchor="w")
        self.pair_table.column("lanes", width=90, stretch=False, anchor="center")
        self.pair_table.column("r1", width=100, stretch=False, anchor="center")
        self.pair_table.column("r2", width=100, stretch=False, anchor="center")
        self.pair_table.column("status", width=90, stretch=False, anchor="center")
        self.pair_table.tag_configure("ERROR", foreground=COLOR_DANGER)
        self.pair_table.tag_configure("WARNING", foreground=COLOR_WARN)
        self.pair_table.tag_configure("PASS", foreground=COLOR_OK)
        pair_scroll = ttk.Scrollbar(pair_wrap, orient="vertical", command=self.pair_table.yview)
        self.pair_table.configure(yscrollcommand=pair_scroll.set)
        self.pair_table.grid(row=0, column=0, sticky="nsew")
        pair_scroll.grid(row=0, column=1, sticky="ns")
        pair_wrap.columnconfigure(0, weight=1)
        self.pair_empty_label = ttk.Label(pairing, textvariable=self.pair_empty_var, style="Hint.TLabel")
        self.pair_empty_label.grid(row=2, column=0, columnspan=2, sticky="w", pady=(SPACE_SM, 0))
        pair_actions = ttk.Frame(pairing, style="Surface.TFrame")
        pair_actions.grid(row=3, column=0, columnspan=2, sticky="ew", pady=(SPACE_SM, 0))
        self.manual_pair_btn = ttk.Button(pair_actions, text="手动配对", command=self._manual_pair)
        self.manual_pair_btn.pack(side="left")
        self.delete_sample_btn = ttk.Button(
            pair_actions,
            text="删除样本",
            command=self._delete_samples,
            style="Danger.TButton",
        )
        self.delete_sample_btn.pack(side="right")
        pairing.columnconfigure(0, weight=1)

        advanced = ttk.LabelFrame(frm, text="高级设置", padding=SPACE_MD)
        advanced.grid(row=3, column=0, sticky="ew", pady=(0, SPACE_MD))

        flash = ttk.LabelFrame(advanced, text="FLASH", padding=SPACE_SM)
        flash.grid(row=0, column=0, sticky="nsew", padx=(0, SPACE_SM), pady=(0, SPACE_SM))
        ttk.Label(flash, text="最小重叠 -m", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.flash_min_entry = ttk.Entry(flash, textvariable=self.flash_min_var, width=10)
        self.flash_min_entry.grid(row=0, column=1, sticky="w", pady=SPACE_XS)
        ttk.Label(flash, text="最大错配比例 -x", style="Surface.TLabel").grid(row=1, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.flash_mismatch_entry = ttk.Entry(flash, textvariable=self.flash_mismatch_var, width=10)
        self.flash_mismatch_entry.grid(row=1, column=1, sticky="w", pady=SPACE_XS)

        cap3 = ttk.LabelFrame(advanced, text="CAP3", padding=SPACE_SM)
        cap3.grid(row=0, column=1, sticky="nsew", pady=(0, SPACE_SM))
        ttk.Label(cap3, text="重叠长度 -o", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.cap3_overlap_entry = ttk.Entry(cap3, textvariable=self.cap3_overlap_var, width=10)
        self.cap3_overlap_entry.grid(row=0, column=1, sticky="w", pady=SPACE_XS)
        ttk.Label(cap3, text="重叠一致性 -p", style="Surface.TLabel").grid(row=1, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.cap3_identity_entry = ttk.Entry(cap3, textvariable=self.cap3_identity_var, width=10)
        self.cap3_identity_entry.grid(row=1, column=1, sticky="w", pady=SPACE_XS)

        filters = ttk.LabelFrame(advanced, text="筛选与上限", padding=SPACE_SM)
        filters.grid(row=1, column=0, sticky="nsew", padx=(0, SPACE_SM))
        ttk.Label(filters, text="cluster 最小计数", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.min_cluster_entry = ttk.Entry(filters, textvariable=self.min_cluster_count_var, width=10)
        self.min_cluster_entry.grid(row=0, column=1, sticky="w", pady=SPACE_XS)
        ttk.Label(filters, text="组装前序列上限", style="Surface.TLabel").grid(row=1, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.max_unique_entry = ttk.Entry(filters, textvariable=self.max_unique_var, width=10)
        self.max_unique_entry.grid(row=1, column=1, sticky="w", pady=SPACE_XS)
        ttk.Label(
            filters,
            text="超过上限会失败，建议先检查扩增子多样性或过滤低质量 reads",
            style="Hint.TLabel",
            wraplength=400,
        ).grid(row=2, column=0, columnspan=2, sticky="ew", pady=(SPACE_XS, 0))

        primers = ttk.LabelFrame(advanced, text="引物", padding=SPACE_SM)
        primers.grid(row=1, column=1, sticky="nsew")
        self.primer_rows_frame = ttk.Frame(primers, style="Surface.TFrame")
        self.primer_rows_frame.grid(row=0, column=0, sticky="ew")
        self.primer_add_btn = ttk.Button(primers, text="增加引物", command=self._add_primer_row)
        self.primer_add_btn.grid(row=1, column=0, sticky="w", pady=(SPACE_SM, 0))
        self.primer_hint_var = tk.StringVar(value=self._primer_hint())
        ttk.Label(
            primers,
            textvariable=self.primer_hint_var,
            style="Hint.TLabel",
            wraplength=420,
        ).grid(row=2, column=0, sticky="ew", pady=(SPACE_XS, 0))
        primers.columnconfigure(0, weight=1)
        advanced.columnconfigure(0, weight=1)
        advanced.columnconfigure(1, weight=1)
        initial_pairs = list(self.primer_pairs) or [("", "")]
        for forward, reverse in initial_pairs:
            self._add_primer_row(forward, reverse)

        run = ttk.LabelFrame(shell, text="运行", padding=SPACE_MD)
        run.pack(fill="x", padx=SPACE_LG, pady=(0, SPACE_MD))
        btns = ttk.Frame(run, style="Surface.TFrame")
        btns.grid(row=0, column=0, sticky="ew")
        self.start_btn = tk.Button(
            btns,
            text="开始",
            command=self._start,
            font=self._font(12, "bold"),
            bg=COLOR_ACCENT,
            fg="#FFFFFF",
            activebackground=COLOR_ACCENT_ACTIVE,
            activeforeground="#FFFFFF",
            disabledforeground="#D0D7DE",
            relief="flat",
            bd=0,
            padx=SPACE_LG,
            pady=SPACE_SM,
            highlightthickness=2,
            highlightbackground=COLOR_SURFACE,
            highlightcolor=COLOR_FOCUS,
            cursor="hand2",
        )
        self.start_btn.pack(side="left")
        self.cancel_btn = ttk.Button(btns, text="取消", command=self._cancel, state="disabled")
        self.cancel_btn.pack(side="left", padx=(SPACE_XL, 0))
        self.open_output_btn = ttk.Button(btns, text="打开输出目录", command=self._open_output)
        self.open_output_btn.pack(side="right")
        self.runtime_label = ttk.Label(run, textvariable=self.runtime_var, style="Hint.TLabel", wraplength=980)
        self.runtime_label.grid(row=1, column=0, sticky="ew", pady=(SPACE_MD, SPACE_XS))
        self.status_caption = ttk.Label(run, text="状态", style="Surface.TLabel")
        self.status_caption.grid(row=2, column=0, sticky="w")
        self.status_label = ttk.Label(run, textvariable=self.status_var, style="Status.TLabel", wraplength=980)
        self.status_label.grid(row=3, column=0, sticky="ew")
        self.progress = ttk.Progressbar(run, mode="indeterminate")
        self.progress.grid(row=4, column=0, sticky="ew", pady=(SPACE_SM, 0))
        self.progress.grid_remove()
        run.columnconfigure(0, weight=1)

        results = ttk.LabelFrame(frm, text="结果", padding=SPACE_MD)
        results.grid(row=4, column=0, sticky="nsew")
        ttk.Label(results, text="批次清单", style="Section.TLabel").grid(row=0, column=0, sticky="w")
        summary_wrap = ttk.Frame(results, style="Surface.TFrame")
        summary_wrap.grid(row=1, column=0, sticky="nsew", pady=(SPACE_XS, SPACE_MD))
        self.summary = tk.Text(
            summary_wrap,
            height=8,
            wrap="word",
            font=self._font(12),
            fg=COLOR_TEXT,
            bg=COLOR_SURFACE,
            relief="solid",
            bd=1,
            highlightthickness=2,
            highlightbackground=COLOR_LINE,
            highlightcolor=COLOR_FOCUS,
            padx=SPACE_SM,
            pady=SPACE_SM,
        )
        summary_scroll = ttk.Scrollbar(summary_wrap, orient="vertical", command=self.summary.yview)
        self.summary.configure(yscrollcommand=summary_scroll.set)
        self.summary.grid(row=0, column=0, sticky="nsew")
        summary_scroll.grid(row=0, column=1, sticky="ns")
        summary_wrap.columnconfigure(0, weight=1)
        summary_wrap.rowconfigure(0, weight=1)
        self._show_summary_placeholder()

        ttk.Label(results, text="批次质控汇总", style="Section.TLabel").grid(row=2, column=0, sticky="w")
        qc_frame = ttk.Frame(results, style="Surface.TFrame")
        qc_frame.grid(row=3, column=0, sticky="nsew", pady=(SPACE_XS, 0))
        qc_columns = tuple(key for key, _title in QC_COLUMNS)
        self.qc_table = ttk.Treeview(qc_frame, columns=qc_columns, show="headings", height=6)
        qc_widths = {
            "sample": 110,
            "raw_pairs": 130,
            "clean_reads": 110,
            "primer_pairs": 150,
            "merged": 120,
            "unique": 150,
            "filtered": 150,
            "contigs": 90,
            "status_text": 80,
            "note": 260,
        }
        for key, title in QC_COLUMNS:
            self.qc_table.heading(key, text=title)
            self.qc_table.column(key, width=qc_widths[key], stretch=False)
        self.qc_table.tag_configure("failed", foreground=COLOR_DANGER)
        self.qc_table.tag_configure("success", foreground=COLOR_OK)
        self.qc_table.tag_configure("skipped", foreground=COLOR_WARN)
        self.qc_table.tag_configure("not_run", foreground=COLOR_MUTED)
        qc_scroll_x = ttk.Scrollbar(qc_frame, orient="horizontal", command=self.qc_table.xview)
        qc_scroll_y = ttk.Scrollbar(qc_frame, orient="vertical", command=self.qc_table.yview)
        self.qc_table.configure(xscrollcommand=qc_scroll_x.set, yscrollcommand=qc_scroll_y.set)
        self.qc_table.grid(row=0, column=0, sticky="nsew")
        qc_scroll_y.grid(row=0, column=1, sticky="ns")
        qc_scroll_x.grid(row=1, column=0, sticky="ew")
        qc_frame.columnconfigure(0, weight=1)
        qc_frame.rowconfigure(0, weight=1)
        self.qc_empty_label = ttk.Label(results, textvariable=self.qc_empty_var, style="Hint.TLabel")
        self.qc_empty_label.grid(row=4, column=0, sticky="w", pady=(SPACE_SM, 0))
        results.columnconfigure(0, weight=1)
        results.rowconfigure(1, weight=1)
        results.rowconfigure(3, weight=1)

        frm.columnconfigure(0, weight=1)
        frm.rowconfigure(4, weight=1)

        self._run_widgets = [
            self.input_entry,
            self.output_entry,
            self.input_browse_btn,
            self.input_files_btn,
            self.input_clear_btn,
            self.output_browse_btn,
            self.manual_pair_btn,
            self.delete_sample_btn,
            self.flash_min_entry,
            self.flash_mismatch_entry,
            self.cap3_overlap_entry,
            self.cap3_identity_entry,
            self.min_cluster_entry,
            self.max_unique_entry,
            self.primer_add_btn,
        ]
        self._run_widgets.extend(self._primer_widgets)
        self.protocol("WM_DELETE_WINDOW", self._on_close)
        self._restore_input(self._settings)
        if self._restore_note:
            self._set_status(self._restore_note)
            self._set_status_kind("error")
            self._set_pair_empty(self._restore_note)
        elif self.input_mode == "files" or self.input_var.get().strip():
            self._refresh_pairing()
        else:
            self._set_pair_empty(PAIR_EMPTY_IDLE)

    def _on_page_configure(self, _event=None) -> None:
        self.canvas.configure(scrollregion=self.canvas.bbox("all"))

    def _on_canvas_configure(self, event) -> None:
        self.canvas.itemconfigure(self._page_window, width=event.width)
        wrap = max(480, event.width - 80)
        self.pair_summary_label.configure(wraplength=wrap)
        self.runtime_label.configure(wraplength=wrap)
        self.status_label.configure(wraplength=wrap)

    def _on_mousewheel(self, event) -> None:
        if os.name == "nt":
            self.canvas.yview_scroll(int(-event.delta / 120), "units")
        else:
            self.canvas.yview_scroll(int(-event.delta), "units")

    def _set_pair_empty(self, text: str | None) -> None:
        if text:
            self.pair_empty_var.set(text)
            self.pair_empty_label.grid()
        else:
            self.pair_empty_label.grid_remove()

    def _set_qc_empty(self, text: str | None) -> None:
        if text:
            self.qc_empty_var.set(text)
            self.qc_empty_label.grid()
        else:
            self.qc_empty_label.grid_remove()

    def _show_summary_placeholder(self) -> None:
        self.summary.configure(state="normal")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", SUMMARY_EMPTY)
        self.summary.configure(fg=COLOR_MUTED)
        self._summary_is_placeholder = True

    def _set_status_kind(self, kind: str) -> None:
        self._status_kind = kind
        styles = {
            "idle": "Status.TLabel",
            "running": "Status.TLabel",
            "ok": "Ok.TLabel",
            "error": "Error.TLabel",
        }
        self.status_label.configure(style=styles.get(kind, "Status.TLabel"))

    def _set_running_ui(self, running: bool) -> None:
        entry_state = "disabled" if running else "normal"
        for widget in self._run_widgets:
            widget.configure(state=entry_state)
        if running:
            self.start_btn.configure(state="disabled")
            self.cancel_btn.configure(state="normal")
            self.progress.grid()
            self.progress.start(12)
        else:
            self.start_btn.configure(state="normal")
            self.cancel_btn.configure(state="disabled")
            self.progress.stop()
            self.progress.grid_remove()

    def _choose_input(self) -> None:
        path = filedialog.askdirectory(title="选择输入文件夹")
        if path:
            self._set_input_dir(path)

    def _choose_input_files(self) -> None:
        paths = filedialog.askopenfilenames(
            title="选择 FASTQ 文件",
            filetypes=fastq_filetypes(),
        )
        if paths:
            self._accept_input_files([Path(path) for path in paths])

    def _set_input_dir(self, path: str) -> None:
        self.input_mode = "folder"
        self.selected_files = []
        self._syncing_input = True
        self.input_var.set(path)
        self._syncing_input = False
        self.manual_pairs = []
        self._refresh_pairing()

    def _set_input_files(self, paths: list[Path]) -> None:
        files = unique_paths(paths)
        self.input_mode = "files"
        self.selected_files = files
        self._syncing_input = True
        self.input_var.set(file_summary(len(files)))
        self._syncing_input = False
        self.manual_pairs = []
        self._refresh_pairing()

    def _accept_input_files(self, paths: list[Path]) -> None:
        if self.input_mode == "files" and self.selected_files:
            files = merge_selected_files(self.selected_files, paths)
            kept = []
            selected = {path.resolve() if path.exists() else path for path in files}
            for sample, r1, r2 in self.manual_pairs:
                left = r1.resolve() if r1.exists() else r1
                right = r2.resolve() if r2.exists() else r2
                if left in selected and right in selected:
                    kept.append((sample, r1, r2))
            self.input_mode = "files"
            self.selected_files = files
            self._syncing_input = True
            self.input_var.set(file_summary(len(files)))
            self._syncing_input = False
            self.manual_pairs = kept
            self._refresh_pairing()
            return
        self._set_input_files(paths)

    def _clear_input(self) -> None:
        if self._batch_running:
            return
        self.input_mode = "folder"
        self.selected_files = []
        self.manual_pairs = []
        self.folder_scan = None
        self._syncing_input = True
        self.input_var.set("")
        self._syncing_input = False
        self._refresh_pairing()

    def _on_input_edited(self, _event=None) -> None:
        if self._syncing_input or self._batch_running:
            return
        raw = self.input_var.get().strip()
        if self.input_mode == "files" and raw == file_summary(len(self.selected_files)):
            return
        kind, path = classify_typed_input(raw)
        if kind == "empty":
            self.input_mode = "folder"
            self.selected_files = []
            self.manual_pairs = []
            self._refresh_pairing()
            return
        if kind == "folder" and path is not None:
            self._set_input_dir(str(path))
            return
        if kind == "files" and path is not None:
            self._set_input_files([path])
            return
        self.input_mode = "folder"
        self.selected_files = []
        self.folder_scan = None
        self.pair_summary_var.set("配对摘要：输入无效")
        self._set_pair_empty(INVALID_INPUT)

    def _restore_input(self, settings: dict) -> None:
        saved_files = [Path(item) for item in settings.get("input_files") or [] if item]
        if saved_files:
            if missing_files(saved_files):
                self.input_mode = "folder"
                self.selected_files = []
                self._syncing_input = True
                self.input_var.set("")
                self._syncing_input = False
                self._restore_note = RESTORE_MISSING
                return
            self._set_input_files(saved_files)
            return
        saved_dir = str(settings.get("input_dir", "")).strip()
        if saved_dir:
            self._set_input_dir(saved_dir)

    def _persist_settings(self) -> None:
        options = None
        try:
            options = AnalysisOptions(
                max_unique=int(self.max_unique_var.get().strip()),
                min_cluster_count=int(self.min_cluster_count_var.get().strip()),
                flash_min_overlap=int(self.flash_min_var.get().strip()),
                flash_max_mismatch=float(self.flash_mismatch_var.get().strip()),
                cap3_overlap=int(self.cap3_overlap_var.get().strip()),
                cap3_identity=int(self.cap3_identity_var.get().strip()),
                primer_pairs=self._raw_primer_pairs(),
            )
        except ValueError:
            options = AnalysisOptions()
        input_dir = "" if self.input_mode == "files" else self.input_var.get().strip()
        input_files = [str(path) for path in self.selected_files] if self.input_mode == "files" else []
        save_settings(input_dir, self.output_var.get().strip(), options, input_files=input_files)

    def _on_close(self) -> None:
        pairs = self._validated_primer_pairs()
        if pairs is None:
            return
        try:
            save_primer_config(pairs)
        except OSError as exc:
            messagebox.showerror(APP_NAME, f"无法写入引物配置文件: {exc}")
            return
        self.primer_pairs = pairs
        self._persist_settings()
        self.destroy()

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
        if not target_ok:
            messagebox.showinfo(APP_NAME, DROP_TARGET)
            return
        kind, payload, error = classify_drop(paths)
        if error or payload is None:
            messagebox.showinfo(APP_NAME, error or DROP_REJECT)
            return
        if kind == "folder":
            self._set_input_dir(str(payload))
            return
        self._accept_input_files(list(payload))

    def _choose_output(self) -> None:
        path = filedialog.askdirectory(title="选择输出目录")
        if path:
            self.output_var.set(path)

    def _refresh_runtime(self) -> None:
        try:
            tools = detect_toolchain()
            self.runtime_var.set(format_runtime_summary(tools))
            self.runtime_label.configure(style="Hint.TLabel")
        except BatchError as exc:
            self.runtime_var.set(f"运行环境：{exc}")
            self.runtime_label.configure(style="Error.TLabel")

    def _read_options(self) -> AnalysisOptions | None:
        try:
            options = AnalysisOptions(
                max_unique=int(self.max_unique_var.get().strip()),
                min_cluster_count=int(self.min_cluster_count_var.get().strip()),
                flash_min_overlap=int(self.flash_min_var.get().strip()),
                flash_max_mismatch=float(self.flash_mismatch_var.get().strip()),
                cap3_overlap=int(self.cap3_overlap_var.get().strip()),
                cap3_identity=int(self.cap3_identity_var.get().strip()),
                primer_pairs=self._raw_primer_pairs(),
            )
            options.validate()
        except ValueError:
            self._set_status("高级设置、序列上限和 cluster 最小计数必须是数字")
            self._set_status_kind("error")
            messagebox.showerror(APP_NAME, "高级设置、序列上限和 cluster 最小计数必须是数字")
            return None
        except BatchError as exc:
            self._set_status(str(exc))
            self._set_status_kind("error")
            messagebox.showerror(APP_NAME, str(exc))
            return None
        return options

    def _start(self) -> None:
        self._on_input_edited()
        output_dir = self.output_var.get().strip()
        options = self._read_options()
        if options is None:
            return
        if (self.input_mode != "files" and not self.input_var.get().strip()) or not output_dir:
            self._set_status("请选择输入和输出目录")
            self._set_status_kind("error")
            messagebox.showerror(APP_NAME, "请选择输入和输出目录")
            return
        input_dir = ""
        input_files: list[Path] | None = None
        try:
            if self.input_mode == "files":
                absent = missing_files(self.selected_files)
                if absent:
                    raise BatchError(MISSING_FILES.format(names="、".join(path.name for path in absent)))
                if not self.selected_files:
                    raise BatchError(INVALID_INPUT)
                input_files = list(self.selected_files)
            else:
                kind, path = classify_typed_input(self.input_var.get())
                if kind == "folder" and path is not None:
                    input_dir = str(require_input_dir(path))
                elif kind == "files" and path is not None:
                    input_files = [path]
                    self._set_input_files(input_files)
                else:
                    raise BatchError(INVALID_INPUT)
            output_dir = str(prepare_output_dir(output_dir))
            detect_toolchain()
        except BatchError as exc:
            self._set_status(str(exc))
            self._set_status_kind("error")
            messagebox.showerror(APP_NAME, str(exc))
            return

        try:
            save_primer_config(options.primer_pairs)
        except OSError as exc:
            self._set_status(f"无法写入引物配置文件: {exc}")
            self._set_status_kind("error")
            messagebox.showerror(APP_NAME, f"无法写入引物配置文件: {exc}")
            return
        self.primer_pairs = list(options.primer_pairs)

        self._refresh_pairing()
        overwrite = False
        if self.folder_scan is not None and any(
            (Path(output_dir) / sample.sample).exists() for sample in self.folder_scan.samples
        ):
            overwrite = bool(
                messagebox.askyesno(APP_NAME, "输出目录中已有样本结果。是否按当前参数重新分析并覆盖？")
            )

        self.cancel_event.clear()
        self._set_running_ui(True)
        self.summary.configure(state="normal", fg=COLOR_TEXT)
        self.summary.delete("1.0", "end")
        self._summary_is_placeholder = False
        self._clear_qc_table()
        self._set_qc_empty("正在运行。完成后这里显示质控汇总。")
        self._output_dir = output_dir
        self._batch_running = True
        self._batch_started_at = time.monotonic()
        self._sample_started_at = None
        self._current_sample = ""
        self._set_status_kind("running")
        self._set_status("开始")
        self._tick_timer()
        self.worker = threading.Thread(
            target=self._run,
            args=(input_dir, output_dir, options, input_files, overwrite),
            daemon=True,
        )
        self.worker.start()

    def _run(
        self,
        input_dir: str,
        output_dir: str,
        options: AnalysisOptions,
        input_files: list[Path] | None = None,
        overwrite: bool = False,
    ) -> None:
        def progress(sample, step, index, total, runtime):
            text = f"{step}"
            if sample:
                text = f"样本 {sample}（{index + 1}/{total}）：{step}"
            self.after(0, lambda s=sample, t=text: self._update_progress(s, t))

        try:
            summary = run_batch(
                Path(input_dir) if input_dir else None,
                Path(output_dir),
                overwrite=overwrite,
                progress=progress,
                cancel_event=self.cancel_event,
                options=options,
                manual_pairs=list(self.manual_pairs),
                input_files=input_files,
            )
            save_settings(
                input_dir,
                output_dir,
                options,
                input_files=[str(path) for path in input_files] if input_files else [],
            )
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
        self._set_running_ui(False)
        if error:
            self.status_var.set(error)
            self._status_base = error
            self._set_status_kind("error")
            self._show_summary_placeholder()
            self._set_qc_empty(QC_EMPTY_IDLE)
            messagebox.showerror(APP_NAME, error)
            return
        self.status_var.set("完成")
        self._status_base = "完成"
        self._set_status_kind("ok")
        self.summary.configure(state="normal", fg=COLOR_TEXT)
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", summary)
        self._summary_is_placeholder = False
        self._show_qc_table()

    def _clear_qc_table(self) -> None:
        for row in self.qc_table.get_children():
            self.qc_table.delete(row)

    def _show_qc_table(self) -> None:
        self._clear_qc_table()
        path = Path(getattr(self, "_output_dir", "")) / "batch_summary.csv"
        if not path.is_file():
            self._set_qc_empty(QC_EMPTY_MISSING)
            return
        rows = read_qc_table(path)
        headers = rows[0] if rows else []
        for row in rows[1:]:
            status = row[8] if len(row) > 8 else ""
            tags = (status,) if status in {"success", "failed", "skipped", "not_run"} else ()
            self.qc_table.insert("", "end", values=format_qc_display_row(headers, row), tags=tags)
        if self.qc_table.get_children():
            self._set_qc_empty(None)
        else:
            self._set_qc_empty("质控汇总是空的。可打开输出目录核对 batch_summary.csv。")

    def _primer_hint(self) -> str:
        return "每一对都必须同时填写正向引物和反向引物。全部留空则跳过去引物。可使用兼并碱基，例如 Y、R、K。read pairs 匹配其中一对即保留，并按列表靠前的一对切除。"

    def _raw_primer_pairs(self) -> list[tuple[str, str]]:
        return [(row["forward"].get(), row["reverse"].get()) for row in self._primer_rows]

    def _validated_primer_pairs(self) -> list[tuple[str, str]] | None:
        try:
            return validate_primer_pairs(self._raw_primer_pairs())
        except BatchError as exc:
            self._set_status(str(exc))
            self._set_status_kind("error")
            messagebox.showerror(APP_NAME, str(exc))
            return None

    def _refresh_primer_widgets(self) -> None:
        self._primer_widgets = []
        for row in self._primer_rows:
            self._primer_widgets.extend([row["forward_entry"], row["reverse_entry"], row["delete_btn"]])
        self._run_widgets = [widget for widget in self._run_widgets if widget not in getattr(self, "_old_primer_widgets", [])]
        self._old_primer_widgets = list(self._primer_widgets)
        self._run_widgets.extend(self._primer_widgets)
        for index, row in enumerate(self._primer_rows, start=1):
            row["label"].configure(text=f"第{index}对")

    def _add_primer_row(self, forward: str = "", reverse: str = "") -> None:
        if self._batch_running:
            return
        row_frame = ttk.Frame(self.primer_rows_frame, style="Surface.TFrame")
        row_frame.pack(fill="x", pady=SPACE_XS)
        label = ttk.Label(row_frame, text="", style="Surface.TLabel")
        label.grid(row=0, column=0, rowspan=2, sticky="nw", padx=(0, SPACE_SM))
        ttk.Label(row_frame, text="正向引物", style="Surface.TLabel").grid(row=0, column=1, sticky="w", padx=(0, SPACE_SM))
        forward_var = tk.StringVar(value=forward)
        forward_entry = ttk.Entry(row_frame, textvariable=forward_var, width=28)
        forward_entry.grid(row=0, column=2, sticky="ew", pady=SPACE_XS)
        ttk.Label(row_frame, text="反向引物", style="Surface.TLabel").grid(row=1, column=1, sticky="w", padx=(0, SPACE_SM))
        reverse_var = tk.StringVar(value=reverse)
        reverse_entry = ttk.Entry(row_frame, textvariable=reverse_var, width=28)
        reverse_entry.grid(row=1, column=2, sticky="ew", pady=SPACE_XS)
        delete_btn = ttk.Button(row_frame, text="删除", command=lambda frame=row_frame: self._delete_primer_row(frame))
        delete_btn.grid(row=0, column=3, rowspan=2, padx=(SPACE_SM, 0))
        row_frame.columnconfigure(2, weight=1)
        self._primer_rows.append(
            {
                "frame": row_frame,
                "label": label,
                "forward": forward_var,
                "reverse": reverse_var,
                "forward_entry": forward_entry,
                "reverse_entry": reverse_entry,
                "delete_btn": delete_btn,
            }
        )
        self._refresh_primer_widgets()

    def _delete_primer_row(self, frame: ttk.Frame) -> None:
        if self._batch_running:
            return
        self._primer_rows = [row for row in self._primer_rows if row["frame"] is not frame]
        frame.destroy()
        if not self._primer_rows:
            self._add_primer_row()
            return
        self._refresh_primer_widgets()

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
        raw = self.input_var.get().strip()
        for row in self.pair_table.get_children():
            self.pair_table.delete(row)
        if self.input_mode == "files":
            if not self.selected_files:
                self.pair_summary_var.set("配对摘要：尚未扫描")
                self._set_pair_empty(PAIR_EMPTY_IDLE)
                return
            absent = missing_files(self.selected_files)
            if absent:
                self.pair_summary_var.set("配对摘要：选中的 FASTQ 文件不存在")
                self._set_pair_empty(MISSING_FILES.format(names="、".join(path.name for path in absent)))
                return
            scan = scan_fastq_files(self.selected_files)
        else:
            if not raw:
                self.pair_summary_var.set("配对摘要：尚未扫描")
                self._set_pair_empty(PAIR_EMPTY_IDLE)
                return
            folder = Path(raw)
            if not folder.is_dir():
                self.pair_summary_var.set("配对摘要：输入无效")
                self._set_pair_empty(INVALID_INPUT)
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
                tags=(sample.status,),
            )
        missing = sum(1 for sample in scan.samples for text in sample.errors if "缺少" in text)
        duplicates = sum(1 for sample in scan.samples for text in sample.errors if "多个" in text)
        self.pair_summary_var.set(
            f"配对摘要：样本 {len(scan.samples)}，双端文库 {libraries}，泳道 {len(lanes)}，"
            f"分块 {len(chunks)}，缺少配对 {missing}，重复文件 {duplicates}，"
            f"无法配对 {len(scan.unpaired_files)}，歧义 {len(scan.ambiguous_files)}"
        )
        if scan.samples:
            self._set_pair_empty(None)
        else:
            self._set_pair_empty(PAIR_EMPTY_NONE)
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
                        self.pair_table.item(item, values=values, tags=(sample.status,))

            self.after(0, show)

        threading.Thread(target=work, daemon=True).start()

    def _delete_samples(self) -> None:
        if self._batch_running:
            return
        if self.input_mode != "files":
            messagebox.showinfo(APP_NAME, DELETE_FOLDER_MODE)
            return
        selected = self.pair_table.selection()
        if not selected:
            messagebox.showinfo(APP_NAME, DELETE_NEED_SELECTION)
            return
        if not messagebox.askyesno(APP_NAME, DELETE_CONFIRM):
            return
        names = [str(self.pair_table.item(item, "values")[0]) for item in selected]
        scan = self.folder_scan
        if scan is None:
            return
        remaining = remove_selected_samples(self.selected_files, scan, names)
        if not remaining:
            self._clear_input()
            return
        self.selected_files = remaining
        self.manual_pairs = keep_manual_pairs(self.manual_pairs, remaining, names)
        self._syncing_input = True
        self.input_var.set(file_summary(len(remaining)))
        self._syncing_input = False
        self._refresh_pairing()

    def _manual_pair(self) -> None:
        if self.input_mode == "files":
            if not self.selected_files:
                messagebox.showerror(APP_NAME, "请先选择 FASTQ 文件")
                return
            file_map = {str(path): path for path in self.selected_files}
            files = sorted(file_map)
        else:
            raw = self.input_var.get().strip()
            folder = Path(raw)
            if not raw or not folder.is_dir():
                messagebox.showerror(APP_NAME, "请先选择输入文件夹或 FASTQ 文件")
                return
            file_map = {path.name: path for path in folder.iterdir() if path.is_file()}
            files = sorted(file_map)
        dialog = tk.Toplevel(self)
        dialog.title("手动配对")
        dialog.transient(self)
        dialog.resizable(False, False)
        dialog.configure(bg=COLOR_BG)
        body = ttk.Frame(dialog, padding=SPACE_LG)
        body.pack(fill="both", expand=True)
        sample_var = tk.StringVar()
        r1_var = tk.StringVar()
        r2_var = tk.StringVar()
        ttk.Label(body, text="样本名").grid(row=0, column=0, sticky="w", pady=SPACE_XS)
        sample_entry = ttk.Entry(body, textvariable=sample_var, width=40)
        sample_entry.grid(row=0, column=1, sticky="ew", padx=(SPACE_SM, 0), pady=SPACE_XS)
        ttk.Label(body, text="R1 文件").grid(row=1, column=0, sticky="w", pady=SPACE_XS)
        ttk.Combobox(body, textvariable=r1_var, values=files, width=38).grid(
            row=1, column=1, sticky="ew", padx=(SPACE_SM, 0), pady=SPACE_XS
        )
        ttk.Label(body, text="R2 文件").grid(row=2, column=0, sticky="w", pady=SPACE_XS)
        ttk.Combobox(body, textvariable=r2_var, values=files, width=38).grid(
            row=2, column=1, sticky="ew", padx=(SPACE_SM, 0), pady=SPACE_XS
        )
        actions = ttk.Frame(body)
        actions.grid(row=3, column=0, columnspan=2, sticky="e", pady=(SPACE_MD, 0))

        def confirm():
            sample = sample_var.get().strip()
            r1 = file_map.get(r1_var.get().strip())
            r2 = file_map.get(r2_var.get().strip())
            if not sample or r1 is None or r2 is None or not r1.is_file() or not r2.is_file():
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

        ttk.Button(actions, text="取消", command=dialog.destroy).pack(side="right")
        ttk.Button(actions, text="确认", command=confirm).pack(side="right", padx=(0, SPACE_SM))
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        dialog.grab_set()
        sample_entry.focus_set()
        dialog.wait_window()

    def _about(self) -> None:
        dialog = tk.Toplevel(self)
        dialog.title("关于")
        dialog.transient(self)
        dialog.geometry("640x560")
        dialog.minsize(480, 360)
        dialog.configure(bg=COLOR_BG)
        body = ttk.Frame(dialog, padding=SPACE_LG)
        body.pack(fill="both", expand=True)
        text = tk.Text(
            body,
            wrap="word",
            font=self._font(12),
            fg=COLOR_TEXT,
            bg=COLOR_SURFACE,
            relief="solid",
            bd=1,
            highlightthickness=2,
            highlightbackground=COLOR_LINE,
            highlightcolor=COLOR_FOCUS,
            padx=SPACE_SM,
            pady=SPACE_SM,
        )
        scroll = ttk.Scrollbar(body, orient="vertical", command=text.yview)
        text.configure(yscrollcommand=scroll.set)
        text.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        text.insert("1.0", ABOUT_TEXT + f"\n版本 {__version__}")
        text.configure(state="disabled")
        footer = ttk.Frame(dialog, padding=(SPACE_LG, 0, SPACE_LG, SPACE_LG))
        footer.pack(fill="x")
        ttk.Button(footer, text="关闭", command=dialog.destroy).pack(side="right")
        dialog.bind("<Escape>", lambda _event: dialog.destroy())
        dialog.grab_set()
        dialog.focus_set()


def run_gui() -> None:
    app = App()
    app.mainloop()
