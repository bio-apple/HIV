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
from hiv_assemble.input_dialog import choose_input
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
from hiv_assemble.paths import (
    default_batch_name,
    gui_artifact_dir,
    gui_open_dir,
    gui_write_dir,
    prepare_output_dir,
    require_input_dir,
    validate_batch_name,
)
from hiv_assemble.pipeline import run_batch
from hiv_assemble.reads import validate_pair
from hiv_assemble.runtime import detect_toolchain
from hiv_assemble.summary import (
    QC_COLUMNS,
    default_overview_record,
    format_qc_display_row,
    list_analysis_records,
    overview_totals,
    read_overview_sample_rows,
    read_qc_table,
)
from hiv_assemble.primer_config import ensure_primer_config, load_primer_config, save_primer_config
from hiv_assemble.settings import load_settings, save_analysis_params, save_settings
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

用途：对 HIV 扩增子 Illumina 双端 reads 依次做 fastp 质控、cutadapt 引物切除、FLASH 双端合并和 cd-hit-est 去冗余。CAP 引物对应的 reads 再做 CAP3 组装，输出 contig FASTA。NCAP 引物对应的 reads 做到代表序列筛选后停止。
默认只把 cluster 计数达到 10 的代表序列交给后续步骤。CAP3 默认重叠长度下限为 40，重叠一致性为 90。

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
COLOR_NAV = "#E8EEF3"

PAIR_EMPTY_IDLE = "选择输入文件夹或 FASTQ 文件后，这里显示样本配对。"
PAIR_EMPTY_NONE = "没有识别到可配对的 FASTQ 样本。"
SUMMARY_EMPTY = "批次尚未运行。完成后这里显示成功、失败和跳过的样本。"
QC_EMPTY_IDLE = "批次尚未运行。完成后这里显示质控汇总。"
QC_EMPTY_MISSING = "没有找到批次质控汇总文件。可打开输出目录核对 batch_summary.csv。"
LOG_EMPTY = "当前批次还没有 batch.log。"
HISTORY_EMPTY = "当前输出目录还没有历史分析记录。"
HISTORY_NEED_OUTPUT = "请先在系统设置中选择输出目录。"
OVERVIEW_SAMPLE_EMPTY = "当前输出目录还没有历史分析记录。"
OVERVIEW_SAMPLE_NEED_OUTPUT = "请先在系统设置中选择输出目录。"
OVERVIEW_SAMPLE_NEED_SELECTION = "请先选择一条历史分析记录。"
UNPAIRED_EMPTY = "没有无法配对文件。"
AMBIGUOUS_EMPTY = "没有无法确定方向的文件。"
UNSAVED_PARAMS = "分析参数尚未保存"
EDIT_BEFORE_START = "请先保存或取消分析参数的修改"

PAGES = (
    ("overview", "项目概览"),
    ("import", "数据导入"),
    ("samples", "样本管理"),
    ("run", "运行分析"),
    ("results", "结果查看"),
    ("log", "分析日志"),
    ("settings", "系统设置"),
    ("about", "关于"),
)
PIPELINE_STEPS = (
    "核对 reads",
    "质量控制",
    "去引物",
    "FLASH 合并",
    "去掉短于 500 bp 的合并 reads",
    "去冗余",
    "筛选代表序列",
    "CAP3 组装",
)
PIPELINE_STEPS_SPLIT = (
    "核对 reads",
    "质量控制",
    "去引物",
    "CAP：FLASH 合并",
    "CAP：去掉短于 500 bp 的合并 reads",
    "CAP：去冗余",
    "CAP：筛选代表序列",
    "CAP：CAP3 组装",
    "NCAP：FLASH 合并",
    "NCAP：去掉短于 500 bp 的合并 reads",
    "NCAP：去冗余",
    "NCAP：筛选代表序列",
)
PAIR_STATUS_TEXT = {"PASS": "通过", "WARNING": "警告", "ERROR": "错误"}
HEADER_STATUS = {
    "idle": "就绪",
    "running": "运行中",
    "ok": "完成",
    "error": "失败",
}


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


def pair_status_text(status: str) -> str:
    return PAIR_STATUS_TEXT.get(status, status)


def header_status_text(kind: str) -> str:
    return HEADER_STATUS.get(kind, HEADER_STATUS["idle"])


def ask_unsaved_params(parent: tk.Misc) -> str:
    result = {"value": "stay"}
    dialog = tk.Toplevel(parent)
    dialog.title(APP_NAME)
    dialog.transient(parent)
    dialog.resizable(False, False)
    dialog.configure(bg=COLOR_BG)
    body = ttk.Frame(dialog, padding=SPACE_LG)
    body.pack(fill="both", expand=True)
    ttk.Label(body, text=UNSAVED_PARAMS).pack(anchor="w")
    actions = ttk.Frame(body)
    actions.pack(fill="x", pady=(SPACE_MD, 0))

    def choose(value: str) -> None:
        result["value"] = value
        dialog.destroy()

    ttk.Button(actions, text="留下", command=lambda: choose("stay")).pack(side="right")
    ttk.Button(actions, text="放弃", command=lambda: choose("discard")).pack(side="right", padx=(0, SPACE_SM))
    ttk.Button(actions, text="保存", command=lambda: choose("save")).pack(side="right", padx=(0, SPACE_SM))
    dialog.protocol("WM_DELETE_WINDOW", lambda: choose("stay"))
    dialog.grab_set()
    parent.wait_window(dialog)
    return result["value"]


class App(_BaseTk):
    def __init__(self) -> None:
        super().__init__()
        self.title(APP_NAME)
        self.geometry("1280x820")
        self.minsize(1100, 680)
        self.configure(bg=COLOR_BG)
        self.cancel_event = threading.Event()
        self.worker: threading.Thread | None = None
        settings = load_settings()
        self._settings = settings
        self.primer_pairs: list = []
        forward_primer = settings.get("forward_primer", "")
        reverse_primer = settings.get("reverse_primer", "")
        try:
            ensure_primer_config()
            self.primer_pairs = load_primer_config()
            if self.primer_pairs:
                forward_primer, reverse_primer = self.primer_pairs[0].forward, self.primer_pairs[0].reverse
            else:
                forward_primer, reverse_primer = "", ""
        except BatchError as exc:
            self._primer_load_error = str(exc)
        else:
            self._primer_load_error = ""

        self.input_var = tk.StringVar(value=settings.get("input_dir", ""))
        self.output_var = tk.StringVar(value=settings.get("output_dir", ""))
        self.batch_name_var = tk.StringVar(value=settings.get("batch_name", ""))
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
        self.header_status_var = tk.StringVar(value="就绪")
        self.status_var = tk.StringVar(value="就绪")
        self.pair_summary_var = tk.StringVar(value="配对摘要：尚未扫描")
        self.pair_empty_var = tk.StringVar(value=PAIR_EMPTY_IDLE)
        self.qc_empty_var = tk.StringVar(value=QC_EMPTY_IDLE)
        self.overview_input_var = tk.StringVar(value="输入：尚未选择")
        self.overview_output_var = tk.StringVar(value="输出目录：尚未选择")
        self.overview_batch_var = tk.StringVar(value="批次名：尚未填写")
        self.overview_write_var = tk.StringVar(value="实际写入路径：尚未选择")
        self.overview_samples_var = tk.StringVar(value="样本：尚未扫描")
        self.overview_pair_var = tk.StringVar(value="配对问题：无")
        self.overview_run_var = tk.StringVar(value="上次运行：尚无结果")
        self.overview_stat_vars = {
            "batches": tk.StringVar(value="—"),
            "samples": tk.StringVar(value="—"),
            "success": tk.StringVar(value="—"),
            "failed": tk.StringVar(value="—"),
        }
        self.overview_selected_batch_var = tk.StringVar(value="")
        self.history_empty_var = tk.StringVar(value=HISTORY_NEED_OUTPUT)
        self.overview_sample_empty_var = tk.StringVar(value=OVERVIEW_SAMPLE_NEED_OUTPUT)
        self.batch_progress_var = tk.StringVar(value="批次进度：尚未开始")
        self.sample_progress_var = tk.StringVar(value="当前样本：尚未开始")
        self.unpaired_var = tk.StringVar(value=UNPAIRED_EMPTY)
        self.ambiguous_var = tk.StringVar(value=AMBIGUOUS_EMPTY)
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
        self._current_step = ""
        self._batch_index = 0
        self._batch_total = 0
        self._timer_job: str | None = None
        self._log_job: str | None = None
        self._close_job: str | None = None
        self._closing = False
        self._output_dir = ""
        self._summary_is_placeholder = True
        self._trim_primers = bool(self.primer_pairs)
        self._params_editing = True
        self._saved_params: dict | None = None
        self._run_widgets: list[tk.Widget] = []
        self._pages: dict[str, ttk.Frame] = {}
        self._nav_buttons: dict[str, tk.Button] = {}
        self._current_page = "overview"
        self._step_labels: dict[str, ttk.Label] = {}
        self._step_states: dict[str, str] = {}

        self._ui_family = self._choose_ui_family()
        self._apply_style()
        self._build()
        self._refresh_runtime()
        self._enable_drag_drop()
        self.output_var.trace_add("write", lambda *_args: self._on_output_changed())
        self.batch_name_var.trace_add("write", lambda *_args: self._on_output_changed())
        self._show_page("overview")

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
        style.configure("Nav.TFrame", background=COLOR_NAV)
        style.configure("TLabel", background=COLOR_BG, foreground=COLOR_TEXT, font=self._font(12))
        style.configure("Muted.TLabel", background=COLOR_BG, foreground=COLOR_MUTED, font=self._font(11))
        style.configure("Hint.TLabel", background=COLOR_SURFACE, foreground=COLOR_MUTED, font=self._font(11))
        style.configure("Surface.TLabel", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(12))
        style.configure("Title.TLabel", background=COLOR_BG, foreground=COLOR_TEXT, font=self._font(16, "bold"))
        style.configure("Section.TLabel", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(13, "bold"))
        style.configure("Stat.TLabel", background=COLOR_SURFACE, foreground=COLOR_TEXT, font=self._font(16, "bold"))
        style.configure("Status.TLabel", background=COLOR_BG, foreground=COLOR_TEXT, font=self._font(12, "bold"))
        style.configure("Error.TLabel", background=COLOR_BG, foreground=COLOR_DANGER, font=self._font(12, "bold"))
        style.configure("Ok.TLabel", background=COLOR_BG, foreground=COLOR_OK, font=self._font(12, "bold"))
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
        header = ttk.Frame(self, padding=(SPACE_LG, SPACE_MD, SPACE_LG, SPACE_SM))
        header.pack(fill="x")
        ttk.Label(header, text=APP_NAME, style="Title.TLabel").pack(side="left")
        ttk.Label(header, text=f"版本 {__version__}", style="Muted.TLabel").pack(side="left", padx=(SPACE_MD, 0), pady=(6, 0))
        self.header_status_label = ttk.Label(header, textvariable=self.header_status_var, style="Status.TLabel")
        self.header_status_label.pack(side="right", pady=(6, 0))

        body = ttk.Frame(self)
        body.pack(fill="both", expand=True)
        nav = tk.Frame(body, bg=COLOR_NAV, width=168)
        nav.pack(side="left", fill="y")
        nav.pack_propagate(False)
        tk.Label(nav, text="工作区", bg=COLOR_NAV, fg=COLOR_MUTED, font=self._font(11)).pack(
            anchor="w", padx=SPACE_MD, pady=(SPACE_MD, SPACE_SM)
        )
        for key, title in PAGES:
            button = tk.Button(
                nav,
                text=title,
                command=lambda page=key: self._request_page(page),
                font=self._font(12),
                bg=COLOR_NAV,
                fg=COLOR_TEXT,
                activebackground=COLOR_SURFACE,
                activeforeground=COLOR_TEXT,
                relief="flat",
                bd=0,
                anchor="w",
                padx=SPACE_MD,
                pady=SPACE_SM,
                highlightthickness=0,
                cursor="hand2",
            )
            button.pack(fill="x", padx=SPACE_SM, pady=2)
            self._nav_buttons[key] = button

        self.content = ttk.Frame(body, padding=(SPACE_LG, SPACE_SM, SPACE_LG, SPACE_LG))
        self.content.pack(side="left", fill="both", expand=True)
        for key, _title in PAGES:
            page = ttk.Frame(self.content)
            page.place(relx=0, rely=0, relwidth=1, relheight=1)
            self._pages[key] = page

        self._build_overview(self._pages["overview"])
        self._build_import(self._pages["import"])
        self._build_samples(self._pages["samples"])
        self._build_run(self._pages["run"])
        self._build_results(self._pages["results"])
        self._build_log(self._pages["log"])
        self._build_settings(self._pages["settings"])
        self._build_about(self._pages["about"])

        self._run_widgets = [
            self.output_entry,
            self.batch_name_entry,
            self.input_choose_btn,
            self.output_browse_btn,
            self.manual_pair_btn,
            self.delete_sample_btn,
        ]
        self.protocol("WM_DELETE_WINDOW", self._on_close)
        self._saved_params = self._current_param_snapshot()
        self._lock_params()
        if self._primer_load_error:
            messagebox.showerror(APP_NAME, self._primer_load_error)
        self._restore_input(self._settings)
        if self._restore_note:
            self._set_header_status("idle")
            self._set_pair_empty(self._restore_note)
        elif self.input_mode == "files" or self.input_var.get().strip():
            self._refresh_pairing()
        else:
            self._set_pair_empty(PAIR_EMPTY_IDLE)
        self._load_output_artifacts()
        self._refresh_overview()
        self._show_page("overview")

    def _build_overview(self, page: ttk.Frame) -> None:
        self.overview_canvas = tk.Canvas(page, highlightthickness=0, bg=COLOR_BG, bd=0)
        overview_scroll = ttk.Scrollbar(page, orient="vertical", command=self.overview_canvas.yview)
        self.overview_canvas.configure(yscrollcommand=overview_scroll.set)
        overview_scroll.pack(side="right", fill="y")
        self.overview_canvas.pack(side="left", fill="both", expand=True)
        card = ttk.LabelFrame(self.overview_canvas, text="项目概览", padding=SPACE_MD)
        window = self.overview_canvas.create_window((0, 0), window=card, anchor="nw")
        card.bind("<Configure>", lambda _event: self.overview_canvas.configure(scrollregion=self.overview_canvas.bbox("all")))
        self.overview_canvas.bind("<Configure>", lambda event: self.overview_canvas.itemconfigure(window, width=event.width))
        self._bind_overview_scroll(self.overview_canvas)
        for var in (
            self.overview_input_var,
            self.overview_output_var,
            self.overview_batch_var,
            self.overview_write_var,
            self.overview_samples_var,
            self.overview_pair_var,
            self.overview_run_var,
        ):
            ttk.Label(card, textvariable=var, style="Surface.TLabel", wraplength=900).pack(
                anchor="w", pady=SPACE_XS
            )
        stats = ttk.Frame(card, style="Surface.TFrame")
        stats.pack(fill="x", pady=(SPACE_MD, 0))
        for index, (key, title) in enumerate(
            (("batches", "批次"), ("samples", "样本"), ("success", "成功"), ("failed", "失败"))
        ):
            cell = tk.Frame(
                stats,
                bg=COLOR_SURFACE,
                highlightbackground=COLOR_LINE,
                highlightthickness=1,
                padx=SPACE_MD,
                pady=SPACE_SM,
            )
            cell.grid(row=0, column=index, sticky="nsew", padx=(0 if index == 0 else SPACE_SM, 0))
            ttk.Label(cell, text=title, style="Hint.TLabel").pack(anchor="w")
            ttk.Label(cell, textvariable=self.overview_stat_vars[key], style="Stat.TLabel").pack(anchor="w")
            stats.columnconfigure(index, weight=1)
        ttk.Label(card, text="历史分析记录", style="Section.TLabel").pack(anchor="w", pady=(SPACE_MD, SPACE_XS))
        history_wrap = ttk.Frame(card, style="Surface.TFrame")
        history_wrap.pack(fill="x")
        columns = ("label", "success", "failed", "skipped", "summary")
        self.history_table = ttk.Treeview(history_wrap, columns=columns, show="headings", height=10)
        self.history_table.heading("label", text="批次名")
        self.history_table.heading("success", text="成功")
        self.history_table.heading("failed", text="失败")
        self.history_table.heading("skipped", text="跳过")
        self.history_table.heading("summary", text="批次清单")
        self.history_table.column("label", width=220, stretch=True, anchor="w")
        self.history_table.column("success", width=80, stretch=False, anchor="center")
        self.history_table.column("failed", width=80, stretch=False, anchor="center")
        self.history_table.column("skipped", width=80, stretch=False, anchor="center")
        self.history_table.column("summary", width=100, stretch=False, anchor="center")
        history_scroll = ttk.Scrollbar(history_wrap, orient="vertical", command=self.history_table.yview)
        self.history_table.configure(yscrollcommand=history_scroll.set)
        self.history_table.pack(side="left", fill="both", expand=True)
        history_scroll.pack(side="right", fill="y")
        self.history_table.bind("<Double-1>", lambda _event: self._open_history_record())
        self.history_table.bind("<<TreeviewSelect>>", lambda _event: self._refresh_overview_samples())
        self._history_batch_names: dict[str, str] = {}
        self.history_empty_label = ttk.Label(card, textvariable=self.history_empty_var, style="Hint.TLabel")
        self.history_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
        ttk.Label(card, text="所选批次的样本情况", style="Section.TLabel").pack(anchor="w", pady=(SPACE_MD, SPACE_XS))
        ttk.Label(card, textvariable=self.overview_selected_batch_var, style="Hint.TLabel").pack(anchor="w")
        sample_wrap = ttk.Frame(card, style="Surface.TFrame")
        sample_wrap.pack(fill="x", pady=(SPACE_XS, 0))
        sample_columns = ("sample", "status", "note")
        self.overview_sample_table = ttk.Treeview(sample_wrap, columns=sample_columns, show="headings", height=8)
        self.overview_sample_table.heading("sample", text="样本名")
        self.overview_sample_table.heading("status", text="状态")
        self.overview_sample_table.heading("note", text="说明")
        self.overview_sample_table.column("sample", width=160, stretch=False, anchor="w")
        self.overview_sample_table.column("status", width=80, stretch=False, anchor="center")
        self.overview_sample_table.column("note", width=420, stretch=True, anchor="w")
        self.overview_sample_table.tag_configure("failed", foreground=COLOR_DANGER)
        self.overview_sample_table.tag_configure("success", foreground=COLOR_OK)
        self.overview_sample_table.tag_configure("skipped", foreground=COLOR_WARN)
        self.overview_sample_table.tag_configure("not_run", foreground=COLOR_MUTED)
        sample_scroll = ttk.Scrollbar(sample_wrap, orient="vertical", command=self.overview_sample_table.yview)
        self.overview_sample_table.configure(yscrollcommand=sample_scroll.set)
        self.overview_sample_table.pack(side="left", fill="both", expand=True)
        sample_scroll.pack(side="right", fill="y")
        self.overview_sample_empty_label = ttk.Label(
            card, textvariable=self.overview_sample_empty_var, style="Hint.TLabel"
        )
        self.overview_sample_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
        actions = ttk.Frame(card, style="Surface.TFrame")
        actions.pack(fill="x", pady=(SPACE_MD, 0))
        ttk.Button(actions, text="查看结果", command=self._open_history_record).pack(side="left")
        ttk.Button(actions, text="前往运行分析", command=lambda: self._request_page("run")).pack(
            side="left", padx=(SPACE_SM, 0)
        )
        self._bind_overview_scroll(card)

    def _bind_overview_scroll(self, widget: tk.Misc) -> None:
        widget.bind("<MouseWheel>", self._on_overview_wheel, add="+")
        widget.bind("<Button-4>", self._on_overview_wheel, add="+")
        widget.bind("<Button-5>", self._on_overview_wheel, add="+")
        for child in widget.winfo_children():
            self._bind_overview_scroll(child)

    def _on_overview_wheel(self, event) -> str:
        if getattr(event, "num", None) == 4 or getattr(event, "delta", 0) > 0:
            self.overview_canvas.yview_scroll(-1, "units")
        else:
            self.overview_canvas.yview_scroll(1, "units")
        return "break"

    def _about_text_key(self, event) -> str | None:
        if event.state & 0x4 or event.state & 0x8 or event.state & 0x100000:
            if event.keysym.lower() in {"c", "a"}:
                return None
        if event.keysym in {
            "Left",
            "Right",
            "Up",
            "Down",
            "Home",
            "End",
            "Next",
            "Prior",
            "Shift_L",
            "Shift_R",
            "Control_L",
            "Control_R",
            "Meta_L",
            "Meta_R",
            "Alt_L",
            "Alt_R",
            "Command",
        }:
            return None
        return "break"

    def _build_import(self, page: ttk.Frame) -> None:
        card = ttk.LabelFrame(page, text="数据导入", padding=SPACE_MD)
        card.pack(fill="x")
        self.drop_zone = tk.Frame(
            card,
            bg=COLOR_SURFACE,
            highlightbackground=COLOR_LINE,
            highlightthickness=1,
            bd=0,
        )
        self.drop_zone.pack(fill="x")
        self.drop_hint = tk.Label(
            self.drop_zone,
            text="拖入一个输入文件夹，或一组 FASTQ 文件\n支持 .fastq、.fq、.fastq.gz、.fq.gz\n已选文件时，再次浏览或拖入 FASTQ 会追加。",
            bg=COLOR_SURFACE,
            fg=COLOR_MUTED,
            font=self._font(12),
            justify="center",
        )
        self.drop_hint.pack(fill="x", padx=SPACE_LG, pady=(SPACE_XL, SPACE_SM))
        self.input_choose_btn = ttk.Button(self.drop_zone, text="浏览", command=self._choose_input)
        self.input_choose_btn.pack(pady=(0, SPACE_XL))

    def _build_samples(self, page: ttk.Frame) -> None:
        pairing = ttk.LabelFrame(page, text="样本配对", padding=SPACE_MD)
        pairing.pack(fill="both", expand=True)
        self.pair_summary_label = ttk.Label(
            pairing,
            textvariable=self.pair_summary_var,
            style="Surface.TLabel",
            wraplength=900,
        )
        self.pair_summary_label.pack(fill="x", pady=(0, SPACE_SM))
        columns = ("sample", "lanes", "r1", "r2", "status")
        pair_wrap = ttk.Frame(pairing, style="Surface.TFrame")
        pair_wrap.pack(fill="both", expand=True)
        self.pair_table = ttk.Treeview(pair_wrap, columns=columns, show="headings", height=8)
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
        self.pair_table.pack(side="left", fill="both", expand=True)
        pair_scroll.pack(side="right", fill="y")
        self.pair_empty_label = ttk.Label(pairing, textvariable=self.pair_empty_var, style="Hint.TLabel")
        self.pair_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
        ttk.Label(pairing, text="无法配对文件", style="Section.TLabel").pack(anchor="w", pady=(SPACE_MD, SPACE_XS))
        ttk.Label(pairing, textvariable=self.unpaired_var, style="Hint.TLabel", wraplength=900).pack(anchor="w")
        ttk.Label(pairing, text="无法确定方向的文件", style="Section.TLabel").pack(anchor="w", pady=(SPACE_MD, SPACE_XS))
        ttk.Label(pairing, textvariable=self.ambiguous_var, style="Hint.TLabel", wraplength=900).pack(anchor="w")
        pair_actions = ttk.Frame(pairing, style="Surface.TFrame")
        pair_actions.pack(fill="x", pady=(SPACE_SM, 0))
        self.manual_pair_btn = ttk.Button(pair_actions, text="手动配对", command=self._manual_pair)
        self.manual_pair_btn.pack(side="left")
        self.delete_sample_btn = ttk.Button(
            pair_actions,
            text="删除样本",
            command=self._delete_samples,
            style="Danger.TButton",
        )
        self.delete_sample_btn.pack(side="right")

    def _build_run(self, page: ttk.Frame) -> None:
        run = ttk.LabelFrame(page, text="运行分析", padding=SPACE_MD)
        run.pack(fill="both", expand=True)
        btns = ttk.Frame(run, style="Surface.TFrame")
        btns.pack(fill="x")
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
        ttk.Label(run, textvariable=self.batch_progress_var, style="Surface.TLabel").pack(anchor="w", pady=(SPACE_MD, SPACE_XS))
        ttk.Label(run, textvariable=self.sample_progress_var, style="Surface.TLabel").pack(anchor="w")
        self.status_label = ttk.Label(run, textvariable=self.status_var, style="Status.TLabel", wraplength=900)
        self.status_label.pack(anchor="w", pady=(SPACE_SM, 0))
        self.progress = ttk.Progressbar(run, mode="determinate", maximum=100)
        self.progress.pack(fill="x", pady=(SPACE_SM, SPACE_MD))
        ttk.Label(run, text="当前样本步骤", style="Section.TLabel").pack(anchor="w")
        steps = ttk.Frame(run, style="Surface.TFrame")
        steps.pack(fill="x", pady=(SPACE_SM, 0))
        self._steps_frame = steps
        self._rebuild_steps(PIPELINE_STEPS)

    def _build_results(self, page: ttk.Frame) -> None:
        results = ttk.LabelFrame(page, text="结果查看", padding=SPACE_MD)
        results.pack(fill="both", expand=True)
        top = ttk.Frame(results, style="Surface.TFrame")
        top.pack(fill="x")
        ttk.Label(top, text="批次清单", style="Section.TLabel").pack(side="left")
        ttk.Button(top, text="打开输出目录", command=self._open_output).pack(side="right")
        summary_wrap = ttk.Frame(results, style="Surface.TFrame")
        summary_wrap.pack(fill="both", expand=True, pady=(SPACE_XS, SPACE_MD))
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
        self.summary.pack(side="left", fill="both", expand=True)
        summary_scroll.pack(side="right", fill="y")
        self._show_summary_placeholder()

        ttk.Label(results, text="批次质控汇总", style="Section.TLabel").pack(anchor="w")
        qc_frame = ttk.Frame(results, style="Surface.TFrame")
        qc_frame.pack(fill="both", expand=True, pady=(SPACE_XS, 0))
        qc_columns = tuple(key for key, _title in QC_COLUMNS)
        self.qc_table = ttk.Treeview(qc_frame, columns=qc_columns, show="headings", height=6)
        qc_widths = {
            "sample": 110,
            "raw_pairs": 130,
            "clean_reads": 110,
            "primer_pairs": 150,
            "cap_primer_pairs": 170,
            "ncap_primer_pairs": 180,
            "merged": 120,
            "cap_merged": 150,
            "ncap_merged": 160,
            "unique": 150,
            "cap_unique": 170,
            "ncap_unique": 180,
            "filtered": 150,
            "cap_filtered": 170,
            "ncap_filtered": 180,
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
        self.qc_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))

    def _build_log(self, page: ttk.Frame) -> None:
        card = ttk.LabelFrame(page, text="分析日志", padding=SPACE_MD)
        card.pack(fill="both", expand=True)
        wrap = ttk.Frame(card, style="Surface.TFrame")
        wrap.pack(fill="both", expand=True)
        self.log_text = tk.Text(
            wrap,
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
        scroll = ttk.Scrollbar(wrap, orient="vertical", command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=scroll.set)
        self.log_text.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        self._set_log_text(LOG_EMPTY)

    def _build_about(self, page: ttk.Frame) -> None:
        card = ttk.LabelFrame(page, text="关于", padding=SPACE_MD)
        card.pack(fill="both", expand=True)
        wrap = ttk.Frame(card, style="Surface.TFrame")
        wrap.pack(fill="both", expand=True)
        about_body = ABOUT_TEXT + f"\n版本 {__version__}"
        self.about_text = tk.Text(
            wrap,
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
        scroll = ttk.Scrollbar(wrap, orient="vertical", command=self.about_text.yview)
        self.about_text.configure(yscrollcommand=scroll.set)
        self.about_text.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        self.about_text.insert("1.0", about_body)
        self.about_text.bind("<Key>", self._about_text_key)
        self.about_text.bind("<<Paste>>", lambda _event: "break")
        self.about_text.bind("<<Cut>>", lambda _event: "break")

    def _build_settings(self, page: ttk.Frame) -> None:
        canvas = tk.Canvas(page, highlightthickness=0, bg=COLOR_BG, bd=0)
        scroll = ttk.Scrollbar(page, orient="vertical", command=canvas.yview)
        canvas.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        canvas.pack(side="left", fill="both", expand=True)
        advanced = ttk.LabelFrame(canvas, text="系统设置", padding=SPACE_MD)
        window = canvas.create_window((0, 0), window=advanced, anchor="nw")
        advanced.bind("<Configure>", lambda _event: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.bind("<Configure>", lambda event: canvas.itemconfigure(window, width=event.width))

        top = ttk.Frame(advanced, style="Surface.TFrame")
        top.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, SPACE_SM))
        self.edit_params_btn = ttk.Button(top, text="修改", command=self._begin_edit_params)
        self.save_params_btn = ttk.Button(top, text="保存", command=self._save_params)
        self.cancel_params_btn = ttk.Button(top, text="取消", command=self._cancel_param_edit)
        self.restore_defaults_btn = ttk.Button(top, text="恢复默认", command=self._restore_defaults)
        self._refresh_param_buttons()
        self.runtime_label = ttk.Label(advanced, textvariable=self.runtime_var, style="Hint.TLabel", wraplength=860)
        self.runtime_label.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(0, SPACE_SM))

        paths = ttk.LabelFrame(advanced, text="输出", padding=SPACE_SM)
        paths.grid(row=2, column=0, columnspan=2, sticky="ew", pady=(0, SPACE_SM))
        ttk.Label(paths, text="输出目录", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.output_entry = ttk.Entry(paths, textvariable=self.output_var)
        self.output_entry.grid(row=0, column=1, sticky="ew", pady=SPACE_XS)
        self.output_browse_btn = ttk.Button(paths, text="浏览", command=self._choose_output)
        self.output_browse_btn.grid(row=0, column=2, padx=(SPACE_SM, 0), pady=SPACE_XS)
        ttk.Label(paths, text="批次名", style="Surface.TLabel").grid(row=1, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.batch_name_entry = ttk.Entry(paths, textvariable=self.batch_name_var)
        self.batch_name_entry.grid(row=1, column=1, sticky="ew", pady=SPACE_XS)
        ttk.Label(
            paths,
            text="结果写入输出目录下的批次名文件夹。批次名为空时，开始分析会按当前时间生成。",
            style="Hint.TLabel",
        ).grid(row=2, column=1, columnspan=2, sticky="w", pady=(0, SPACE_XS))
        paths.columnconfigure(1, weight=1)

        flash = ttk.LabelFrame(advanced, text="FLASH", padding=SPACE_SM)
        flash.grid(row=3, column=0, sticky="nsew", padx=(0, SPACE_SM), pady=(0, SPACE_SM))
        ttk.Label(flash, text="最小重叠 -m", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.flash_min_entry = ttk.Entry(flash, textvariable=self.flash_min_var, width=10)
        self.flash_min_entry.grid(row=0, column=1, sticky="w", pady=SPACE_XS)
        ttk.Label(flash, text="最大错配比例 -x", style="Surface.TLabel").grid(row=1, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.flash_mismatch_entry = ttk.Entry(flash, textvariable=self.flash_mismatch_var, width=10)
        self.flash_mismatch_entry.grid(row=1, column=1, sticky="w", pady=SPACE_XS)

        cap3 = ttk.LabelFrame(advanced, text="CAP3", padding=SPACE_SM)
        cap3.grid(row=3, column=1, sticky="nsew", pady=(0, SPACE_SM))
        ttk.Label(cap3, text="重叠长度 -o", style="Surface.TLabel").grid(row=0, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.cap3_overlap_entry = ttk.Entry(cap3, textvariable=self.cap3_overlap_var, width=10)
        self.cap3_overlap_entry.grid(row=0, column=1, sticky="w", pady=SPACE_XS)
        ttk.Label(cap3, text="重叠一致性 -p", style="Surface.TLabel").grid(row=1, column=0, sticky="w", padx=(0, SPACE_SM), pady=SPACE_XS)
        self.cap3_identity_entry = ttk.Entry(cap3, textvariable=self.cap3_identity_var, width=10)
        self.cap3_identity_entry.grid(row=1, column=1, sticky="w", pady=SPACE_XS)

        filters = ttk.LabelFrame(advanced, text="筛选与上限", padding=SPACE_SM)
        filters.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(0, SPACE_SM))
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
            wraplength=860,
        ).grid(row=2, column=0, columnspan=2, sticky="ew", pady=(SPACE_XS, 0))

        primers = ttk.LabelFrame(advanced, text="引物", padding=SPACE_SM)
        primers.grid(row=5, column=0, columnspan=2, sticky="ew")
        self._primer_group_frames: dict[str, ttk.Frame] = {}
        self._primer_empty_labels: dict[str, ttk.Label] = {}
        self._primer_add_buttons: list[ttk.Button] = []
        group_notes = {
            "CAP": "匹配后的 reads 做 CAP3 组装。",
            "NCAP": "匹配后的 reads 不做 CAP3 组装。",
        }
        for row, group in enumerate(("CAP", "NCAP")):
            base = row * 4
            ttk.Label(primers, text=f"{group} 引物", style="Section.TLabel").grid(
                row=base, column=0, sticky="w", pady=(SPACE_MD if row else 0, SPACE_XS)
            )
            ttk.Label(primers, text=group_notes[group], style="Hint.TLabel").grid(
                row=base + 1, column=0, sticky="w", pady=(0, SPACE_XS)
            )
            frame = ttk.Frame(primers, style="Surface.TFrame")
            frame.grid(row=base + 2, column=0, sticky="ew")
            self._primer_group_frames[group] = frame
            empty = ttk.Label(frame, text="这一组还没有引物。", style="Hint.TLabel")
            self._primer_empty_labels[group] = empty
            add_btn = ttk.Button(primers, text=f"增加 {group} 引物", command=lambda item=group: self._add_primer_row(group=item))
            add_btn.grid(row=base + 3, column=0, sticky="w", pady=(SPACE_XS, 0))
            self._primer_add_buttons.append(add_btn)
        self.primer_add_btn = self._primer_add_buttons[0]
        self.primer_hint_var = tk.StringVar(value=self._primer_hint())
        ttk.Label(
            primers,
            textvariable=self.primer_hint_var,
            style="Hint.TLabel",
            wraplength=860,
        ).grid(row=8, column=0, sticky="ew", pady=(SPACE_MD, 0))
        primers.columnconfigure(0, weight=1)
        advanced.columnconfigure(0, weight=1)
        advanced.columnconfigure(1, weight=1)
        for pair in self.primer_pairs:
            self._add_primer_row(pair.forward, pair.reverse, pair.group)
        self._refresh_primer_widgets()

    def _request_page(self, key: str) -> None:
        if self._current_page == "settings" and key != "settings" and not self._confirm_leave_params():
            return
        self._show_page(key)

    def _show_page(self, key: str) -> None:
        self._current_page = key
        self._pages[key].tkraise()
        for name, button in self._nav_buttons.items():
            if name == key:
                button.configure(bg=COLOR_SURFACE, fg=COLOR_ACCENT, font=self._font(12, "bold"))
            else:
                button.configure(bg=COLOR_NAV, fg=COLOR_TEXT, font=self._font(12))
        if key == "overview":
            self._refresh_overview()
        elif key == "results" and not self._batch_running:
            self._load_output_artifacts()
        elif key == "log":
            self._refresh_log()
            self._schedule_log_refresh()
        elif key == "settings":
            self._refresh_runtime()

    def _output_folder(self) -> Path | None:
        raw = self.output_var.get().strip()
        if not raw:
            return None
        return gui_artifact_dir(Path(raw), self.batch_name_var.get())

    def _on_output_changed(self) -> None:
        if self._batch_running:
            return
        self._load_output_artifacts()
        self._refresh_overview()

    def _load_output_artifacts(self) -> None:
        folder = self._output_folder()
        if folder is None or not folder.is_dir():
            if not self._batch_running:
                self._show_summary_placeholder()
                self._clear_qc_table()
                self._set_qc_empty(QC_EMPTY_IDLE)
                self._set_log_text(LOG_EMPTY)
            return
        summary_path = folder / "batch_summary.txt"
        if summary_path.is_file():
            self._output_dir = str(folder)
            self._set_summary_text(summary_path.read_text(encoding="utf-8"))
        elif not self._batch_running:
            self._show_summary_placeholder()
        qc_path = folder / "batch_summary.csv"
        if qc_path.is_file():
            self._output_dir = str(folder)
            self._show_qc_table()
        elif not self._batch_running:
            self._clear_qc_table()
            self._set_qc_empty(QC_EMPTY_IDLE)
        self._refresh_log()

    def _refresh_overview(self) -> None:
        if self.input_mode == "files" and self.selected_files:
            input_text = file_summary(len(self.selected_files))
        else:
            input_text = self.input_var.get().strip() or "尚未选择"
        output_text = self.output_var.get().strip() or "尚未选择"
        batch_name = self.batch_name_var.get().strip()
        self.overview_input_var.set(f"输入：{input_text}")
        self.overview_output_var.set(f"输出目录：{output_text}")
        if batch_name:
            self.overview_batch_var.set(f"批次名：{batch_name}")
            write_text = str(Path(output_text) / batch_name) if output_text != "尚未选择" else "尚未选择"
        else:
            self.overview_batch_var.set("批次名：尚未填写")
            write_text = output_text
        self.overview_write_var.set(f"实际写入路径：{write_text}")
        scan = self.folder_scan
        if scan is None:
            self.overview_samples_var.set("样本：尚未扫描")
            self.overview_pair_var.set("配对问题：无")
        else:
            errors = sum(1 for sample in scan.samples if sample.status == "ERROR")
            warnings = sum(1 for sample in scan.samples if sample.status == "WARNING")
            self.overview_samples_var.set(f"样本：{len(scan.samples)}")
            self.overview_pair_var.set(
                f"配对问题：错误 {errors}，警告 {warnings}，无法配对 {len(scan.unpaired_files)}，"
                f"无法确定方向 {len(scan.ambiguous_files)}"
            )
        folder = self._output_folder()
        summary_path = folder / "batch_summary.txt" if folder is not None else None
        if self._batch_running:
            self.overview_run_var.set("上次运行：正在运行")
        elif summary_path is not None and summary_path.is_file():
            self.overview_run_var.set("上次运行：当前批次中已有批次清单")
        else:
            self.overview_run_var.set("上次运行：尚无结果")
        if self._restore_note:
            self.overview_run_var.set(self._restore_note)
        self._refresh_history()

    def _refresh_history(self) -> None:
        for row in self.history_table.get_children():
            self.history_table.delete(row)
        self._history_batch_names = {}
        raw = self.output_var.get().strip()
        if not raw:
            for var in self.overview_stat_vars.values():
                var.set("—")
            self.history_empty_var.set(HISTORY_NEED_OUTPUT)
            self.history_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
            self._refresh_overview_samples()
            return
        records = list_analysis_records(Path(raw))
        totals = overview_totals(records)
        for key, var in self.overview_stat_vars.items():
            var.set(str(totals[key]))
        current = self.batch_name_var.get().strip()
        selected = default_overview_record(records, current)
        selected_item = ""
        for record in records:
            item = self.history_table.insert(
                "",
                "end",
                values=(
                    record["label"],
                    record["success"],
                    record["failed"],
                    record["skipped"],
                    "有" if record["has_summary"] else "无",
                ),
            )
            self._history_batch_names[item] = record["batch_name"]
            if selected is not None and record["batch_name"] == selected["batch_name"]:
                selected_item = item
        if selected_item:
            self.history_table.selection_set(selected_item)
        if records:
            self.history_empty_label.pack_forget()
        else:
            self.history_empty_var.set(HISTORY_EMPTY)
            self.history_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
        self._refresh_overview_samples()

    def _refresh_overview_samples(self) -> None:
        for row in self.overview_sample_table.get_children():
            self.overview_sample_table.delete(row)
        raw = self.output_var.get().strip()
        if not raw:
            self.overview_selected_batch_var.set("")
            self.overview_sample_empty_var.set(OVERVIEW_SAMPLE_NEED_OUTPUT)
            self.overview_sample_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
            return
        records = list_analysis_records(Path(raw))
        if not records:
            self.overview_selected_batch_var.set("")
            self.overview_sample_empty_var.set(OVERVIEW_SAMPLE_EMPTY)
            self.overview_sample_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
            return
        selection = self.history_table.selection()
        if not selection:
            self.overview_selected_batch_var.set("")
            self.overview_sample_empty_var.set(OVERVIEW_SAMPLE_NEED_SELECTION)
            self.overview_sample_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
            return
        batch_name = self._history_batch_names.get(selection[0], "")
        label = next((record["label"] for record in records if record["batch_name"] == batch_name), batch_name)
        self.overview_selected_batch_var.set(label)
        folder = Path(raw) if not batch_name else Path(raw) / batch_name
        rows = read_overview_sample_rows(folder)
        if rows is None:
            self.overview_sample_empty_var.set(QC_EMPTY_MISSING)
            self.overview_sample_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
            return
        status_tags = {"成功": "success", "失败": "failed", "跳过": "skipped", "未运行": "not_run"}
        for sample, status, note in rows:
            tag = status_tags.get(status, "")
            self.overview_sample_table.insert("", "end", values=(sample, status, note), tags=(tag,) if tag else ())
        if rows:
            self.overview_sample_empty_label.pack_forget()
        else:
            self.overview_sample_empty_var.set("质控汇总是空的。可打开输出目录核对 batch_summary.csv。")
            self.overview_sample_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))

    def _open_history_record(self) -> None:
        if self._batch_running:
            return
        selection = self.history_table.selection()
        if not selection:
            messagebox.showinfo(APP_NAME, "请先选择一条历史分析记录")
            return
        self.batch_name_var.set(self._history_batch_names.get(selection[0], ""))
        self._persist_settings()
        self._request_page("results")

    def _set_log_text(self, text: str) -> None:
        self.log_text.configure(state="normal")
        self.log_text.delete("1.0", "end")
        self.log_text.insert("1.0", text)
        self.log_text.configure(state="disabled")
        self.log_text.see("end")

    def _refresh_log(self) -> None:
        folder = self._output_folder()
        path = folder / "batch.log" if folder is not None else None
        if path is None or not path.is_file():
            self._set_log_text(LOG_EMPTY)
            return
        try:
            self._set_log_text(path.read_text(encoding="utf-8"))
        except OSError:
            self._set_log_text(LOG_EMPTY)

    def _schedule_log_refresh(self) -> None:
        if self._log_job is not None:
            self.after_cancel(self._log_job)
            self._log_job = None
        if self._current_page == "log" and self._batch_running:
            self._refresh_log()
            self._log_job = self.after(1000, self._schedule_log_refresh)

    def _rebuild_steps(self, names: tuple[str, ...]) -> None:
        for child in self._steps_frame.winfo_children():
            child.destroy()
        self._step_labels = {}
        self._step_states = {}
        self._pipeline_steps = names
        for index, name in enumerate(names, start=1):
            label = ttk.Label(self._steps_frame, text=f"{index}. {name}    等待", style="Surface.TLabel")
            label.pack(anchor="w", pady=2)
            self._step_labels[name] = label
            self._step_states[name] = "等待"
        self._reset_steps()

    def _reset_steps(self) -> None:
        for name in self._pipeline_steps:
            state = "跳过" if name == "去引物" and not self._trim_primers else "等待"
            self._set_step_state(name, state)

    def _set_step_state(self, name: str, state: str) -> None:
        self._step_states[name] = state
        index = self._pipeline_steps.index(name) + 1
        self._step_labels[name].configure(text=f"{index}. {name}    {state}")

    def _advance_steps(self, step: str) -> None:
        if step in {"CAP：跳过", "NCAP：跳过"}:
            prefix = step.split("：", 1)[0] + "："
            for name in self._pipeline_steps:
                if name.startswith(prefix):
                    self._set_step_state(name, "跳过")
            return
        if step not in self._step_labels:
            if step in {"准备", "开始", "完成"}:
                return
            return
        seen = False
        for name in self._pipeline_steps:
            if name == step:
                seen = True
                self._set_step_state(name, "进行中")
                continue
            if not seen and self._step_states.get(name) != "跳过":
                self._set_step_state(name, "完成")
        self._current_step = step

    def _set_pair_empty(self, text: str | None) -> None:
        if text:
            self.pair_empty_var.set(text)
            self.pair_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
        else:
            self.pair_empty_label.pack_forget()

    def _set_qc_empty(self, text: str | None) -> None:
        if text:
            self.qc_empty_var.set(text)
            self.qc_empty_label.pack(anchor="w", pady=(SPACE_SM, 0))
        else:
            self.qc_empty_label.pack_forget()

    def _set_summary_text(self, text: str) -> None:
        self.summary.configure(state="normal")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", text)
        self.summary.configure(fg=COLOR_TEXT)
        self._summary_is_placeholder = False

    def _show_summary_placeholder(self) -> None:
        self.summary.configure(state="normal")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", SUMMARY_EMPTY)
        self.summary.configure(fg=COLOR_MUTED)
        self._summary_is_placeholder = True

    def _set_header_status(self, kind: str) -> None:
        self._status_kind = kind
        self.header_status_var.set(header_status_text(kind))
        styles = {
            "idle": "Status.TLabel",
            "running": "Status.TLabel",
            "ok": "Ok.TLabel",
            "error": "Error.TLabel",
        }
        self.header_status_label.configure(style=styles.get(kind, "Status.TLabel"))

    def _set_running_ui(self, running: bool) -> None:
        entry_state = "disabled" if running else "normal"
        for widget in self._run_widgets:
            widget.configure(state=entry_state)
        self._apply_param_lock()
        self._refresh_param_buttons()
        if running:
            self.start_btn.configure(state="disabled")
            self.cancel_btn.configure(state="normal")
        else:
            self.start_btn.configure(state="normal")
            self.cancel_btn.configure(state="disabled")
            self.progress.configure(value=0)

    def _choose_input(self) -> None:
        if self._batch_running:
            return
        initial = ""
        if self.input_mode == "files" and self.selected_files:
            initial = str(self.selected_files[0])
        else:
            initial = self.input_var.get().strip()
        paths = choose_input(self, initial)
        if paths is None:
            return
        kind, payload, error = classify_drop(paths)
        if error or payload is None:
            messagebox.showinfo(APP_NAME, error or DROP_REJECT)
            return
        if kind == "folder":
            self._set_input_dir(str(payload))
            self._show_page("samples")
            return
        self._accept_input_files(list(payload))
        self._show_page("samples")

    def _set_input_dir(self, path: str) -> None:
        self.input_mode = "folder"
        self.selected_files = []
        self._syncing_input = True
        self.input_var.set(path)
        self._syncing_input = False
        self.manual_pairs = []
        self._restore_note = ""
        self._refresh_pairing()

    def _set_input_files(self, paths: list[Path]) -> None:
        files = unique_paths(paths)
        self.input_mode = "files"
        self.selected_files = files
        self._syncing_input = True
        self.input_var.set(file_summary(len(files)))
        self._syncing_input = False
        self.manual_pairs = []
        self._restore_note = ""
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
            self._restore_note = ""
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
        self._restore_note = ""
        self._syncing_input = True
        self.input_var.set("")
        self._syncing_input = False
        self._refresh_pairing()
        self._refresh_overview()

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

    def _current_param_snapshot(self) -> dict:
        return {
            "flash_min": self.flash_min_var.get(),
            "flash_mismatch": self.flash_mismatch_var.get(),
            "cap3_overlap": self.cap3_overlap_var.get(),
            "cap3_identity": self.cap3_identity_var.get(),
            "min_cluster": self.min_cluster_count_var.get(),
            "max_unique": self.max_unique_var.get(),
            "primers": [(row["forward"].get(), row["reverse"].get(), row["group"]) for row in self._primer_rows],
        }

    def _params_dirty(self) -> bool:
        return self._saved_params is not None and self._current_param_snapshot() != self._saved_params

    def _param_widgets(self) -> list[tk.Widget]:
        widgets: list[tk.Widget] = [
            self.flash_min_entry,
            self.flash_mismatch_entry,
            self.cap3_overlap_entry,
            self.cap3_identity_entry,
            self.min_cluster_entry,
            self.max_unique_entry,
        ]
        widgets.extend(self._primer_add_buttons)
        widgets.extend(self._primer_widgets)
        return widgets

    def _apply_param_lock(self) -> None:
        locked = (not self._params_editing) or self._batch_running
        state = "disabled" if locked else "normal"
        for widget in self._param_widgets():
            widget.configure(state=state)

    def _refresh_param_buttons(self) -> None:
        for button in (self.edit_params_btn, self.save_params_btn, self.cancel_params_btn, self.restore_defaults_btn):
            button.pack_forget()
        if self._params_editing and not self._batch_running:
            self.save_params_btn.pack(side="right")
            self.cancel_params_btn.pack(side="right", padx=(0, SPACE_SM))
            self.restore_defaults_btn.pack(side="right", padx=(0, SPACE_SM))
            return
        self.edit_params_btn.pack(side="right")
        self.edit_params_btn.configure(state="disabled" if self._batch_running else "normal")

    def _lock_params(self) -> None:
        self._params_editing = False
        self._apply_param_lock()
        self._refresh_param_buttons()

    def _begin_edit_params(self) -> None:
        if self._batch_running:
            return
        self._params_editing = True
        self._apply_param_lock()
        self._refresh_param_buttons()

    def _restore_saved_params(self) -> None:
        snap = self._saved_params or self._current_param_snapshot()
        self.flash_min_var.set(str(snap["flash_min"]))
        self.flash_mismatch_var.set(str(snap["flash_mismatch"]))
        self.cap3_overlap_var.set(str(snap["cap3_overlap"]))
        self.cap3_identity_var.set(str(snap["cap3_identity"]))
        self.min_cluster_count_var.set(str(snap["min_cluster"]))
        self.max_unique_var.set(str(snap["max_unique"]))
        for row in list(self._primer_rows):
            row["frame"].destroy()
        self._primer_rows = []
        for forward, reverse, group in snap["primers"]:
            self._add_primer_row(forward, reverse, group)
        self._refresh_primer_widgets()

    def _cancel_param_edit(self) -> None:
        if self._batch_running or not self._params_editing:
            return
        self._restore_saved_params()
        self._lock_params()

    def _options_from_snapshot(self, snap: dict) -> AnalysisOptions:
        from hiv_assemble.primers import PrimerPair

        options = AnalysisOptions(
            max_unique=int(str(snap["max_unique"]).strip()),
            min_cluster_count=int(str(snap["min_cluster"]).strip()),
            flash_min_overlap=int(str(snap["flash_min"]).strip()),
            flash_max_mismatch=float(str(snap["flash_mismatch"]).strip()),
            cap3_overlap=int(str(snap["cap3_overlap"]).strip()),
            cap3_identity=int(str(snap["cap3_identity"]).strip()),
            primer_pairs=[PrimerPair(forward, reverse, group) for forward, reverse, group in snap["primers"]],
        )
        options.validate()
        return options

    def _saved_options(self) -> AnalysisOptions | None:
        try:
            return self._options_from_snapshot(self._saved_params or self._current_param_snapshot())
        except ValueError:
            messagebox.showerror(APP_NAME, "系统设置中的数值必须是数字")
            self._show_page("settings")
            return None
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            self._show_page("settings")
            return None

    def _save_params(self) -> bool:
        if self._batch_running or not self._params_editing:
            return False
        options = self._read_options()
        if options is None:
            return False
        try:
            save_analysis_params(options)
            save_primer_config(options.primer_pairs)
        except OSError as exc:
            messagebox.showerror(APP_NAME, f"无法写入引物配置文件: {exc}")
            return False
        self.primer_pairs = list(options.primer_pairs)
        self._primer_load_error = ""
        self._trim_primers = options.trim_primers()
        self._saved_params = self._current_param_snapshot()
        self._lock_params()
        return True

    def _confirm_leave_params(self) -> bool:
        if not self._params_editing:
            return True
        if not self._params_dirty():
            self._lock_params()
            return True
        choice = ask_unsaved_params(self)
        if choice == "stay":
            return False
        if choice == "save":
            return self._save_params()
        self._restore_saved_params()
        self._lock_params()
        return True

    def _persist_settings(self) -> None:
        try:
            options = self._options_from_snapshot(self._saved_params or self._current_param_snapshot())
        except (ValueError, BatchError, TypeError, KeyError):
            options = AnalysisOptions()
        input_dir = "" if self.input_mode == "files" else self.input_var.get().strip()
        input_files = [str(path) for path in self.selected_files] if self.input_mode == "files" else []
        save_settings(
            input_dir,
            self.output_var.get().strip(),
            options,
            input_files=input_files,
            batch_name=self.batch_name_var.get().strip(),
        )

    def _restore_defaults(self) -> None:
        if self._batch_running or not self._params_editing:
            return
        self.flash_min_var.set(str(FLASH_MIN_OVERLAP))
        self.flash_mismatch_var.set(str(FLASH_MAX_MISMATCH))
        self.cap3_overlap_var.set(str(CAP3_OVERLAP))
        self.cap3_identity_var.set(str(CAP3_IDENTITY))
        self.min_cluster_count_var.set(str(DEFAULT_MIN_CLUSTER_COUNT))
        self.max_unique_var.set(str(DEFAULT_MAX_UNIQUE))
        try:
            pairs = load_primer_config()
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return
        for row in list(self._primer_rows):
            row["frame"].destroy()
        self._primer_rows = []
        for pair in pairs:
            self._add_primer_row(pair.forward, pair.reverse, pair.group)
        self._refresh_primer_widgets()

    def _finish_close(self) -> None:
        self._persist_settings()
        self.destroy()

    def _wait_then_close(self) -> None:
        if self.worker is not None and self.worker.is_alive():
            self._close_job = self.after(200, self._wait_then_close)
            return
        self._close_job = None
        self._finish_close()

    def _on_close(self) -> None:
        if self._closing:
            return
        if self._batch_running:
            self._closing = True
            self._cancel()
            self._wait_then_close()
            return
        if not self._confirm_leave_params():
            return
        self._finish_close()

    def _enable_drag_drop(self) -> None:
        if DND_FILES is None:
            return
        for widget in (self.drop_zone, self.drop_hint, self.input_choose_btn):
            widget.drop_target_register(DND_FILES)
            widget.dnd_bind("<<Drop>>", self._on_drop)

    def _on_drop(self, event) -> None:
        if self._batch_running:
            messagebox.showinfo(APP_NAME, "当前批次尚未结束")
            return
        paths = split_drop_paths(event.data)
        target_ok = event.widget in {self.drop_zone, self.drop_hint, self.input_choose_btn}
        if not target_ok:
            messagebox.showinfo(APP_NAME, DROP_TARGET)
            return
        kind, payload, error = classify_drop(paths)
        if error or payload is None:
            messagebox.showinfo(APP_NAME, error or DROP_REJECT)
            return
        if kind == "folder":
            self._set_input_dir(str(payload))
            self._show_page("samples")
            return
        self._accept_input_files(list(payload))
        self._show_page("samples")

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
            messagebox.showerror(APP_NAME, "系统设置中的数值必须是数字")
            return None
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return None
        return options

    def _start(self) -> None:
        if self._params_editing:
            messagebox.showinfo(APP_NAME, EDIT_BEFORE_START)
            self._show_page("settings")
            return
        if self._primer_load_error and not (self._saved_params or {}).get("primers"):
            messagebox.showerror(APP_NAME, self._primer_load_error)
            self._show_page("settings")
            return
        output_dir = self.output_var.get().strip()
        options = self._saved_options()
        if options is None:
            self._show_page("settings")
            return
        has_input = bool(self.selected_files) if self.input_mode == "files" else bool(self.input_var.get().strip())
        if not has_input:
            messagebox.showerror(APP_NAME, "请选择输入")
            self._show_page("import")
            return
        if not output_dir:
            messagebox.showerror(APP_NAME, "请选择输出目录")
            self._show_page("settings")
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
            batch_name = validate_batch_name(self.batch_name_var.get())
            if not batch_name:
                batch_name = default_batch_name()
            write_dir = gui_write_dir(Path(output_dir), batch_name)
            if write_dir.exists() and not write_dir.is_dir():
                raise BatchError("批次名路径不是文件夹")
            detect_toolchain()
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            if "批次名" in str(exc):
                self._show_page("settings")
            return
        self.batch_name_var.set(batch_name)
        self._persist_settings()
        self.primer_pairs = list(options.primer_pairs)

        self._refresh_pairing()
        overwrite = False
        if self.folder_scan is not None and any(
            (write_dir / sample.sample).exists() for sample in self.folder_scan.samples
        ):
            overwrite = bool(
                messagebox.askyesno(APP_NAME, "该批次名文件夹中已有样本结果。是否按当前参数重新分析并覆盖？")
            )

        self.cancel_event.clear()
        self._trim_primers = options.trim_primers()
        self._rebuild_steps(PIPELINE_STEPS_SPLIT if self._trim_primers else PIPELINE_STEPS)
        self._set_running_ui(True)
        self._show_summary_placeholder()
        self._clear_qc_table()
        self._set_qc_empty("正在运行。完成后这里显示质控汇总。")
        self._output_dir = str(write_dir)
        self._batch_running = True
        self.output_var.set(output_dir)
        self._batch_started_at = time.monotonic()
        self._sample_started_at = None
        self._current_sample = ""
        self._current_step = ""
        self._batch_index = 0
        self._batch_total = 0
        self._set_header_status("running")
        self._set_status("开始")
        self._tick_timer()
        self._schedule_log_refresh()
        self.worker = threading.Thread(
            target=self._run,
            args=(input_dir, str(write_dir), options, input_files, overwrite),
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
            self.after(0, lambda s=sample, st=step, i=index, t=total: self._update_progress(s, st, i, t))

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
                self.output_var.get().strip(),
                options,
                input_files=[str(path) for path in input_files] if input_files else [],
                batch_name=self.batch_name_var.get().strip(),
            )
            save_primer_config(options.primer_pairs)
            self.after(0, lambda: self._finish(summary, None))
        except BatchError as exc:
            self.after(0, lambda: self._finish("", str(exc)))
        except Exception as exc:  # noqa: BLE001
            self.after(0, lambda: self._finish("", f"未预期错误: {exc}"))

    def _update_progress(self, sample: str, step: str, index: int, total: int) -> None:
        if sample and sample != self._current_sample:
            self._current_sample = sample
            self._sample_started_at = time.monotonic()
            self._reset_steps()
        self._batch_index = index
        self._batch_total = total
        if total:
            done = index if step != "完成" else total
            self.progress.configure(value=max(0, min(100, int(done * 100 / total))))
            self.batch_progress_var.set(f"批次进度：{min(index + 1, total)}/{total}")
        if sample:
            self.sample_progress_var.set(f"当前样本：{sample}")
            self._advance_steps(step)
        text = step
        if sample:
            text = f"样本 {sample}（{index + 1}/{total}）：{step}"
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
        if self._log_job is not None:
            self.after_cancel(self._log_job)
            self._log_job = None

    def _finish(self, summary: str, error: str | None) -> None:
        self._stop_timer()
        self._set_running_ui(False)
        if error:
            self.status_var.set(error)
            self._status_base = error
            self._set_header_status("error")
            self._set_summary_text(error)
            self._clear_qc_table()
            self._set_qc_empty(error)
            self._refresh_log()
            self._refresh_overview()
            if not self._closing:
                messagebox.showerror(APP_NAME, error)
                self._show_page("results")
            return
        self.status_var.set("完成")
        self._status_base = "完成"
        self._set_header_status("ok")
        self._set_summary_text(summary)
        self._show_qc_table()
        self._refresh_log()
        self._refresh_overview()
        self.progress.configure(value=100)
        if not self._closing:
            self._show_page("results")

    def _clear_qc_table(self) -> None:
        for row in self.qc_table.get_children():
            self.qc_table.delete(row)

    def _show_qc_table(self) -> None:
        self._clear_qc_table()
        folder = self._output_folder()
        path = (folder / "batch_summary.csv") if folder is not None else Path(getattr(self, "_output_dir", "")) / "batch_summary.csv"
        if not path.is_file():
            self._set_qc_empty(QC_EMPTY_MISSING)
            return
        rows = read_qc_table(path)
        headers = rows[0] if rows else []
        for row in rows[1:]:
            status = row[headers.index("status")] if "status" in headers and headers.index("status") < len(row) else ""
            tags = (status,) if status in {"success", "failed", "skipped", "not_run"} else ()
            self.qc_table.insert("", "end", values=format_qc_display_row(headers, row), tags=tags)
        if self.qc_table.get_children():
            self._set_qc_empty(None)
        else:
            self._set_qc_empty("质控汇总是空的。可打开输出目录核对 batch_summary.csv。")

    def _primer_hint(self) -> str:
        return "引物分成 CAP 和 NCAP。每一对都必须同时填写正向引物和反向引物。某一组可以留空。全部留空则跳过去引物。可使用兼并碱基，例如 Y、R、K。双端 read pairs 匹配其中一对即保留，并按列表靠前的一对切除和归类。"

    def _raw_primer_pairs(self) -> list:
        from hiv_assemble.primers import PrimerPair

        return [PrimerPair(row["forward"].get(), row["reverse"].get(), row["group"]) for row in self._primer_rows]

    def _refresh_primer_widgets(self) -> None:
        self._primer_widgets = []
        for row in self._primer_rows:
            self._primer_widgets.extend([row["forward_entry"], row["reverse_entry"], row["delete_btn"]])
        counts = {"CAP": 0, "NCAP": 0}
        for row in self._primer_rows:
            counts[row["group"]] += 1
            row["label"].configure(text=f"第 {counts[row['group']]} 对")
        for group, empty in self._primer_empty_labels.items():
            if counts[group]:
                empty.pack_forget()
            else:
                empty.pack(anchor="w", pady=SPACE_XS)
        if hasattr(self, "flash_min_entry"):
            self._apply_param_lock()

    def _add_primer_row(self, forward: str = "", reverse: str = "", group: str = "CAP") -> None:
        if self._batch_running or (hasattr(self, "edit_params_btn") and not self._params_editing):
            return
        row_frame = ttk.Frame(self._primer_group_frames[group], style="Surface.TFrame")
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
        delete_btn = ttk.Button(
            row_frame,
            text="删除",
            command=lambda frame=row_frame: self._delete_primer_row(frame),
            style="Danger.TButton",
        )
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
                "group": group,
            }
        )
        self._refresh_primer_widgets()

    def _delete_primer_row(self, frame: ttk.Frame) -> None:
        if self._batch_running or not self._params_editing:
            return
        self._primer_rows = [row for row in self._primer_rows if row["frame"] is not frame]
        frame.destroy()
        self._refresh_primer_widgets()

    def _cancel(self) -> None:
        self.cancel_event.set()
        self._set_status("正在取消…")

    def _open_output(self) -> None:
        path = self.output_var.get().strip()
        if not path:
            messagebox.showinfo(APP_NAME, "请先选择输出目录")
            self._show_page("settings")
            return
        output_dir = Path(path)
        output_dir.mkdir(parents=True, exist_ok=True)
        folder = gui_open_dir(output_dir, self.batch_name_var.get())
        if os.name == "nt":
            os.startfile(folder)  # type: ignore[attr-defined]
        else:
            os.system(f'open "{folder}"')

    def _refresh_pairing(self) -> None:
        raw = self.input_var.get().strip()
        for row in self.pair_table.get_children():
            self.pair_table.delete(row)
        self.unpaired_var.set(UNPAIRED_EMPTY)
        self.ambiguous_var.set(AMBIGUOUS_EMPTY)
        if self.input_mode == "files":
            if not self.selected_files:
                self.pair_summary_var.set("配对摘要：尚未扫描")
                self._set_pair_empty(PAIR_EMPTY_IDLE)
                self._refresh_overview()
                return
            absent = missing_files(self.selected_files)
            if absent:
                self.pair_summary_var.set("配对摘要：选中的 FASTQ 文件不存在")
                self._set_pair_empty(MISSING_FILES.format(names="、".join(path.name for path in absent)))
                self._refresh_overview()
                return
            scan = scan_fastq_files(self.selected_files)
        else:
            if not raw:
                self.pair_summary_var.set("配对摘要：尚未扫描")
                self._set_pair_empty(PAIR_EMPTY_IDLE)
                self.folder_scan = None
                self._refresh_overview()
                return
            folder = Path(raw)
            if not folder.is_dir():
                self.pair_summary_var.set("配对摘要：输入无效")
                self._set_pair_empty(INVALID_INPUT)
                self.folder_scan = None
                self._refresh_overview()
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
                    pair_status_text(sample.status),
                ),
                tags=(sample.status,),
            )
        missing = sum(1 for sample in scan.samples for text in sample.errors if "缺少" in text)
        duplicates = sum(1 for sample in scan.samples for text in sample.errors if "多个" in text)
        self.pair_summary_var.set(
            f"配对摘要：样本 {len(scan.samples)}，双端文库 {libraries}，泳道 {len(lanes)}，"
            f"分块 {len(chunks)}，缺少配对 {missing}，重复文件 {duplicates}，"
            f"无法配对 {len(scan.unpaired_files)}，无法确定方向 {len(scan.ambiguous_files)}"
        )
        if scan.unpaired_files:
            self.unpaired_var.set("、".join(path.name for path in scan.unpaired_files))
        if scan.ambiguous_files:
            self.ambiguous_var.set("、".join(path.name for path in scan.ambiguous_files))
        if scan.samples:
            self._set_pair_empty(None)
        else:
            self._set_pair_empty(PAIR_EMPTY_NONE)
        self._refresh_overview()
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
                        values[-1] = pair_status_text(sample.status)
                        self.pair_table.item(item, values=values, tags=(sample.status,))
                    self._refresh_overview()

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

def run_gui() -> None:
    app = App()
    app.mainloop()
