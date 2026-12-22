from __future__ import annotations

import os
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from hiv_assemble import APP_NAME, __version__
from hiv_assemble.errors import BatchError
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.pipeline import run_batch
from hiv_assemble.runtime import detect_toolchain
from hiv_assemble.settings import load_settings, save_settings
from hiv_assemble.versions import (
    CAP3_IDENTITY,
    CAP3_OVERLAP,
    CAP3_VERSION,
    DEFAULT_MAX_UNIQUE,
    FASTP_VERSION,
    FLASH_MAX_MISMATCH,
    FLASH_MIN_OVERLAP,
    FLASH_VERSION,
)


ABOUT_TEXT = f"""HIVAmpliconAssemble

用途：对 HIV 扩增子 Illumina 双端读段进行 fastp 质量控制、FLASH 合并、去冗余，并用 CAP3 做 de novo 组装，输出 contig FASTA。

FLASH {FLASH_VERSION}
出处：https://ccb.jhu.edu/software/FLASH/
许可：开源软件

fastp {FASTP_VERSION}
出处：https://github.com/OpenGene/fastp
许可：MIT

CAP3 {CAP3_VERSION}
出处：https://faculty.sites.iastate.edu/xqhuang/cap3-assembly-program
许可：非营利机构可免费使用；商业使用需另行授权。本程序按非营利科研自用分发官网程序，不得用于商业再分发。

Cygwin：用于在 Windows 上运行官网 32 位 Cygwin 版 CAP3。
WSL / Ubuntu 24.04 LTS：用于优先运行官网 64 位 Linux 版 CAP3 和 fastp。
Windows fastp.exe：WSL 不可用时的 fastp 回退程序。
"""


class App(tk.Tk):
    def __init__(self) -> None:
        super().__init__()
        self.title(APP_NAME)
        self.geometry("820x680")
        self.cancel_event = threading.Event()
        self.worker: threading.Thread | None = None
        settings = load_settings()

        self.input_var = tk.StringVar(value=settings.get("input_dir", ""))
        self.output_var = tk.StringVar(value=settings.get("output_dir", ""))
        self.max_unique_var = tk.StringVar(value=str(settings.get("max_unique", DEFAULT_MAX_UNIQUE)))
        self.flash_min_var = tk.StringVar(value=str(settings.get("flash_min_overlap", FLASH_MIN_OVERLAP)))
        self.flash_mismatch_var = tk.StringVar(value=str(settings.get("flash_max_mismatch", FLASH_MAX_MISMATCH)))
        self.cap3_overlap_var = tk.StringVar(value=str(settings.get("cap3_overlap", CAP3_OVERLAP)))
        self.cap3_identity_var = tk.StringVar(value=str(settings.get("cap3_identity", CAP3_IDENTITY)))
        self.runtime_var = tk.StringVar(value="运行环境：尚未检测")
        self.status_var = tk.StringVar(value="就绪")

        self._build()
        self._refresh_runtime()

    def _build(self) -> None:
        pad = {"padx": 10, "pady": 4}
        frm = ttk.Frame(self)
        frm.pack(fill="both", expand=True)

        ttk.Label(frm, text="输入文件夹").grid(row=0, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.input_var, width=70).grid(row=0, column=1, sticky="ew", **pad)
        ttk.Button(frm, text="浏览", command=self._choose_input).grid(row=0, column=2, **pad)

        ttk.Label(frm, text="输出目录").grid(row=1, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.output_var, width=70).grid(row=1, column=1, sticky="ew", **pad)
        ttk.Button(frm, text="浏览", command=self._choose_output).grid(row=1, column=2, **pad)

        ttk.Label(frm, text="去冗余后序列上限").grid(row=2, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.max_unique_var, width=12).grid(row=2, column=1, sticky="w", **pad)
        ttk.Label(
            frm,
            text="超过此值会失败，建议先检查扩增子多样性或过滤低质量读段",
            wraplength=520,
        ).grid(row=3, column=1, columnspan=2, sticky="w", **pad)

        advanced = ttk.LabelFrame(frm, text="高级设置")
        advanced.grid(row=4, column=0, columnspan=3, sticky="ew", padx=10, pady=6)
        ttk.Label(advanced, text="FLASH 最小重叠 -m").grid(row=0, column=0, sticky="w", padx=8, pady=4)
        ttk.Entry(advanced, textvariable=self.flash_min_var, width=10).grid(row=0, column=1, sticky="w", padx=8)
        ttk.Label(advanced, text="FLASH 最大错配比例 -x").grid(row=0, column=2, sticky="w", padx=8)
        ttk.Entry(advanced, textvariable=self.flash_mismatch_var, width=10).grid(row=0, column=3, sticky="w", padx=8)
        ttk.Label(advanced, text="CAP3 重叠长度 -o").grid(row=1, column=0, sticky="w", padx=8, pady=4)
        ttk.Entry(advanced, textvariable=self.cap3_overlap_var, width=10).grid(row=1, column=1, sticky="w", padx=8)
        ttk.Label(advanced, text="CAP3 重叠一致性 -p").grid(row=1, column=2, sticky="w", padx=8)
        ttk.Entry(advanced, textvariable=self.cap3_identity_var, width=10).grid(row=1, column=3, sticky="w", padx=8)

        ttk.Label(frm, textvariable=self.runtime_var).grid(row=5, column=0, columnspan=3, sticky="w", **pad)
        ttk.Label(frm, textvariable=self.status_var).grid(row=6, column=0, columnspan=3, sticky="w", **pad)

        btns = ttk.Frame(frm)
        btns.grid(row=7, column=0, columnspan=3, sticky="w", **pad)
        self.start_btn = ttk.Button(btns, text="开始", command=self._start)
        self.start_btn.pack(side="left", padx=4)
        self.cancel_btn = ttk.Button(btns, text="取消", command=self._cancel, state="disabled")
        self.cancel_btn.pack(side="left", padx=4)
        ttk.Button(btns, text="打开输出目录", command=self._open_output).pack(side="left", padx=4)
        ttk.Button(btns, text="关于", command=self._about).pack(side="left", padx=4)

        ttk.Label(frm, text="批次清单").grid(row=8, column=0, sticky="w", **pad)
        self.summary = tk.Text(frm, height=16, wrap="word")
        self.summary.grid(row=9, column=0, columnspan=3, sticky="nsew", padx=10, pady=6)
        frm.columnconfigure(1, weight=1)
        frm.rowconfigure(9, weight=1)

    def _choose_input(self) -> None:
        path = filedialog.askdirectory(title="选择输入文件夹")
        if path:
            self.input_var.set(path)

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
                f"CAP3 {tools.cap3_version}（{tools.cap3_label}）"
            )
        except BatchError as exc:
            self.runtime_var.set(f"运行环境：{exc}")

    def _read_options(self) -> AnalysisOptions | None:
        try:
            options = AnalysisOptions(
                max_unique=int(self.max_unique_var.get().strip()),
                flash_min_overlap=int(self.flash_min_var.get().strip()),
                flash_max_mismatch=float(self.flash_mismatch_var.get().strip()),
                cap3_overlap=int(self.cap3_overlap_var.get().strip()),
                cap3_identity=int(self.cap3_identity_var.get().strip()),
            )
            options.validate()
        except ValueError:
            messagebox.showerror(APP_NAME, "高级设置和序列上限必须是数字")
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
            detect_toolchain()
        except BatchError as exc:
            messagebox.showerror(APP_NAME, str(exc))
            return

        self.cancel_event.clear()
        self.start_btn.configure(state="disabled")
        self.cancel_btn.configure(state="normal")
        self.summary.delete("1.0", "end")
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
            self.after(0, lambda: self.status_var.set(text))
            self.after(0, lambda: self.runtime_var.set(f"运行环境：{runtime}"))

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
            )
            save_settings(input_dir, output_dir, options)
            self.after(0, lambda: self._finish(summary, None))
        except BatchError as exc:
            self.after(0, lambda: self._finish("", str(exc)))
        except Exception as exc:  # noqa: BLE001
            self.after(0, lambda: self._finish("", f"未预期错误: {exc}"))

    def _finish(self, summary: str, error: str | None) -> None:
        self.start_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        if error:
            self.status_var.set("未开始")
            messagebox.showerror(APP_NAME, error)
            return
        self.status_var.set("完成")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", summary)

    def _cancel(self) -> None:
        self.cancel_event.set()
        self.status_var.set("正在取消…")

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

    def _about(self) -> None:
        messagebox.showinfo("关于", ABOUT_TEXT + f"\n版本 {__version__}")


def run_gui() -> None:
    app = App()
    app.mainloop()
