from __future__ import annotations

import subprocess
import sys
import tkinter as tk
from pathlib import Path
from tkinter import ttk

from hiv_assemble.fastq.filename_parser import looks_like_fastq

CHOOSE_TITLE = "浏览"
CHOOSE_PROMPT = "选择一个输入文件夹，或一组 FASTQ 文件"


def choose_input(parent: tk.Misc, initial_dir: str = "") -> list[str] | None:
    start = _start_dir(initial_dir)
    if sys.platform == "darwin":
        try:
            return _choose_input_macos()
        except (OSError, RuntimeError):
            pass
    return _choose_input_tk(parent, start)


def _start_dir(initial_dir: str) -> Path:
    path = Path(initial_dir).expanduser() if initial_dir.strip() else Path.home()
    if path.is_file():
        path = path.parent
    if path.is_dir():
        return path
    return Path.home()


def _choose_input_macos() -> list[str] | None:
    script = """
ObjC.import("AppKit");
function run() {
  var panel = $.NSOpenPanel.openPanel;
  panel.canChooseFiles = true;
  panel.canChooseDirectories = true;
  panel.allowsMultipleSelection = true;
  panel.canCreateDirectories = false;
  panel.title = "浏览";
  panel.message = "选择一个输入文件夹，或一组 FASTQ 文件";
  panel.prompt = "选择";
  var result = panel.runModal;
  if (result != $.NSModalResponseOK) {
    return "";
  }
  var urls = panel.URLs;
  var paths = [];
  for (var i = 0; i < urls.count; i++) {
    paths.push(ObjC.unwrap(urls.objectAtIndex(i).path));
  }
  return paths.join("\\n");
}
"""
    completed = subprocess.run(
        ["osascript", "-l", "JavaScript", "-e", script],
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        raise RuntimeError(completed.stderr.strip() or "无法打开浏览对话框")
    text = completed.stdout.strip()
    if not text:
        return None
    return [line for line in text.splitlines() if line]


def _choose_input_tk(parent: tk.Misc, start: Path) -> list[str] | None:
    dialog = _InputChooser(parent, start)
    parent.wait_window(dialog)
    return dialog.result


class _InputChooser(tk.Toplevel):
    def __init__(self, parent: tk.Misc, start: Path) -> None:
        super().__init__(parent)
        self.title(CHOOSE_TITLE)
        self.result: list[str] | None = None
        self.current = start
        self.transient(parent)
        self.grab_set()
        self.geometry("720x480")

        ttk.Label(self, text=CHOOSE_PROMPT).pack(anchor="w", padx=12, pady=(12, 4))
        self.path_var = tk.StringVar(value=str(self.current))
        ttk.Label(self, textvariable=self.path_var).pack(anchor="w", padx=12)

        wrap = ttk.Frame(self)
        wrap.pack(fill="both", expand=True, padx=12, pady=8)
        self.listbox = tk.Listbox(wrap, selectmode="extended")
        scroll = ttk.Scrollbar(wrap, orient="vertical", command=self.listbox.yview)
        self.listbox.configure(yscrollcommand=scroll.set)
        self.listbox.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        self.listbox.bind("<Double-1>", self._on_double)
        self._entries: list[Path] = []

        buttons = ttk.Frame(self)
        buttons.pack(fill="x", padx=12, pady=(0, 12))
        ttk.Button(buttons, text="上级目录", command=self._go_up).pack(side="left")
        ttk.Button(buttons, text="选择此文件夹", command=self._choose_current).pack(side="left", padx=(8, 0))
        ttk.Button(buttons, text="取消", command=self._cancel).pack(side="right")
        ttk.Button(buttons, text="选择", command=self._choose_selection).pack(side="right", padx=(0, 8))
        self.protocol("WM_DELETE_WINDOW", self._cancel)
        self._reload()

    def _reload(self) -> None:
        self.path_var.set(str(self.current))
        self.listbox.delete(0, "end")
        self._entries = []
        try:
            children = sorted(self.current.iterdir(), key=lambda path: (not path.is_dir(), path.name.lower()))
        except OSError:
            children = []
        for path in children:
            if path.is_dir():
                self.listbox.insert("end", f"[文件夹] {path.name}")
                self._entries.append(path)
            elif path.is_file() and looks_like_fastq(path.name):
                self.listbox.insert("end", path.name)
                self._entries.append(path)

    def _selected_paths(self) -> list[Path]:
        return [self._entries[index] for index in self.listbox.curselection()]

    def _on_double(self, _event=None) -> None:
        selected = self._selected_paths()
        if len(selected) == 1 and selected[0].is_dir():
            self.current = selected[0]
            self._reload()

    def _go_up(self) -> None:
        parent = self.current.parent
        if parent != self.current:
            self.current = parent
            self._reload()

    def _choose_current(self) -> None:
        self.result = [str(self.current)]
        self.destroy()

    def _choose_selection(self) -> None:
        selected = self._selected_paths()
        if not selected:
            return
        self.result = [str(path) for path in selected]
        self.destroy()

    def _cancel(self) -> None:
        self.result = None
        self.destroy()
