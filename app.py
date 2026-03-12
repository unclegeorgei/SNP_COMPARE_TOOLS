"""Tkinter GUI entry for comparing touchstone files and generating reports."""

from __future__ import annotations

from dataclasses import dataclass, field
import queue
import random
import re
import threading
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from typing import Callable

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
import numpy as np

from alignment import AlignmentError, align_and_interpolate
from error_calc import compute_error_percent
from plotting import PlotError, save_comparison_plot, save_error_plot
from report_builder import (
    CaseResult,
    ElementResult,
    ReportMeta,
    build_report_html,
    write_report,
)
from touchstone_utils import ParseError, extract_parameter_series, load_network


MAX_ELEMENTS = 16
MAX_COMBO_NPORTS = 20
EXT_PORT_RE = re.compile(r"\.s(\d+)p$", re.IGNORECASE)
BNP_PORT_RE = re.compile(r"\.b(\d+)p$", re.IGNORECASE)
NUM_PORTS_RE = re.compile(r"^\s*\[\s*Number\s+of\s+Ports\s*\]\s*(\d+)\s*$", re.IGNORECASE)


def is_touchstone_file(path: Path) -> bool:
    return bool(re.search(r"\.(s\d+p|snp)$", path.name, flags=re.IGNORECASE))


def list_touchstone_files(folder: Path) -> list[Path]:
    return sorted([p for p in folder.iterdir() if p.is_file() and is_touchstone_file(p)])


def infer_nports_fast(path: Path) -> int | None:
    m = EXT_PORT_RE.search(path.name)
    if m:
        return int(m.group(1))
    mb = BNP_PORT_RE.search(path.name)
    if mb:
        return int(mb.group(1))
    try:
        with path.open("r", encoding="utf-8", errors="ignore") as f:
            for raw in f:
                line = raw.strip()
                if not line:
                    continue
                p = NUM_PORTS_RE.match(line)
                if p:
                    return int(p.group(1))
                if line.startswith(("!", "#")):
                    continue
                tokens = line.split()
                try:
                    nums = [float(tok) for tok in tokens]
                except ValueError:
                    break
                if len(nums) >= 3:
                    pair_count = len(nums) - 1
                    if pair_count % 2 == 0:
                        n2 = pair_count // 2
                        n = int(round(n2 ** 0.5))
                        if n > 0 and n * n == n2:
                            return n
                break
    except Exception:
        return None
    return None


def convert_bnp_to_snp_tree(root_folder: Path) -> tuple[int, list[str]]:
    converted = 0
    warnings: list[str] = []
    bnp_files = sorted([p for p in root_folder.rglob("*") if p.is_file() and p.suffix.lower() == ".bnp"])
    for src in bnp_files:
        nports = infer_nports_fast(src)
        if not nports:
            warnings.append(f"{src}（无法识别端口数，未转换）")
            continue
        dst = src.with_suffix(f".s{nports}p")
        try:
            dst.write_bytes(src.read_bytes())
            converted += 1
        except Exception as exc:
            warnings.append(f"{src}（转换失败: {exc}）")
    return converted, warnings


@dataclass
class CaseSelector:
    case_name: str
    case_dir: Path
    file_a: Path
    file_b: Path
    element_map_a: dict[str, tuple[int, int, str]]
    element_options_a: list[str]
    element_map_b: dict[str, tuple[int, int, str]]
    element_options_b: list[str]
    container: ttk.LabelFrame
    selectors_frame: ttk.Frame
    count_var: tk.IntVar
    snp_count: int
    nports_a: int
    nports_b: int
    use_text_mode: bool = False
    default_elements_a: list[str] = field(default_factory=list)
    default_elements_b: list[str] = field(default_factory=list)
    element_var_pairs: list[tuple[tk.StringVar, tk.StringVar]] = field(default_factory=list)


class CompareApp:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self.root.title("Touchstone SNP Compare")
        self.root.geometry("1120x760")

        self.mode_var = tk.StringVar(value="compare")
        self.folder_var = tk.StringVar()
        self.compare_matrix_type_var = tk.StringVar(value="S")
        self.report_matrix_type_var = tk.StringVar(value="S")
        self.file_a_var = tk.StringVar()
        self.file_b_var = tk.StringVar()
        self.compare_element_count_var = tk.IntVar(value=1)
        self.status_var = tk.StringVar(value="请选择文件夹并扫描")

        self.competitor_version_var = tk.StringVar()
        self.sonicpi_version_var = tk.StringVar()
        self.tester_var = tk.StringVar()
        self.test_date_var = tk.StringVar()
        self.tolerance_var = tk.StringVar(value="5")

        self.compare_element_map: dict[str, tuple[int, int]] = {}
        self.compare_element_options: list[str] = []
        self.compare_element_map_a: dict[str, tuple[int, int, str]] = {}
        self.compare_element_options_a: list[str] = []
        self.compare_element_map_b: dict[str, tuple[int, int, str]] = {}
        self.compare_element_options_b: list[str] = []
        self.compare_element_var_pairs: list[tuple[tk.StringVar, tk.StringVar]] = []
        self.compare_file_count = 1
        self.compare_default_elements_a: list[str] = []
        self.compare_default_elements_b: list[str] = []
        self.default_pair_cache: dict[tuple[str, int], list[str]] = {}
        self.compare_force_type: str | None = None
        self.report_force_type: str | None = None
        self.compare_results_cache: list[dict[str, object]] = []
        self.compare_canvas: FigureCanvasTkAgg | None = None
        self.compare_figure: Figure | None = None

        self.case_selectors: list[CaseSelector] = []
        self.subfolder_warnings: list[str] = []
        self.spd_fallback_warnings: list[str] = []
        self.scan_progress_var = tk.StringVar(value="扫描状态：空闲")
        self.scan_queue: queue.Queue[tuple[str, object]] = queue.Queue()
        self.scan_running = False
        self.last_convert_count = 0
        self.last_convert_warnings: list[str] = []

        self._build_ui()
        self._update_mode_state()

    def _build_ui(self) -> None:
        pad = {"padx": 8, "pady": 6}
        frame = ttk.Frame(self.root)
        frame.pack(fill="both", expand=True, padx=10, pady=10)

        ttk.Label(frame, text="工作模式:").grid(row=0, column=0, sticky="e", **pad)
        mode_bar = ttk.Frame(frame)
        mode_bar.grid(row=0, column=1, columnspan=4, sticky="w", **pad)
        ttk.Radiobutton(
            mode_bar,
            text="执行比较",
            variable=self.mode_var,
            value="compare",
            command=self._update_mode_state,
        ).grid(row=0, column=0, padx=4)
        ttk.Radiobutton(
            mode_bar,
            text="生成报告",
            variable=self.mode_var,
            value="report",
            command=self._update_mode_state,
        ).grid(row=0, column=1, padx=4)

        ttk.Label(frame, text="文件夹路径:").grid(row=1, column=0, sticky="e", **pad)
        ttk.Entry(frame, textvariable=self.folder_var, width=90).grid(
            row=1, column=1, columnspan=4, sticky="we", **pad
        )
        ttk.Button(frame, text="选择", command=self._pick_folder).grid(row=1, column=5, **pad)
        self.scan_button = ttk.Button(frame, text="扫描", command=self._scan_folder)
        self.scan_button.grid(row=1, column=6, **pad)

        self.compare_frame = ttk.LabelFrame(frame, text="执行比较配置")
        self.compare_frame.grid(row=2, column=0, columnspan=7, sticky="we", **pad)
        self._build_compare_section(self.compare_frame)

        self.report_frame = ttk.LabelFrame(frame, text="报告配置")
        self.report_frame.grid(row=3, column=0, columnspan=7, sticky="nsew", **pad)
        self._build_report_section(self.report_frame)

        ttk.Label(frame, textvariable=self.status_var, foreground="#1f4f99").grid(
            row=4, column=0, columnspan=7, sticky="w", **pad
        )
        ttk.Label(frame, textvariable=self.scan_progress_var, foreground="#666666").grid(
            row=5, column=0, columnspan=7, sticky="w", **pad
        )
        self.scan_progress = ttk.Progressbar(frame, mode="determinate", maximum=100, value=0)
        self.scan_progress.grid(row=6, column=0, columnspan=7, sticky="we", padx=8, pady=4)

        frame.columnconfigure(4, weight=1)
        frame.rowconfigure(3, weight=1)

    def _build_compare_section(self, parent: ttk.LabelFrame) -> None:
        pad = {"padx": 8, "pady": 6}

        ttk.Label(parent, text="参数类型:").grid(row=0, column=0, sticky="e", **pad)
        self.compare_matrix_combo = ttk.Combobox(
            parent,
            textvariable=self.compare_matrix_type_var,
            state="readonly",
            values=["S", "Z"],
            width=10,
        )
        self.compare_matrix_combo.grid(row=0, column=1, sticky="w", **pad)
        self.compare_matrix_combo.bind("<<ComboboxSelected>>", self._on_compare_matrix_change)

        ttk.Label(parent, text="文件 A:").grid(row=1, column=0, sticky="e", **pad)
        self.file_a_combo = ttk.Combobox(parent, textvariable=self.file_a_var, state="readonly", width=42)
        self.file_a_combo.grid(row=1, column=1, sticky="w", **pad)
        self.file_a_combo.bind("<<ComboboxSelected>>", lambda _e: self._refresh_compare_elements())

        ttk.Label(parent, text="文件 B:").grid(row=1, column=2, sticky="e", **pad)
        self.file_b_combo = ttk.Combobox(parent, textvariable=self.file_b_var, state="readonly", width=42)
        self.file_b_combo.grid(row=1, column=3, sticky="w", **pad)
        self.file_b_combo.bind("<<ComboboxSelected>>", lambda _e: self._refresh_compare_elements())

        ttk.Label(parent, text="元素个数:").grid(row=2, column=0, sticky="e", **pad)
        self.compare_count_spin = ttk.Spinbox(
            parent,
            from_=1,
            to=MAX_ELEMENTS,
            width=8,
            textvariable=self.compare_element_count_var,
            command=self._rebuild_compare_element_selectors,
        )
        self.compare_count_spin.grid(row=2, column=1, sticky="w", **pad)
        self.compare_count_spin.bind("<FocusOut>", lambda _e: self._rebuild_compare_element_selectors())
        self.compare_count_spin.state(["disabled"])

        self.compare_elements_frame = ttk.LabelFrame(parent, text="矩阵元素")
        self.compare_elements_frame.grid(row=3, column=0, columnspan=4, sticky="we", **pad)

        self.compare_button = ttk.Button(parent, text="执行比较", command=self._run_compare)
        self.compare_button.grid(row=4, column=0, sticky="w", **pad)
        self.compare_save_button = ttk.Button(
            parent, text="保存当前对比图", command=self._save_compare_figure
        )
        self.compare_save_button.grid(row=4, column=1, sticky="w", **pad)
        self.compare_save_button.state(["disabled"])

        self.compare_plot_frame = ttk.LabelFrame(parent, text="对比图预览")
        self.compare_plot_frame.grid(row=5, column=0, columnspan=4, sticky="we", **pad)

        parent.columnconfigure(3, weight=1)
        self._rebuild_compare_element_selectors()

    def _build_report_section(self, parent: ttk.LabelFrame) -> None:
        pad = {"padx": 8, "pady": 6}

        meta = ttk.Frame(parent)
        meta.pack(fill="x", expand=False)

        ttk.Label(meta, text="友商版本:").grid(row=0, column=0, sticky="e", **pad)
        ttk.Entry(meta, textvariable=self.competitor_version_var, width=24).grid(row=0, column=1, **pad)
        ttk.Label(meta, text="SonicPI版本:").grid(row=0, column=2, sticky="e", **pad)
        ttk.Entry(meta, textvariable=self.sonicpi_version_var, width=24).grid(row=0, column=3, **pad)

        ttk.Label(meta, text="测试人:").grid(row=1, column=0, sticky="e", **pad)
        ttk.Entry(meta, textvariable=self.tester_var, width=24).grid(row=1, column=1, **pad)
        ttk.Label(meta, text="测试日期:").grid(row=1, column=2, sticky="e", **pad)
        ttk.Entry(meta, textvariable=self.test_date_var, width=24).grid(row=1, column=3, **pad)

        ttk.Label(meta, text="参数类型:").grid(row=2, column=0, sticky="e", **pad)
        self.report_matrix_combo = ttk.Combobox(
            meta,
            textvariable=self.report_matrix_type_var,
            state="readonly",
            values=["S", "Z"],
            width=10,
        )
        self.report_matrix_combo.grid(row=2, column=1, sticky="w", **pad)
        self.report_matrix_combo.bind("<<ComboboxSelected>>", self._on_report_matrix_change)

        ttk.Label(meta, text="容许误差(%):").grid(row=3, column=0, sticky="e", **pad)
        ttk.Entry(meta, textvariable=self.tolerance_var, width=24).grid(row=3, column=1, sticky="w", **pad)
        self.report_button = ttk.Button(meta, text="生成报告", command=self._generate_report)
        self.report_button.grid(row=3, column=2, sticky="w", **pad)

        meta.columnconfigure(4, weight=1)

        list_container = ttk.LabelFrame(parent, text="子文件夹配置（每个案例单独选择元素）")
        list_container.pack(fill="both", expand=True, padx=8, pady=8)

        self.case_canvas = tk.Canvas(list_container, borderwidth=0)
        self.case_scroll = ttk.Scrollbar(list_container, orient="vertical", command=self.case_canvas.yview)
        self.case_inner = ttk.Frame(self.case_canvas)

        self.case_inner.bind(
            "<Configure>",
            lambda _e: self.case_canvas.configure(scrollregion=self.case_canvas.bbox("all")),
        )

        self.case_canvas.create_window((0, 0), window=self.case_inner, anchor="nw")
        self.case_canvas.configure(yscrollcommand=self.case_scroll.set)

        self.case_canvas.pack(side="left", fill="both", expand=True)
        self.case_scroll.pack(side="right", fill="y")

    def _update_mode_state(self) -> None:
        mode = self.mode_var.get()
        if mode == "compare":
            self.compare_button.state(["!disabled"])
            self.report_button.state(["disabled"])
            self.compare_frame.grid()
            self.report_frame.grid_remove()
            self.compare_frame.configure(text="执行比较配置")
        else:
            self.compare_button.state(["disabled"])
            self.report_button.state(["!disabled"])
            self.compare_frame.grid_remove()
            self.report_frame.grid()
            self.report_frame.configure(text="报告配置")

    def _on_compare_matrix_change(self, _event: object | None = None) -> None:
        self.compare_force_type = self.compare_matrix_type_var.get().strip().upper()
        self._refresh_compare_elements()

    def _on_report_matrix_change(self, _event: object | None = None) -> None:
        self.report_force_type = self.report_matrix_type_var.get().strip().upper()
        self._scan_folder()

    def _pick_folder(self) -> None:
        path = filedialog.askdirectory(title="选择文件夹")
        if path:
            self.folder_var.set(path)
            self._scan_folder()

    def _scan_folder(self) -> None:
        if self.scan_running:
            self.status_var.set("扫描进行中，请稍候")
            return

        folder_text = self.folder_var.get().strip()
        if not folder_text:
            self.status_var.set("请先选择文件夹")
            return

        folder = Path(folder_text)
        if not folder.exists() or not folder.is_dir():
            self.status_var.set("文件夹路径无效")
            return

        mode = self.mode_var.get()
        matrix_type = (
            self.compare_matrix_type_var.get().strip().upper()
            if mode == "compare"
            else self.report_matrix_type_var.get().strip().upper()
        )
        self.scan_running = True
        self.scan_button.state(["disabled"])
        self.scan_progress.configure(mode="determinate", maximum=100, value=0)
        self.scan_progress_var.set("扫描状态：准备中")
        self.status_var.set("扫描中，请稍候...")
        self.scan_queue = queue.Queue()
        self.default_pair_cache.clear()

        t = threading.Thread(
            target=self._scan_worker,
            args=(folder, mode, matrix_type),
            daemon=True,
        )
        t.start()
        self.root.after(100, self._poll_scan_queue)

    def _scan_worker(self, folder: Path, mode: str, matrix_type: str) -> None:
        try:
            self.scan_queue.put(("progress", {"value": 0, "total": 1, "text": "预处理 .bnp 文件"}))
            converted_count, convert_warnings = convert_bnp_to_snp_tree(folder)
            self.scan_queue.put(
                (
                    "convert_done",
                    {"converted_count": converted_count, "convert_warnings": convert_warnings},
                )
            )

            if mode == "compare":
                files = list_touchstone_files(folder)
                names = [p.name for p in files]
                self.scan_queue.put(
                    ("compare_done", {"names": names, "count": len(files), "folder": folder})
                )
            else:
                dirs = [d for d in sorted(folder.rglob("*")) if d.is_dir()]
                total = max(1, len(dirs))
                cases_payload: list[dict[str, object]] = []
                subfolder_warnings: list[str] = []
                spd_fallback_warnings: list[str] = []

                for idx, candidate in enumerate(dirs, start=1):
                    self.scan_queue.put(
                        (
                            "progress",
                            {
                                "value": idx,
                                "total": total,
                                "text": f"扫描子文件夹 {idx}/{total}",
                            },
                        )
                    )
                    files = list_touchstone_files(candidate)
                    if not files:
                        continue

                    folder_case_name = str(candidate.relative_to(folder))
                    if len(files) < 2:
                        subfolder_warnings.append(f"{folder_case_name}（参数文件少于 2 个）")
                        continue

                    spd_files = sorted(
                        [p for p in candidate.iterdir() if p.is_file() and p.suffix.lower() == ".spd"]
                    )
                    if spd_files:
                        case_name = spd_files[0].stem
                    else:
                        case_name = folder_case_name
                        spd_fallback_warnings.append(
                            f"{folder_case_name}（未找到 .spd，案例名回退为子文件夹名）"
                        )

                    file_a, file_b = files[0], files[1]
                    nports_a = infer_nports_fast(file_a)
                    nports_b = infer_nports_fast(file_b)
                    if nports_a is None or nports_b is None:
                        subfolder_warnings.append(
                            f"{folder_case_name}（无法快速识别端口数，请改为 .sNp 命名）"
                        )
                        continue
                    nports_base = min(nports_a, nports_b)
                    use_text_mode = max(nports_a, nports_b) > MAX_COMBO_NPORTS
                    element_options_a: list[str] = []
                    element_map_a: dict[str, tuple[int, int, str]] = {}
                    element_options_b: list[str] = []
                    element_map_b: dict[str, tuple[int, int, str]] = {}
                    if not use_text_mode:
                        element_options_a, element_map_a = self._build_dual_type_options(nports_a)
                        element_options_b, element_map_b = self._build_dual_type_options(nports_b)

                    snp_count = len(files)
                    default_elements_a = self._build_default_elements(
                        nports=nports_base,
                        count=snp_count,
                        force_type=self.report_force_type,
                    )
                    default_elements_b = list(default_elements_a)
                    cases_payload.append(
                        {
                            "case_name": case_name,
                            "case_dir": str(candidate),
                            "file_a": str(file_a),
                            "file_b": str(file_b),
                            "element_map_a": element_map_a,
                            "element_options_a": element_options_a,
                            "element_map_b": element_map_b,
                            "element_options_b": element_options_b,
                            "snp_count": snp_count,
                            "nports_a": nports_a,
                            "nports_b": nports_b,
                            "use_text_mode": use_text_mode,
                            "default_elements_a": default_elements_a,
                            "default_elements_b": default_elements_b,
                        }
                    )

                self.scan_queue.put(
                    (
                        "report_done",
                        {
                            "cases": cases_payload,
                            "subfolder_warnings": subfolder_warnings,
                            "spd_fallback_warnings": spd_fallback_warnings,
                        },
                    )
                )
        except Exception as exc:
            self.scan_queue.put(("scan_error", str(exc)))
        finally:
            self.scan_queue.put(("scan_finished", None))

    def _poll_scan_queue(self) -> None:
        while True:
            try:
                event, payload = self.scan_queue.get_nowait()
            except queue.Empty:
                break

            if event == "progress":
                data = payload if isinstance(payload, dict) else {}
                total = max(1, int(data.get("total", 1)))
                value = max(0, min(total, int(data.get("value", 0))))
                self.scan_progress.configure(mode="determinate", maximum=total, value=value)
                self.scan_progress_var.set(f"扫描状态：{data.get('text', '')}")
            elif event == "convert_done":
                data = payload if isinstance(payload, dict) else {}
                self.last_convert_count = int(data.get("converted_count", 0))
                self.last_convert_warnings = list(data.get("convert_warnings", []))
            elif event == "compare_done":
                data = payload if isinstance(payload, dict) else {}
                self._apply_compare_scan_result(
                    names=list(data.get("names", [])),
                    count=int(data.get("count", 0)),
                )
            elif event == "report_done":
                data = payload if isinstance(payload, dict) else {}
                self._apply_report_scan_result(
                    cases_payload=list(data.get("cases", [])),
                    subfolder_warnings=list(data.get("subfolder_warnings", [])),
                    spd_fallback_warnings=list(data.get("spd_fallback_warnings", [])),
                )
            elif event == "scan_error":
                self.status_var.set(f"扫描失败: {payload}")
                messagebox.showerror("扫描失败", str(payload))
            elif event == "scan_finished":
                self.scan_running = False
                self.scan_button.state(["!disabled"])
                self.scan_progress_var.set("扫描状态：完成")
                if self.last_convert_count > 0:
                    self.status_var.set(self.status_var.get() + f"；已转换 {self.last_convert_count} 个 .bnp")
                if self.last_convert_warnings:
                    messagebox.showwarning(
                        "BNP 转换警告",
                        "以下 .bnp 未成功转换为 .sNp:\n" + "\n".join(self.last_convert_warnings),
                    )
                self.last_convert_count = 0
                self.last_convert_warnings = []

        if self.scan_running:
            self.root.after(100, self._poll_scan_queue)

    def _apply_compare_scan_result(self, names: list[str], count: int) -> None:
        self.scan_progress.configure(mode="determinate", maximum=1, value=1)
        self.compare_file_count = max(1, count)
        self.file_a_combo["values"] = names
        self.file_b_combo["values"] = names

        if not names:
            self.file_a_var.set("")
            self.file_b_var.set("")
            self.compare_element_options = []
            self.compare_element_map.clear()
            self.compare_element_options_a = []
            self.compare_element_map_a.clear()
            self.compare_element_options_b = []
            self.compare_element_map_b.clear()
            self.compare_default_elements_a = []
            self.compare_default_elements_b = []
            self.compare_element_count_var.set(1)
            self.compare_count_spin.configure(to=1)
            self._rebuild_compare_element_selectors()
            self.status_var.set("扫描完成：根目录参数文件 0 个")
            return

        if self.file_a_var.get() not in names:
            self.file_a_var.set(names[0])
        if self.file_b_var.get() not in names:
            self.file_b_var.set(names[0 if len(names) == 1 else 1])

        self.compare_element_count_var.set(self.compare_file_count)
        self.compare_count_spin.configure(to=self.compare_file_count)
        self.compare_count_spin.state(["disabled"])
        self._refresh_compare_elements()
        self.status_var.set(f"扫描完成：根目录参数文件 {count} 个")

    def _apply_report_scan_result(
        self,
        cases_payload: list[dict[str, object]],
        subfolder_warnings: list[str],
        spd_fallback_warnings: list[str],
    ) -> None:
        self.scan_progress.configure(mode="determinate", maximum=1, value=1)
        for widget in self.case_inner.winfo_children():
            widget.destroy()
        self.case_selectors.clear()
        self.subfolder_warnings = subfolder_warnings
        self.spd_fallback_warnings = spd_fallback_warnings

        row = 0
        for item in cases_payload:
            case_name = str(item["case_name"])
            case_dir = Path(str(item["case_dir"]))
            file_a = Path(str(item["file_a"]))
            file_b = Path(str(item["file_b"]))
            element_map_a = dict(item["element_map_a"])
            element_options_a = list(item["element_options_a"])
            element_map_b = dict(item["element_map_b"])
            element_options_b = list(item["element_options_b"])
            snp_count = int(item["snp_count"])
            nports_a = int(item["nports_a"])
            nports_b = int(item["nports_b"])
            use_text_mode = bool(item["use_text_mode"])
            default_elements_a = list(item["default_elements_a"])
            default_elements_b = list(item["default_elements_b"])

            box = ttk.LabelFrame(
                self.case_inner,
                text=f"{case_name}  [{file_a.name} vs {file_b.name}]",
            )
            box.grid(row=row, column=0, sticky="we", padx=8, pady=6)
            box.columnconfigure(2, weight=1)

            count_var = tk.IntVar(value=max(1, snp_count))
            ttk.Label(box, text="元素个数:").grid(row=0, column=0, sticky="e", padx=6, pady=4)
            spin_to = max(1, snp_count)
            spin = ttk.Spinbox(box, from_=1, to=spin_to, width=8, textvariable=count_var)
            spin.grid(row=0, column=1, sticky="w", padx=6, pady=4)
            spin.state(["disabled"])

            selectors_frame = ttk.Frame(box)
            selectors_frame.grid(row=1, column=0, columnspan=3, sticky="we", padx=6, pady=4)

            case_selector = CaseSelector(
                case_name=case_name,
                case_dir=case_dir,
                file_a=file_a,
                file_b=file_b,
                element_map_a=element_map_a,
                element_options_a=element_options_a,
                element_map_b=element_map_b,
                element_options_b=element_options_b,
                container=box,
                selectors_frame=selectors_frame,
                count_var=count_var,
                snp_count=snp_count,
                nports_a=nports_a,
                nports_b=nports_b,
                use_text_mode=use_text_mode,
                default_elements_a=default_elements_a,
                default_elements_b=default_elements_b,
            )
            self.case_selectors.append(case_selector)

            spin.configure(command=lambda cs=case_selector: self._rebuild_case_element_selectors(cs))
            spin.bind("<FocusOut>", lambda _e, cs=case_selector: self._rebuild_case_element_selectors(cs))
            self._rebuild_case_element_selectors(case_selector)
            row += 1

        report_count = len(self.case_selectors)
        status = f"扫描完成：报告案例 {report_count} 个"
        if report_count == 0 and self.subfolder_warnings:
            status += f"；首个失败原因：{self.subfolder_warnings[0]}"
        elif report_count == 0:
            status += "；未发现包含参数文件的子文件夹"
        self.status_var.set(status)

    def _scan_compare_files(self, folder: Path) -> int:
        files = list_touchstone_files(folder)
        names = [p.name for p in files]

        self.file_a_combo["values"] = names
        self.file_b_combo["values"] = names

        if not names:
            self.file_a_var.set("")
            self.file_b_var.set("")
            self.compare_element_options = []
            self.compare_element_map.clear()
            self._rebuild_compare_element_selectors()
            return 0

        if self.file_a_var.get() not in names:
            self.file_a_var.set(names[0])
        if self.file_b_var.get() not in names:
            self.file_b_var.set(names[0 if len(names) == 1 else 1])

        self._refresh_compare_elements()
        return len(files)

    def _scan_report_cases(self, root_folder: Path) -> int:
        for widget in self.case_inner.winfo_children():
            widget.destroy()
        self.case_selectors.clear()
        self.subfolder_warnings.clear()
        self.spd_fallback_warnings.clear()

        matrix_type = self.report_matrix_type_var.get().strip().upper()
        row = 0
        for candidate in sorted(root_folder.rglob("*")):
            if not candidate.is_dir():
                continue
            files = list_touchstone_files(candidate)
            if not files:
                continue

            folder_case_name = str(candidate.relative_to(root_folder))
            if len(files) < 2:
                self.subfolder_warnings.append(f"{folder_case_name}（参数文件少于 2 个）")
                continue

            spd_files = sorted([p for p in candidate.iterdir() if p.is_file() and p.suffix.lower() == ".spd"])
            if spd_files:
                case_name = spd_files[0].stem
            else:
                case_name = folder_case_name
                self.spd_fallback_warnings.append(
                    f"{folder_case_name}（未找到 .spd，案例名回退为子文件夹名）"
                )

            file_a, file_b = files[0], files[1]
            try:
                nports_a = infer_nports_fast(file_a)
                nports_b = infer_nports_fast(file_b)
                if nports_a is None or nports_b is None:
                    self.subfolder_warnings.append(
                        f"{folder_case_name}（无法快速识别端口数，请改为 .sNp 命名）"
                    )
                    continue
                if nports_a != nports_b:
                    self.subfolder_warnings.append(
                        f"{folder_case_name}（端口数不同: A={nports_a}, B={nports_b}）"
                    )
                    continue

                nports = nports_a
                use_text_mode = max(nports_a, nports_b) > MAX_COMBO_NPORTS
                element_options_a: list[str] = []
                element_map_a: dict[str, tuple[int, int, str]] = {}
                element_options_b: list[str] = []
                element_map_b: dict[str, tuple[int, int, str]] = {}
                if not use_text_mode:
                    element_options_a, element_map_a = self._build_dual_type_options(nports_a)
                    element_options_b, element_map_b = self._build_dual_type_options(nports_b)

                snp_count = len(files)
                default_elements_a = self._build_default_elements(
                    nports=min(nports_a, nports_b),
                    count=snp_count,
                    force_type=self.report_force_type,
                )
                default_elements_b = list(default_elements_a)
            except Exception as exc:
                self.subfolder_warnings.append(f"{folder_case_name}（文件解析失败: {exc}）")
                continue

            box = ttk.LabelFrame(
                self.case_inner,
                text=f"{case_name}  [{file_a.name} vs {file_b.name}]",
            )
            box.grid(row=row, column=0, sticky="we", padx=8, pady=6)
            box.columnconfigure(2, weight=1)

            count_var = tk.IntVar(value=max(1, snp_count))
            ttk.Label(box, text="元素个数:").grid(row=0, column=0, sticky="e", padx=6, pady=4)
            spin_to = max(1, snp_count)
            spin = ttk.Spinbox(box, from_=1, to=spin_to, width=8, textvariable=count_var)
            spin.grid(row=0, column=1, sticky="w", padx=6, pady=4)
            spin.state(["disabled"])

            selectors_frame = ttk.Frame(box)
            selectors_frame.grid(row=1, column=0, columnspan=3, sticky="we", padx=6, pady=4)

            case_selector = CaseSelector(
                case_name=case_name,
                case_dir=candidate,
                file_a=file_a,
                file_b=file_b,
                element_map_a=element_map_a,
                element_options_a=element_options_a,
                element_map_b=element_map_b,
                element_options_b=element_options_b,
                container=box,
                selectors_frame=selectors_frame,
                count_var=count_var,
                snp_count=snp_count,
                nports_a=nports_a,
                nports_b=nports_b,
                use_text_mode=use_text_mode,
                default_elements_a=default_elements_a,
                default_elements_b=default_elements_b,
            )
            self.case_selectors.append(case_selector)

            spin.configure(command=lambda cs=case_selector: self._rebuild_case_element_selectors(cs))
            spin.bind("<FocusOut>", lambda _e, cs=case_selector: self._rebuild_case_element_selectors(cs))
            self._rebuild_case_element_selectors(case_selector)

            row += 1

        return len(self.case_selectors)

    @staticmethod
    def _format_element(matrix_type: str, i: int, j: int, nports: int) -> str:
        if nports <= 9:
            return f"{matrix_type}{i + 1}{j + 1}"
        return f"{matrix_type}{i + 1},{j + 1}"

    def _build_dual_type_options(self, nports: int) -> tuple[list[str], dict[str, tuple[int, int, str]]]:
        options: list[str] = []
        mapping: dict[str, tuple[int, int, str]] = {}
        for mtype in ("S", "Z"):
            for i in range(nports):
                for j in range(nports):
                    key = self._format_element(mtype, i, j, nports)
                    options.append(key)
                    mapping[key] = (i, j, mtype)
        return options, mapping

    def _pick_default_pair(self, matrix_type: str, nports: int) -> list[str]:
        key = (matrix_type.upper(), nports)
        if key in self.default_pair_cache:
            return self.default_pair_cache[key]

        if nports <= 1:
            elem = CompareApp._format_element(matrix_type, 0, 0, nports)
            self.default_pair_cache[key] = [elem]
            return self.default_pair_cache[key]

        diag = [CompareApp._format_element(matrix_type, k, k, nports) for k in range(nports)]
        offdiag = [
            CompareApp._format_element(matrix_type, i, j, nports)
            for i in range(nports)
            for j in range(nports)
            if i != j
        ]
        if not diag or not offdiag:
            pair = [CompareApp._format_element(matrix_type, 0, 0, nports)]
        else:
            pair = [random.choice(diag), random.choice(offdiag)]

        self.default_pair_cache[key] = pair
        return pair

    def _build_default_elements(
        self,
        nports: int,
        count: int,
        force_type: str | None,
    ) -> list[str]:
        if force_type in {"S", "Z"}:
            pair = self._pick_default_pair(force_type, nports)
        else:
            # Initial rule: diagonal defaults use Z, off-diagonal defaults use S.
            diag = self._pick_default_pair("Z", nports)[0]
            if nports <= 1:
                pair = [diag]
            else:
                off = self._pick_default_pair("S", nports)[1] if len(self._pick_default_pair("S", nports)) > 1 else self._pick_default_pair("S", nports)[0]
                pair = [diag, off]
        if count <= 1:
            return [pair[0]]
        if len(pair) == 1:
            return [pair[0] for _ in range(count)]
        return [pair[i % 2] for i in range(count)]

    def _refresh_compare_elements(self) -> None:
        try:
            file_a, file_b = self._resolve_compare_paths()
            net_a = load_network(str(file_a))
            net_b = load_network(str(file_b))

            self.compare_element_options_a, self.compare_element_map_a = self._build_dual_type_options(
                net_a.nports
            )
            self.compare_element_options_b, self.compare_element_map_b = self._build_dual_type_options(
                net_b.nports
            )
            self.compare_default_elements_a = self._build_default_elements(
                nports=net_a.nports,
                count=self.compare_file_count,
                force_type=self.compare_force_type,
            )
            self.compare_default_elements_b = self._build_default_elements(
                nports=net_b.nports,
                count=self.compare_file_count,
                force_type=self.compare_force_type,
            )
            self._rebuild_compare_element_selectors()
        except Exception:
            self.compare_element_options_a = []
            self.compare_element_map_a.clear()
            self.compare_element_options_b = []
            self.compare_element_map_b.clear()
            self.compare_default_elements_a = []
            self.compare_default_elements_b = []
            self._rebuild_compare_element_selectors()

    def _resolve_compare_paths(self) -> tuple[Path, Path]:
        folder = Path(self.folder_var.get().strip())
        if not folder.exists() or not folder.is_dir():
            raise ValueError("文件夹路径无效")

        file_a_name = self.file_a_var.get().strip()
        file_b_name = self.file_b_var.get().strip()
        if not file_a_name or not file_b_name:
            raise ValueError("请先选择根目录下两个参数文件")

        file_a = folder / file_a_name
        file_b = folder / file_b_name
        if not file_a.exists() or not file_b.exists():
            raise ValueError("比较文件不存在，请重新扫描")
        return file_a, file_b

    def _rebuild_compare_element_selectors(self) -> None:
        for widget in self.compare_elements_frame.winfo_children():
            widget.destroy()

        try:
            count = int(self.compare_element_count_var.get())
        except (ValueError, tk.TclError):
            count = 1
        # In auto mode, number of selectors always follows SNP file count.
        count = max(1, self.compare_file_count)
        self.compare_element_count_var.set(count)

        self.compare_element_var_pairs.clear()
        for idx in range(count):
            ttk.Label(self.compare_elements_frame, text=f"元素 {idx + 1}:").grid(
                row=idx, column=0, sticky="e", padx=6, pady=4
            )
            var_a = tk.StringVar()
            var_b = tk.StringVar()
            combo_a = ttk.Combobox(
                self.compare_elements_frame,
                textvariable=var_a,
                state="readonly",
                values=self.compare_element_options_a,
                width=16,
            )
            combo_a.grid(row=idx, column=1, sticky="w", padx=6, pady=4)
            ttk.Label(self.compare_elements_frame, text="vs").grid(
                row=idx, column=2, sticky="e", padx=4, pady=4
            )
            combo_b = ttk.Combobox(
                self.compare_elements_frame,
                textvariable=var_b,
                state="readonly",
                values=self.compare_element_options_b,
                width=16,
            )
            combo_b.grid(row=idx, column=3, sticky="w", padx=6, pady=4)

            if idx < len(self.compare_default_elements_a):
                var_a.set(self.compare_default_elements_a[idx])
            elif self.compare_element_options_a:
                var_a.set(self.compare_element_options_a[min(idx, len(self.compare_element_options_a) - 1)])

            if idx < len(self.compare_default_elements_b):
                var_b.set(self.compare_default_elements_b[idx])
            elif self.compare_element_options_b:
                var_b.set(self.compare_element_options_b[min(idx, len(self.compare_element_options_b) - 1)])

            self.compare_element_var_pairs.append((var_a, var_b))

    def _rebuild_case_element_selectors(self, case: CaseSelector) -> None:
        for widget in case.selectors_frame.winfo_children():
            widget.destroy()

        try:
            count = int(case.count_var.get())
        except (ValueError, tk.TclError):
            count = 1
        # In auto mode, number of selectors always follows case SNP file count.
        count = max(1, case.snp_count)
        case.count_var.set(count)
        case.element_var_pairs.clear()

        for idx in range(count):
            ttk.Label(case.selectors_frame, text=f"元素 {idx + 1}:").grid(
                row=idx, column=0, sticky="e", padx=6, pady=3
            )
            var_a = tk.StringVar()
            var_b = tk.StringVar()
            if case.use_text_mode:
                ttk.Entry(case.selectors_frame, textvariable=var_a, width=16).grid(
                    row=idx, column=1, sticky="w", padx=6, pady=3
                )
                ttk.Label(case.selectors_frame, text="vs").grid(
                    row=idx, column=2, sticky="e", padx=4, pady=3
                )
                ttk.Entry(case.selectors_frame, textvariable=var_b, width=16).grid(
                    row=idx, column=3, sticky="w", padx=6, pady=3
                )
                ttk.Label(case.selectors_frame, text="格式: S1,1 / Z2,3").grid(
                    row=idx, column=4, sticky="w", padx=6, pady=3
                )
            else:
                combo_a = ttk.Combobox(
                    case.selectors_frame,
                    textvariable=var_a,
                    state="readonly",
                    values=case.element_options_a,
                    width=16,
                )
                combo_a.grid(row=idx, column=1, sticky="w", padx=6, pady=3)
                ttk.Label(case.selectors_frame, text="vs").grid(
                    row=idx, column=2, sticky="e", padx=4, pady=3
                )
                combo_b = ttk.Combobox(
                    case.selectors_frame,
                    textvariable=var_b,
                    state="readonly",
                    values=case.element_options_b,
                    width=16,
                )
                combo_b.grid(row=idx, column=3, sticky="w", padx=6, pady=3)
            if idx < len(case.default_elements_a):
                var_a.set(case.default_elements_a[idx])
            elif case.element_options_a:
                var_a.set(case.element_options_a[min(idx, len(case.element_options_a) - 1)])
            if idx < len(case.default_elements_b):
                var_b.set(case.default_elements_b[idx])
            elif case.element_options_b:
                var_b.set(case.element_options_b[min(idx, len(case.element_options_b) - 1)])
            case.element_var_pairs.append((var_a, var_b))

    @staticmethod
    def _sanitize_name(text: str) -> str:
        return re.sub(r"[^A-Za-z0-9._-]", "_", text)

    @staticmethod
    def _parse_element_to_index(label: str, nports: int) -> tuple[int, int]:
        text = label.strip().upper()
        m = re.match(r"^[SZ]\s*(\d+)\s*,\s*(\d+)$", text)
        if m:
            i = int(m.group(1)) - 1
            j = int(m.group(2)) - 1
        else:
            m2 = re.match(r"^[SZ](\d)(\d)$", text)
            if not m2:
                raise ValueError("invalid label")
            i = int(m2.group(1)) - 1
            j = int(m2.group(2)) - 1
        if i < 0 or j < 0 or i >= nports or j >= nports:
            raise ValueError("index out of range")
        return i, j

    def _get_selected_compare_elements(
        self,
    ) -> list[tuple[str, str, tuple[int, int, str], tuple[int, int, str]]]:
        selected: list[tuple[str, str, tuple[int, int, str], tuple[int, int, str]]] = []
        for var_a, var_b in self.compare_element_var_pairs:
            elem_a = var_a.get().strip()
            elem_b = var_b.get().strip()
            if not elem_a or not elem_b:
                continue
            if elem_a not in self.compare_element_map_a:
                raise ValueError(f"文件A参数索引越界: {elem_a}")
            if elem_b not in self.compare_element_map_b:
                raise ValueError(f"文件B参数索引越界: {elem_b}")
            selected.append(
                (
                    elem_a,
                    elem_b,
                    self.compare_element_map_a[elem_a],
                    self.compare_element_map_b[elem_b],
                )
            )

        if not selected:
            raise ValueError("请至少选择一组矩阵元素")

        # Deduplicate by pair order
        dedup: dict[tuple[str, str], tuple[str, str, tuple[int, int, str], tuple[int, int, str]]] = {}
        for item in selected:
            dedup[(item[0], item[1])] = item
        return list(dedup.values())

    def _get_selected_case_elements(
        self, case: CaseSelector
    ) -> list[tuple[str, str, tuple[int, int, str], tuple[int, int, str]]]:
        selected: list[tuple[str, str, tuple[int, int, str], tuple[int, int, str]]] = []
        for var_a, var_b in case.element_var_pairs:
            elem_a = var_a.get().strip()
            elem_b = var_b.get().strip()
            if not elem_a or not elem_b:
                continue
            if case.use_text_mode:
                try:
                    parsed_a = self._parse_element_to_index(elem_a, case.nports_a)
                    parsed_b = self._parse_element_to_index(elem_b, case.nports_b)
                    idx_a = (parsed_a[0], parsed_a[1], elem_a.strip().upper()[0])
                    idx_b = (parsed_b[0], parsed_b[1], elem_b.strip().upper()[0])
                except ValueError:
                    raise ValueError(
                        f"案例 {case.case_name} 参数格式错误: {elem_a} vs {elem_b}，请用 S1,1 或 Z2,3"
                    )
            else:
                if elem_a not in case.element_map_a:
                    raise ValueError(f"案例 {case.case_name} 文件A参数索引越界: {elem_a}")
                if elem_b not in case.element_map_b:
                    raise ValueError(f"案例 {case.case_name} 文件B参数索引越界: {elem_b}")
                idx_a = case.element_map_a[elem_a]
                idx_b = case.element_map_b[elem_b]
            selected.append((elem_a, elem_b, idx_a, idx_b))

        if not selected:
            raise ValueError(f"案例 {case.case_name} 未选择矩阵元素")

        dedup: dict[tuple[str, str], tuple[str, str, tuple[int, int, str], tuple[int, int, str]]] = {}
        for item in selected:
            dedup[(item[0], item[1])] = item
        return list(dedup.values())

    def _compare_pair_for_elements(
        self,
        file_a: Path,
        file_b: Path,
        matrix_type: str,
        elements: list[str],
        element_map: dict[str, tuple[int, int]],
        output_dir: Path,
        progress_cb: Callable[[str], None] | None = None,
    ) -> list[tuple[str, Path, Path, float]]:
        net_a = load_network(str(file_a))
        net_b = load_network(str(file_b))
        if net_a.nports != net_b.nports:
            raise ValueError(f"两个文件端口数不同: A={net_a.nports}, B={net_b.nports}")

        safe_a = self._sanitize_name(file_a.stem)
        safe_b = self._sanitize_name(file_b.stem)
        results: list[tuple[str, Path, Path, float]] = []

        for element in elements:
            if progress_cb:
                progress_cb(f"{element}: 计算误差")
            i, j = element_map[element]
            series_a = extract_parameter_series(net_a, i, j, matrix_type)
            series_b = extract_parameter_series(net_b, i, j, matrix_type)

            aligned = align_and_interpolate(
                series_a.frequency_hz,
                series_a.value,
                series_b.frequency_hz,
                series_b.value,
            )
            err = compute_error_percent(aligned.value_a, aligned.value_b)
            mean_error = float(np.nanmean(err)) if not np.all(np.isnan(err)) else float("nan")

            safe_elem = self._sanitize_name(element)
            prefix = f"compare_{matrix_type}_{safe_elem}_{safe_a}_vs_{safe_b}"
            curve_png = output_dir / f"{prefix}_curve.png"
            error_png = output_dir / f"{prefix}_error.png"

            if progress_cb:
                progress_cb(f"{element}: 输出参数曲线图")
            save_comparison_plot(
                output_png=str(curve_png),
                frequency_hz=aligned.frequency_hz,
                value_a=aligned.value_a,
                value_b=aligned.value_b,
                label_a=file_a.name,
                label_b=file_b.name,
                element_label=element,
            )
            if progress_cb:
                progress_cb(f"{element}: 输出误差曲线图")
            save_error_plot(
                output_png=str(error_png),
                frequency_hz=aligned.frequency_hz,
                error_percent=err,
                element_label=element,
                label_a=file_a.name,
                label_b=file_b.name,
            )

            results.append((element, curve_png, error_png, mean_error))

        return results

    def _compare_pair_for_mixed_elements(
        self,
        file_a: Path,
        file_b: Path,
        element_pairs: list[tuple[str, str, tuple[int, int, str], tuple[int, int, str]]],
        output_dir: Path,
        progress_cb: Callable[[str], None] | None = None,
    ) -> list[tuple[str, Path, Path, float]]:
        net_a = load_network(str(file_a))
        net_b = load_network(str(file_b))

        safe_a = self._sanitize_name(file_a.stem)
        safe_b = self._sanitize_name(file_b.stem)
        results: list[tuple[str, Path, Path, float]] = []

        for elem_a, elem_b, idx_a, idx_b in element_pairs:
            if progress_cb:
                progress_cb(f"{elem_a} vs {elem_b}: 计算误差")
            series_a = extract_parameter_series(net_a, idx_a[0], idx_a[1], idx_a[2])
            series_b = extract_parameter_series(net_b, idx_b[0], idx_b[1], idx_b[2])

            aligned = align_and_interpolate(
                series_a.frequency_hz,
                series_a.value,
                series_b.frequency_hz,
                series_b.value,
            )
            err = compute_error_percent(aligned.value_a, aligned.value_b)
            mean_error = float(np.nanmean(err)) if not np.all(np.isnan(err)) else float("nan")

            pair_label = f"{elem_a}_vs_{elem_b}"
            safe_pair = self._sanitize_name(pair_label)
            prefix = f"compare_{safe_pair}_{safe_a}_vs_{safe_b}"
            curve_png = output_dir / f"{prefix}_curve.png"
            error_png = output_dir / f"{prefix}_error.png"

            if progress_cb:
                progress_cb(f"{elem_a} vs {elem_b}: 输出参数曲线图")
            save_comparison_plot(
                output_png=str(curve_png),
                frequency_hz=aligned.frequency_hz,
                value_a=aligned.value_a,
                value_b=aligned.value_b,
                label_a=f"{file_a.name} {elem_a}",
                label_b=f"{file_b.name} {elem_b}",
                element_label=pair_label,
            )
            if progress_cb:
                progress_cb(f"{elem_a} vs {elem_b}: 输出误差曲线图")
            save_error_plot(
                output_png=str(error_png),
                frequency_hz=aligned.frequency_hz,
                error_percent=err,
                element_label=pair_label,
                label_a=file_a.name,
                label_b=file_b.name,
            )

            results.append((pair_label, curve_png, error_png, mean_error))

        return results

    def _compute_mixed_results_for_preview(
        self,
        file_a: Path,
        file_b: Path,
        element_pairs: list[tuple[str, str, tuple[int, int, str], tuple[int, int, str]]],
    ) -> list[dict[str, object]]:
        net_a = load_network(str(file_a))
        net_b = load_network(str(file_b))
        results: list[dict[str, object]] = []

        for elem_a, elem_b, idx_a, idx_b in element_pairs:
            series_a = extract_parameter_series(net_a, idx_a[0], idx_a[1], idx_a[2])
            series_b = extract_parameter_series(net_b, idx_b[0], idx_b[1], idx_b[2])
            aligned = align_and_interpolate(
                series_a.frequency_hz,
                series_a.value,
                series_b.frequency_hz,
                series_b.value,
            )
            err = compute_error_percent(aligned.value_a, aligned.value_b)
            mean_error = float(np.nanmean(err)) if not np.all(np.isnan(err)) else float("nan")
            pair_label = f"{elem_a}_vs_{elem_b}"
            results.append(
                {
                    "pair_label": pair_label,
                    "freq": aligned.frequency_hz,
                    "value_a": aligned.value_a,
                    "value_b": aligned.value_b,
                    "error": err,
                    "label_a": f"{file_a.name} {elem_a}",
                    "label_b": f"{file_b.name} {elem_b}",
                    "mean_error": mean_error,
                }
            )
        return results

    def _render_compare_preview(self, results: list[dict[str, object]]) -> None:
        for child in self.compare_plot_frame.winfo_children():
            child.destroy()

        fig = Figure(figsize=(9, 5.5), dpi=100)
        ax1 = fig.add_subplot(211)
        ax2 = fig.add_subplot(212)
        ax1.set_xscale("log")
        ax1.set_yscale("log")
        ax2.set_xscale("log")

        for item in results:
            freq = np.asarray(item["freq"], dtype=float)
            val_a = np.asarray(item["value_a"], dtype=float)
            val_b = np.asarray(item["value_b"], dtype=float)
            err = np.asarray(item["error"], dtype=float)
            pair = str(item["pair_label"])
            label_a = str(item["label_a"])
            label_b = str(item["label_b"])

            ax1.plot(freq, val_a, linewidth=1.3, linestyle="-", label=f"{pair} | {label_a}")
            ax1.plot(freq, val_b, linewidth=1.3, linestyle="--", label=f"{pair} | {label_b}")
            ax2.plot(freq, err, linewidth=1.3, label=pair)

        ax1.set_title("参数对比")
        ax1.set_xlabel("Frequency (Hz)")
        ax1.set_ylabel("abs(parameter)")
        ax1.grid(True, which="both", linestyle="--", alpha=0.35)
        ax1.legend(fontsize=7, ncol=1)

        ax2.set_title("误差曲线")
        ax2.set_xlabel("Frequency (Hz)")
        ax2.set_ylabel("Error (%)")
        ax2.grid(True, which="both", linestyle="--", alpha=0.35)
        ax2.legend(fontsize=8, ncol=2)

        fig.tight_layout()
        canvas = FigureCanvasTkAgg(fig, master=self.compare_plot_frame)
        canvas.draw()
        canvas.get_tk_widget().pack(fill="both", expand=True)
        self.compare_canvas = canvas
        self.compare_figure = fig
        self.compare_save_button.state(["!disabled"])

    def _save_compare_figure(self) -> None:
        if self.compare_figure is None:
            messagebox.showerror("错误", "当前没有可保存的对比图")
            return
        path = filedialog.asksaveasfilename(
            title="保存对比图",
            defaultextension=".png",
            filetypes=[("PNG Image", "*.png"), ("All files", "*.*")],
        )
        if not path:
            return
        self.compare_figure.savefig(path, dpi=160)
        messagebox.showinfo("完成", f"图像已保存:\n{path}")

    def _run_compare(self) -> None:
        if self.mode_var.get() != "compare":
            messagebox.showerror("错误", "当前为报告模式，请切换到执行比较模式")
            return

        try:
            file_a, file_b = self._resolve_compare_paths()
            matrix_type = self.compare_matrix_type_var.get().strip().upper()
            if matrix_type not in {"S", "Z"}:
                raise ValueError("参数类型仅支持 S/Z")

            element_pairs = self._get_selected_compare_elements()
            results = self._compute_mixed_results_for_preview(
                file_a=file_a,
                file_b=file_b,
                element_pairs=element_pairs,
            )
            self.compare_results_cache = results
            self._render_compare_preview(results)

            lines = [f"执行成功，已在界面显示 {len(results)} 组对比结果。"]
            for item in results:
                lines.append(f"{item['pair_label']} 平均误差: {item['mean_error']:.6f}%")
            lines.append("如需落盘，请点击“保存当前对比图”。")

            self.status_var.set("执行比较成功")
            messagebox.showinfo("完成", "\n".join(lines))
        except (ParseError, AlignmentError, PlotError, ValueError) as exc:
            self.status_var.set(f"执行比较失败: {exc}")
            messagebox.showerror("执行比较失败", str(exc))

    def _generate_report(self) -> None:
        if self.mode_var.get() != "report":
            messagebox.showerror("错误", "当前为执行比较模式，请切换到生成报告模式")
            return

        try:
            folder = Path(self.folder_var.get().strip())
            if not folder.exists() or not folder.is_dir():
                raise ValueError("文件夹路径无效")
            if not self.case_selectors:
                raise ValueError("未识别到可用子文件夹案例，请先扫描")

            matrix_type = self.report_matrix_type_var.get().strip().upper()
            if matrix_type not in {"S", "Z"}:
                raise ValueError("参数类型仅支持 S/Z")

            competitor_version = self.competitor_version_var.get().strip()
            sonicpi_version = self.sonicpi_version_var.get().strip()
            tester = self.tester_var.get().strip()
            test_date = self.test_date_var.get().strip()
            if not all([competitor_version, sonicpi_version, tester, test_date]):
                raise ValueError("请完整填写友商版本、SonicPI版本、测试人、测试日期")

            try:
                tolerance = float(self.tolerance_var.get().strip())
            except ValueError as exc:
                raise ValueError("容许误差必须是数字") from exc
            if tolerance < 0:
                raise ValueError("容许误差不能为负数")

            report_root = folder / f"{folder.name}测试报告输出"
            report_root.mkdir(parents=True, exist_ok=True)

            cases: list[CaseResult] = []
            element_count_total = 0
            for case_selector in self.case_selectors:
                element_count_total += len(self._get_selected_case_elements(case_selector))
            total_steps = max(1, element_count_total * 3 + len(self.case_selectors) + 1)
            current_step = 0
            self.scan_progress.configure(mode="determinate", maximum=total_steps, value=0)

            def tick(message: str) -> None:
                nonlocal current_step
                current_step += 1
                self.scan_progress.configure(value=min(current_step, total_steps))
                self.scan_progress_var.set(f"报告进度：{message}")
                self.status_var.set(f"报告生成中：{message}")
                self.root.update_idletasks()

            for case_selector in self.case_selectors:
                tick(f"案例 {case_selector.case_name}: 准备")
                case = CaseResult(
                    case_name=case_selector.case_name,
                    file_a_name=case_selector.file_a.name,
                    file_b_name=case_selector.file_b.name,
                    passed=False,
                )

                element_pairs = self._get_selected_case_elements(case_selector)
                case_assets = report_root / Path(case_selector.case_name)
                case_assets.mkdir(parents=True, exist_ok=True)

                results = self._compare_pair_for_mixed_elements(
                    file_a=case_selector.file_a,
                    file_b=case_selector.file_b,
                    element_pairs=element_pairs,
                    output_dir=case_assets,
                    progress_cb=lambda msg, case_name=case_selector.case_name: tick(
                        f"案例 {case_name}: {msg}"
                    ),
                )

                case_pass = True
                for element, curve_png, error_png, mean_error in results:
                    case.elements.append(
                        ElementResult(
                            element_label=element,
                            curve_image_rel=str(curve_png.relative_to(report_root)),
                            error_image_rel=str(error_png.relative_to(report_root)),
                            mean_error_percent=mean_error,
                        )
                    )
                    if np.isnan(mean_error) or mean_error >= tolerance:
                        case_pass = False

                case.passed = case_pass
                cases.append(case)

            report_path = report_root / f"{folder.name}测试报告.html"
            meta = ReportMeta(
                competitor_version=competitor_version,
                sonicpi_version=sonicpi_version,
                tester=tester,
                test_date=test_date,
                matrix_type=matrix_type,
                tolerance_percent=tolerance,
            )

            html = build_report_html(meta, cases, report_root)
            tick("写入 HTML 报告")
            write_report(report_path, html)

            if self.subfolder_warnings:
                messagebox.showwarning(
                    "警告",
                    "以下子文件夹未纳入报告:\n" + "\n".join(self.subfolder_warnings),
                )
            if self.spd_fallback_warnings:
                messagebox.showwarning(
                    "警告",
                    "以下子文件夹未找到 .spd，案例名已回退为子文件夹名:\n"
                    + "\n".join(self.spd_fallback_warnings),
                )

            self.scan_progress.configure(value=total_steps)
            self.scan_progress_var.set("报告进度：完成")
            self.status_var.set("报告生成成功")
            messagebox.showinfo("完成", f"报告已生成:\n{report_path}")
        except (ParseError, AlignmentError, PlotError, ValueError) as exc:
            self.status_var.set(f"报告生成失败: {exc}")
            messagebox.showerror("报告生成失败", str(exc))


def main() -> None:
    root = tk.Tk()
    CompareApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
