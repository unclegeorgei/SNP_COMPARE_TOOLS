"""HTML report building utilities."""

from __future__ import annotations

import base64
from dataclasses import dataclass, field
from html import escape
from pathlib import Path


@dataclass
class ElementResult:
    element_label: str
    curve_image_rel: str
    error_image_rel: str
    mean_error_percent: float


@dataclass
class CaseResult:
    case_name: str
    file_a_name: str
    file_b_name: str
    elements: list[ElementResult] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    passed: bool = False


@dataclass
class ReportMeta:
    competitor_version: str
    sonicpi_version: str
    tester: str
    test_date: str
    matrix_type: str
    tolerance_percent: float


def _fmt_percent(value: float) -> str:
    if value != value:  # NaN
        return "NaN"
    return f"{value:.6f}%"


def _to_data_uri(image_path: Path) -> str:
    if not image_path.exists():
        return ""
    data = base64.b64encode(image_path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{data}"


def build_report_html(meta: ReportMeta, cases: list[CaseResult], base_dir: Path) -> str:
    table_rows: list[str] = []
    for idx, case in enumerate(cases, start=1):
        status_text = "通过" if case.passed else "不通过"
        css_cls = "pass" if case.passed else "fail"
        case_anchor = f"case-{idx}"
        table_rows.append(
            "<tr>"
            f"<td>{idx}</td>"
            f"<td><a href=\"#{case_anchor}\">{escape(case.case_name)}</a></td>"
            f"<td class=\"{css_cls}\">{status_text}</td>"
            "</tr>"
        )
    summary_table = (
        "<table>"
        "<thead><tr><th>序号</th><th>案例名字</th><th>结果</th></tr></thead>"
        f"<tbody>{''.join(table_rows)}</tbody>"
        "</table>"
    )
    total_cases = len(cases)
    pass_cases = sum(1 for c in cases if c.passed)
    pass_rate = 0.0 if total_cases == 0 else (pass_cases / total_cases) * 100.0
    conclusion_text = f"结论：共计 {total_cases} 个案例，通过率为 {pass_rate:.2f}%"

    sections: list[str] = []

    for idx, case in enumerate(cases, start=1):
        case_anchor = f"case-{idx}"
        section_lines: list[str] = [
            f"<div id=\"{case_anchor}\" class=\"case-page {'first' if idx == 1 else ''}\">",
            f"<h2>案例 {idx}：{escape(case.case_name)}</h2>",
            (
                "<p><b>对比文件：</b>"
                f"{escape(case.file_a_name)} vs {escape(case.file_b_name)}"
                "</p>"
            ),
        ]

        for note in case.notes:
            section_lines.append(f"<p class='note'>{escape(note)}</p>")

        for element in case.elements:
            curve_uri = _to_data_uri(base_dir / element.curve_image_rel)
            error_uri = _to_data_uri(base_dir / element.error_image_rel)
            section_lines.extend(
                [
                    f"<h3>{escape(element.element_label)}</h3>",
                    f"<img src=\"{curve_uri}\" alt=\"curve\">",
                    f"<img src=\"{error_uri}\" alt=\"error\">",
                    (
                        "<p><b>所有频点平均误差：</b>"
                        f"{_fmt_percent(element.mean_error_percent)}"
                        "</p>"
                    ),
                ]
            )

        section_lines.append("</div>")
        sections.append("\n".join(section_lines))

    body = "\n".join(sections) if sections else "<p>无可用案例结果。</p>"

    return f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
  <meta charset="UTF-8">
  <title>测试报告</title>
  <style>
    body {{ font-family: "Segoe UI", "Microsoft YaHei", sans-serif; margin: 24px; }}
    h1 {{ margin-bottom: 8px; }}
    p {{ margin: 6px 0; }}
    table {{ border-collapse: collapse; margin: 12px 0 18px; min-width: 420px; }}
    th, td {{ border: 1px solid #bbb; padding: 6px 10px; text-align: left; }}
    th {{ background: #f3f3f3; }}
    .pass {{ color: #0b8f3b; font-weight: 700; }}
    .fail {{ color: #c62828; font-weight: 700; }}
    img {{ max-width: 960px; width: 100%; border: 1px solid #ddd; margin: 8px 0 18px; }}
    .note {{ color: #b00020; }}
    hr {{ margin: 26px 0; }}
    .case-page {{ page-break-before: always; }}
    .case-page.first {{ page-break-before: auto; }}
  </style>
</head>
<body>
  <h1>{escape(meta.matrix_type)} 参数测试报告</h1>
  <table>
    <tbody>
      <tr><th>友商版本</th><td>{escape(meta.competitor_version)}</td><th>SonicPI版本</th><td>{escape(meta.sonicpi_version)}</td></tr>
      <tr><th>测试人</th><td>{escape(meta.tester)}</td><th>测试日期</th><td>{escape(meta.test_date)}</td></tr>
      <tr><th>参数类型</th><td>{escape(meta.matrix_type)}</td><th>容许误差</th><td>{meta.tolerance_percent:.6f}%</td></tr>
    </tbody>
  </table>
  {summary_table}
  <p><b>{conclusion_text}</b></p>
  <hr>
  {body}
</body>
</html>
"""


def write_report(report_path: Path, html_text: str) -> Path:
    report_path.write_text(html_text, encoding="utf-8")
    return report_path
