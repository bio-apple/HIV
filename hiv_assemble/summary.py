from __future__ import annotations

from pathlib import Path


def write_batch_summary(path: Path, rows: list[dict], unpaired: list[str], conflicts: list[str]) -> str:
    lines = ["HIV 扩增子分析批次清单", ""]
    groups = (
        ("成功", "success"),
        ("失败", "failed"),
        ("跳过", "skipped"),
        ("未运行", "pending"),
    )
    for title, status in groups:
        lines.append(f"{title}:")
        items = [row for row in rows if row["status"] == status]
        if not items:
            lines.append("  （无）")
        for row in items:
            detail = f"  {row['sample']}"
            if row.get("reason"):
                detail += f"  {row['reason']}"
            lines.append(detail)
        lines.append("")
    lines.append("无法配对文件:")
    if unpaired:
        lines.extend(f"  {name}" for name in unpaired)
    else:
        lines.append("  （无）")
    lines.append("")
    lines.append("配对冲突:")
    if conflicts:
        lines.extend(f"  {name}" for name in conflicts)
    else:
        lines.append("  （无）")
    text = "\n".join(lines) + "\n"
    path.write_text(text, encoding="utf-8")
    return text
