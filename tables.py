"""Point import and reproducible tabular exports, including cached Excel summaries."""
import csv
from pathlib import Path

import openpyxl
import xlsxwriter
from xlsxwriter.utility import xl_col_to_name

from geometry import COLUMNS


FIRST = ("cell_id status mitotic_stage pole_distance_um angle_deg angle_source "
         "chromatin_dist_um confidence measure_note").split()
DETAIL = FIRST + [k for k in COLUMNS if k not in FIRST]
METRICS = [("pole_distance_um", "pole_confidence"), ("angle_deg", "angle_confidence"),
           ("chromatin_dist_um", "chromatin_confidence")]


def read_points(path):
    path = Path(path)
    if path.suffix.lower() == ".xlsx":
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        try:
            ws = wb["测量明细"] if "测量明细" in wb else wb.active
            data = list(ws.values)
        finally:
            wb.close()
    else:
        with path.open(encoding="utf-8-sig", newline="") as f:
            data = list(csv.reader(f))
    if not data:
        raise ValueError(f"Empty table: {path.name}")
    header = [str(h or "").strip() for h in data[0]]
    if len(header) != len(set(header)):
        raise ValueError("Duplicate column names in input table.")
    if not {"x_px", "y_px", "z_best"}.issubset(header):
        raise ValueError("Missing columns. Expected x_px, y_px, z_best.")
    rows = []
    for index, line in enumerate(data[1:], 2):
        if not any(v not in (None, "") for v in line):
            continue
        if len(line) != len(header):
            raise ValueError(f"Check number of columns at line {index}.")
        row = dict(zip(header, line))
        for key in ("cell_id", "duplicate_of"):
            value = row.get(key)
            row[key] = str(value).strip() if value is not None else ""
        if not row["cell_id"] and "cand" in row:
            row["cell_id"] = f"cand-{row['cand']}"
        if not row["cell_id"]:
            raise ValueError(f"Missing cell_id at line {index}.")
        rows.append(row)
    if len(rows) != len({r["cell_id"] for r in rows}):
        raise ValueError("Duplicate cell_id. Use a unique ID and set duplicate_of instead.")
    return rows


def write_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def export(out, rows, name, draft):
    write_csv(out / "measurements.csv", rows)
    with xlsxwriter.Workbook(out / "measurements.xlsx",
                             {"strings_to_formulas": False, "strings_to_urls": False}) as wb:
        summary = wb.add_worksheet("目视复核")
        detail = wb.add_worksheet("测量明细")
        for sheet in (summary, detail):
            sheet.hide_gridlines(2)
            sheet.set_default_row(19)
        header = wb.add_format(dict(bg_color="#155653", font_color="white", bold=True,
                                    font_size=10, valign="vcenter"))
        title = wb.add_format(dict(bg_color="#14344E", font_color="white", bold=True,
                                   font_size=15, valign="vcenter", indent=1))
        note = wb.add_format(dict(font_color="#774219", bg_color="#FFF3DD", font_size=10,
                                  valign="vcenter", text_wrap=True, indent=1))
        formats = {}
        for odd, color in enumerate(["#F0F6F7", "#FFFFFF"]):
            for key, opts in [("text", {}), ("numeric", {"num_format": "0.000"}),
                              ("wrap", {"text_wrap": True}), ("link", {"font_color": "#17668F", "underline": True})]:
                formats[odd, key] = wb.add_format({"font_size": 10, "bg_color": color,
                                                   "valign": "vcenter", **opts})
        detail.write_row(0, 0, DETAIL, header)
        detail.set_row(0, 25)
        detail.freeze_panes(1, 2)
        detail.autofilter(0, 0, len(rows), len(DETAIL)-1)
        for j, key in enumerate(DETAIL):
            width = max(14, len(key)+6, max((len(str(r[key])) for r in rows if isinstance(r[key], str)), default=0)+2)
            detail.set_column(j, j, 64 if key == "measure_note" else min(width, 45))
        for i, row in enumerate(rows, 1):
            note_len = len(str(row["measure_note"] or ""))
            detail.set_row(i, max(24, min(380, 17 * (1 + note_len // 27))))
            for j, key in enumerate(DETAIL):
                value = row[key]
                if key in ("panel_file", "roi_file") and value:
                    detail.write_url(i, j, "external:" + value, formats[i%2, "link"], value)
                    continue
                kind = "wrap" if key == "measure_note" else "numeric" if isinstance(value, float) else "text"
                detail.write(i, j, value, formats[i%2, kind])
        summary.set_column("A:A", 3)
        for j, w in enumerate([23, 17, 33, 19, 19, 20, 23, 22], 1):
            summary.set_column(j, j, w)
        summary.set_row(1, 32)
        label = "自动候选，待逐层复核" if draft else "按输入端点重算"
        summary.merge_range("B2:I2", f"{name}  /  纺锤体测量  /  {label}", title)
        summary.merge_range("B3:I3", "主角度相对局部 Actin 切线。距离为 XY 投影。空白代表无法测量或未标注。", note)
        summary.write_row("B5", ["核查状态", "编号数", "极距有值", "夹角有值", "染色质间距有值",
                                 "来源为 TPX2", "来源为 DNA", "径向法有值"], header)
        end = max(2, len(rows) + 1)

        def ref(col):
            return f"'测量明细'!${col}$2:${col}${end}"

        fields = [("A", None), ("D", None), ("E", None), ("G", None),
                  ("F", "TPX2"), ("F", "DNA"), ("R", None)]
        for i, status in enumerate(("confirmed", "review", "excluded"), 6):
            fmt = formats[i%2, "text"]
            summary.write(i-1, 1, status, fmt)
            for j, (col, source) in enumerate(fields, 2):
                key = DETAIL[ord(col) - 65]
                val = sum(r["status"] == status and (r[key] == source if source else r[key] is not None)
                          for r in rows)
                formula = f'=COUNTIFS({ref("B")},$B{i},{ref(col)},"{source or "<>"}")'
                summary.write_formula(i-1, j, formula, fmt, val)
        summary.write("B9", "全部编号", header)
        for j, (col, source) in enumerate(fields, 2):
            letter = xl_col_to_name(j)
            key = DETAIL[ord(col) - 65]
            val = sum((r[key] == source if source else r[key] is not None) for r in rows)
            summary.write_formula(8, j, f"=SUM({letter}6:{letter}8)", header, val)
        summary.merge_range("B10:C10", "可靠读数  /  分项计数", header)
        for j, (metric, rank) in enumerate(METRICS, 3):
            col, rating = [xl_col_to_name(DETAIL.index(k)) for k in (metric, rank)]
            val = sum(r["status"] == "confirmed" and r[metric] is not None and r[rank] in ("high", "medium")
                      for r in rows)
            terms = [f'COUNTIFS({ref("B")},"confirmed",{ref(col)},"<>",{ref(rating)},"{level}")'
                     for level in ("high", "medium")]
            summary.write_formula(9, j, "=" + "+".join(terms), header, val)
        summary.merge_range("G10:I10", "仅计 confirmed 且该项为 high 或 medium 的读数", note)
        summary.write_row("B12", ["编号", "核查状态", "分期", "极距 (µm)", "局部夹角 (°)", "角度来源",
                                  "染色质间距 (µm)", "测量可信度"], header)
        summary.freeze_panes(12, 2)
        for i, row in enumerate(rows, 12):
            for j, key in enumerate(FIRST[:8]):
                cell = f"'测量明细'!{xl_col_to_name(j)}{i-10}"
                fmt = formats[i%2, "numeric" if j in (3, 4, 6) else "text"]
                value = row[key] if row[key] is not None else ""
                summary.write_formula(i, j+1, f'=IF({cell}="","",{cell})', fmt, value)
