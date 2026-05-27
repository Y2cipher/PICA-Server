from __future__ import annotations

from io import BytesIO
from typing import Any


def build_xlsx(data: dict[str, Any]) -> BytesIO:
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter

    workbook = Workbook()
    workbook.remove(workbook.active)
    sig_fill = PatternFill("solid", fgColor="FFF1B8")
    header_font = Font(bold=True)

    sheets = [
        ("Table 2", table2_rows(data)),
        ("Table 3", table3_rows(data)),
        ("Table 4", table4_rows(data)),
    ]

    for title, rows in sheets:
        sheet = workbook.create_sheet(title)
        for row_index, row in enumerate(rows, 1):
            for col_index, item in enumerate(row, 1):
                value, sig = unpack_export_cell(item)
                cell = sheet.cell(row=row_index, column=col_index, value=value)
                if row_index == 1:
                    cell.font = header_font
                if sig:
                    cell.fill = sig_fill

        for column_cells in sheet.columns:
            values = [str(cell.value or "") for cell in column_cells]
            width = min(max(len(value) for value in values) + 2, 42)
            sheet.column_dimensions[get_column_letter(column_cells[0].column)].width = width
        sheet.freeze_panes = "B2"

    buffer = BytesIO()
    workbook.save(buffer)
    buffer.seek(0)
    return buffer


def build_docx(data: dict[str, Any]) -> BytesIO:
    from docx import Document

    document = Document()
    document.add_heading("pica PLINK Tables 2, 3, and 4", level=0)

    for title, rows in [
        ("Table 2", table2_rows(data)),
        ("Table 3", table3_rows(data)),
        ("Table 4", table4_rows(data)),
    ]:
        document.add_heading(title, level=1)
        if not rows:
            document.add_paragraph("No data.")
            continue

        table = document.add_table(rows=1, cols=len(rows[0]))
        table.style = "Table Grid"
        for index, header in enumerate(rows[0]):
            table.rows[0].cells[index].text = str(unpack_export_cell(header)[0])

        for row in rows[1:]:
            cells = table.add_row().cells
            for index, item in enumerate(row):
                value, sig = unpack_export_cell(item)
                paragraph = cells[index].paragraphs[0]
                run = paragraph.add_run(str(value))
                run.bold = sig

    buffer = BytesIO()
    document.save(buffer)
    buffer.seek(0)
    return buffer


def table2_rows(data: dict[str, Any]) -> list[list[Any]]:
    rows = [["SNP", "Minor allele", "Major allele", "MAF", "Minor hom", "Het", "Major hom", "pHWE"]]
    for row in data.get("table2", {}).get("rows", []):
        rows.append(
            [
                row.get("snp", ""),
                row.get("minorAllele", ""),
                row.get("majorAllele", ""),
                display(row.get("maf")),
                display(row.get("minorHom")),
                display(row.get("heterozygote")),
                display(row.get("majorHom")),
                export_metric(row.get("pHwe")),
            ]
        )
    return rows


def table3_rows(data: dict[str, Any]) -> list[list[Any]]:
    groups = data.get("table3", {}).get("groups") or data.get("metadata", {}).get("groups", [])
    header = ["SNP"]
    for index, group in enumerate(groups):
        p_label, or_label = assoc_labels(index, group)
        header.extend(
            [
                f"{group} minor hom",
                f"{group} het",
                f"{group} major hom",
                p_label,
                or_label,
            ]
        )

    rows = [header]
    for row in data.get("table3", {}).get("rows", []):
        output = [row.get("snp", "")]
        for group in groups:
            group_data = row.get("groups", {}).get(group, {})
            genotypes = group_data.get("genotypes", {})
            assoc = group_data.get("assoc", {})
            output.extend(
                [
                    display(genotypes.get("minorHom")),
                    display(genotypes.get("heterozygote")),
                    display(genotypes.get("majorHom")),
                    export_metric(assoc.get("p")),
                    display(assoc.get("or")),
                ]
            )
        rows.append(output)
    return rows


def table4_rows(data: dict[str, Any]) -> list[list[Any]]:
    table4 = data.get("table4", {})
    groups = table4.get("groups") or data.get("metadata", {}).get("groups", [])
    adjustments = table4.get("adjustments", ["crude", "sex", "age"])
    models = table4.get("models", ["ADD", "DOM", "REC"])

    header = ["SNP"]
    for group in groups:
        for adjustment in adjustments:
            for model in models:
                header.append(f"{group} {adjustment} {model}")

    rows = [header]
    for row in table4.get("rows", []):
        output = [row.get("snp", "")]
        for group in groups:
            for adjustment in adjustments:
                for model in models:
                    output.append(export_metric(row.get("groups", {}).get(group, {}).get(adjustment, {}).get(model)))
        rows.append(output)
    return rows


def display(cell: dict[str, Any] | None) -> str:
    if not cell:
        return "NA"
    return str(cell.get("display", "NA"))


def export_metric(cell: dict[str, Any] | None) -> dict[str, Any]:
    if not cell:
        return {"value": "NA", "sig": False}
    return {"value": cell.get("display", "NA"), "sig": bool(cell.get("sig"))}


def unpack_export_cell(item: Any) -> tuple[Any, bool]:
    if isinstance(item, dict) and "value" in item:
        return item.get("value", ""), bool(item.get("sig"))
    return item, False


def assoc_labels(index: int, group: str) -> tuple[str, str]:
    letter = chr(65 + index) if index < 26 else str(index + 1)
    return f"P{letter} ({group})", f"OR{letter} ({group})"
