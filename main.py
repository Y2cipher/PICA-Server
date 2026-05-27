from __future__ import annotations

import os
import shutil
import tempfile
import zipfile
from pathlib import Path
from typing import Any

from fastapi import FastAPI, File, Form, HTTPException, Request, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, StreamingResponse

from exporters import build_docx, build_xlsx
from plink_parser import parse_group_names, parse_plink_directory


app = FastAPI(title="pica API", version="1.0.0")

frontend_origins = [
    origin.strip()
    for origin in os.getenv("FRONTEND_ORIGINS", "*").split(",")
    if origin.strip()
]

app.add_middleware(
    CORSMiddleware,
    allow_origins=frontend_origins,
    allow_credentials=False,
    allow_methods=["*"],
    allow_headers=["*"],
)


@app.get("/api/health")
def health() -> dict[str, str]:
    return {"status": "ok"}


@app.post("/api/analyze")
async def analyze_plink_zip(
    file: UploadFile = File(...),
    groups: str = Form(""),
) -> JSONResponse:
    if not file.filename or not file.filename.lower().endswith(".zip"):
        raise HTTPException(status_code=400, detail="Upload a .zip file containing PLINK outputs.")

    group_names = parse_group_names(groups)

    with tempfile.TemporaryDirectory(prefix="pica-") as temp_dir:
        temp_root = Path(temp_dir)
        zip_path = temp_root / "upload.zip"
        extract_root = temp_root / "extracted"
        extract_root.mkdir()

        with zip_path.open("wb") as handle:
            while chunk := await file.read(1024 * 1024):
                handle.write(chunk)

        try:
            extract_zip_safely(zip_path, extract_root)
        except zipfile.BadZipFile as exc:
            raise HTTPException(status_code=400, detail="The uploaded file is not a valid ZIP archive.") from exc

        result = parse_plink_directory(extract_root, group_names)

    return JSONResponse(result)


@app.post("/api/export/{file_type}")
async def export_report(file_type: str, request: Request) -> StreamingResponse:
    data: dict[str, Any] = await request.json()
    if "result" in data and isinstance(data["result"], dict):
        data = data["result"]

    if file_type == "xlsx":
        buffer = build_xlsx(data)
        media_type = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
        filename = "pica_tables.xlsx"
    elif file_type == "docx":
        buffer = build_docx(data)
        media_type = "application/vnd.openxmlformats-officedocument.wordprocessingml.document"
        filename = "pica_tables.docx"
    else:
        raise HTTPException(status_code=404, detail="Export type must be docx or xlsx.")

    return StreamingResponse(
        buffer,
        media_type=media_type,
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


def extract_zip_safely(zip_path: Path, destination: Path) -> None:
    destination_root = destination.resolve()

    with zipfile.ZipFile(zip_path) as archive:
        for member in archive.infolist():
            if member.is_dir():
                continue

            member_path = destination / member.filename
            resolved_member_path = member_path.resolve()
            if destination_root not in resolved_member_path.parents and resolved_member_path != destination_root:
                raise HTTPException(status_code=400, detail="ZIP archive contains an unsafe file path.")

            resolved_member_path.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(member) as source, resolved_member_path.open("wb") as target:
                shutil.copyfileobj(source, target)
