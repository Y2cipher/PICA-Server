# pica server

FastAPI backend for pica, a PLINK ZIP to Tables 2, 3, and 4 converter.

## Files

- `main.py` - FastAPI app, upload endpoint, export endpoints, CORS.
- `plink_parser.py` - PLINK file parsing and table assembly.
- `exporters.py` - DOCX and XLSX generation.
- `requirements.txt` - Python dependencies for Render.
- `runtime.txt` - Python runtime hint.
- `tests/` - parser tests.
- `render.yaml` - Render deploy config.

## Local Setup

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
uvicorn main:app --reload --host 0.0.0.0 --port 8000
```

Health check:

```text
http://localhost:8000/api/health
```

## Render Setup

Create a new Render web service from this GitHub repo. Render can read `render.yaml` automatically.

After your Netlify frontend is live, set this Render environment variable:

```text
FRONTEND_ORIGINS=https://your-netlify-site.netlify.app
```

Using `*` works during early testing, but the Netlify URL is better for production.

## API Endpoints

- `GET /api/health`
- `POST /api/analyze`
- `POST /api/export/docx`
- `POST /api/export/xlsx`

`POST /api/analyze` expects multipart form data:

- `file`: a `.zip` containing PLINK output files.
- `groups`: comma-separated prefixes such as `AsyAll, AsyUn, AsyCer, AsySv, AsyCerSv`.
