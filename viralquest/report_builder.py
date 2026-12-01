"""
report_builder.py — Assemble the self-contained consolidated HTML for
``viralquest-report`` from a ``VQ_REPORT`` data dict (see report_data.py).

Mirrors html_report.py but draws its template, CSS and JS from
``viralquest/components-report/`` and injects the multi-sample sections.
"""

from __future__ import annotations

import base64
import json
import re
from pathlib import Path

from .d3_asset import load_d3

_HERE       = Path(__file__).parent
_COMPONENTS = _HERE / "components-report"
# Tabs shared with the per-sample report are read from its components so there
# is a single source (the Sequence Viewer is still kept as a synced copy).
_SAMPLE_COMPONENTS = _HERE / "components"


# ── Public entry point ─────────────────────────────────────────────────────

def write_report(report_data: dict, output_html: str | Path, *, d3_js: str | None = None) -> Path:
    """Build and write the consolidated self-contained HTML report."""
    output_html = Path(output_html)
    output_html.parent.mkdir(parents=True, exist_ok=True)
    html = _render_template(report_data, d3_js=d3_js or _fetch_d3())
    output_html.write_text(html, encoding="utf-8")
    return output_html


# ── Asset helpers ──────────────────────────────────────────────────────────

def _asset_data_uri(filename: str) -> str:
    path = _COMPONENTS / "assets" / filename
    if not path.exists():
        return ""
    data = base64.b64encode(path.read_bytes()).decode()
    ext  = path.suffix.lower().lstrip(".")
    mime = {"png": "image/png", "svg": "image/svg+xml", "ico": "image/x-icon"}.get(ext, "image/png")
    return f"data:{mime};base64,{data}"


def _read(name: str) -> str:
    return (_COMPONENTS / name).read_text(encoding="utf-8")


def _synteny_css() -> str:
    """The Synteny tab's block of the per-sample stylesheet (single source for
    the General Synteny tab): from its banner to the next one."""
    css = (_SAMPLE_COMPONENTS / "base.css").read_text(encoding="utf-8")
    m = re.search(r"/\* =+\s*\n\s*Synteny tab\s*\n\s*=+ \*/.*?(?=/\* =+\s*\n|\Z)", css, re.S)
    return "\n" + m.group(0) if m else ""


def _taxonomy_css() -> str:
    """The Taxonomy tab's block of the per-sample stylesheet (single source for
    both single-sample and multi-sample Taxonomy tabs)."""
    css = (_SAMPLE_COMPONENTS / "base.css").read_text(encoding="utf-8")
    m = re.search(r"/\* =+\s*\n\s*Taxonomy tab\s*\n\s*=+ \*/.*?(?=/\* =+\s*\n|\Z)", css, re.S)
    return "\n" + m.group(0) if m else ""


# ── Template rendering ─────────────────────────────────────────────────────

def _render_template(report_data: dict, d3_js: str) -> str:
    template = _read("shell.html")

    meta = report_data.get("meta", {})
    n = meta.get("n_samples", 0)
    title = f"ViralQuest Report — {n} sample{'s' if n != 1 else ''}"
    if meta.get("dataset"):
        title = f"{meta['dataset']} · {title}"

    replacements = {
        "{{TITLE}}":        title,
        "{{VQ_FAVICON}}":   _asset_data_uri("favicon.png"),
        "{{VQ_LOGO}}":      _asset_data_uri("logo-bg-text.png"),
        "{{VQ_STYLES}}":    _read("base.css") + _synteny_css() + _taxonomy_css(),
        "{{VQ_DATA}}":      json.dumps(report_data, ensure_ascii=False),
        "{{VQ_D3}}":        d3_js,
        "{{VQ_EXPORT}}":    _read("export.js"),
        "{{VQ_ABOUT}}":     _read("section_about.js"),
        "{{VQ_OVERVIEW}}":  _read("section_overview.js"),
        "{{VQ_CLUSTERS}}":  _read("section_clusters.js"),
        "{{VQ_VIEWER}}":         _read("section_viewer.js"),
        "{{VQ_VIEWER_REPORT}}":  _read("section_viewer_report.js"),
        "{{VQ_VIRUSES}}":        (_SAMPLE_COMPONENTS / "section_viruses.js").read_text(encoding="utf-8"),
        "{{VQ_VIRUSES_REPORT}}": _read("section_viruses_report.js"),
        "{{VQ_QUANT}}":          _read("section_quant.js"),
        "{{VQ_SYNTENY}}":        (_SAMPLE_COMPONENTS / "section_synteny.js").read_text(encoding="utf-8"),
        "{{VQ_TAXONOMY}}":       (_SAMPLE_COMPONENTS / "section_taxonomy.js").read_text(encoding="utf-8"),
        "{{VQ_EVE}}":            (_SAMPLE_COMPONENTS / "eve_section.js").read_text(encoding="utf-8"),
    }

    html = template
    for placeholder, content in replacements.items():
        html = html.replace(placeholder, content, 1)

    missed = re.findall(r"\{\{VQ_\w+\}\}", html)
    if missed:
        import warnings
        warnings.warn(f"Unresolved template placeholders: {missed}", stacklevel=2)

    return html


# ── D3 (bundled with the package; shared loader with the per-sample report) ─

def _fetch_d3() -> str:
    """D3 source for the report (bundled copy; see d3_asset.load_d3)."""
    return load_d3()
