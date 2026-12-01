"""
html_report.py — Assemble the self-contained ViralQuest HTML report.

Reads a ViralQuest JSON report dict (from exporter.ReportExporter.export()),
builds the _taxonomy_tree structure, inlines D3, all CSS, and all JS
component files, then writes a single .html file that has no external deps.
"""

from __future__ import annotations

import base64
import json
import re
from pathlib import Path
from typing import Any

from .biodata import LLM_ERROR_CLASSES, NOVELTY_TIERS
from .d3_asset import load_d3

_HERE        = Path(__file__).parent
_COMPONENTS  = _HERE / "components"


# ── Public entry point ────────────────────────────────────────────────────────

def write_report(report: dict, output_path: str | Path, *, d3_js: str | None = None) -> Path:
    """
    Build and write the self-contained HTML report.

    Parameters
    ----------
    report      : dict produced by ReportExporter.export()
    output_path : destination .html file
    d3_js       : optional pre-fetched D3 source (skips network fetch)

    Returns
    -------
    Path to the written file.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    report = _enrich_report(report)
    html   = _render_template(report, d3_js=d3_js or _fetch_d3())
    output_path.write_text(html, encoding="utf-8")
    return output_path


# ── Report enrichment ─────────────────────────────────────────────────────────

def _enrich_report(report: dict) -> dict:
    """Add _taxonomy_tree and pre-aggregated stats to the report."""
    seqs     = report.get("sequences", [])
    clusters = report.get("clusters", [])
    ps       = report.get("pipeline_stats") or {}   # pre-computed by exporter when available

    report["_taxonomy_tree"]  = _build_taxonomy_tree(seqs)
    report["summary"]         = _build_summary(seqs, clusters, ps)
    report["blast_stats"]     = _build_blast_stats(seqs, ps)
    report["hmm_stats"]       = _build_hmm_stats(seqs, ps)
    report["llm_stats"]       = _build_llm_stats(seqs, ps)
    report["heuristic_stats"] = _build_heuristic_stats(seqs, ps)
    report["salmon_stats"]    = _build_salmon_stats(report.get("salmon_quant"))
    report["seq_quality_stats"] = _build_seq_quality_stats(seqs)
    report["eve_stats"]       = _build_eve_stats(seqs, ps, report.get("eve_report"))
    report["workflow"]        = ps.get("workflow")   # None for reports from older versions
    return report


def _build_summary(seqs: list[dict], clusters: list[dict], ps: dict) -> dict:
    blast = ps.get("blast") or {}
    hmm   = ps.get("hmm")   or {}
    cap3  = ps.get("cap3")  or {}   # present only when --cap3 ran
    return {
        "total_sequences": blast.get("total_input",    len(seqs)),
        "confirmed_viral": blast.get("total_confirmed", sum(1 for s in seqs if s.get("is_viral"))),
        "total_orfs":      hmm.get("total_orfs",       sum(len(s.get("orfs") or []) for s in seqs)),
        "total_clusters":  ps.get("clusters",          len(clusters)),
        "cap3_used":       bool(cap3.get("used")),
        "cap3_contigs":    cap3.get("contigs"),
        "cap3_singlets":   cap3.get("singlets"),
    }


def _build_blast_stats(seqs: list[dict], ps: dict) -> dict:
    blast = ps.get("blast") or {}
    return {
        "refseq_unique_seqs":  blast.get("refseq_unique_seqs",  sum(1 for s in seqs if s.get("blastx_hits"))),
        "nr_unique_seqs":      blast.get("nr_unique_seqs",      sum(1 for s in seqs if s.get("blastx_nr_hits"))),
        "blastn_unique_seqs":  blast.get("blastn_unique_seqs",  sum(1 for s in seqs if s.get("blastn_hits"))),
        "total_input":         blast.get("total_input"),
        "total_viral_flagged": blast.get("total_viral_flagged"),
        "total_confirmed":     blast.get("total_confirmed",     len(seqs)),
    }


def _build_hmm_stats(seqs: list[dict], ps: dict) -> dict:
    hmm = ps.get("hmm") or {}
    if hmm:
        return {
            "rvdb_hits":   hmm.get("rvdb_hits",   0),
            "vfam_hits":   hmm.get("vfam_hits",   0),
            "eggnog_hits": hmm.get("eggnog_hits", 0),
            "pfam_hits":   hmm.get("pfam_hits",   0),
        }
    counts: dict[str, int] = {"RVDB": 0, "Vfam": 0, "EggNOG": 0, "Pfam": 0}
    for s in seqs:
        for orf in (s.get("orfs") or []):
            for dom in (orf.get("domains") or []):
                db = dom.get("database", "")
                if db in counts:
                    counts[db] += 1
    return {
        "rvdb_hits":   counts["RVDB"],
        "vfam_hits":   counts["Vfam"],
        "eggnog_hits": counts["EggNOG"],
        "pfam_hits":   counts["Pfam"],
    }


_VIRAL_CLASSES = frozenset({"viral", "viral-known", "viral-unknown"})


def _build_llm_stats(seqs: list[dict], ps: dict) -> dict:
    llm = ps.get("llm") or {}
    if llm and llm.get("present") is not None:
        out = dict(llm)
        if out.get("present") and "viral" not in out:
            out["viral"] = (out.get("viral_known") or 0) + (out.get("viral_unknown") or 0)
        return out
    scored = [s for s in seqs if s.get("llm_output")]
    if not scored:
        return {"present": False}
    scores = [
        s["llm_output"]["vq_score"]
        for s in scored
        if s["llm_output"].get("classification") not in LLM_ERROR_CLASSES
    ]
    first = scored[0]["llm_output"]
    return {
        "present":     True,
        "model":       first.get("model"),
        "mode":        first.get("mode"),
        "scored":      len(scored),
        "viral":       sum(1 for s in scored if s["llm_output"].get("classification") in _VIRAL_CLASSES),
        "non_viral":   sum(1 for s in scored if s["llm_output"].get("classification") == "non-viral"),
        "api_error":   sum(1 for s in scored if s["llm_output"].get("classification") == "api-error"),
        "parse_error": sum(1 for s in scored if s["llm_output"].get("classification") == "parse-error"),
        "avg_score":   round(sum(scores) / len(scores), 1) if scores else None,
    }


def _build_heuristic_stats(seqs: list[dict], ps: dict) -> dict:
    heur = ps.get("heuristic") or {}
    if heur and heur.get("present") is not None:
        out = dict(heur)
        if out.get("present") and "viral" not in out:
            out["viral"] = (out.get("viral_known") or 0) + (out.get("viral_unknown") or 0)
        return out
    scored = [s for s in seqs if s.get("heuristic_output")]
    if not scored:
        return {"present": False}
    scores = [s["heuristic_output"]["vq_score"] for s in scored]
    return {
        "present":   True,
        "scored":    len(scored),
        "viral":     sum(1 for s in scored if s["heuristic_output"].get("classification") in _VIRAL_CLASSES),
        "non_viral": sum(1 for s in scored if s["heuristic_output"].get("classification") == "non-viral"),
        "avg_score": round(sum(scores) / len(scores), 1) if scores else None,
        "novelty":   {t: n for t in NOVELTY_TIERS
                      if (n := sum(1 for s in scored if s["heuristic_output"].get("novelty") == t))},
    }


def _build_salmon_stats(salmon_quant: dict | None) -> dict:
    if not salmon_quant:
        return {"present": False}
    conserved = salmon_quant.get("conserved_quant") or []
    conserved_count = len(conserved)
    conserved_detected = sum(1 for e in conserved if (e.get("tpm") or 0) > 0)
    return {
        "present":         True,
        "pathway":         salmon_quant.get("pathway", "reference"),
        "mapping_rate":    salmon_quant.get("mapping_rate"),
        "total_reads":     salmon_quant.get("total_reads"),
        "viral_expressed": sum(1 for e in (salmon_quant.get("viral_quant") or []) if (e.get("tpm") or 0) > 0),
        "ref_hk_count":    len(salmon_quant.get("ref_hk_quant") or []),
        "pfam_hk_count":   len(salmon_quant.get("pfam_hk_quant") or []),
        # Conserved genes are bundled per kingdom and only the host's own set
        # ever collects reads, so the detected count carries the signal — the
        # bare total (tens of thousands) says nothing on its own.
        "conserved_count":    conserved_count,
        "conserved_detected": conserved_detected,
    }



def _structural_repeats(sq: dict) -> int:
    """
    Count direct + inverted dot-plot segments, excluding the identity diagonal
    and low-complexity self-matches. Mirrors the viewer's ``_segClass`` so the
    Read QC tab summary agrees with the Sequence Viewer legend (single source of
    truth = the drawn dot-plot segments, not the self-BLASTn HSPs).
    """
    segs = (sq.get("dotplot") or {}).get("segments") or []
    low  = sq.get("low_complexity_regions") or []

    def in_low(pos: float) -> bool:
        return any(a <= pos <= b for a, b in low)

    n = 0
    for x1, y1, x2, y2 in segs:
        if abs(y1 - x1) < 1e-6 and abs(y2 - x2) < 1e-6:
            continue                                   # diagonal
        if in_low((x1 + x2) / 2) or in_low((y1 + y2) / 2):
            continue                                   # low-complexity self-match
        n += 1
    return n


def _build_seq_quality_stats(seqs: list[dict]) -> dict:
    """Aggregate the per-sequence seq_quality signals into a summary card."""
    analyzed = [s["seq_quality"] for s in seqs if s.get("seq_quality")]
    if not analyzed:
        return {"present": False}
    scores  = [q.get("kmer_repeat_score") or 0.0 for q in analyzed]
    repeats = [_structural_repeats(q) for q in analyzed]
    return {
        "present":             True,
        "seqs_analyzed":       len(analyzed),
        "with_repeats":        sum(1 for r in repeats if r > 0),
        "with_low_complexity": sum(1 for q in analyzed if q.get("low_complexity_regions")),
        "total_repeats":       sum(repeats),
        "mean_repeat_score":   round(sum(scores) / len(scores), 4),
        "max_repeat_score":    round(max(scores), 4),
        "kmer_size":           analyzed[0].get("kmer_size"),
    }


def _build_eve_stats(seqs: list[dict], ps: dict, eve_report: dict | None) -> dict:
    """Aggregate host-genome EVE detection stats for the Run card and EVEs tab."""
    flagged = [s for s in seqs if (s.get("eve_result") or {}).get("hits")]
    ev_ps = ps.get("eve") or {}
    if not eve_report and not ev_ps and not flagged:
        return {"present": False, "has_hits": False}
    eve_n = sum(1 for s in flagged if s["eve_result"].get("status") == "EVE")
    part_n = sum(1 for s in flagged if s["eve_result"].get("status") == "EVE-partial")
    total_hits = sum(len(s["eve_result"].get("hits") or []) for s in flagged)
    host_name = (eve_report or {}).get("host_genome") or ev_ps.get("host_genome")
    return {
        "present":       True,
        "has_hits":      bool(flagged),
        "host_genome":   host_name,
        "queried":       (eve_report or {}).get("queried", ev_ps.get("queried", len(seqs))),
        "eve":           eve_n,
        "eve_partial":   part_n,
        "total_flagged": len(flagged),
        "total_hits":    total_hits,
    }


def _build_taxonomy_tree(sequences: list[dict]) -> dict:
    """
    Convert flat sequence taxonomy dicts into a D3-hierarchy-compatible tree.

    Shape:
        {name: "Viruses", children: [
            {name: <phylum>, children: [
                {name: <order>, children: [
                    {name: <family>, children: [
                        {name: <genus>, children: [
                            {name: <seq_id>, seq_id: <seq_id>, family: <family>, is_leaf: true}
                        ]}
                    ]}
                ]}
            ]}
        ]}
    """
    root: dict[str, Any] = {"name": "Viruses", "children": []}
    idx: dict[str, dict] = {}

    for seq in sequences:
        tax   = seq.get("taxonomy") or {}
        parts = [
            tax.get("phylum")  or "Unclassified",
            tax.get("order")   or "Unclassified",
            tax.get("family")  or "Unclassified",
            tax.get("genus")   or "Unclassified",
        ]
        parent: dict = root
        key    = ""
        for name in parts:
            key += "/" + name
            if key not in idx:
                node: dict[str, Any] = {"name": name, "children": []}
                parent["children"].append(node)
                idx[key] = node
            parent = idx[key]

        parent["children"].append({
            "name":    seq.get("id", ""),
            "seq_id":  seq.get("id", ""),
            "family":  tax.get("family") or "Unclassified",
            "is_leaf": True,
        })

    return root


# ── Asset helpers ─────────────────────────────────────────────────────────────

def _asset_data_uri(filename: str) -> str:
    """Return a base64 data URI for an asset in components/assets/."""
    path = _COMPONENTS / "assets" / filename
    if not path.exists():
        return ""
    data = base64.b64encode(path.read_bytes()).decode()
    ext  = path.suffix.lower().lstrip(".")
    mime = {"png": "image/png", "svg": "image/svg+xml", "ico": "image/x-icon"}.get(ext, "image/png")
    return f"data:{mime};base64,{data}"


# ── Template rendering ────────────────────────────────────────────────────────

def _render_template(report: dict, d3_js: str) -> str:
    template_path = _COMPONENTS / "shell.html"
    template      = template_path.read_text(encoding="utf-8")

    sample_name = (
        (report.get("meta") or {}).get("input_file", {}).get("name", "")
        or "ViralQuest Report"
    )

    replacements = {
        "{{SAMPLE_NAME}}":  sample_name,
        "{{VQ_FAVICON}}":   _asset_data_uri("favicon.png"),
        "{{VQ_LOGO}}":      _asset_data_uri("logo-bg-text.png"),
        "{{VQ_STYLES}}":    (_COMPONENTS / "base.css").read_text(encoding="utf-8"),
        "{{VQ_DATA}}":      json.dumps(report, ensure_ascii=False),
        "{{VQ_D3}}":        d3_js,
        "{{VQ_EXPORT}}":    (_COMPONENTS / "export.js").read_text(encoding="utf-8"),
        "{{VQ_ABOUT}}":     (_COMPONENTS / "section_about.js").read_text(encoding="utf-8"),
        "{{VQ_STATS}}":     (_COMPONENTS / "section_stats.js").read_text(encoding="utf-8"),
        "{{VQ_VIRUSES}}":   (_COMPONENTS / "section_viruses.js").read_text(encoding="utf-8"),
        "{{VQ_CLUSTERS}}":  (_COMPONENTS / "section_clusters.js").read_text(encoding="utf-8"),
        "{{VQ_VIEWER}}":    (_COMPONENTS / "section_viewer.js").read_text(encoding="utf-8"),
        "{{VQ_SYNTENY}}":   (_COMPONENTS / "section_synteny.js").read_text(encoding="utf-8"),
        "{{VQ_TAXONOMY}}":  (_COMPONENTS / "section_taxonomy.js").read_text(encoding="utf-8"),
        "{{VQ_SALMON}}":    (_COMPONENTS / "section_salmon.js").read_text(encoding="utf-8"),
        "{{VQ_EVE}}":       (_COMPONENTS / "eve_section.js").read_text(encoding="utf-8"),
    }

    html = template
    for placeholder, content in replacements.items():
        html = html.replace(placeholder, content, 1)

    # Warn if any placeholder was missed
    missed = re.findall(r"\{\{VQ_\w+\}\}", html)
    if missed:
        import warnings
        warnings.warn(f"Unresolved template placeholders: {missed}", stacklevel=2)

    return html


# ── D3 fetching / caching ─────────────────────────────────────────────────────

def _fetch_d3() -> str:
    """D3 source for the report (bundled copy; see d3_asset.load_d3)."""
    return load_d3()


# ── CLI convenience ───────────────────────────────────────────────────────────

def _cli() -> None:
    import argparse, sys

    parser = argparse.ArgumentParser(
        description="Build a self-contained ViralQuest HTML report from a JSON file."
    )
    parser.add_argument("input_json",  help="Path to ViralQuest JSON report")
    parser.add_argument("output_html", help="Destination HTML file")
    parser.add_argument(
        "--d3", metavar="d3.min.js",
        help="Local D3 source file (skips network fetch)"
    )
    args = parser.parse_args()

    report = json.loads(Path(args.input_json).read_text(encoding="utf-8"))
    d3_js  = Path(args.d3).read_text(encoding="utf-8") if args.d3 else None

    out = write_report(report, args.output_html, d3_js=d3_js)
    print(f"Report written to {out}", file=sys.stderr)


if __name__ == "__main__":
    _cli()
