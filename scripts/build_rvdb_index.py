#!/usr/bin/env python3
"""
build_rvdb_index.py — Build an enriched ``data/hmm-index/RVDB-index.json``
from the official Pasteur U-RVDB protein HMM SQLite annotation database
(https://rvdb-prot.pasteur.fr/#annotations).

Combines:
  - ``U-RVDBv29.0-prot-hmm.sqlite`` (13,373 HMM families: model length,
    sequence count, LCA taxid, curated reference keywords ``fam_kw_ref``,
    protein-header keywords ``fam_kw_seqnames``, and taxonomic spread
    ``fam_tax``)
  - Existing ``data/hmm-index/RVDB-index.json`` (preserves existing LCA names)
  - ``data/viralTax.json.xz`` (resolves remaining NCBI viral TaxIDs offline)

Usage:
    python scripts/build_rvdb_index.py \\
        --sqlite U-RVDBv29.0-prot-hmm.sqlite \\
        --out data/hmm-index/RVDB-index.json
"""

from __future__ import annotations

import argparse
import json
import lzma
import sqlite3
from pathlib import Path

# Generic non-informative tokens filtered out of concise functional summaries
# (retained only if no more specific functional keyword exists).
_STOPWORDS = frozenset({
    "a", "an", "and", "at", "by", "for", "from", "in", "into", "of", "on", "or",
    "the", "to", "with", "without", "as", "is", "no", "not",
    "protein", "proteins", "domain", "domains", "virus", "viruses", "viral",
    "putative", "hypothetical", "uncharacterized", "unknown", "unnamed",
    "predicted", "probable", "possible", "potential", "like", "related",
    "similar", "conserved", "family", "superfamily", "subfamily", "group",
    "type", "class", "member", "containing", "associated", "specific",
    "found", "terminal", "region", "fragment", "partial", "complete",
    "sequence", "genome", "genomic", "gene", "genes", "isolate", "strain",
    "chain", "subunit", "component", "factor", "element", "product",
    "encoding", "encoded", "expressed", "major", "minor", "large", "small",
    "short", "long", "early", "late", "non", "anti", "pre", "pro",
    "dna", "rna", "acid", "binding", "dependent", "directed",
    "human", "bat", "avian", "insect", "fly", "wuhan", "hubei", "beijing",
    "shanghai", "guangdong", "zhejiang", "jiangsu", "sichuan", "yunnan",
    "severe", "acute", "respiratory", "syndrome", "fever", "mosaic", "leaf",
    "yellow", "spot", "ring", "curl", "wilt", "necrosis", "chlorotic",
    "associated", "unclassified", "sp", "nov", "var", "strain",
})

# High-value viral functional tokens promoted when present in keyword lists.
_FUNCTIONAL_BOOST = frozenset({
    "rdrp", "polymerase", "replicase", "helicase", "methyltransferase",
    "capping", "protease", "peptidase", "proteinase", "integrase",
    "transcriptase", "rnase", "endonuclease", "exonuclease", "primase",
    "ligase", "kinase", "topoisomerase", "atpase", "ntpase", "reductase",
    "polyprotein", "orf1ab", "capsid", "nucleocapsid", "nucleoprotein",
    "coat", "glycoprotein", "envelope", "matrix", "spike", "membrane",
    "polyhedrin", "granulin", "fiber", "tail", "portal", "head", "shell",
    "tegument", "movement", "gag", "pol", "env", "rep", "rev", "tat", "nef",
    "vif", "vpr", "vpu", "gp120", "gp41", "gp64", "vp1", "vp2", "vp3", "vp4",
    "vp39", "ns1", "ns2", "ns3", "ns4", "ns5", "p74", "pif", "lef",
    "hemagglutinin", "neuraminidase", "fusion", "phosphoprotein", "core",
    "structural", "nonstructural", "ankyrin", "ubiquitin", "caspase",
    "chitinase", "cathepsin", "thymidine", "ribonucleotide", "esterase",
})


def _collapse_phrases(tokens: list[str]) -> list[str]:
    """Recombine common split bigram/trigram functional terms cleanly."""
    lower_set = set(tokens)
    phrases: list[str] = []
    consumed: set[str] = set()

    if {"rna", "dependent", "polymerase"} <= lower_set:
        phrases.append("RNA-dependent RNA polymerase")
        consumed.update({"rna", "dependent", "polymerase"})
    elif {"dna", "dependent", "polymerase"} <= lower_set or {"dna", "directed", "polymerase"} <= lower_set:
        phrases.append("DNA-directed polymerase")
        consumed.update({"dna", "dependent", "directed", "polymerase"})
    if {"reverse", "transcriptase"} <= lower_set:
        phrases.append("reverse transcriptase")
        consumed.update({"reverse", "transcriptase"})
    if {"aspartyl", "protease"} <= lower_set:
        phrases.append("aspartyl protease")
        consumed.update({"aspartyl", "protease"})
    if {"ribonucleotide", "reductase"} <= lower_set:
        phrases.append("ribonucleotide reductase")
        consumed.update({"ribonucleotide", "reductase"})
    if {"thymidine", "kinase"} <= lower_set:
        phrases.append("thymidine kinase")
        consumed.update({"thymidine", "kinase"})
    if {"envelope", "glycoprotein"} <= lower_set:
        phrases.append("envelope glycoprotein")
        consumed.update({"envelope", "glycoprotein"})
    if {"major", "capsid"} <= lower_set:
        phrases.append("major capsid")
        consumed.update({"major", "capsid"})

    for tok in tokens:
        if tok in consumed or tok in _STOPWORDS:
            continue
        if len(tok) <= 1 or tok.isdigit():
            continue
        phrases.append(tok)

    # Deduplicate preserving order
    out: list[str] = []
    seen: set[str] = set()
    for p in phrases:
        key = p.lower()
        if key not in seen:
            seen.add(key)
            out.append(p)
    return out


def _rank_keywords(kw_rows: list[tuple[str, int]], max_keep: int = 5) -> list[str]:
    """Extract top informative functional keywords/phrases from (word, freq) pairs."""
    if not kw_rows:
        return []
    raw_tokens = [w.strip().lower() for w, _ in kw_rows[:18] if w and w.strip()]
    phrases = _collapse_phrases(raw_tokens)
    if not phrases:
        return []
    # Promote known viral functional phrases/tokens to the front while preserving
    # frequency order within each tier.
    boosted = [
        p for p in phrases
        if any(part in _FUNCTIONAL_BOOST for part in p.lower().replace("-", " ").split())
    ]
    others = [p for p in phrases if p not in boosted]
    return (boosted + others)[:max_keep]


def _clean_str(value) -> str:
    """Coerce JSON values (including NaN floats / None) to a stripped string."""
    return value.strip() if isinstance(value, str) else ""


def _load_taxid_names(
    existing_index: Path | None,
    viral_tax_xz: Path | None,
    con: sqlite3.Connection,
) -> dict[int, str]:
    """Build a taxid -> name mapping offline from viralTax.json.xz + existing RVDB index."""
    tax_names: dict[int, str] = {}

    if viral_tax_xz and viral_tax_xz.is_file():
        with lzma.open(viral_tax_xz, "rt", encoding="utf-8") as fh:
            records = json.load(fh)
        for rec in records:
            tid = rec.get("TaxId")
            name = rec.get("ScientificName")
            if tid and name:
                tax_names[int(tid)] = str(name)

    # Existing RVDB-index.json maps FAM IDs directly to canonical NCBI LCA names
    # (including higher ranks like Riboviria, Viruses, Nidovirales, Orthoretrovirinae).
    if existing_index and existing_index.is_file():
        old = json.loads(existing_index.read_text(encoding="utf-8"))
        old_map = {
            r["RVDB_TargetID"]: _clean_str(r.get("RVDB_Type") or r.get("RVDB_Description"))
            for r in old
            if r.get("RVDB_TargetID")
        }
        for fid, lca in con.execute("SELECT id, LCAtaxid FROM family").fetchall():
            if not lca:
                continue
            fam_id = f"FAM{fid:06d}"
            old_name = old_map.get(fam_id, "")
            # Only trust clean taxon names (not already-enriched "func (Taxon)" strings)
            if old_name and " — " not in old_name and "(" not in old_name:
                tax_names[int(lca)] = old_name

    return tax_names


def build_rvdb_index(
    sqlite_path: Path,
    out_path: Path,
    existing_index: Path | None = None,
    viral_tax_xz: Path | None = None,
) -> list[dict]:
    con = sqlite3.connect(str(sqlite_path))
    cur = con.cursor()

    tax_names = _load_taxid_names(existing_index, viral_tax_xz, con)

    # Pre-load keywords into memory (fast O(1) lookup across all 13,373 families)
    kw_by_id: dict[int, str] = dict(cur.execute("SELECT id, str FROM keyword").fetchall())

    ref_by_fam: dict[int, list[tuple[str, int]]] = {}
    for fam_id, kw_id, freq in cur.execute(
        "SELECT famId, kwId, freq FROM fam_kw_ref ORDER BY famId, freq DESC"
    ):
        w = kw_by_id.get(kw_id)
        if w:
            lst = ref_by_fam.setdefault(fam_id, [])
            if len(lst) < 18:
                lst.append((w, freq))

    seq_by_fam: dict[int, list[tuple[str, int]]] = {}
    for fam_id, kw_id, freq in cur.execute(
        "SELECT famId, kwId, freq FROM fam_kw_seqnames ORDER BY famId, freq DESC"
    ):
        w = kw_by_id.get(kw_id)
        if w:
            lst = seq_by_fam.setdefault(fam_id, [])
            if len(lst) < 18:
                lst.append((w, freq))

    tax_by_fam: dict[int, list[tuple[int, int]]] = {}
    for fam_id, taxid, freq in cur.execute(
        "SELECT famId, taxid, freq FROM fam_tax ORDER BY famId, freq DESC"
    ):
        lst = tax_by_fam.setdefault(fam_id, [])
        if len(lst) < 5:
            lst.append((taxid, freq))

    families = cur.execute(
        "SELECT id, size, nbseq, LCAtaxid FROM family ORDER BY id"
    ).fetchall()
    con.close()

    records: list[dict] = []
    for fid, size, nbseq, lca_taxid in families:
        target_id = f"FAM{fid:06d}"
        lca_name = tax_names.get(int(lca_taxid), "") if lca_taxid else ""

        ref_kws = _rank_keywords(ref_by_fam.get(fid, []), max_keep=5)
        seq_kws = _rank_keywords(seq_by_fam.get(fid, []), max_keep=5)

        # Primary functional summary: prefer curated ref keywords, fallback to seqnames
        primary_kws = ref_kws[:4] if ref_kws else seq_kws[:4]
        # Avoid repeating the exact LCA taxon name inside the functional keywords
        lca_low = lca_name.lower()
        clean_kws = [k for k in primary_kws if k.lower() != lca_low]

        if clean_kws and lca_name:
            description = f"{', '.join(clean_kws)} ({lca_name})"
        elif clean_kws:
            description = ", ".join(clean_kws)
        elif lca_name:
            description = lca_name
        else:
            description = target_id

        # Concise structured details string for Sequence Viewer tooltips / LLM context
        det_parts: list[str] = [f"HMM {size:,} aa · {nbseq:,} seqs"]
        if lca_name:
            det_parts.append(f"LCA: {lca_name} (taxid {lca_taxid})")
        elif lca_taxid:
            det_parts.append(f"LCA taxid: {lca_taxid}")
        if ref_kws:
            det_parts.append(f"Ref: {', '.join(ref_kws)}")
        if seq_kws:
            det_parts.append(f"Seq: {', '.join(seq_kws)}")
        top_taxa = [
            f"{tax_names[tid]} ({cnt})"
            for tid, cnt in tax_by_fam.get(fid, [])[:3]
            if tid in tax_names
        ]
        if top_taxa:
            det_parts.append(f"Top taxa: {', '.join(top_taxa)}")

        records.append({
            "RVDB_TargetID":    target_id,
            "RVDB_Description": description,
            "RVDB_Type":        lca_name,
            "RVDB_Details":     " | ".join(det_parts),
        })

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(records, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    return records


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description="Build enriched RVDB-index.json from U-RVDB SQLite.")
    ap.add_argument("--sqlite", type=Path, default=root / "U-RVDBv29.0-prot-hmm.sqlite")
    ap.add_argument("--out", type=Path, default=root / "data/hmm-index/RVDB-index.json")
    ap.add_argument("--existing", type=Path, default=root / "data/hmm-index/RVDB-index.json")
    ap.add_argument("--viral-tax", type=Path, default=root / "data/viralTax.json.xz")
    args = ap.parse_args()

    recs = build_rvdb_index(args.sqlite, args.out, existing_index=args.existing, viral_tax_xz=args.viral_tax)
    size_mb = args.out.stat().st_size / (1024 * 1024)
    print(f"Wrote {len(recs):,} enriched RVDB records -> {args.out} ({size_mb:.2f} MB)")


if __name__ == "__main__":
    main()
