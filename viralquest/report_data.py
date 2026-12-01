"""
report_data.py — Assemble the single ``VQ_REPORT`` structure injected into the
consolidated HTML, from a list of loaded :class:`SampleReport` objects.

Shape produced by :func:`build_report_data`::

    {
      "meta":      {dataset, generated, viralquest_version, n_samples, input_root},
      "samples":   [ <per-sample overview summary, incl. salmon rollup>, ... ],
      "sequences": [ <every stamped sequence, for the viewer>, ... ],
      "clusters":  [ <cross-sample clusters>, ... ],   # filled in stage 2
      "has_clusters": bool,
      "general_synteny": {references, clusters} | None,  # report_synteny.py
    }

The per-sample *overview* summaries are intentionally compact (counts and
small arrays) so Section 1 can render many samples without re-scanning the
full sequence list client-side.  The full ``sequences`` array is still shipped
because the Sequence Viewer (Section 3) needs the raw records.
"""

from __future__ import annotations

from collections import Counter
from datetime import datetime, timezone
from statistics import median

from viralquest.biodata import LLM_ERROR_CLASSES
from viralquest.report_loader import SampleReport


# ── Per-sample step detection ──────────────────────────────────────────────

def _detect_steps(s: SampleReport) -> dict[str, bool]:
    """Which optional pipeline stages ran for this sample (for the uniformity matrix)."""
    ps    = s.pipeline_stats
    blast = ps.get("blast", {}) or {}
    seqs  = s.sequences

    nr = (bool(blast.get("nr_run")) or bool(blast.get("nr_unique_seqs"))
          or any(seq.get("blastx_nr_hits") for seq in seqs))
    blastn = (bool((ps.get("blastn", {}) or {}).get("run")) or bool(blast.get("blastn_unique_seqs"))
              or any(seq.get("blastn_hits") for seq in seqs))
    salmon = s.salmon_quant is not None
    llm = bool((ps.get("llm", {}) or {}).get("present")) or any(seq.get("llm_output") for seq in seqs)
    cap3 = bool((ps.get("cap3", {}) or {}).get("used"))

    return {"nr": nr, "blastn": blastn, "salmon": salmon, "llm": llm, "cap3": cap3}


def _summarize_workflow(s: SampleReport) -> dict | None:
    """Pipeline workflow record (steps, times, options) — ``None`` for runs older than v3.0.2.

    Also reconciles steps added post-hoc by ``--reload`` (synteny backfill,
    ``--host-genome`` EVE scan) when older reloaded JSONs carry the top-level
    results without an updated entry in ``workflow.steps``.
    """
    wf = s.pipeline_stats.get("workflow")
    if not isinstance(wf, dict) or not wf.get("steps"):
        return None

    options = dict(wf.get("options") or {})
    steps = [
        {
            "key":     st.get("key"),
            "label":   st.get("label") or st.get("key"),
            "status":  st.get("status") or "done",
            "seconds": st.get("seconds"),
            "details": dict(st.get("details") or {}),
            "message": st.get("message"),
        }
        for st in wf["steps"] if st.get("key")
    ]

    # Reconcile synteny added via --reload if missing or still marked skipped.
    if s.report.get("synteny") is not None:
        syn_idx = next((i for i, st in enumerate(steps) if st["key"] == "synteny"), None)
        if syn_idx is None or steps[syn_idx]["status"] == "skipped":
            syn_step = {
                "key":     "synteny",
                "label":   "Synteny  —  NCBI reference ORFs · DIAMOND blastp",
                "status":  "done",
                "seconds": None,
                "details": {"References": len((s.report.get("synteny") or {}).get("references") or {})},
                "message": "added via --reload",
            }
            if syn_idx is not None:
                steps[syn_idx] = syn_step
            else:
                after = next((i for i, st in enumerate(steps) if st["key"] in ("pfam", "blastn")), None)
                steps.insert(after + 1 if after is not None else len(steps), syn_step)
        options["synteny"] = True

    # Reconcile EVE scan added via --reload --host-genome if missing or still skipped.
    ev = s.report.get("eve_report") or (s.pipeline_stats.get("eve") or {})
    has_eve_run = bool(
        (isinstance(ev, dict) and (ev.get("run") or ev.get("host_genome")))
        or any(q.get("eve_result") for q in s.sequences)
    )
    if has_eve_run:
        host_name = (ev.get("host_genome") if isinstance(ev, dict) else None) or options.get("host_genome")
        if host_name:
            options["host_genome"] = host_name
        eve_idx = next((i for i, st in enumerate(steps) if st["key"] == "eves"), None)
        if eve_idx is None or steps[eve_idx]["status"] == "skipped":
            eve_step = {
                "key":     "eves",
                "label":   f"EVE detection  —  {host_name}" if host_name else "EVE detection",
                "status":  "done",
                "seconds": None,
                "details": {
                    k: v for k, v in (
                        ("Host genome", host_name),
                        ("Queried",     ev.get("queried") if isinstance(ev, dict) else None),
                        ("EVE",         ev.get("eve_count", ev.get("eve")) if isinstance(ev, dict) else None),
                        ("EVE-partial", ev.get("partial_count", ev.get("eve_partial")) if isinstance(ev, dict) else None),
                        ("Host hits",   ev.get("total_hits") if isinstance(ev, dict) else None),
                    ) if v is not None
                },
                "message": "added via --reload --host-genome",
            }
            if eve_idx is not None:
                steps[eve_idx] = eve_step
            else:
                before = next((i for i, st in enumerate(steps) if st["key"] in ("heuristic", "llm", "export")), len(steps))
                steps.insert(before, eve_step)

    raw_total = wf.get("total_seconds")
    step_sum = round(sum(st["seconds"] for st in steps if st.get("seconds")), 2)
    total_seconds = (
        round(max(float(raw_total), step_sum), 2) if raw_total is not None
        else (step_sum if step_sum > 0 else None)
    )

    return {
        "started_at":    wf.get("started_at"),
        "finished_at":   wf.get("finished_at"),
        "total_seconds": total_seconds,
        "options":       options,
        "version":       (s.report.get("meta") or {}).get("viralquest_version"),
        "steps":         steps,
    }


def _best_species(seq: dict) -> str | None:
    """Best BLASTx species: NR first hit, fallback RefSeq first hit."""
    for key in ("blastx_nr_hits", "blastx_hits"):
        hits = seq.get(key) or []
        if hits:
            return hits[0].get("species") or None
    return None


def _input_reads(sq: dict) -> int | None:
    mapped, rate = sq.get("total_reads"), sq.get("mapping_rate")
    if not mapped or not rate:
        return None
    return int(round(mapped / (rate / 100.0)))


def _summarize_salmon(s: SampleReport) -> dict | None:
    """
    Kingdom-level rollup of a sample's Salmon quantification.

    Deliberately a rollup and never the rows: ``conserved_quant`` carries ~11k
    bundled housekeeping genes per sample and only the handful belonging to the
    real host ever collects reads, so shipping the table would bloat the HTML
    for data the report only ever aggregates.

    ``detected`` (genes with TPM > 0) is the load-bearing number, not a measure
    of position — a median over a kingdom is 0.0 for every kingdom, and a median
    over just the detected genes lets a single stray transcript outrank the
    actual host.  Totals and detection counts are what separate the two.
    """
    sq = s.salmon_quant
    if not sq:
        return None

    def _tpm(entry: dict) -> float:
        return entry.get("tpm") or 0.0

    conserved: dict[str, dict] = {}
    for entry in sq.get("conserved_quant", []) or []:
        kingdom = entry.get("kingdom") or "Unknown"
        row = conserved.setdefault(kingdom, {"n": 0, "detected": 0, "tpm_sum": 0.0})
        row["n"] += 1
        tpm = _tpm(entry)
        row["tpm_sum"] += tpm
        if tpm > 0:
            row["detected"] += 1
    for row in conserved.values():
        row["tpm_sum"] = round(row["tpm_sum"], 3)

    ref_entries = sq.get("ref_hk_quant") or []
    ref_hk      = [_tpm(e) for e in ref_entries]
    ref_found   = sorted(v for v in ref_hk if v > 0)

    return {
        "pathway":       sq.get("pathway"),
        "mapping_rate":  sq.get("mapping_rate"),
        "total_reads":   sq.get("total_reads"),
        "viral_tpm_sum": round(sum(_tpm(e) for e in (sq.get("viral_quant") or [])), 3),
        # Reads assigned to the viral contigs (Salmon's NumReads, fractional).
        "viral_reads":   round(sum(e.get("num_reads") or 0.0 for e in (sq.get("viral_quant") or [])), 1),
        # Library size, estimated as mapped reads / mapping rate: the denominator
        # for reads per million, which (unlike TPM) compares across samples.
        "input_reads":   _input_reads(sq),
        "conserved":     conserved,
        "ref_hk": {
            "n":        len(ref_hk),
            "detected": len(ref_found),
            "tpm_sum":  round(sum(ref_hk), 3),
            "median":   round(median(ref_found), 3) if ref_found else None,
            # Gene-level rows, so the report's heatmap can put housekeeping
            # genes on the same axis as the viral clusters.  A curated panel is
            # tens of genes, not thousands, so this stays small.  The
            # ``VQ_REFHK_`` prefix is an index-building detail — strip it once
            # here rather than in every consumer.
            "genes": [
                {
                    "name": (e.get("name") or "").removeprefix("VQ_REFHK_"),
                    "tpm":  round(_tpm(e), 3),
                }
                for e in ref_entries
            ],
        },
    }


def _summarize_sample(s: SampleReport) -> dict:
    """Compact overview record for one sample."""
    ps    = s.pipeline_stats
    blast = ps.get("blast", {}) or {}
    seqs  = s.sequences

    families = Counter(
        (seq.get("taxonomy") or {}).get("family") or "Unclassified"
        for seq in seqs
    )
    lengths = [seq.get("length") for seq in seqs if seq.get("length")]

    heur_scores = [
        seq["heuristic_output"]["vq_score"]
        for seq in seqs
        if (seq.get("heuristic_output") or {}).get("vq_score") is not None
    ]
    llm_scores = [
        seq["llm_output"]["vq_score"]
        for seq in seqs
        if (seq.get("llm_output") or {}).get("vq_score") is not None
        and seq["llm_output"].get("classification") not in LLM_ERROR_CLASSES
    ]

    ev = s.report.get("eve_report") or (ps.get("eve") or {})
    has_eve_run = bool(
        (isinstance(ev, dict) and (ev.get("run") or ev.get("host_genome")))
        or any(seq.get("eve_result") for seq in seqs)
    )
    extra_steps = {
        "synteny":     s.report.get("synteny") is not None,
        "seq_quality": any(seq.get("seq_quality") for seq in seqs),
        "eves":        has_eve_run,
        "heuristic":   bool((ps.get("heuristic") or {}).get("present") or any(seq.get("heuristic_output") for seq in seqs)),
        "host_genome": (ev.get("host_genome") if isinstance(ev, dict) else None) if has_eve_run else None,
        "reloaded":    bool(
            (s.report.get("meta") or {}).get("orfs_recalled_with")
            or s.report.get("synteny") is not None
            or has_eve_run
        ),
    }

    return {
        "sample":       s.sample,
        "n_input":      blast.get("total_input"),
        "n_viral":      blast.get("total_viral_flagged"),
        "n_confirmed":  blast.get("total_confirmed", len(seqs)),
        "families":     dict(families),
        "lengths":      lengths,
        "heuristic_scores": heur_scores,
        "llm_scores":   llm_scores,
        "n_clusters":   0,   # filled in stage 2 (cross-sample clusters per sample)
        "steps":        _detect_steps(s),
        "extra_steps":  extra_steps,
        "workflow":     _summarize_workflow(s),
        "salmon":       _summarize_salmon(s),
    }


# ── Public entry point ─────────────────────────────────────────────────────

def build_report_data(
    samples:    list[SampleReport],
    input_root: str = "",
    version:    str = "unknown",
    clusters:   list[dict] | None = None,
    dataset:    str | None = None,
    general_synteny: dict | None = None,
) -> dict:
    """Build the ``VQ_REPORT`` dict from loaded samples (+ optional clusters)."""
    clusters = clusters or []

    sequences: list[dict] = []
    for s in samples:
        sequences.extend(s.sequences)

    summaries = [_summarize_sample(s) for s in samples]

    # Per-sample cross-sample cluster counts (stage 2 populates `clusters`).
    if clusters:
        per_sample = Counter()
        for c in clusters:
            for sample in c.get("samples", []) or []:
                per_sample[sample] += 1
        for summary in summaries:
            summary["n_clusters"] = per_sample.get(summary["sample"], 0)

    # Collect EVE host-genome metadata across samples (when any sample ran --host-genome).
    eve_genomes: list[str] = []
    eve_flagged = 0
    for s in samples:
        ev = s.report.get("eve_report") or (s.pipeline_stats.get("eve") if s.pipeline_stats else None)
        if ev and ev.get("host_genome") and ev["host_genome"] not in eve_genomes:
            eve_genomes.append(ev["host_genome"])
    for q in sequences:
        if (q.get("eve_result") or {}).get("hits"):
            eve_flagged += 1

    # Collect per-sample synteny reference CDS metadata so Taxonomy can always
    # resolve gene products revealed by per-sample synteny (even with --no-synteny).
    synteny_refs: dict[str, dict] = {}
    for s in samples:
        syn = s.report.get("synteny") or {}
        for acc, ref in (syn.get("references") or {}).items():
            if acc and acc not in synteny_refs and isinstance(ref, dict):
                synteny_refs[acc] = ref

    return {
        "meta": {
            "dataset":            dataset,
            "generated":          datetime.now(timezone.utc).isoformat(),
            "viralquest_version": version,
            "n_samples":          len(samples),
            "input_root":         str(input_root),
        },
        "samples":      summaries,
        "sequences":    sequences,
        "clusters":     clusters,
        "has_clusters": bool(clusters),
        # Cross-sample synteny (report_synteny.py); sequences carry `general_synteny`.
        "general_synteny":    general_synteny,
        "synteny_references": synteny_refs,
        "has_eve":      eve_flagged > 0,
        "eve_genomes":  eve_genomes,
    }
