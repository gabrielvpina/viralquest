import dataclasses
import json
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from loguru import logger

from viralquest.biodata import (
    LLM_ERROR_CLASSES,
    NOVELTY_TIERS,
    EveReport,
    InputFasta,
    NucSequence,
    SalmonQuantReport,
    Taxonomy,
    ViralCluster,
)

# HMM banks whose role is FILTER (mirrors hmm.HMM_ROLES; kept local so the
# exporter does not pull pyhmmer into its import graph). Their domains are
# collapsed to the single best-scoring hit per bank on export; every other bank
# is treated as CHARACTERIZE and keeps its non-overlapping domains.
_FILTER_HMM_DBS = frozenset({"RVDB", "Vfam", "EggNOG"})


# ---------------------------------------------------------------------------
# Generic recursive converter
# ---------------------------------------------------------------------------

def _to_serializable(obj: Any) -> Any:
    """
    Recursively convert a dataclass tree to JSON-serializable Python types.

    Handles:
      - uuid.UUID  → str
      - pathlib.Path → str
      - dataclasses  → dict of field-name: converted-value
      - list / dict  → recursed element-wise
      - everything else → returned as-is (int, float, str, bool, None)
    """
    if isinstance(obj, uuid.UUID):
        return str(obj)
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, list):
        return [_to_serializable(item) for item in obj]
    if isinstance(obj, dict):
        return {k: _to_serializable(v) for k, v in obj.items()}
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return {
            f.name: _to_serializable(getattr(obj, f.name))
            for f in dataclasses.fields(obj)
        }
    return obj


def select_confirmed_sequences(
    nuc_seqs: list, force: bool = False, nr_run: bool | None = None,
) -> list:
    """
    The set of sequences that appear in the final report — single source of truth.

    Mirrors the viral-confirmation rule used when building the report:
      - force        → every sequence (no filtering)
      - NR was run   → is_viral AND has NR BLASTx hits  (the --nr-db pathway)
      - NR not run   → is_viral                         (RefSeq / HMM only)

    *nr_run* should come from the CLI flag (--nr-db). An NR search that ran but
    returned no viral hits must yield zero confirmed sequences — not fall back
    to the permissive RefSeq/HMM rule. Only when *nr_run* is None (callers
    without access to the flag) is it inferred from the data.
    """
    if force:
        return list(nuc_seqs)
    if nr_run is None:
        nr_run = any(s.blastx_nr_hits for s in nuc_seqs)
    if nr_run:
        return [s for s in nuc_seqs if s.is_viral and s.blastx_nr_hits]
    return [s for s in nuc_seqs if s.is_viral]


# ---------------------------------------------------------------------------
# ReportExporter
# ---------------------------------------------------------------------------

class ReportExporter:
    """
    Serialises pipeline output to a structured JSON report.

    The top-level JSON has three keys:

        meta       — run metadata (timestamp, version, input file info)
        sequences  — one record per NucSequence with all nested annotations
        clusters   — one record per ViralCluster with member alignments

    Notes
    -----
    - ViralFamilyInfo is intentionally excluded: it is an LLM input artefact
      and carries no additional information beyond what Taxonomy already holds.
    - Raw nucleotide and amino-acid sequences are always included so the HTML
      report is fully self-contained.
    - UUIDs are serialised as strings; None values are preserved.

    Parameters
    ----------
    include_llm : bool
        Include LlmOutput in each sequence record.  Set to False when the
        pipeline was run without LLM scoring so the field is simply absent
        from the output rather than appearing as null everywhere.
    force : bool
        When True, export every sequence that entered the pipeline regardless
        of viral confirmation status.  Equivalent to --force in the CLI.
        Useful when the user wants to inspect all sequences or perform their
        own downstream filtering.  Clusters are also exported in full.
    """

    def __init__(
        self, include_llm: bool = True, force: bool = False, nr_run: bool | None = None,
    ):
        self.include_llm = include_llm
        self.force       = force
        self.nr_run      = nr_run

    # --- public ---------------------------------------------------------------

    def export(
        self,
        nuc_seqs:      list[NucSequence],
        clusters:      list[ViralCluster],
        input_fasta:   InputFasta | None        = None,
        output_path:   str | Path | None        = None,
        version:        str                      = "unknown",
        salmon_report:  SalmonQuantReport | None = None,
        cap3:           dict | None              = None,
        blastn:         dict | None              = None,
        synteny_refs:   dict | None              = None,
        eve_report:     EveReport | None         = None,
    ) -> dict:
        """
        Build the report dictionary, optionally write it to *output_path*,
        and return it for programmatic use.

        Parameters
        ----------
        nuc_seqs      : sequences produced by the pipeline
        clusters      : ViralCluster objects from SequenceTracker
        input_fasta   : InputFasta from FastaParser (None if not available)
        output_path   : if given, the report is written as indented JSON here
        version       : viralquest version string embedded in meta
        salmon_report : if given, a ``salmon_quant`` key is added to the JSON
        cap3          : CAP3 assembly stats (``used``/``contigs``/``singlets``)
                        when --cap3 ran; None otherwise
        blastn        : BLASTn run status (mode, db, queried, failed ids)
                        when BLASTn ran; None otherwise
        synteny_refs  : {accession: RefGenome} from SyntenyAnalyzer when the
                        synteny step ran; adds a top-level ``synteny`` key
        """
        nr_run = (
            self.nr_run if self.nr_run is not None
            else any(s.blastx_nr_hits for s in nuc_seqs)
        )
        confirmed = select_confirmed_sequences(nuc_seqs, force=self.force, nr_run=nr_run)
        if self.force:
            confirmed_clusters = clusters
            logger.warning(
                f"Force mode: exporting all {len(nuc_seqs)} sequence(s) "
                f"without viral confirmation filters."
            )
        else:
            filter_label = (
                "NR BLASTx viral confirmation"
                if nr_run
                else "RefSeq / HMM viral confirmation (NR not run)"
            )
            dropped = len(nuc_seqs) - len(confirmed)
            if dropped:
                logger.info(
                    f"Exporter: {dropped} sequence(s) excluded — did not pass "
                    f"{filter_label}."
                )
            confirmed_ids      = {s.id for s in confirmed}
            confirmed_clusters = [
                c for c in clusters if c.representative_id in confirmed_ids
            ]

        report = {
            "meta":           self._build_meta(input_fasta, version),
            "pipeline_stats": self._build_pipeline_stats(
                nuc_seqs, confirmed, confirmed_clusters, cap3, blastn, nr_run, eve_report,
            ),
            "sequences":      [self._seq_to_dict(s) for s in confirmed],
            "clusters":       [self._cluster_to_dict(c) for c in confirmed_clusters],
        }

        if salmon_report is not None:
            report["salmon_quant"] = _to_serializable(salmon_report)

        if synteny_refs is not None:
            report["synteny"] = self._build_synteny(confirmed, synteny_refs)

        if eve_report is not None:
            report["eve_report"] = _to_serializable(eve_report)

        if output_path is not None:
            self.write(report, output_path)

        return report

    @staticmethod
    def write(report: dict, output_path: str | Path) -> Path:
        """Write a report dict (from export()) as indented JSON."""
        path = Path(output_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2, ensure_ascii=False)
        logger.success(
            f"Report written → '{path}'  "
            f"({len(report['sequences'])} sequences, {len(report['clusters'])} clusters)."
        )
        return path

    # --- private --------------------------------------------------------------

    def _build_meta(self, input_fasta: InputFasta | None, version: str) -> dict:
        meta: dict = {
            "viralquest_version": version,
            "timestamp":          datetime.now(timezone.utc).isoformat(),
        }
        if input_fasta is not None:
            meta["input_file"] = {
                "name":       input_fasta.name,
                "path":       str(input_fasta.path),
                "num_seqs":   input_fasta.num_seqs,
                "size_bytes": input_fasta.size,
            }
        return meta

    def _seq_to_dict(self, seq: NucSequence) -> dict:
        """
        Convert one NucSequence applying field-level rules:
          - viral_family_info is excluded (LLM input artefact)
          - llm_output is included only when self.include_llm is True
        """
        d: dict = {
            "id":             seq.id,
            "uid":            str(seq.uid),
            "sample_name":    seq.sample_name,
            "sequence":       seq.sequence,
            "length":         seq.length,
            "n_count":        seq.n_count,
            "gc_content":     seq.gc_content,
            "is_viral":       seq.is_viral,
            "cluster_id":     seq.cluster_id,
            "orfs":           [self._orf_to_dict(o) for o in seq.orfs],
            "blastx_hits":    [_to_serializable(h) for h in seq.blastx_hits],
            "blastx_nr_hits": [_to_serializable(h) for h in seq.blastx_nr_hits],
            "blastn_hits":    [_to_serializable(h) for h in seq.blastn_hits],
            "taxonomy":       self._taxonomy_to_dict(seq.taxonomy) if seq.taxonomy else None,
            "blastn_taxonomy": self._blastn_taxonomy_to_dict(seq.blastn_taxonomy) if seq.blastn_taxonomy else None,
            "coverage":       _to_serializable(seq.coverage) if seq.coverage else None,
            "seq_quality":    _to_serializable(seq.seq_quality) if seq.seq_quality else None,
            "eve_result":     _to_serializable(seq.eve_result) if seq.eve_result else None,
            # Heuristic score always runs, so the field is always present.
            "heuristic_output": _to_serializable(seq.heuristic_output) if seq.heuristic_output else None,
            "synteny":        _to_serializable(seq.synteny) if seq.synteny else None,
        }
        if self.include_llm:
            d["llm_output"] = _to_serializable(seq.llm_output) if seq.llm_output else None
        return d

    @staticmethod
    def _orf_to_dict(orf) -> dict:
        """
        Serialize one Orf, thinning its HMM domains by the role of each bank.

        FILTER banks (RVDB / Vfam / EggNOG) answer one question — "is this
        viral?" — and routinely fire several models of the same family over the
        same stretch, which all render identically in the genome map and drown
        the hit that matters. Only their top-scoring hit survives, one per bank.

        CHARACTERIZE banks (Pfam) describe protein architecture, where distinct
        domains at distinct positions are real signal. Every Pfam domain is kept
        unless it overlaps a higher-scoring one, so a multi-domain ORF stays
        legible without stacking rival calls for the same region.

        Hit multiplicity is not lost: the ORF's ``raw_hmm_counts`` keeps the
        per-database totals and ``pipeline_stats.hmm`` still counts every
        threshold-passing hit.
        """
        d = _to_serializable(orf)

        best: dict[str, dict] = {}            # FILTER banks → single best hit
        by_db: dict[str, list[dict]] = {}     # CHARACTERIZE banks → all hits
        for dom in d.get("domains", []):
            db = dom.get("database", "")
            if db in _FILTER_HMM_DBS:
                if db not in best or dom.get("score", 0) > best[db].get("score", 0):
                    best[db] = dom
            else:
                by_db.setdefault(db, []).append(dom)

        kept = list(best.values())
        for doms in by_db.values():
            # Greedy, highest score first: a domain is dropped only when it
            # overlaps one already kept from the same bank.
            for dom in sorted(doms, key=lambda x: x.get("score", 0), reverse=True):
                a, b = dom.get("start", 0), dom.get("stop", 0)
                if not any(
                    a < k.get("stop", 0) and b > k.get("start", 0)
                    for k in kept if k.get("database") == dom.get("database")
                ):
                    kept.append(dom)

        # Deterministic order: left to right along the ORF, as the map draws them.
        d["domains"] = sorted(
            kept, key=lambda dom: (dom.get("start", 0), dom.get("database", ""))
        )
        return d

    @staticmethod
    def _build_synteny(confirmed: list, refs: dict) -> dict:
        """
        Synteny clusters: one per reference accession, holding the exported
        sequences whose best viral BLASTn hit is that record. References are
        stored once here (sequences point at them by accession). Clusters are
        ordered by member count, then organism.
        """
        members: dict[str, list[str]] = {}
        for s in confirmed:
            if s.synteny and s.synteny.reference in refs:
                members.setdefault(s.synteny.reference, []).append(s.id)
        clusters = sorted(
            ({"reference": acc, "members": ids} for acc, ids in members.items()),
            key=lambda c: (-len(c["members"]), refs[c["reference"]].organism, c["reference"]),
        )
        return {
            "references": {acc: _to_serializable(refs[acc]) for acc in members},
            "clusters":   clusters,
        }

    @staticmethod
    def _cluster_to_dict(cluster: ViralCluster) -> dict:
        """
        Serialize a ViralCluster, explicitly adding the computed 'size'
        property which is not a dataclass field and would otherwise be missed.
        """
        return {
            "cluster_id":        cluster.cluster_id,
            "species":           cluster.species,
            "representative_id": cluster.representative_id,
            "size":              cluster.size,
            "members":           [_to_serializable(m) for m in cluster.members],
        }

    @staticmethod
    def _build_pipeline_stats(
        all_seqs:   list,
        confirmed:  list,
        clusters:   list,
        cap3:       dict | None = None,
        blastn:     dict | None = None,
        nr_run:     bool = False,
        eve_report: EveReport | None = None,
    ) -> dict:
        """
        Aggregate counts from the full (pre-filter) sequence set so the HTML
        report can show meaningful pipeline-wide numbers rather than counts
        derived only from the exported subset.
        """
        # BLAST
        refseq_seqs   = sum(1 for s in all_seqs if s.blastx_hits)
        nr_seqs       = sum(1 for s in confirmed if s.blastx_nr_hits)
        blastn_seqs   = sum(1 for s in confirmed if s.blastn_hits)
        viral_seqs    = sum(1 for s in all_seqs if s.is_viral)

        # HMM — count domains across ORFs from the full set
        db_counts: dict[str, int] = {"RVDB": 0, "Vfam": 0, "EggNOG": 0, "Pfam": 0}
        total_orfs = 0
        for s in all_seqs:
            total_orfs += len(s.orfs)
            for orf in s.orfs:
                for dom in orf.domains:
                    if dom.database in db_counts:
                        db_counts[dom.database] += 1

        # LLM — only from confirmed (LLM runs on viral seqs)
        scored = [s for s in confirmed if s.llm_output]
        llm_scores = [
            s.llm_output.vq_score for s in scored
            if s.llm_output.classification not in LLM_ERROR_CLASSES
        ]

        # Heuristic — runs on every confirmed sequence
        heur = [s for s in confirmed if s.heuristic_output]
        heur_scores = [s.heuristic_output.vq_score for s in heur]

        _VIRAL_CLS = ("viral", "viral-known", "viral-unknown")
        stats: dict = {
            "blast": {
                "refseq_unique_seqs": refseq_seqs,
                "nr_unique_seqs":     nr_seqs,
                "blastn_unique_seqs": blastn_seqs,
                "total_confirmed":    len(confirmed),
                "total_input":        len(all_seqs),
                "total_viral_flagged": viral_seqs,
                "nr_run":             nr_run,
            },
            "hmm": {
                "rvdb_hits":   db_counts["RVDB"],
                "vfam_hits":   db_counts["Vfam"],
                "eggnog_hits": db_counts["EggNOG"],
                "pfam_hits":   db_counts["Pfam"],
                "total_orfs":  total_orfs,
            },
            "llm": {
                "present":     bool(scored),
                "model":       scored[0].llm_output.model if scored else None,
                "mode":        scored[0].llm_output.mode  if scored else None,
                "scored":      len(scored),
                "viral":       sum(1 for s in scored if s.llm_output.classification in _VIRAL_CLS),
                "non_viral":   sum(1 for s in scored if s.llm_output.classification == "non-viral"),
                "api_error":   sum(1 for s in scored if s.llm_output.classification == "api-error"),
                "parse_error": sum(1 for s in scored if s.llm_output.classification == "parse-error"),
                "avg_score":   round(sum(llm_scores) / len(llm_scores), 1) if llm_scores else None,
            },
            "heuristic": {
                "present":     bool(heur),
                "scored":      len(heur),
                "viral":       sum(1 for s in heur if s.heuristic_output.classification in _VIRAL_CLS),
                "non_viral":   sum(1 for s in heur if s.heuristic_output.classification == "non-viral"),
                "avg_score":   round(sum(heur_scores) / len(heur_scores), 1) if heur_scores else None,
                "novelty":     {t: sum(1 for s in heur if s.heuristic_output.novelty == t)
                                for t in NOVELTY_TIERS},
            },
            "clusters": len(clusters),
        }

        # CAP3 — only present when the optional --cap3 assembly step ran.
        if cap3:
            stats["cap3"] = cap3

        # BLASTn — only present when BLASTn ran. Distinguishes "no hits" from
        # "query failed": failed sequences carry an empty blastn_hits list too.
        if blastn:
            stats["blastn"] = blastn

        # EVE detection — only present when --host-genome was supplied.
        if eve_report is not None:
            stats["eve"] = {
                "run":           True,
                "host_genome":   eve_report.host_genome,
                "queried":       eve_report.queried,
                "eve":           eve_report.eve_count,
                "eve_partial":   eve_report.partial_count,
                "total_flagged": eve_report.eve_count + eve_report.partial_count,
                "total_hits":    eve_report.total_hits,
            }

        return stats

    @classmethod
    def _blastn_taxonomy_to_dict(cls, bt) -> dict:
        d = _to_serializable(bt)
        d["taxonomy"] = cls._taxonomy_to_dict(bt.taxonomy) if bt.taxonomy else None
        return d

    @staticmethod
    def _taxonomy_to_dict(tax: Taxonomy) -> dict:
        """
        Serialize Taxonomy, renaming the Python-safe 'class_' field to 'class'
        since JSON has no keyword restrictions.
        """
        d = _to_serializable(tax)
        d["class"] = d.pop("class_")
        return d
