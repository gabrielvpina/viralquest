"""
eves.py — Endogenous Viral Element (EVE) detection against a host genome.

Runs BLASTn of confirmed viral ``NucSequence`` objects against a user-supplied
host genome FASTA (``--host-genome``), identifies full (``EVE``) and partial
(``EVE-partial``) host-genome alignments, attaches an ``EveResult`` to every
matching ``NucSequence``, and returns a run-level ``EveReport``.

Works identically in both NR and non-NR pipeline modes (the caller passes the
confirmed viral sequences) and is also invoked by ``--reload --host-genome`` to
screen sequences from older ViralQuest JSON reports.
"""

from __future__ import annotations

import csv
import gzip
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from loguru import logger

from viralquest.biodata import (
    BlastnResult,
    BlastxResult,
    EveHit,
    EveReport,
    EveResult,
    HmmDomain,
    NOVELTY_TIERS,
    NucSequence,
    Orf,
)
from viralquest.setup_env import resolve_tool


# ===========================================================================
# CALIBRATION — EVE detection & flagging thresholds
# ===========================================================================

# BLASTn search parameters
EVE_EVALUE:          float = 1e-5
EVE_MAX_TARGET_SEQS: int   = 10
EVE_MAX_HITS_PER_SEQ: int  = 10

# Per-HSP hit filters (discard tiny / very weak random matches)
EVE_MIN_ALN_LEN:     int   = 50     # minimum alignment length (bp)
EVE_MIN_IDENTITY:    float = 70.0   # minimum nucleotide percent identity (%)
EVE_MIN_COVERAGE:    float = 10.0   # minimum single-HSP query coverage (%)

# Classification threshold: "EVE" (full / strong host integration) vs "EVE-partial"
EVE_FULL_COV:        float = 70.0   # best-HSP query coverage >= 70%
EVE_FULL_ID:         float = 80.0   # best-HSP identity >= 80%

# BLASTn tabular output format (column order is coupled to _parse_tsv)
_OUTFMT = (
    "6 qseqid sseqid stitle pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qlen slen qcovhsp sstrand"
)

_TSV_HEADERS = (
    "qseqid", "status", "sseqid", "stitle", "qlen", "slen",
    "pident", "aln_length", "mismatches", "gap_opens",
    "qstart", "qend", "sstart", "send", "strand",
    "qcovhsp", "evalue", "bit_score",
)


# ===========================================================================
# Classification helper
# ===========================================================================

def classify_eve(best_coverage: float, best_identity: float) -> str:
    """Return ``'EVE'`` for strong full-contig HSP alignments, else ``'EVE-partial'``."""
    if best_coverage >= EVE_FULL_COV and best_identity >= EVE_FULL_ID:
        return "EVE"
    return "EVE-partial"


# ===========================================================================
# EveDetector
# ===========================================================================

class EveDetector:
    """
    Screens confirmed viral ``NucSequence`` objects against a host genome FASTA
    using BLASTn and attaches an ``EveResult`` to every sequence with qualifying
    host alignments.
    """

    def __init__(
        self,
        host_genome:      str | Path,
        threads:          int   = 2,
        e_value:          float = EVE_EVALUE,
        min_aln_length:   int   = EVE_MIN_ALN_LEN,
        min_identity:     float = EVE_MIN_IDENTITY,
        min_coverage:     float = EVE_MIN_COVERAGE,
        max_target_seqs:  int   = EVE_MAX_TARGET_SEQS,
        max_hits_per_seq: int   = EVE_MAX_HITS_PER_SEQ,
        blastn_bin:       str   = "blastn",
        makeblastdb_bin:  str   = "makeblastdb",
        cleanup:          bool  = True,
    ):
        self.host_genome      = Path(host_genome)
        self.threads          = max(1, int(threads))
        self.e_value          = float(e_value)
        self.min_aln_length   = int(min_aln_length)
        self.min_identity     = float(min_identity)
        self.min_coverage     = float(min_coverage)
        self.max_target_seqs  = int(max_target_seqs)
        self.max_hits_per_seq = int(max_hits_per_seq)
        self.blastn_bin       = resolve_tool("blastn", blastn_bin if blastn_bin != "blastn" else None) or blastn_bin
        self.makeblastdb_bin  = resolve_tool("makeblastdb", makeblastdb_bin if makeblastdb_bin != "makeblastdb" else None) or makeblastdb_bin
        self.cleanup          = cleanup

    # ── public ────────────────────────────────────────────────────────────────

    def run(
        self,
        viral_seqs: list[NucSequence],
        outdir:     Path | None = None,
    ) -> EveReport:
        """
        Align *viral_seqs* against ``self.host_genome``, attach ``EveResult``
        objects in place, persist ``eve_blastn.tsv`` when *outdir* is given,
        and return an ``EveReport`` summary.
        """
        if not self.host_genome.exists():
            raise FileNotFoundError(f"Host genome FASTA not found: {self.host_genome}")

        # Reset any stale EVE annotations (e.g. when re-running via --reload).
        for seq in viral_seqs:
            seq.eve_result = None

        seqs = [s for s in viral_seqs if s.sequence]
        if not seqs:
            logger.warning("EVE detection: no viral sequences to screen — skipping.")
            return EveReport(
                host_genome=self.host_genome.name,
                queried=0,
                eve_count=0,
                partial_count=0,
                total_hits=0,
                host_contigs=[],
            )

        work_dir = Path(outdir) if outdir else Path(tempfile.mkdtemp(prefix="vq_eves_"))
        work_dir.mkdir(parents=True, exist_ok=True)
        own_temp = outdir is None

        query_fa  = work_dir / "eve_queries.fa"
        raw_tsv   = work_dir / "eve_raw.tsv"
        db_dir    = work_dir / "_host_db"

        logger.info(
            f"EVE detection: screening {len(seqs)} viral sequence(s) against "
            f"host genome '{self.host_genome.name}' (threads={self.threads})."
        )

        try:
            self._write_query_fasta(seqs, query_fa)
            raw_hits = self._run_blastn(query_fa, raw_tsv, db_dir)
        finally:
            if self.cleanup:
                query_fa.unlink(missing_ok=True)
                raw_tsv.unlink(missing_ok=True)
                if db_dir.exists():
                    shutil.rmtree(db_dir, ignore_errors=True)
                if own_temp and work_dir.exists():
                    shutil.rmtree(work_dir, ignore_errors=True)

        report = self._attach_and_summarize(raw_hits, seqs)

        if outdir is not None:
            self._write_tsv(seqs, work_dir / "eve_blastn.tsv")

        flagged = report.eve_count + report.partial_count
        if flagged:
            logger.warning(
                f"EVE detection: {flagged}/{len(seqs)} sequence(s) aligned to host genome "
                f"({report.eve_count} EVE, {report.partial_count} EVE-partial; "
                f"{report.total_hits} qualifying alignment(s))."
            )
        else:
            logger.success(
                f"EVE detection: 0/{len(seqs)} sequence(s) aligned to host genome."
            )

        return report

    # ── BLASTn execution ──────────────────────────────────────────────────────

    @staticmethod
    def _write_query_fasta(seqs: list[NucSequence], path: Path) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            for seq in seqs:
                fh.write(f">{seq.id}\n{seq.sequence}\n")

    @staticmethod
    def _has_existing_blastdb(path: Path) -> bool:
        """True if a pre-built BLAST nucleotide DB already exists with prefix *path*."""
        p = str(path)
        return any(
            Path(p + ext).exists()
            for ext in (".nin", ".ndb", ".nal", ".00.nin", ".00.ndb")
        )

    @staticmethod
    def _is_gzipped(path: Path) -> bool:
        if path.suffix.lower() == ".gz":
            return True
        try:
            with open(path, "rb") as fh:
                return fh.read(2) == b"\x1f\x8b"
        except OSError:
            return False

    def _build_host_db(self, db_dir: Path) -> Path:
        """Build a temporary nucleotide BLAST database from ``self.host_genome``."""
        db_dir.mkdir(parents=True, exist_ok=True)
        db_prefix = db_dir / "host_genome"
        cmd = [
            self.makeblastdb_bin,
            "-dbtype", "nucl",
            "-out",    str(db_prefix),
            "-title",  self.host_genome.name,
        ]
        if self._is_gzipped(self.host_genome):
            logger.debug(f"EVE makeblastdb (gzipped): {self.host_genome.name}")
            # Stream decompressed bytes into makeblastdb stdin (never pass GzipFile
            # directly as stdin=, because subprocess uses its raw compressed fileno).
            proc = subprocess.Popen(
                cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            )
            assert proc.stdin is not None
            try:
                with gzip.open(self.host_genome, "rb") as gz:
                    shutil.copyfileobj(gz, proc.stdin)
            except BrokenPipeError:
                pass
            finally:
                proc.stdin.close()
                proc.stdin = None
            _, raw_err = proc.communicate()
            stderr = raw_err.decode("utf-8", errors="replace").strip()
            rc = proc.returncode
        else:
            logger.debug(f"EVE makeblastdb: {self.host_genome.name}")
            proc = subprocess.run(cmd + ["-in", str(self.host_genome)], capture_output=True, text=True)
            stderr = proc.stderr.strip()
            rc = proc.returncode

        if rc != 0:
            raise RuntimeError(f"makeblastdb failed on '{self.host_genome}': {stderr}")
        return db_prefix

    def _run_blastn(self, query_fa: Path, out_tsv: Path, db_dir: Path) -> list[EveHit]:
        """Run BLASTn of *query_fa* against the host genome and parse hits."""
        if not shutil.which(self.blastn_bin) and not Path(self.blastn_bin).is_file():
            raise RuntimeError(
                f"blastn binary not found ({self.blastn_bin!r}). "
                "Install BLAST+ or run 'viralquest-setup'."
            )

        use_db = self._has_existing_blastdb(self.host_genome)
        has_mkdb = bool(shutil.which(self.makeblastdb_bin) or Path(self.makeblastdb_bin).is_file())

        cmd = [
            self.blastn_bin,
            "-task",    "blastn",
            "-query",   str(query_fa),
            "-out",     str(out_tsv),
            "-outfmt",  _OUTFMT,
            "-evalue",  str(self.e_value),
        ]

        if use_db:
            cmd += [
                "-db",              str(self.host_genome),
                "-num_threads",     str(self.threads),
                "-max_target_seqs", str(self.max_target_seqs),
            ]
        elif has_mkdb:
            db_prefix = self._build_host_db(db_dir)
            cmd += [
                "-db",              str(db_prefix),
                "-num_threads",     str(self.threads),
                "-max_target_seqs", str(self.max_target_seqs),
            ]
        else:
            if self._is_gzipped(self.host_genome):
                raise RuntimeError(
                    "makeblastdb is required to search a gzipped --host-genome FASTA."
                )
            logger.warning(
                "EVE detection: makeblastdb not found — falling back to single-threaded blastn -subject."
            )
            cmd += ["-subject", str(self.host_genome)]

        logger.debug(f"EVE blastn: {' '.join(cmd)}")
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"EVE blastn failed (exit {proc.returncode}): {proc.stderr.strip()}")

        return self.parse_tsv(out_tsv)

    # ── Parsing & attachment ──────────────────────────────────────────────────

    @classmethod
    def parse_tsv(cls, tsv_path: Path) -> list[EveHit]:
        """Parse BLASTn outfmt-6 output into ``EveHit`` objects."""
        hits: list[EveHit] = []
        if not tsv_path.exists() or tsv_path.stat().st_size == 0:
            return hits

        with open(tsv_path, newline="", encoding="utf-8") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                if len(row) < 15:
                    continue
                try:
                    qstart_raw, qend_raw = int(row[7]), int(row[8])
                    sstart_raw, send_raw = int(row[9]), int(row[10])
                    qlen = int(row[13])
                    slen = int(row[14])

                    # Normalise coordinates so start <= end; derive strand cleanly.
                    qstart, qend = (qstart_raw, qend_raw) if qstart_raw <= qend_raw else (qend_raw, qstart_raw)
                    sstart, send = (sstart_raw, send_raw) if sstart_raw <= send_raw else (send_raw, sstart_raw)

                    if len(row) > 16 and row[16].strip():
                        raw_strand = row[16].strip().lower()
                        strand = "-" if raw_strand in ("minus", "-") else "+"
                    else:
                        strand = "-" if sstart_raw > send_raw else "+"

                    # Compute exact HSP query coverage from coordinates (more precise than integer qcovhsp).
                    if qlen > 0:
                        qcovhsp = round(((qend - qstart + 1) / qlen) * 100.0, 2)
                    elif len(row) > 15:
                        qcovhsp = round(float(row[15]), 2)
                    else:
                        qcovhsp = 0.0

                    hits.append(EveHit(
                        qseqid     = row[0],
                        sseqid     = row[1],
                        stitle     = row[2] or row[1],
                        pident     = round(float(row[3]), 2),
                        aln_length = int(row[4]),
                        mismatches = int(row[5]),
                        gap_opens  = int(row[6]),
                        qstart     = qstart,
                        qend       = qend,
                        sstart     = sstart,
                        send       = send,
                        strand     = strand,
                        qlen       = qlen,
                        slen       = slen,
                        qcovhsp    = min(100.0, qcovhsp),
                        evalue     = float(row[11]),
                        bit_score  = round(float(row[12]), 2),
                    ))
                except (ValueError, IndexError) as exc:
                    logger.warning(f"Skipping malformed EVE BLASTn row: {exc}")
        return hits

    def _attach_and_summarize(
        self,
        raw_hits: list[EveHit],
        seqs:     list[NucSequence],
    ) -> EveReport:
        """Filter hits, attach ``EveResult`` to matching sequences, return ``EveReport``."""
        seq_map = {s.id: s for s in seqs}
        by_query: dict[str, list[EveHit]] = defaultdict(list)

        for hit in raw_hits:
            if hit.qseqid not in seq_map:
                continue
            if hit.evalue > self.e_value:
                continue
            if hit.aln_length < self.min_aln_length:
                continue
            if hit.pident < self.min_identity:
                continue
            if hit.qcovhsp < self.min_coverage:
                continue
            by_query[hit.qseqid].append(hit)

        eve_count = 0
        partial_count = 0
        total_hits = 0
        contig_meta: dict[str, dict] = {}

        for seq in seqs:
            hits = by_query.get(seq.id)
            if not hits:
                continue

            ranked = sorted(hits, key=lambda h: (h.bit_score, h.pident), reverse=True)
            kept   = ranked[:self.max_hits_per_seq]

            best     = kept[0]
            best_cov = round(min(100.0, float(best.qcovhsp)), 2)
            status   = classify_eve(best_cov, best.pident)
            seq.eve_result = EveResult(
                status         = status,
                best_coverage  = best_cov,
                best_identity  = best.pident,
                best_evalue    = best.evalue,
                best_bit_score = best.bit_score,
                host_contig    = best.sseqid,
                hits           = kept,
            )

            if status == "EVE":
                eve_count += 1
            else:
                partial_count += 1
            total_hits += len(kept)

            for h in kept:
                rec = contig_meta.setdefault(h.sseqid, {
                    "id":     h.sseqid,
                    "title":  h.stitle,
                    "length": h.slen,
                    "seqs":   set(),
                    "n_hits": 0,
                })
                rec["seqs"].add(seq.id)
                rec["n_hits"] += 1
                if h.slen > rec["length"]:
                    rec["length"] = h.slen

        host_contigs = [
            {
                "id":     r["id"],
                "title":  r["title"],
                "length": r["length"],
                "n_seqs": len(r["seqs"]),
                "n_hits": r["n_hits"],
            }
            for r in sorted(
                contig_meta.values(),
                key=lambda x: (-len(x["seqs"]), -x["n_hits"], x["id"]),
            )
        ]

        return EveReport(
            host_genome   = self.host_genome.name,
            queried       = len(seqs),
            eve_count     = eve_count,
            partial_count = partial_count,
            total_hits    = total_hits,
            host_contigs  = host_contigs,
        )

    @staticmethod
    def _write_tsv(seqs: list[NucSequence], out_path: Path) -> Path:
        with open(out_path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(_TSV_HEADERS)
            for seq in seqs:
                eve = seq.eve_result
                if not eve:
                    continue
                for h in eve.hits:
                    writer.writerow([
                        h.qseqid, eve.status, h.sseqid, h.stitle,
                        h.qlen, h.slen, h.pident, h.aln_length,
                        h.mismatches, h.gap_opens, h.qstart, h.qend,
                        h.sstart, h.send, h.strand, h.qcovhsp,
                        h.evalue, h.bit_score,
                    ])
        logger.info(f"EVE alignments table → {out_path}")
        return out_path


# ===========================================================================
# Reload helpers — reconstruct NucSequence objects from an existing JSON
# ===========================================================================

def _blastx_from_dict(d: dict) -> BlastxResult:
    sseq = d.get("subject_seq") or ""
    slen = int(d.get("subject_length") or 0)
    h = BlastxResult(
        query_id       = d.get("query_id", ""),
        subject_id     = d.get("subject_id", ""),
        subject_title  = d.get("subject_title", ""),
        pct_identity   = float(d.get("pct_identity") or 0.0),
        aln_length     = int(d.get("aln_length") or 0),
        mismatches     = int(d.get("mismatches") or 0),
        gap_opens      = int(d.get("gap_opens") or 0),
        query_start    = int(d.get("query_start") or 0),
        query_end      = int(d.get("query_end") or 0),
        subject_start  = int(d.get("subject_start") or 0),
        subject_end    = int(d.get("subject_end") or 0),
        e_value        = float(d.get("e_value") if d.get("e_value") is not None else 1.0),
        bit_score      = float(d.get("bit_score") or 0.0),
        subject_seq    = sseq,
        subject_length = slen or len(sseq),
    )
    h.query_coverage = float(d.get("query_coverage") or 0.0)
    if d.get("species"):
        h.species = d["species"]
    return h


def _eve_from_dict(d: dict | None) -> EveResult | None:
    if not isinstance(d, dict):
        return None
    raw_hits = d.get("hits") or []
    if not raw_hits:
        return None
    hits = [
        EveHit(
            qseqid     = h.get("qseqid", ""),
            sseqid     = h.get("sseqid", ""),
            stitle     = h.get("stitle", ""),
            qlen       = int(h.get("qlen") or 0),
            slen       = int(h.get("slen") or 0),
            pident     = float(h.get("pident") or 0.0),
            aln_length = int(h.get("aln_length") or 0),
            mismatches = int(h.get("mismatches") or 0),
            gap_opens  = int(h.get("gap_opens") or 0),
            qstart     = int(h.get("qstart") or 0),
            qend       = int(h.get("qend") or 0),
            sstart     = int(h.get("sstart") or 0),
            send       = int(h.get("send") or 0),
            strand     = h.get("strand") or "+",
            qcovhsp    = float(h.get("qcovhsp") or 0.0),
            evalue     = float(h.get("evalue") if h.get("evalue") is not None else 1.0),
            bit_score  = float(h.get("bit_score") or 0.0),
        )
        for h in raw_hits
    ]
    best_cov = d.get("best_coverage")
    if best_cov is None:
        best_cov = hits[0].qcovhsp if hits else float(d.get("merged_query_coverage") or 0.0)
    return EveResult(
        status         = d.get("status") or classify_eve(float(best_cov), float(d.get("best_identity") or 0.0)),
        best_coverage  = float(best_cov),
        best_identity  = float(d.get("best_identity") or (hits[0].pident if hits else 0.0)),
        best_evalue    = float(d.get("best_evalue") if d.get("best_evalue") is not None else (hits[0].evalue if hits else 1.0)),
        best_bit_score = float(d.get("best_bit_score") or (hits[0].bit_score if hits else 0.0)),
        host_contig    = d.get("host_contig") or (hits[0].sseqid if hits else ""),
        hits           = hits,
    )


def _blastn_from_dict(d: dict) -> BlastnResult:
    return BlastnResult(
        qseqid      = d.get("qseqid", ""),
        qlen        = int(d.get("qlen") or 0),
        slen        = int(d.get("slen") or 0),
        qcovhsp     = int(round(float(d.get("qcovhsp") or 0))),
        pident      = float(d.get("pident") or 0.0),
        evalue      = float(d.get("evalue") if d.get("evalue") is not None else 1.0),
        bit_score   = float(d.get("bit_score") or 0.0),
        stitle      = d.get("stitle", ""),
        accession   = d.get("accession"),
        query_start = d.get("query_start"),
        query_end   = d.get("query_end"),
    )


def _orf_from_dict(d: dict) -> Orf:
    orf = Orf(
        start_codon    = d.get("start_codon", ""),
        stop_codon     = d.get("stop_codon", ""),
        start_position = int(d.get("start_position") or 0),
        stop_position  = int(d.get("stop_position") or 0),
        strand         = d.get("strand", "+"),
        frame          = int(d.get("frame") or 1),
        length_aa      = int(d.get("length_aa") or 0),
        length_nt      = int(d.get("length_nt") or 0),
        bigger_than_50 = bool(d.get("bigger_than_50", False)),
        aa_sequence    = d.get("aa_sequence", ""),
        nuc_sequence   = d.get("nuc_sequence", ""),
        orf_type       = d.get("orf_type", ""),
        name           = d.get("name", ""),
    )
    for dom in d.get("domains") or []:
        orf.domains.append(HmmDomain(
            database    = dom.get("database", ""),
            target      = dom.get("target", ""),
            score       = float(dom.get("score") or 0.0),
            e_value     = float(dom.get("e_value") if dom.get("e_value") is not None else 1.0),
            start       = int(dom.get("start") or 0),
            stop        = int(dom.get("stop") or 0),
            length      = int(dom.get("length") or 0),
            description = dom.get("description", ""),
            type        = dom.get("type", ""),
            details     = dom.get("details", ""),
        ))
    raw_counts = d.get("raw_hmm_counts")
    if isinstance(raw_counts, dict) and raw_counts:
        orf.raw_hmm_counts = {str(k): int(v) for k, v in raw_counts.items()}
    elif orf.domains:
        counts: dict[str, int] = {}
        for dom in orf.domains:
            counts[dom.database] = counts.get(dom.database, 0) + 1
        orf.raw_hmm_counts = counts
    return orf


def reconstruct_sequences_from_report(report: dict) -> list[NucSequence]:
    """
    Reconstruct ``NucSequence`` objects from an exported ViralQuest JSON report
    so ``EveDetector`` and ``HeuristicScorer`` can run identically in ``--reload``
    mode on historical runs.
    """
    seqs: list[NucSequence] = []
    for sd in report.get("sequences") or []:
        seq = NucSequence(
            id          = sd.get("id", ""),
            sequence    = sd.get("sequence") or sd.get("sequence_nt") or "",
            sample_name = sd.get("sample_name") or "",
        )
        if not seq.length and sd.get("length"):
            seq.length = int(sd["length"])
        seq.is_viral = bool(sd.get("is_viral", True))
        seq.blastx_hits    = [_blastx_from_dict(h) for h in (sd.get("blastx_hits") or [])]
        seq.blastx_nr_hits = [_blastx_from_dict(h) for h in (sd.get("blastx_nr_hits") or [])]
        seq.blastn_hits    = [_blastn_from_dict(h) for h in (sd.get("blastn_hits") or [])]
        seq.orfs           = [_orf_from_dict(o) for o in (sd.get("orfs") or [])]
        seq.eve_result     = _eve_from_dict(sd.get("eve_result"))
        seqs.append(seq)
    return seqs


def apply_eve_to_report(
    report:      dict,
    host_genome: str | Path,
    outdir:      Path | None = None,
    threads:     int = 2,
    **detector_kwargs,
) -> EveReport:
    """
    Run EVE detection + heuristic re-scoring on an existing report dict
    (used by ``viralquest --reload --host-genome``). Mutates *report* in place
    and returns the resulting ``EveReport``.
    """
    from viralquest.exporter import _to_serializable
    from viralquest.score_heuristic import HeuristicScorer

    seqs = reconstruct_sequences_from_report(report)
    detector = EveDetector(host_genome=host_genome, threads=threads, **detector_kwargs)
    eve_report = detector.run(seqs, outdir=outdir)

    # Re-score so EVE penalties are reflected in heuristic_output.
    HeuristicScorer().score(seqs)

    seq_by_id = {s.id: s for s in seqs}
    for sd in report.get("sequences") or []:
        obj = seq_by_id.get(sd.get("id", ""))
        if obj is None:
            continue
        sd["eve_result"] = _to_serializable(obj.eve_result) if obj.eve_result else None
        sd["heuristic_output"] = (
            _to_serializable(obj.heuristic_output) if obj.heuristic_output else None
        )

    report["eve_report"] = _to_serializable(eve_report)

    ps = report.setdefault("pipeline_stats", {})
    ps["eve"] = {
        "run":           True,
        "host_genome":   eve_report.host_genome,
        "queried":       eve_report.queried,
        "eve":           eve_report.eve_count,
        "eve_partial":   eve_report.partial_count,
        "total_flagged": eve_report.eve_count + eve_report.partial_count,
        "total_hits":    eve_report.total_hits,
    }

    # Refresh pipeline_stats.heuristic to mirror the re-scored sequences.
    heur = [s for s in seqs if s.heuristic_output]
    heur_scores = [s.heuristic_output.vq_score for s in heur]
    ps["heuristic"] = {
        "present":   bool(heur),
        "scored":    len(heur),
        "viral":     sum(1 for s in heur if s.heuristic_output.classification in ("viral", "viral-known", "viral-unknown")),
        "non_viral": sum(1 for s in heur if s.heuristic_output.classification == "non-viral"),
        "avg_score": round(sum(heur_scores) / len(heur_scores), 1) if heur_scores else None,
        "novelty":   {t: sum(1 for s in heur if s.heuristic_output.novelty == t)
                      for t in NOVELTY_TIERS},
    }

    return eve_report
