"""Tests for Endogenous Viral Element (EVE) detection, scoring penalties, --reload, and reports."""

from __future__ import annotations

import gzip
import json
import random
import sqlite3
from pathlib import Path
from unittest.mock import patch

import pytest

from viralquest import cli
from viralquest.biodata import (
    BlastnResult,
    BlastxResult,
    EveHit,
    EveResult,
    HmmDomain,
    NucSequence,
    Orf,
)
from viralquest.eves import (
    EVE_FULL_COV,
    EVE_FULL_ID,
    EVE_MIN_COVERAGE,
    EveDetector,
    apply_eve_to_report,
    classify_eve,
    reconstruct_sequences_from_report,
)
from viralquest.exporter import ReportExporter, select_confirmed_sequences
from viralquest.html_report import _enrich_report, _render_template, write_report
from viralquest.report_builder import _render_template as render_multi_template
from viralquest.report_data import build_report_data
from viralquest.report_db import write_sqlite
from viralquest.report_loader import load_samples
from viralquest.score_ai import LlmMode, PromptBuilder
from viralquest.score_heuristic import (
    EVE_PENALTY_MILD,
    EVE_PENALTY_SEVERE,
    HeuristicScorer,
    _eve_penalty,
)

STUB_D3 = "/* d3-stub */"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _rand_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=length))


def _mutate(seq: str, frac: float, seed: int = 99) -> str:
    rng = random.Random(seed)
    bases = list(seq)
    n = int(len(bases) * frac)
    for idx in rng.sample(range(len(bases)), n):
        bases[idx] = rng.choice([b for b in "ACGT" if b != bases[idx]])
    return "".join(bases)


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _make_hit(
    qseqid: str = "v1",
    sseqid: str = "chr1",
    qstart: int = 1,
    qend: int = 800,
    sstart: int = 1000,
    send: int = 1799,
    qlen: int = 1000,
    slen: int = 50000,
    pident: float = 95.0,
    strand: str = "+",
    evalue: float = 1e-80,
    bit_score: float = 1200.0,
) -> EveHit:
    aln_len = qend - qstart + 1
    return EveHit(
        qseqid=qseqid, sseqid=sseqid, stitle=f"{sseqid} host scaffold",
        qlen=qlen, slen=slen, pident=pident, aln_length=aln_len,
        mismatches=int(aln_len * (100 - pident) / 100), gap_opens=0,
        qstart=qstart, qend=qend, sstart=sstart, send=send,
        strand=strand, qcovhsp=round(aln_len / qlen * 100, 2),
        evalue=evalue, bit_score=bit_score,
    )


def _viral_seq(
    seq_id: str,
    sequence: str,
    *,
    nr: bool = True,
    eve: EveResult | None = None,
) -> NucSequence:
    s = NucSequence(id=seq_id, sequence=sequence)
    s.is_viral = True
    bx = BlastxResult(
        query_id=seq_id, subject_id="YP_0001.1",
        subject_title="RNA-dependent RNA polymerase [Test virus]",
        pct_identity=92.0, aln_length=250, mismatches=10, gap_opens=0,
        query_start=1, query_end=750, subject_start=1, subject_end=250,
        e_value=1e-60, bit_score=380.0,
    )
    bx.query_coverage = 85.0
    s.blastx_hits.append(bx)
    if nr:
        s.blastx_nr_hits.append(bx)
    s.blastn_hits.append(BlastnResult(
        qseqid=seq_id, qlen=len(sequence), slen=len(sequence),
        qcovhsp=85, pident=94.0, evalue=1e-90, bit_score=500.0,
        stitle="Test virus isolate 1, complete genome",
    ))
    orf = Orf(
        start_codon="ATG", stop_codon="TAA", start_position=0, stop_position=min(len(sequence), 600),
        strand="+", frame=1, length_aa=200, length_nt=600, bigger_than_50=True,
        aa_sequence="M" * 200, nuc_sequence=sequence[:600], orf_type="complete",
        name=f"{seq_id}_ORF1",
    )
    orf.domains.append(HmmDomain(
        database="RVDB", target="FAM0001", score=140.0, e_value=1e-40,
        start=10, stop=190, length=180, description="Viral polymerase", type="", details="",
    ))
    orf.raw_hmm_counts = {"RVDB": 4}
    s.orfs.append(orf)
    s.eve_result = eve
    return s


# ---------------------------------------------------------------------------
# Unit tests: classification & per-HSP coverage filtering
# ---------------------------------------------------------------------------

class TestEveHelpers:
    def test_classify_eve_vs_partial(self):
        assert classify_eve(EVE_FULL_COV, EVE_FULL_ID) == "EVE"
        assert classify_eve(95.0, 99.0) == "EVE"
        assert classify_eve(69.9, 99.0) == "EVE-partial"
        assert classify_eve(95.0, 79.9) == "EVE-partial"
        assert classify_eve(25.0, 75.0) == "EVE-partial"

    def test_per_hsp_coverage_keeps_simple_best_hsp_without_merging(self, tmp_path):
        # Two disjoint 40% HSPs should NOT be merged to 80% — best HSP coverage stays 40% (EVE-partial).
        dna = _rand_dna(1000, seed=7)
        seq = _viral_seq("v_split", dna)
        hits = [
            _make_hit(qseqid="v_split", qstart=1,   qend=400, qlen=1000, pident=95.0, bit_score=600.0),
            _make_hit(qseqid="v_split", qstart=501, qend=900, qlen=1000, pident=94.0, bit_score=580.0),
            # Tiny 5% HSP below EVE_MIN_COVERAGE is dropped
            _make_hit(qseqid="v_split", qstart=920, qend=969, qlen=1000, pident=98.0, bit_score=90.0),
        ]
        det = EveDetector(host_genome=tmp_path / "host.fa", min_coverage=EVE_MIN_COVERAGE)
        rep = det._attach_and_summarize(hits, [seq])
        assert rep.eve_count == 0
        assert rep.partial_count == 1
        assert seq.eve_result is not None
        assert seq.eve_result.status == "EVE-partial"
        assert seq.eve_result.best_coverage == pytest.approx(40.0)
        assert len(seq.eve_result.hits) == 2


# ---------------------------------------------------------------------------
# Unit tests: HeuristicScorer EVE penalties
# ---------------------------------------------------------------------------

class TestEveScorePenalty:
    def test_no_eve_gives_penalty_1(self):
        assert _eve_penalty(None) == 1.0

    def test_strong_alignment_severe_penalty(self):
        eve = EveResult(
            status="EVE", best_coverage=95.0, best_identity=99.0,
            best_evalue=1e-120, best_bit_score=1500.0, host_contig="chr1",
            hits=[_make_hit(pident=99.0, qstart=1, qend=950)],
        )
        assert _eve_penalty(eve) == pytest.approx(EVE_PENALTY_SEVERE)

    def test_weak_alignment_still_penalised_but_milder(self):
        eve = EveResult(
            status="EVE-partial", best_coverage=10.0, best_identity=70.0,
            best_evalue=1e-6, best_bit_score=80.0, host_contig="chr1",
            hits=[_make_hit(pident=70.0, qstart=1, qend=100)],
        )
        pen = _eve_penalty(eve)
        assert pen == pytest.approx(EVE_PENALTY_MILD)
        assert pen < 1.0  # penalty never disappears

    def test_penalty_relaxes_monotonically_as_id_and_cov_decrease(self):
        tiers = [
            (98.0, 90.0),
            (90.0, 75.0),
            (85.0, 50.0),
            (78.0, 30.0),
            (72.0, 15.0),
        ]
        penalties = []
        for pid, cov in tiers:
            eve = EveResult(
                status=classify_eve(cov, pid), best_coverage=cov, best_identity=pid,
                best_evalue=1e-10, best_bit_score=200.0, host_contig="chr1",
                hits=[_make_hit(pident=pid, qstart=1, qend=int(cov * 10))],
            )
            penalties.append(_eve_penalty(eve))
        # Strictly increasing factor (= strictly lighter penalty) as alignment weakens
        assert penalties == sorted(penalties)
        assert len(set(penalties)) == len(penalties)
        assert all(EVE_PENALTY_SEVERE <= p <= EVE_PENALTY_MILD < 1.0 for p in penalties)

    def test_heuristic_scorer_applies_eve_penalty_and_records_analysis(self):
        dna = _rand_dna(1000, seed=1)
        clean = _viral_seq("clean", dna)
        strong_eve = _viral_seq("eve_full", dna, eve=EveResult(
            status="EVE", best_coverage=95.0, best_identity=98.5,
            best_evalue=1e-120, best_bit_score=1600.0, host_contig="chr2",
            hits=[_make_hit(qseqid="eve_full", sseqid="chr2", pident=98.5, qstart=1, qend=950)],
        ))
        partial_eve = _viral_seq("eve_part", dna, eve=EveResult(
            status="EVE-partial", best_coverage=25.0, best_identity=78.0,
            best_evalue=1e-12, best_bit_score=180.0, host_contig="chr2",
            hits=[_make_hit(qseqid="eve_part", sseqid="chr2", pident=78.0, qstart=1, qend=250)],
        ))

        scores = HeuristicScorer().score([clean, partial_eve, strong_eve])
        sc_clean, sc_part, sc_full = scores

        assert sc_clean.components.eve_penalty == 1.0
        assert sc_full.vq_score < sc_part.vq_score < sc_clean.vq_score
        assert sc_full.components.eve_penalty < sc_part.components.eve_penalty < 1.0
        assert "Host-genome EVE penalty" in sc_full.analysis
        assert "(EVE)" in sc_full.analysis
        assert "(EVE-partial)" in sc_part.analysis
        # Proposal B: full host-integrated EVE (>=90% id / >=80% cov) is classified
        # non-viral, while partial EVE with strong viral support remains viral.
        assert sc_full.classification == "non-viral"
        assert sc_part.classification == "viral"
        assert sc_clean.classification == "viral"

    def test_llm_prompt_includes_host_genome_eve_when_present(self):
        dna = _rand_dna(600, seed=2)
        seq = _viral_seq("v_eve", dna, eve=EveResult(
            status="EVE", best_coverage=90.0, best_identity=96.0,
            best_evalue=1e-90, best_bit_score=900.0, host_contig="chrX",
            hits=[_make_hit(qseqid="v_eve", sseqid="chrX", pident=96.0, qstart=1, qend=540, qlen=600)],
        ))
        payload = PromptBuilder.build_input(seq, LlmMode.LOW)
        assert payload["host_genome_eve"]["status"] == "EVE"
        assert payload["host_genome_eve"]["host_contig"] == "chrX"
        assert payload["host_genome_eve"]["best_coverage"] == 90.0


# ---------------------------------------------------------------------------
# Real BLASTn integration tests (using pixi's makeblastdb + blastn)
# ---------------------------------------------------------------------------

class TestEveDetectorRealBlastn:
    def _build_fixture(self, tmp_path: Path):
        # Construct a synthetic host genome with two scaffolds containing
        # one full viral insertion (on minus strand) and one partial insertion.
        v_full_seq    = _rand_dna(800, seed=10)
        v_partial_seq = _rand_dna(800, seed=20)
        v_clean_seq   = _rand_dna(800, seed=30)

        flank1 = _rand_dna(600, seed=101)
        flank2 = _rand_dna(600, seed=102)
        flank3 = _rand_dna(600, seed=103)

        # Full EVE inserted with ~3% divergence on the minus strand of chr1
        chr1_seq = flank1 + _revcomp(_mutate(v_full_seq, 0.03, seed=41)) + flank2
        # Partial EVE: 280 bp region (35% of viral contig) inserted into chr2
        chr2_seq = flank2 + _mutate(v_partial_seq[150:430], 0.04, seed=42) + flank3

        host_fa = tmp_path / "host_genome.fasta"
        host_fa.write_text(
            f">chr1 Host chromosome 1\n{chr1_seq}\n"
            f">chr2 Host chromosome 2\n{chr2_seq}\n",
            encoding="utf-8",
        )
        seqs = [
            _viral_seq("viral_full_eve", v_full_seq, nr=True),
            _viral_seq("viral_partial_eve", v_partial_seq, nr=False),  # non-NR mode test too
            _viral_seq("viral_clean", v_clean_seq, nr=True),
        ]
        return host_fa, seqs

    def test_detects_full_partial_and_clean_both_modes(self, tmp_path):
        host_fa, seqs = self._build_fixture(tmp_path)

        # Non-NR mode: all is_viral sequences are screened
        non_nr_confirmed = select_confirmed_sequences(seqs, force=False, nr_run=False)
        assert len(non_nr_confirmed) == 3

        eve_dir = tmp_path / "eves"
        report = EveDetector(host_genome=host_fa, threads=2).run(non_nr_confirmed, outdir=eve_dir)

        assert report.host_genome == "host_genome.fasta"
        assert report.queried == 3
        assert report.eve_count == 1
        assert report.partial_count == 1
        assert (eve_dir / "eve_blastn.tsv").is_file()

        by_id = {s.id: s for s in non_nr_confirmed}
        full_eve = by_id["viral_full_eve"].eve_result
        part_eve = by_id["viral_partial_eve"].eve_result
        clean    = by_id["viral_clean"].eve_result

        assert full_eve is not None and full_eve.status == "EVE"
        assert full_eve.host_contig == "chr1"
        assert full_eve.best_hit.strand == "-"
        assert full_eve.best_coverage >= 90.0
        assert full_eve.best_identity >= 90.0

        assert part_eve is not None and part_eve.status == "EVE-partial"
        assert part_eve.host_contig == "chr2"
        assert 25.0 <= part_eve.best_coverage <= 45.0

        assert clean is None

        # NR mode: only NR-confirmed sequences are screened
        nr_confirmed = select_confirmed_sequences(seqs, force=False, nr_run=True)
        assert [s.id for s in nr_confirmed] == ["viral_full_eve", "viral_clean"]
        nr_report = EveDetector(host_genome=host_fa, threads=2).run(nr_confirmed)
        assert nr_report.queried == 2
        assert nr_report.eve_count == 1 and nr_report.partial_count == 0

    def test_supports_gzipped_host_genome(self, tmp_path):
        host_fa, seqs = self._build_fixture(tmp_path)
        gz_path = tmp_path / "host_genome.fna.gz"
        with gzip.open(gz_path, "wb") as gz:
            gz.write(host_fa.read_bytes())

        report = EveDetector(host_genome=gz_path, threads=2).run(seqs)
        assert report.eve_count == 1
        assert report.partial_count == 1

    def test_reload_with_host_genome_updates_json_scores_and_html(self, tmp_path):
        host_fa, seqs = self._build_fixture(tmp_path)

        # Simulate an OLD run exported WITHOUT --host-genome
        HeuristicScorer().score(seqs)
        pre_full_score = seqs[0].heuristic_output.vq_score
        pre_part_score = seqs[1].heuristic_output.vq_score
        pre_clean_score = seqs[2].heuristic_output.vq_score

        json_path = tmp_path / "oldrun_viralquest.json"
        ReportExporter(force=False, nr_run=False).export(
            nuc_seqs=seqs, clusters=[], output_path=json_path, version="3.0.15",
        )

        # Now run --reload with --host-genome
        html_path = cli._reload_report(
            str(json_path), synteny=False, host_genome=str(host_fa), threads=2,
        )
        assert html_path.is_file()
        assert (tmp_path / "features" / "eves" / "eve_blastn.tsv").is_file()

        updated = json.loads(json_path.read_text(encoding="utf-8"))
        assert updated["eve_report"]["eve_count"] == 1
        assert updated["eve_report"]["partial_count"] == 1
        assert updated["pipeline_stats"]["eve"]["total_flagged"] == 2

        u_by_id = {s["id"]: s for s in updated["sequences"]}
        assert u_by_id["viral_full_eve"]["eve_result"]["status"] == "EVE"
        assert u_by_id["viral_partial_eve"]["eve_result"]["status"] == "EVE-partial"
        assert u_by_id["viral_clean"]["eve_result"] is None

        # Scores were re-computed with EVE penalties!
        assert u_by_id["viral_full_eve"]["heuristic_output"]["vq_score"] < pre_full_score
        assert u_by_id["viral_partial_eve"]["heuristic_output"]["vq_score"] < pre_part_score
        assert u_by_id["viral_clean"]["heuristic_output"]["vq_score"] == pre_clean_score
        assert (
            u_by_id["viral_full_eve"]["heuristic_output"]["vq_score"]
            < u_by_id["viral_partial_eve"]["heuristic_output"]["vq_score"]
        )

        html = html_path.read_text(encoding="utf-8")
        assert 'id="tab-eve"' in html
        assert "vqInitEve(VQ_REPORT);" in html
        assert "viral_full_eve" in html and "EVE-partial" in html


# ---------------------------------------------------------------------------
# CLI parsing & pipeline step ordering
# ---------------------------------------------------------------------------

class TestCliHostGenome:
    def test_host_genome_step_runs_before_heuristic_scoring(self):
        args = cli._build_parser().parse_args([
            "-in", "s.fasta", "-out", "out", "--host-genome", "/data/host.fa",
        ])
        steps = cli._build_steps(args)
        eve_idx  = next(i for i, s in enumerate(steps) if s.startswith("EVE detection"))
        heur_idx = next(i for i, s in enumerate(steps) if s.startswith("Heuristic scoring"))
        assert eve_idx == heur_idx - 1
        assert "host.fa" in steps[eve_idx]
        assert cli._workflow_options(args)["host_genome"] == "host.fa"

    def test_reload_accepts_host_genome(self):
        args = cli._build_parser().parse_args([
            "--reload", "run_dir", "--host-genome", "host.fa", "-cpu", "4",
        ])
        assert args.reload == "run_dir"
        assert args.host_genome == "host.fa"
        assert args.cpu == 4


# ---------------------------------------------------------------------------
# Single-sample & Multi-sample HTML + SQLite reports
# ---------------------------------------------------------------------------

class TestEveReports:
    def test_single_sample_and_multisample_share_single_eve_section_js(self):
        import viralquest.html_report as hr
        import viralquest.report_builder as rb
        assert (hr._COMPONENTS / "eve_section.js").is_file()
        assert not (rb._COMPONENTS / "eve_section.js").exists()

    def test_single_sample_html_inlines_eve_section_and_viewer_hooks(self, tmp_path):
        dna = _rand_dna(600, seed=55)
        seq = _viral_seq("v1", dna, eve=EveResult(
            status="EVE", best_coverage=88.0, best_identity=95.0,
            best_evalue=1e-70, best_bit_score=800.0, host_contig="chr1",
            hits=[_make_hit(qseqid="v1", sseqid="chr1", pident=95.0, qstart=1, qend=528, qlen=600)],
        ))
        HeuristicScorer().score([seq])
        report = ReportExporter(nr_run=True).export(nuc_seqs=[seq], clusters=[], version="3.0.15")
        out_html = tmp_path / "single.html"
        write_report(report, out_html, d3_js=STUB_D3)
        html = out_html.read_text(encoding="utf-8")

        assert "{{VQ_EVE}}" not in html
        assert 'id="tab-eve"' in html
        assert 'id="section-eve"' in html
        assert "window.vqInitEve = vqInitEve" in html
        assert "viewer-ms-eve" in html
        assert "vq-eve-track" in html
        assert "vq-badge--eve" in html
        assert "vq-badge--eve-partial" in html

    def test_multisample_report_and_sqlite_include_eve_data(self, tmp_path):
        dna = _rand_dna(600, seed=66)
        s1 = _viral_seq("contig_1", dna, eve=EveResult(
            status="EVE", best_coverage=92.0, best_identity=97.0,
            best_evalue=1e-90, best_bit_score=1000.0, host_contig="chr1",
            hits=[_make_hit(qseqid="contig_1", sseqid="chr1", pident=97.0, qstart=1, qend=552, qlen=600)],
        ))
        s2 = _viral_seq("contig_2", dna, eve=EveResult(
            status="EVE-partial", best_coverage=35.0, best_identity=82.0,
            best_evalue=1e-20, best_bit_score=260.0, host_contig="chr2",
            hits=[_make_hit(qseqid="contig_2", sseqid="chr2", pident=82.0, qstart=100, qend=310, qlen=600)],
        ))
        HeuristicScorer().score([s1, s2])

        exp = ReportExporter(nr_run=True)
        d1 = tmp_path / "sample1"
        d2 = tmp_path / "sample2"
        d1.mkdir()
        d2.mkdir()
        exp.export(nuc_seqs=[s1], clusters=[], output_path=d1 / "sample1_viralquest.json", version="3.0.15")
        exp.export(nuc_seqs=[s2], clusters=[], output_path=d2 / "sample2_viralquest.json", version="3.0.15")

        samples = load_samples(tmp_path)
        data = build_report_data(samples, input_root=str(tmp_path), version="3.0.15", dataset="EVE_STUDY")
        assert data["has_eve"] is True

        html = render_multi_template(data, d3_js=STUB_D3)
        assert "{{VQ_EVE}}" not in html
        assert 'id="tab-eve"' in html
        assert "window.vqInitEve = vqInitEve" in html
        assert "vqInitEve(VQ_REPORT);" in html
        assert "viewer-ms-eve" in html
        assert "vq-eve-track" in html

        db_path = tmp_path / "EVE_STUDY.viralquest.sqlite"
        write_sqlite(data, db_path)
        con = sqlite3.connect(db_path)
        rows = con.execute(
            "SELECT gid, status, host_contig, pct_identity FROM eve_hits ORDER BY gid"
        ).fetchall()
        con.close()
        assert rows == [
            ("sample1::contig_1", "EVE", "chr1", 97.0),
            ("sample2::contig_2", "EVE-partial", "chr2", 82.0),
        ]

    def test_virome_orthogonal_eve_axis_and_legacy_class_compat(self, tmp_path):
        from viralquest.html_report import _build_heuristic_stats, _build_llm_stats

        # Legacy viral_known + viral_unknown stats normalize cleanly to binary "viral"
        legacy_stats = {
            "heuristic": {
                "present": True, "scored": 5, "avg_score": 68.0,
                "viral_known": 2, "viral_unknown": 2, "non_viral": 1,
            },
            "llm": {
                "present": True, "model": "m", "mode": "low", "scored": 5, "avg_score": 70.0,
                "viral_known": 3, "viral_unknown": 1, "non_viral": 1,
            },
        }
        hs = _build_heuristic_stats([], legacy_stats)
        ls = _build_llm_stats([], legacy_stats)
        assert hs["viral"] == 4 and hs["non_viral"] == 1
        assert ls["viral"] == 4 and ls["non_viral"] == 1

        # Legacy per-sequence classifications also aggregate into binary "viral"
        legacy_seqs = [
            {"heuristic_output": {"vq_score": 85, "classification": "viral-known", "novelty": "known"}},
            {"heuristic_output": {"vq_score": 60, "classification": "viral-unknown", "novelty": "divergent"}},
            {"heuristic_output": {"vq_score": 15, "classification": "non-viral", "novelty": "non-viral"}},
        ]
        hs_from_seqs = _build_heuristic_stats(legacy_seqs, {})
        assert hs_from_seqs["viral"] == 2 and hs_from_seqs["non_viral"] == 1

        # Single-sample HTML contains the orthogonal EVE axis markers in Virome
        dna = _rand_dna(600, seed=77)
        s1 = _viral_seq("v_eve", dna, eve=EveResult(
            status="EVE", best_coverage=91.0, best_identity=96.0,
            best_evalue=1e-80, best_bit_score=900.0, host_contig="chr1",
            hits=[_make_hit(qseqid="v_eve", sseqid="chr1", pident=96.0, qstart=1, qend=546, qlen=600)],
        ))
        s2 = _viral_seq("v_exo", dna)
        HeuristicScorer().score([s1, s2])
        report = ReportExporter(nr_run=True).export(nuc_seqs=[s1, s2], clusters=[], version="3.0.15")
        # Full EVE (96% id / 91% cov) is classified non-viral (Proposal B), exogenous stays viral
        assert report["pipeline_stats"]["heuristic"]["viral"] == 1
        assert report["pipeline_stats"]["heuristic"]["non_viral"] == 1

        out_html = tmp_path / "virome_eve.html"
        write_report(report, out_html, d3_js=STUB_D3)
        html = out_html.read_text(encoding="utf-8")
        assert "virome-eve-bar" in html
        assert "stats-viruses-eve" in html
        assert "Origin / EVE" in html
        assert "EVEs Flagged" in html
        assert "eve_status" in html
        assert "isFullEve" in html
        # Confirm _eveObj reads real serialized eve_result (and broken identity legend is gone)
        assert "s?.eve_result" in html
        assert "vq-gradient-legend" not in html

    def test_multisample_workflow_reconciles_reloaded_samples(self, tmp_path):
        dna = _rand_dna(600, seed=88)
        s1 = _viral_seq("c1", dna, eve=EveResult(
            status="EVE", best_coverage=90.0, best_identity=96.0,
            best_evalue=1e-80, best_bit_score=900.0, host_contig="chr1",
            hits=[_make_hit(qseqid="c1", sseqid="chr1", pident=96.0, qstart=1, qend=540, qlen=600)],
        ))
        s2 = _viral_seq("c2", dna)
        HeuristicScorer().score([s1, s2])

        exp = ReportExporter(nr_run=True)
        # Sample 1: has a workflow record from an older run (without 'eves' step),
        # then reloaded with --host-genome (so eve_report exists).
        d1 = tmp_path / "reloaded_wf"
        d1.mkdir()
        rep1 = exp.export(nuc_seqs=[s1], clusters=[], version="3.0.11")
        rep1["eve_report"] = {
            "host_genome": "host.fa", "queried": 1, "eve_count": 1, "partial_count": 0, "total_hits": 1,
        }
        rep1["synteny"] = {"references": {"NC_001": {"title": "Ref"}}}
        rep1["pipeline_stats"]["workflow"] = {
            "started_at": "2026-10-01T00:00:00+00:00",
            "finished_at": "2026-10-01T00:05:00+00:00",
            "total_seconds": 300.0,
            "options": {"input": "a.fa", "threads": 4, "cap3": False, "nr_db": "nr", "blastn": None, "reads": [], "llm": None, "force": False},
            "steps": [
                {"key": "parse", "label": "Parse FASTA", "status": "done", "seconds": 1.0, "details": {}, "message": None},
                {"key": "pfam", "label": "Pfam", "status": "done", "seconds": 10.0, "details": {}, "message": None},
                {"key": "heuristic", "label": "Heuristic", "status": "done", "seconds": 2.0, "details": {}, "message": None},
                {"key": "export", "label": "Export", "status": "done", "seconds": 1.0, "details": {}, "message": None},
            ],
        }
        ReportExporter.write(rep1, d1 / "reloaded_wf_viralquest.json")

        # Sample 2: legacy run without workflow record, reloaded with --host-genome.
        d2 = tmp_path / "reloaded_legacy"
        d2.mkdir()
        rep2 = exp.export(nuc_seqs=[s1], clusters=[], version="3.0.1")
        rep2["eve_report"] = {
            "host_genome": "host.fa", "queried": 1, "eve_count": 1, "partial_count": 0, "total_hits": 1,
        }
        ReportExporter.write(rep2, d2 / "reloaded_legacy_viralquest.json")

        samples = load_samples(tmp_path)
        data = build_report_data(samples, input_root=str(tmp_path), version="3.0.15", dataset="RELOAD_WF")
        by = {s["sample"]: s for s in data["samples"]}

        wf1 = by["reloaded_wf"]["workflow"]
        keys1 = [st["key"] for st in wf1["steps"]]
        assert "synteny" in keys1
        assert "eves" in keys1
        assert keys1.index("eves") < keys1.index("heuristic")
        assert wf1["options"]["host_genome"] == "host.fa"
        assert wf1["options"]["synteny"] is True

        # Legacy reloaded sample exposes extra_steps for the overview fallback
        assert by["reloaded_legacy"]["workflow"] is None
        assert by["reloaded_legacy"]["extra_steps"]["eves"] is True
        assert by["reloaded_legacy"]["extra_steps"]["host_genome"] == "host.fa"
        assert by["reloaded_legacy"]["extra_steps"]["heuristic"] is True
        assert by["reloaded_legacy"]["extra_steps"]["reloaded"] is True
