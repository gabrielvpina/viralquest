"""Tests for score_heuristic: classification and novelty tiers."""
import pytest

from viralquest.biodata import (
    NOVELTY_FLAGS,
    NOVELTY_TIERS,
    BlastnResult,
    BlastxResult,
    NucSequence,
)
from viralquest.score_heuristic import HeuristicScorer, _novelty


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def bx(identity: float, coverage: float = 90.0, title: str = "polymerase [Some virus]") -> BlastxResult:
    h = BlastxResult(
        query_id="s1", subject_id="YP_000001.1", subject_title=title,
        pct_identity=identity, aln_length=300, mismatches=0, gap_opens=0,
        query_start=1, query_end=900, subject_start=1, subject_end=300,
        e_value=1e-50, bit_score=300.0,
    )
    h.query_coverage = coverage
    return h


def bn(identity: float, coverage: int = 90, title: str = "Some virus segment 1, complete") -> BlastnResult:
    return BlastnResult(
        qseqid="s1", qlen=1000, slen=1000, qcovhsp=coverage, pident=identity,
        evalue=1e-100, bit_score=500.0, stitle=title,
    )


def seq_with(blastx=None, blastn=None) -> NucSequence:
    s = NucSequence(id="s1", sequence="ATGC" * 300)
    s.is_viral = True
    if blastx is not None:
        s.blastx_nr_hits.append(blastx)
    if blastn is not None:
        s.blastn_hits.append(blastn)
    return s


# ---------------------------------------------------------------------------
# _novelty — tier boundaries
# ---------------------------------------------------------------------------

class TestNoveltyTiers:
    @pytest.mark.parametrize("nt, cov, tier", [
        (99.0, 90, "known"),
        (95.0, 70, "known"),          # both thresholds inclusive
        (94.9, 90, "variant"),        # just below species-level nt
        (85.0, 70, "variant"),
    ])
    def test_nucleotide_tiers(self, nt, cov, tier):
        assert _novelty("viral", bn(nt, cov), None)[0] == tier

    @pytest.mark.parametrize("aa, tier", [
        (99.0, "variant"),            # aa alone never reaches "known"
        (90.0, "variant"),
        (89.9, "novel-species"),
        (70.0, "novel-species"),
        (69.9, "divergent"),
        (40.0, "divergent"),
        (39.9, "highly-divergent"),
    ])
    def test_amino_acid_tiers(self, aa, tier):
        assert _novelty("viral", None, bx(aa))[0] == tier

    def test_known_needs_nucleotide_coverage(self):
        # 99% nt over 40% of the contig is not a species-level call.
        assert _novelty("viral", bn(99.0, 40), bx(50.0))[0] == "divergent"

    def test_high_aa_low_coverage_is_flagged_variant(self):
        # Long contigs of large DNA viruses: one protein covers little of the contig.
        assert _novelty("viral", None, bx(96.0, coverage=12.0)) == ("variant", ["low-coverage"])

    @pytest.mark.parametrize("aa, tier", [
        (95.0, "variant"),
        (80.0, "novel-species"),
        (55.0, "divergent"),
        (25.0, "highly-divergent"),
    ])
    def test_low_coverage_flag_applies_to_all_blastx_tiers(self, aa, tier):
        assert _novelty("viral", None, bx(aa, coverage=45.0)) == (tier, ["low-coverage"])
        assert _novelty("viral", None, bx(aa, coverage=70.0)) == (tier, [])

    def test_hmm_only(self):
        assert _novelty("viral", None, None) == ("highly-divergent", ["hmm-only"])

    def test_nucleotide_only(self):
        assert _novelty("viral", bn(78.0, 80), None) == ("novel-species", ["nt-only"])
        assert _novelty("viral", bn(65.0, 80), None) == ("divergent", ["nt-only"])
        assert _novelty("viral", bn(78.0, 50), None) == ("novel-species", ["nt-only", "low-coverage"])
        assert _novelty("viral", bn(65.0, 50), None) == ("divergent", ["nt-only", "low-coverage"])
        tier, flags = _novelty("viral", bn(97.0, 30), None)
        assert tier == "novel-species" and flags == ["nt-only", "low-coverage"]

    def test_non_viral_classification_wins(self):
        assert _novelty("non-viral", bn(99.0, 99), bx(99.0)) == ("non-viral", [])

    def test_tiers_and_flags_are_declared(self):
        cases = [("viral", None, bx(a)) for a in (95, 80, 50, 20)] + [("viral", None, None)]
        for args in cases:
            tier, flags = _novelty(*args)
            assert tier in NOVELTY_TIERS
            assert set(flags) <= set(NOVELTY_FLAGS)


# ---------------------------------------------------------------------------
# HeuristicScorer — novelty on the output
# ---------------------------------------------------------------------------

class TestScorerNovelty:
    def test_novelty_attached_to_output(self):
        out = HeuristicScorer().score([seq_with(blastx=bx(78.0))])[0]
        assert out.classification == "viral"
        assert out.novelty == "novel-species" and out.novelty_flags == []

    def test_viral_classification_with_variant_novelty(self):
        # >=90% aa without a close nucleotide hit is classified "viral" with "variant" novelty.
        out = HeuristicScorer().score([seq_with(blastx=bx(97.0))])[0]
        assert out.classification == "viral" and out.novelty == "variant"

    def test_blastn_known(self):
        out = HeuristicScorer().score([seq_with(blastx=bx(98.0), blastn=bn(99.0))])[0]
        assert out.classification == "viral" and out.novelty == "known"

    def test_non_viral_blastn_host_hit(self):
        host = bn(99.0, 95, title="Homo sapiens chromosome 3, complete sequence")
        out = HeuristicScorer().score([seq_with(blastx=bx(60.0), blastn=host)])[0]
        assert out.classification == "non-viral" and out.novelty == "non-viral"

    def test_analysis_mentions_novelty(self):
        out = HeuristicScorer().score([seq_with(blastx=bx(96.0, coverage=10.0))])[0]
        assert "Novelty: variant (low-coverage)." in out.analysis


# ---------------------------------------------------------------------------
# Proposal A — length penalty, completeness bonus, and --reload rescoring
# ---------------------------------------------------------------------------

class TestLengthPenaltyAndCompletenessBonus:
    def test_length_penalty_monotonic_and_plateau(self):
        from viralquest.score_heuristic import LEN_PENALTY_MIN, _length_penalty

        assert _length_penalty(0) == 1.0
        assert _length_penalty(100) == pytest.approx(LEN_PENALTY_MIN)
        assert _length_penalty(250) == pytest.approx(LEN_PENALTY_MIN)
        vals = [_length_penalty(L) for L in (250, 350, 500, 750, 1000)]
        assert vals == sorted(vals)
        assert len(set(vals)) == len(vals)
        assert _length_penalty(1000) == 1.0
        assert _length_penalty(9500) == 1.0

    def test_short_fragment_penalized_without_changing_class_or_novelty(self):
        short_s = NucSequence(id="short_366", sequence="A" * 366)
        short_s.is_viral = True
        short_s.blastx_nr_hits.append(bx(78.0, coverage=95.0))

        long_s = NucSequence(id="long_1500", sequence="A" * 1500)
        long_s.is_viral = True
        long_s.blastx_nr_hits.append(bx(78.0, coverage=95.0))

        sc_short, sc_long = HeuristicScorer().score([short_s, long_s])
        assert sc_short.classification == "viral"
        assert sc_short.novelty == sc_long.novelty == "novel-species"
        assert sc_short.components.length_penalty < 0.72
        assert sc_long.components.length_penalty == 1.0
        assert sc_short.components.completeness_bonus == 0.0
        assert sc_short.vq_score < sc_long.vq_score
        assert "Short-contig penalty" in sc_short.analysis

    def test_completeness_bonus_rewards_near_complete_nt_and_aa_hits(self):
        # Near-complete RNA genome (nt scov ~90%, aa scov ~91%)
        near_full = NucSequence(id="full_rna", sequence="A" * 9200)
        near_full.is_viral = True
        hit_x = BlastxResult(
            query_id="full_rna", subject_id="YP_1.1", subject_title="polyprotein [Test flavivirus]",
            pct_identity=82.0, aln_length=2900, mismatches=500, gap_opens=5,
            query_start=100, query_end=8800, subject_start=100, subject_end=3000,
            e_value=1e-200, bit_score=4000.0, subject_length=3200,
        )
        hit_x.query_coverage = 94.0
        near_full.blastx_nr_hits.append(hit_x)
        near_full.blastn_hits.append(BlastnResult(
            qseqid="full_rna", qlen=9200, slen=10000, qcovhsp=96, pident=86.0,
            evalue=1e-200, bit_score=5000.0, stitle="Test flavivirus, complete genome",
        ))

        # Short 1.1 kb fragment of the same 10 kb genome → no bonus
        frag = NucSequence(id="frag_1100", sequence="A" * 1100)
        frag.is_viral = True
        hit_xf = BlastxResult(
            query_id="frag_1100", subject_id="YP_1.1", subject_title="polyprotein [Test flavivirus]",
            pct_identity=82.0, aln_length=350, mismatches=60, gap_opens=1,
            query_start=1, query_end=1050, subject_start=100, subject_end=450,
            e_value=1e-80, bit_score=500.0, subject_length=3200,
        )
        hit_xf.query_coverage = 94.0
        frag.blastx_nr_hits.append(hit_xf)
        frag.blastn_hits.append(BlastnResult(
            qseqid="frag_1100", qlen=1100, slen=10000, qcovhsp=96, pident=86.0,
            evalue=1e-100, bit_score=800.0, stitle="Test flavivirus, complete genome",
        ))

        sc_full, sc_frag = HeuristicScorer().score([near_full, frag])
        assert sc_full.components.completeness_bonus == pytest.approx(12.0)
        assert sc_frag.components.completeness_bonus == 0.0
        assert sc_full.vq_score > sc_frag.vq_score
        assert "Completeness bonus" in sc_full.analysis

    def test_dsdna_large_genome_gets_aa_completeness_bonus_without_penalty(self):
        # 12 kb contig matching a 130 kb dsDNA genome (nt scov ~9%) but covering 92% of a 1000 aa protein
        s = NucSequence(id="dsdna_12k", sequence="A" * 12000)
        s.is_viral = True
        hit_x = BlastxResult(
            query_id="dsdna_12k", subject_id="YP_2.1", subject_title="major capsid protein [Giant baculovirus]",
            pct_identity=75.0, aln_length=920, mismatches=200, gap_opens=2,
            query_start=100, query_end=2860, subject_start=40, subject_end=960,
            e_value=1e-150, bit_score=1200.0, subject_length=1000,
        )
        hit_x.query_coverage = 85.0
        s.blastx_nr_hits.append(hit_x)
        s.blastn_hits.append(BlastnResult(
            qseqid="dsdna_12k", qlen=12000, slen=130000, qcovhsp=95, pident=80.0,
            evalue=1e-120, bit_score=2000.0, stitle="Giant baculovirus, complete genome",
        ))

        sc = HeuristicScorer().score([s])[0]
        assert sc.components.scov_nt < 0.15
        assert sc.components.scov_aa >= 0.90
        assert sc.components.completeness_bonus >= 8.0

    def test_partial_short_ref_and_eve_never_get_bonus(self):
        from viralquest.biodata import EveHit, EveResult

        # Short partial reference in GenBank (slen 600 nt, "partial") → ignored
        s_part = NucSequence(id="s_part", sequence="A" * 1500)
        s_part.is_viral = True
        s_part.blastn_hits.append(BlastnResult(
            qseqid="s_part", qlen=1500, slen=600, qcovhsp=40, pident=95.0,
            evalue=1e-80, bit_score=500.0, stitle="Some virus RdRp gene, partial cds",
        ))
        sc_p = HeuristicScorer().score([s_part])[0]
        assert sc_p.components.scov_nt is None
        assert sc_p.components.completeness_bonus == 0.0

        # EVE contig >= 1000 nt with 95% nt ref coverage → bonus blocked because eve_penalty < 1
        s_eve = NucSequence(id="s_eve", sequence="A" * 2000)
        s_eve.is_viral = True
        s_eve.blastn_hits.append(BlastnResult(
            qseqid="s_eve", qlen=2000, slen=2100, qcovhsp=95, pident=92.0,
            evalue=1e-150, bit_score=2000.0, stitle="Some virus, complete genome",
        ))
        s_eve.eve_result = EveResult(
            status="EVE", best_coverage=90.0, best_identity=95.0,
            best_evalue=1e-100, best_bit_score=1500.0, host_contig="chr1",
            hits=[EveHit(
                qseqid="s_eve", sseqid="chr1", stitle="chr1", qlen=2000, slen=50000,
                pident=95.0, aln_length=1800, mismatches=90, gap_opens=0,
                qstart=1, qend=1800, sstart=100, send=1899, strand="+",
                qcovhsp=90.0, evalue=1e-100, bit_score=1500.0,
            )],
        )
        sc_e = HeuristicScorer().score([s_eve])[0]
        assert sc_e.components.eve_penalty < 1.0
        assert sc_e.components.completeness_bonus == 0.0

    def test_reload_rescores_old_json_preserving_eve_and_applying_new_score(self, tmp_path):
        import json
        from unittest.mock import patch
        from viralquest import cli
        from viralquest.exporter import ReportExporter

        short_s = NucSequence(id="frag_350", sequence="ATGC" * 87 + "AT")  # 350 nt
        short_s.is_viral = True
        short_s.blastx_nr_hits.append(bx(85.0, coverage=95.0))
        long_s = NucSequence(id="full_2000", sequence="ATGC" * 500)        # 2000 nt
        long_s.is_viral = True
        long_s.blastx_nr_hits.append(bx(85.0, coverage=95.0))
        long_s.blastn_hits.append(BlastnResult(
            qseqid="full_2000", qlen=2000, slen=2100, qcovhsp=95, pident=90.0,
            evalue=1e-150, bit_score=2000.0, stitle="Test virus, complete genome",
        ))

        rep = ReportExporter(nr_run=True).export(nuc_seqs=[short_s, long_s], clusters=[], version="3.0.15")
        # Simulate stale pre-Proposal-A scores
        rep["sequences"][0]["heuristic_output"] = {"seq_id": "frag_350", "vq_score": 80, "classification": "viral"}
        rep["sequences"][1]["heuristic_output"] = {"seq_id": "full_2000", "vq_score": 80, "classification": "viral"}
        rep["synteny"] = {"references": {}, "clusters": []}

        src = tmp_path / "sample_viralquest.json"
        src.write_text(json.dumps(rep), encoding="utf-8")

        with patch("urllib.request.urlopen", side_effect=OSError("offline")):
            cli._reload_report(str(src), synteny=False)

        reloaded = json.loads(src.read_text(encoding="utf-8"))
        by = {s["id"]: s["heuristic_output"] for s in reloaded["sequences"]}
        assert by["frag_350"]["components"]["length_penalty"] < 0.70
        assert by["frag_350"]["vq_score"] < 60
        assert by["full_2000"]["components"]["completeness_bonus"] == pytest.approx(12.0)
        assert by["full_2000"]["vq_score"] > by["frag_350"]["vq_score"]


# ---------------------------------------------------------------------------
# Proposal B — refined non-viral classification & --reload rescoring
# ---------------------------------------------------------------------------

class TestProposalBNonViral:
    def test_broad_host_blastn_without_viral_blastn_is_non_viral(self):
        host = bn(76.0, 83, title="PREDICTED: Bactrocera dorsalis acyl-CoA synthetase")
        out = HeuristicScorer().score([seq_with(blastx=bx(72.0), blastn=host)])[0]
        assert out.classification == "non-viral"
        assert out.novelty == "non-viral"
        assert "broad non-viral host" in out.analysis

    def test_high_identity_partial_host_blastn_without_viral_blastn_is_non_viral(self):
        host = bn(92.0, 40, title="PREDICTED: Anastrepha obliqua uncharacterized LOC123")
        out = HeuristicScorer().score([seq_with(blastx=bx(55.0), blastn=host)])[0]
        assert out.classification == "non-viral"
        assert out.novelty == "non-viral"
        assert "high-identity non-viral host" in out.analysis

    def test_broad_host_blastn_does_not_override_when_viral_blastn_also_present(self):
        s = NucSequence(id="mixed_bn", sequence="A" * 1500)
        s.is_viral = True
        s.blastx_nr_hits.append(bx(72.0, coverage=90.0))
        s.blastn_hits.append(bn(75.0, 55, title="PREDICTED: Bactrocera dorsalis uncharacterized"))
        s.blastn_hits.append(bn(74.0, 80, title="Drosophila sigmavirus isolate 1"))
        out = HeuristicScorer().score([s])[0]
        assert out.classification == "viral"

    def test_synthetic_vector_contaminant_is_non_viral(self):
        vec = bn(98.2, 30, title="Vector pL0-ChnR-AI, complete sequence")
        out = HeuristicScorer().score([seq_with(blastx=bx(99.0, coverage=52.0), blastn=vec)])[0]
        assert out.classification == "non-viral"
        assert out.novelty == "non-viral"
        assert out.vq_score < 25
        assert "synthetic vector / plasmid" in out.analysis

    def test_full_eve_is_non_viral_while_partial_eve_with_strong_viral_support_stays_viral(self):
        from viralquest.biodata import EveHit, EveResult

        s_full = NucSequence(id="full_eve", sequence="A" * 1500)
        s_full.is_viral = True
        s_full.blastx_nr_hits.append(bx(85.0, coverage=95.0))
        s_full.eve_result = EveResult(
            status="EVE", best_coverage=92.0, best_identity=97.0,
            best_evalue=1e-120, best_bit_score=1800.0, host_contig="chr1",
            hits=[EveHit(
                qseqid="full_eve", sseqid="chr1", stitle="chr1", qlen=1500, slen=50000,
                pident=97.0, aln_length=1380, mismatches=40, gap_opens=0,
                qstart=1, qend=1380, sstart=100, send=1479, strand="+",
                qcovhsp=92.0, evalue=1e-120, bit_score=1800.0,
            )],
        )

        s_part = NucSequence(id="real_sigma", sequence="A" * 12000)
        s_part.is_viral = True
        s_part.blastx_nr_hits.append(bx(65.0, coverage=60.0))
        s_part.blastn_hits.append(bn(68.0, 40, title="Drosophila ananassae sigmavirus"))
        s_part.eve_result = EveResult(
            status="EVE-partial", best_coverage=11.0, best_identity=71.0,
            best_evalue=1e-12, best_bit_score=120.0, host_contig="chr1",
            hits=[EveHit(
                qseqid="real_sigma", sseqid="chr1", stitle="chr1", qlen=12000, slen=50000,
                pident=71.0, aln_length=1320, mismatches=300, gap_opens=5,
                qstart=1, qend=1320, sstart=100, send=1419, strand="+",
                qcovhsp=11.0, evalue=1e-12, bit_score=120.0,
            )],
        )

        sc_full, sc_part = HeuristicScorer().score([s_full, s_part])
        assert sc_full.classification == "non-viral"
        assert "full host-integrated EVE" in sc_full.analysis
        assert sc_part.classification == "viral"

    def test_low_score_below_floor_is_non_viral(self):
        # Very weak single-channel BLASTx with tiny coverage → score well below 15
        s = NucSequence(id="weak_frag", sequence="A" * 300)
        s.is_viral = True
        s.blastx_nr_hits.append(bx(28.0, coverage=12.0))
        out = HeuristicScorer().score([s])[0]
        assert out.vq_score < 15
        assert out.classification == "non-viral"
        assert "VQ-score" in out.analysis

    def test_reload_applies_proposal_b_non_viral_rules(self, tmp_path):
        import json
        from unittest.mock import patch
        from viralquest import cli
        from viralquest.exporter import ReportExporter

        vec_s = NucSequence(id="vec_1", sequence="ATGC" * 500)
        vec_s.is_viral = True
        vec_s.blastx_nr_hits.append(bx(98.0, coverage=60.0))
        vec_s.blastn_hits.append(bn(98.5, 35, title="Vector pL0-ChnR-AI, complete sequence"))

        real_s = NucSequence(id="real_1", sequence="ATGC" * 500)
        real_s.is_viral = True
        real_s.blastx_nr_hits.append(bx(70.0, coverage=95.0))
        real_s.blastn_hits.append(bn(75.0, 90, title="Bactrocera orthophasmavirus isolate 1"))

        rep = ReportExporter(nr_run=True).export(nuc_seqs=[vec_s, real_s], clusters=[], version="3.0.15")
        # Simulate pre-Proposal-B JSON where vec_1 was labeled viral with score 83
        rep["sequences"][0]["heuristic_output"] = {"seq_id": "vec_1", "vq_score": 83, "classification": "viral", "novelty": "variant"}
        rep["synteny"] = {"references": {}, "clusters": []}

        src = tmp_path / "reload_b_viralquest.json"
        src.write_text(json.dumps(rep), encoding="utf-8")

        with patch("urllib.request.urlopen", side_effect=OSError("offline")):
            cli._reload_report(str(src), synteny=False)

        reloaded = json.loads(src.read_text(encoding="utf-8"))
        by = {s["id"]: s["heuristic_output"] for s in reloaded["sequences"]}
        assert by["vec_1"]["classification"] == "non-viral"
        assert by["vec_1"]["novelty"] == "non-viral"
        assert by["real_1"]["classification"] == "viral"
        assert reloaded["pipeline_stats"]["heuristic"]["non_viral"] == 1
        assert reloaded["pipeline_stats"]["heuristic"]["viral"] == 1
