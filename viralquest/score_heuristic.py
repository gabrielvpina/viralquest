"""
score_heuristic.py — deterministic, rule-based viral sequence scoring (no LLM).

Produces the same metric as score_ai.SequenceScorer (a 0-100 ``vq_score`` plus a
classification) but computes it from explicit rules over the alignment / HMM
evidence already attached to each ``NucSequence``. It needs no API key, no NR
database, and runs instantly, so the pipeline scores every confirmed sequence
by default; the LLM scorer remains an optional layer on top.

Scoring model
-------------
Three components, each on a 0-100 scale, combined by a weighted average:

    blastn 30%   — best *viral* BLASTn hit (identity x coverage)
    blastx 30%   — best BLASTx hit          (identity x coverage)
    hmm    40%   — FILTER-database HMM evidence (best bit score + hit multiplicity)

Several rules shape the raw average, and they are kept deliberately separate:

  * Renormalisation — a component that is *absent* (e.g. BLASTn was never run)
    is dropped and its weight redistributed over the present components, so the
    score is never artificially capped. Absent is not the same as zero.

  * Low-coverage penalty — applied *inside* each BLAST component. A hit covering
    only a tiny fraction of the query is damped, so high identity over a short
    footprint can no longer carry the component.

  * Single-evidence penalty — applied *after* the weighted sum. A score that
    rests on a single component (e.g. HMM only) is damped, because the other two
    evidence channels are missing.

  * False-positive penalty — applied *after* the weighted sum. If the dominant
    BLASTn hit is to a clearly NON-viral subject at high identity and coverage,
    the whole score is damped multiplicatively. This can override otherwise
    strong BLASTx / HMM signal, flagging a likely host / contaminant contig.

Only the false-positive penalty affects the *classification*; the low-coverage
and single-evidence penalties lower the numeric score alone.

Because RefSeq BLASTx hits are viral by construction and NR BLASTx hits are
pre-filtered to viral subjects upstream (diamond.py), the viral-subject check
and the penalty effectively act on BLASTn — which is exactly where a
non-standard or general user database can introduce false positives.

All thresholds, weights, and the penalty magnitude are module-level constants
grouped under "CALIBRATION" below, so they can be tuned against reference data.
"""

import math
import re

from loguru import logger

from viralquest.biodata import (
    BlastnResult,
    BlastxResult,
    EveResult,
    HeuristicScore,
    NOVELTY_TIERS,
    NucSequence,
    ScoreComponents,
)

# ===========================================================================
# CALIBRATION — all tunable parameters live here
# ===========================================================================

# Base component weights (rubric: blastn 30 / blastx 30 / hmm 40). Renormalised
# over whichever components are present for a given sequence.
WEIGHTS: dict[str, float] = {"blastn": 0.30, "blastx": 0.30, "hmm": 0.40}

# Within an alignment component, how identity and coverage are mixed.
ID_FRAC:  float = 0.6
COV_FRAC: float = 0.4

# Low-coverage penalty (BLASTx and BLASTn). A hit covering less than
# LOWCOV_COV_MIN of the query is weak evidence no matter how high its identity
# is — high identity over a tiny footprint says little about the whole contig.
# When coverage is below the threshold the alignment component is multiplied by
# LOWCOV_PENALTY. This is baked straight into the component value (so it shows up
# in components.blastn / components.blastx), NOT in components.penalty.
LOWCOV_COV_MIN: float = 30.0
LOWCOV_PENALTY: float = 0.5

# Single-evidence penalty. A score resting on a single present component (e.g.
# HMM only, with no BLASTn/BLASTx corroboration) is damped by
# SINGLE_EVIDENCE_PENALTY because the other two evidence channels are missing.
# Unlike the false-positive penalty this only lowers the score — it does NOT
# change the classification.
SINGLE_EVIDENCE_PENALTY: float = 0.7

# Identity ramps (value <= lo scores 0, >= hi scores 100, linear between).
# BLASTx is protein-level so meaningful identity is lower than for nucleotide.
BX_ID_LO, BX_ID_HI = 20.0, 90.0     # BLASTx percent identity
BN_ID_LO, BN_ID_HI = 70.0, 98.0     # BLASTn percent identity
# Shared query-coverage ramp for both BLAST components.
COV_LO,   COV_HI   = 10.0, 80.0

# HMM component.
FILTER_DBS = {"RVDB", "Vfam", "EggNOG"}     # viral-confirmation databases
HMM_SCORE_LO, HMM_SCORE_HI = 50.0, 150.0    # best FILTER-domain bit score ramp
HMM_COUNT_LO, HMM_COUNT_HI = 1.0,  6.0      # FILTER-hit multiplicity ramp
HMM_QUAL_W,   HMM_QUANT_W  = 0.7,  0.3      # qualitative vs quantitative mix

# Classification: "viral-known" demands near-species-level evidence.
KNOWN_ID, KNOWN_COV = 90.0, 70.0

# Novelty tier — how far a viral contig sits from known viruses. Finer than the
# classification; evaluated top-down, the first tier whose criterion is met wins.
#   known            >= NOVELTY_KNOWN_NT nt  (and >= NOVELTY_COV coverage)
#                    95% ANI = species-level vOTU for virus genomes (MIUViG,
#                    Roux et al. 2019).
#   variant          >= NOVELTY_VARIANT_NT nt (>= NOVELTY_COV cov), or
#                    >= NOVELTY_SPECIES_AA aa: same species, divergent variant.
#                    <90% RdRp aa identity separates species (Babaian & Edgar
#                    2022); species split into several vOTUs above ~82.5% ANI
#                    (Virus Evolution 2024, doi:10.1093/ve/veae059).
#   novel-species    NOVELTY_GENUS_AA – NOVELTY_SPECIES_AA aa: 70–90% is the
#                    genus-rank range for RdRp (Babaian & Edgar 2022).
#   divergent        NOVELTY_DIVERGENT_AA – NOVELTY_GENUS_AA aa: new genus or above.
#   highly-divergent < NOVELTY_DIVERGENT_AA aa, or HMM evidence only (no BLAST):
#                    remote homology (Shi et al. 2016 describe <40% aa as highly
#                    divergent; a descriptive, not a formal, cut-off).
# The aa thresholds come from RdRp studies but are applied to the best BLASTx hit
# of any protein — an approximation worth stating when reporting.
NOVELTY_KNOWN_NT     = 95.0
NOVELTY_VARIANT_NT   = 85.0
NOVELTY_SPECIES_AA   = 90.0
NOVELTY_GENUS_AA     = 70.0
NOVELTY_DIVERGENT_AA = 40.0
# Coverage behind a species-level (known / variant) call. A >=90% aa hit below
# it stays "variant" but is flagged "low-coverage": on long contigs of large DNA
# viruses one protein hit covers a small fraction of the contig by nature.
NOVELTY_COV          = 70.0

# False-positive / non-viral BLASTn rules (Proposal B):
#   1. Strong non-viral hit (overrides even secondary viral BLASTn hits).
#   2. Broad host hit with no competing viral BLASTn hit (related host species).
#   3. High-identity partial host hit with no competing viral BLASTn hit.
#   4. Synthetic cloning vector / plasmid contaminant (e.g. MLV RT vector).
# Any triggered rule damps the score by NON_VIRAL_PENALTY and forces "non-viral".
FP_ID, FP_COV       = 90.0, 80.0
FP_HOST_BROAD_ID    = 70.0
FP_HOST_BROAD_COV   = 50.0
FP_HOST_HIGH_ID     = 85.0
FP_HOST_HIGH_COV    = 25.0
FP_VECTOR_ID        = 90.0
FP_VECTOR_COV       = 25.0
NON_VIRAL_PENALTY   = 0.2

# Non-viral classification floors (Proposal B):
#   - Contigs scoring below VIRAL_SCORE_FLOOR are classified "non-viral".
#   - Full host-integrated EVEs (status == "EVE" at >=90% id and >=80% cov)
#     are classified "non-viral" (endogenous host sequence, not exogenous virus).
VIRAL_SCORE_FLOOR:  int   = 15
EVE_NON_VIRAL_ID:   float = 90.0
EVE_NON_VIRAL_COV:  float = 80.0

# Host-genome EVE penalty (--host-genome). Continuous multiplicative damping
# applied whenever a sequence aligns to the host genome:
#   - Strong alignments (high identity and high HSP coverage) receive a
#     severe penalty (EVE_PENALTY_SEVERE = 0.15, an 85% score reduction).
#   - Weaker alignments (lower identity / coverage) relax smoothly toward
#     EVE_PENALTY_MILD = 0.70 (still a 30% penalty — the penalty never
#     vanishes while a qualifying host alignment is present).
EVE_ID_LO,  EVE_ID_HI  = 70.0, 98.0
EVE_COV_LO, EVE_COV_HI = 10.0, 85.0
EVE_ID_FRAC:        float = 0.5
EVE_COV_FRAC:       float = 0.5
EVE_PENALTY_SEVERE: float = 0.15
EVE_PENALTY_MILD:   float = 0.70

# Short-contig length penalty (Proposal A — new-score.md).
# Smooth logarithmic damping below LEN_PENALTY_HI_NT (1000 nt) down to floor
# LEN_PENALTY_MIN (0.55) at/below LEN_PENALTY_LO_NT (250 nt). Small complete
# viral genomes / segments >= 1000 nt receive no penalty (1.0). Never alters
# classification or novelty.
LEN_PENALTY_LO_NT:  int   = 250
LEN_PENALTY_HI_NT:  int   = 1000
LEN_PENALTY_MIN:    float = 0.55

# Reference completeness bonus (Proposal A — new-score.md).
# Strictly non-negative (+0 .. COMP_MAX_BONUS, final score capped at 100),
# rewarding exogenous viral contigs >= COMP_MIN_SEQ_LEN that recover a large
# fraction of their viral BLASTn nucleotide reference (scov_nt) and/or BLASTx
# protein reference (scov_aa). Never rewards EVEs or non-viral FPs.
COMP_MIN_SEQ_LEN:         int   = 1000
COMP_MIN_SLEN_NT:         int   = 800
COMP_MIN_SLEN_AA:         int   = 200
COMP_PARTIAL_MIN_SLEN_NT: int   = 2000
COMP_PARTIAL_MIN_SLEN_AA: int   = 500
COMP_SCOV_LO:             float = 0.30
COMP_SCOV_HI:             float = 0.85
COMP_MAX_BONUS:           float = 12.0
COMP_NT_WEIGHT:           float = 0.60
COMP_AA_WEIGHT:           float = 0.40

_PARTIAL_TITLE_RE = re.compile(r"\bpartial\b", re.IGNORECASE)

# Subject-title viral-term matcher. Searches anywhere in the title (not only
# inside NCBI brackets) so non-standard BLASTn databases are still classified.
_VIRAL_RE = re.compile(
    r"vir(?:us|al|idae|ales|inae|oid|ion|aceae)|phage|bacteriophage",
    re.IGNORECASE,
)

# Synthetic vector / plasmid contaminant matcher (reagent/cloning vectors).
_VECTOR_RE = re.compile(
    r"\b(?:vector|plasmid|cloning|synthetic construct|expression cassette)\b",
    re.IGNORECASE,
)

# Tokens that mark the end of a species name in a BLASTn subject title.
_SPECIES_CUT_RE = re.compile(
    r"\b(?:segment|isolate|strain|gene|genes|complete|partial|polyprotein|"
    r"chromosome|clone|mrna|cds|protein|nonstructural|structural|rna|dna|"
    r"genome|sequence|assembly|scaffold|contig)\b",
    re.IGNORECASE,
)

_VALID_CLASSIFICATIONS = {"viral", "non-viral"}


# ===========================================================================
# Small numeric / text helpers
# ===========================================================================

def _ramp(x: float, lo: float, hi: float) -> float:
    """Linear ramp: 0 at/below lo, 100 at/above hi, interpolated between."""
    if hi <= lo:
        return 100.0 if x >= hi else 0.0
    if x <= lo:
        return 0.0
    if x >= hi:
        return 100.0
    return (x - lo) / (hi - lo) * 100.0


def _alignment_component(
    pident: float, qcov: float,
    id_lo: float, id_hi: float, cov_lo: float, cov_hi: float,
) -> float:
    """
    0-100 from a single alignment's percent identity and query coverage.

    A hit whose query coverage is below LOWCOV_COV_MIN is damped by
    LOWCOV_PENALTY: high identity over a tiny footprint is weak evidence about
    the whole contig, so identity alone must not carry the component.
    """
    comp = ID_FRAC * _ramp(pident, id_lo, id_hi) + COV_FRAC * _ramp(qcov, cov_lo, cov_hi)
    if qcov < LOWCOV_COV_MIN:
        comp *= LOWCOV_PENALTY
    return comp


def _looks_viral(title: str) -> bool:
    """True if the subject title contains a viral / phage term anywhere."""
    return bool(title) and bool(_VIRAL_RE.search(title))


def _extract_species(title: str) -> str:
    """
    Light, deterministic species-name extraction from a BLASTn subject title.
    Drops a leading accession token, cuts at the first descriptor keyword and at
    the first comma / parenthesis. Best-effort only — kept minimal on purpose.
    """
    if not title:
        return ""
    t = title.strip()
    # strip a leading "ACCESSION " token (e.g. "NC_001498.1 Measles virus ...")
    parts = t.split(None, 1)
    if len(parts) == 2 and re.fullmatch(r"[A-Za-z]{1,4}_?\d+(?:\.\d+)?", parts[0]):
        t = parts[1]
    t = re.split(r"[(,]", t, maxsplit=1)[0]
    m = _SPECIES_CUT_RE.search(t)
    if m:
        t = t[: m.start()]
    return t.strip()


# ===========================================================================
# Per-sequence evidence selection
# ===========================================================================

def _best_blastn_overall(seq: NucSequence) -> BlastnResult | None:
    """Strongest BLASTn hit by bit score, viral or not — used for FP detection."""
    return max(seq.blastn_hits, key=lambda h: h.bit_score, default=None)


def _best_viral_blastn(seq: NucSequence) -> BlastnResult | None:
    """Strongest BLASTn hit whose subject looks viral — used for positive signal."""
    viral = [h for h in seq.blastn_hits if _looks_viral(h.stitle)]
    return max(viral, key=lambda h: h.bit_score, default=None)


def _hmm_component(seq: NucSequence) -> float | None:
    """
    FILTER-database HMM evidence as 0-100, or None if no FILTER domain is present.
    Combines the best domain bit score (qualitative) with the raw hit
    multiplicity across FILTER databases (quantitative).
    """
    filter_domains = [d for d in seq.hmm_domains if d.database in FILTER_DBS]
    raw            = seq.hmm_raw_counts
    filter_count   = sum(raw.get(db, 0) for db in FILTER_DBS)
    if not filter_domains and filter_count == 0:
        return None
    best_score = max((d.score for d in filter_domains), default=0.0)
    qual = _ramp(best_score, HMM_SCORE_LO, HMM_SCORE_HI)
    quant = _ramp(filter_count, HMM_COUNT_LO, HMM_COUNT_HI)
    return HMM_QUAL_W * qual + HMM_QUANT_W * quant


def _eve_penalty(eve: EveResult | None) -> float:
    """
    Multiplicative score penalty for a host-genome EVE alignment.

    Returns 1.0 when no host alignment is present. Otherwise computes a
    continuous damping factor in [EVE_PENALTY_SEVERE, EVE_PENALTY_MILD]:
      * strong host alignments (high identity & high HSP query coverage)
        get a severe penalty (down to EVE_PENALTY_SEVERE = 0.15);
      * weaker alignments relax monotonically toward EVE_PENALTY_MILD = 0.70,
        so a penalty always remains in place.
    """
    if eve is None or not eve.hits:
        return 1.0
    id_s  = _ramp(eve.best_identity, EVE_ID_LO, EVE_ID_HI) / 100.0
    cov_s = _ramp(eve.best_coverage, EVE_COV_LO, EVE_COV_HI) / 100.0
    strength = EVE_ID_FRAC * id_s + EVE_COV_FRAC * cov_s
    factor = EVE_PENALTY_MILD - strength * (EVE_PENALTY_MILD - EVE_PENALTY_SEVERE)
    return round(max(EVE_PENALTY_SEVERE, min(EVE_PENALTY_MILD, factor)), 4)


def _length_penalty(length_nt: int) -> float:
    """
    Continuous log-length penalty for short contigs (< LEN_PENALTY_HI_NT).

    Contigs >= 1000 nt (or stubs with unknown length <= 0) receive 1.0.
    Contigs <= 250 nt hit the floor LEN_PENALTY_MIN (0.55).
    """
    if length_nt <= 0 or length_nt >= LEN_PENALTY_HI_NT:
        return 1.0
    if length_nt <= LEN_PENALTY_LO_NT:
        return LEN_PENALTY_MIN
    t = (math.log(length_nt) - math.log(LEN_PENALTY_LO_NT)) / (
        math.log(LEN_PENALTY_HI_NT) - math.log(LEN_PENALTY_LO_NT)
    )
    return round(LEN_PENALTY_MIN + t * (1.0 - LEN_PENALTY_MIN), 4)


def _blastn_scov(viral_bn: BlastnResult | None) -> float | None:
    """Aligned fraction of the viral BLASTn nucleotide subject (0..1), or None if unusable."""
    if viral_bn is None or viral_bn.slen < COMP_MIN_SLEN_NT or viral_bn.qlen <= 0:
        return None
    if _PARTIAL_TITLE_RE.search(viral_bn.stitle or "") and viral_bn.slen < COMP_PARTIAL_MIN_SLEN_NT:
        return None
    aligned_nt = viral_bn.qlen * (max(0.0, min(100.0, float(viral_bn.qcovhsp))) / 100.0)
    return round(min(1.0, aligned_nt / viral_bn.slen), 4)


def _blastx_scov(bx: BlastxResult | None) -> float | None:
    """Aligned fraction of the viral BLASTx protein subject (0..1), or None if unusable."""
    if bx is None:
        return None
    slen_aa = bx.effective_subject_length
    if slen_aa < COMP_MIN_SLEN_AA:
        return None
    if _PARTIAL_TITLE_RE.search(bx.subject_title or "") and slen_aa < COMP_PARTIAL_MIN_SLEN_AA:
        return None
    aligned_aa = abs(bx.subject_end - bx.subject_start) + 1
    if aligned_aa <= 1 and bx.aln_length > 0:
        aligned_aa = bx.aln_length
    return round(min(1.0, aligned_aa / slen_aa), 4)


def _completeness_bonus(
    seq: NucSequence,
    viral_bn: BlastnResult | None,
    bx: BlastxResult | None,
    fp_penalty: float,
    eve_penalty: float,
) -> tuple[float, float | None, float | None]:
    """
    Additive completeness bonus (+0..COMP_MAX_BONUS) based on subject coverage
    against viral BLASTn (nt) and BLASTx (aa) hits.

    Returns ``(bonus, scov_nt, scov_aa)``. Disabled for short contigs
    (< COMP_MIN_SEQ_LEN), non-viral false positives, and host-integrated EVEs.
    """
    scov_nt = _blastn_scov(viral_bn)
    scov_aa = _blastx_scov(bx)

    if seq.length < COMP_MIN_SEQ_LEN or fp_penalty < 1.0 or eve_penalty < 1.0:
        return 0.0, scov_nt, scov_aa

    if scov_nt is not None and scov_aa is not None:
        scov = max(
            COMP_NT_WEIGHT * scov_nt + COMP_AA_WEIGHT * scov_aa,
            scov_nt,
            0.8 * scov_aa,
        )
    elif scov_nt is not None:
        scov = scov_nt
    elif scov_aa is not None:
        scov = scov_aa
    else:
        return 0.0, None, None

    bonus = round(COMP_MAX_BONUS * (_ramp(scov, COMP_SCOV_LO, COMP_SCOV_HI) / 100.0), 2)
    return bonus, scov_nt, scov_aa


# ===========================================================================
# Analysis text
# ===========================================================================

def _build_analysis(
    seq: NucSequence,
    components: dict[str, float],
    applied: dict[str, float],
    fp_penalty: float,
    single_penalty: float,
    fp_hit: BlastnResult | None,
    viral_bn: BlastnResult | None,
    bx: BlastxResult | None,
    eve_penalty: float = 1.0,
    length_penalty: float = 1.0,
    completeness_bonus: float = 0.0,
    scov_nt: float | None = None,
    scov_aa: float | None = None,
) -> str:
    def _lowcov_note(qcov: float) -> str:
        return (f" — low-coverage penalty x{LOWCOV_PENALTY:g}"
                if qcov < LOWCOV_COV_MIN else "")

    parts: list[str] = []
    if "blastx" in components and bx is not None:
        parts.append(
            f"BLASTx best hit {bx.pct_identity:.1f}% identity / "
            f"{bx.query_coverage:.1f}% coverage (component {components['blastx']:.0f}"
            f"{_lowcov_note(bx.query_coverage)})."
        )
    if "blastn" in components and viral_bn is not None:
        parts.append(
            f"Viral BLASTn best hit {viral_bn.pident:.1f}% identity / "
            f"{viral_bn.qcovhsp:.0f}% coverage (component {components['blastn']:.0f}"
            f"{_lowcov_note(viral_bn.qcovhsp)})."
        )
    if "hmm" in components:
        counts = ", ".join(
            f"{db}:{n}" for db, n in seq.hmm_raw_counts.items() if db in FILTER_DBS and n
        ) or "none above threshold"
        parts.append(
            f"HMM FILTER evidence (component {components['hmm']:.0f}); raw hits {counts}."
        )
    if not parts:
        parts.append("No viral alignment or HMM evidence available.")
    if single_penalty < 1.0 and components:
        only = next(iter(components)).upper()
        parts.append(
            f"Single-evidence penalty x{single_penalty:g} applied: score rests on the "
            f"{only} component alone, with no corroboration from the other two channels."
        )
    if fp_penalty < 1.0 and fp_hit is not None:
        parts.append(
            f"False-positive penalty x{fp_penalty:g} applied: dominant BLASTn hit is "
            f"non-viral at {fp_hit.pident:.1f}% identity / {fp_hit.qcovhsp:.0f}% coverage "
            f"('{fp_hit.stitle[:80]}') — possible false positive."
        )
    if eve_penalty < 1.0 and seq.eve_result is not None:
        eve = seq.eve_result
        parts.append(
            f"Host-genome EVE penalty x{eve_penalty:g} applied ({eve.status}): "
            f"aligned to host contig '{eve.host_contig}' at {eve.best_identity:.1f}% identity / "
            f"{eve.best_coverage:.1f}% coverage."
        )
    if length_penalty < 1.0 and seq.length > 0:
        parts.append(
            f"Short-contig penalty x{length_penalty:.2f} applied "
            f"({seq.length:,} nt < {LEN_PENALTY_HI_NT:,} nt)."
        )
    if completeness_bonus > 0.0:
        cov_bits: list[str] = []
        if scov_nt is not None and viral_bn is not None:
            cov_bits.append(f"BLASTn {scov_nt * 100:.0f}% of {viral_bn.slen:,} nt ref")
        if scov_aa is not None and bx is not None:
            cov_bits.append(f"BLASTx {scov_aa * 100:.0f}% of {bx.effective_subject_length:,} aa ref")
        detail = f" ({'; '.join(cov_bits)})" if cov_bits else ""
        parts.append(f"Completeness bonus +{completeness_bonus:.1f} applied{detail}.")
    if applied:
        w = ", ".join(f"{k} {applied[k]*100:.0f}%" for k in applied)
        parts.append(f"Weights applied: {w}.")
    return " ".join(parts)


# ===========================================================================
# Classification
# ===========================================================================

def _novelty(
    classification: str,
    viral_bn: BlastnResult | None,
    bx: BlastxResult | None,
) -> tuple[str, list[str]]:
    """Novelty tier + qualifying flags (see NOVELTY_* in CALIBRATION)."""
    if classification == "non-viral":
        return "non-viral", []
    nt, nt_cov = (viral_bn.pident, viral_bn.qcovhsp) if viral_bn else (None, 0.0)
    aa, aa_cov = (bx.pct_identity, bx.query_coverage) if bx else (None, 0.0)

    if nt is not None and nt >= NOVELTY_KNOWN_NT and nt_cov >= NOVELTY_COV:
        return "known", []
    if nt is not None and nt >= NOVELTY_VARIANT_NT and nt_cov >= NOVELTY_COV:
        return "variant", []

    if aa is None and nt is None:
        return "highly-divergent", ["hmm-only"]
    if aa is None:                                   # viral BLASTn only
        flags = ["nt-only"]
        if nt_cov < NOVELTY_COV:
            flags.append("low-coverage")
        return ("novel-species" if nt >= NOVELTY_GENUS_AA else "divergent"), flags

    aa_flags = [] if aa_cov >= NOVELTY_COV else ["low-coverage"]
    if aa >= NOVELTY_SPECIES_AA:
        return "variant", aa_flags
    if aa >= NOVELTY_GENUS_AA:
        return "novel-species", aa_flags
    if aa >= NOVELTY_DIVERGENT_AA:
        return "divergent", aa_flags
    return "highly-divergent", aa_flags


def _non_viral_blastn_reason(
    fp_hit: BlastnResult | None,
    viral_bn: BlastnResult | None,
) -> str | None:
    """Return a concise reason string if *fp_hit* triggers a non-viral BLASTn
    false-positive rule (Proposal B), else None."""
    if fp_hit is None or _looks_viral(fp_hit.stitle):
        return None
    if fp_hit.pident >= FP_ID and fp_hit.qcovhsp >= FP_COV:
        return "dominant non-viral BLASTn hit"
    if (_VECTOR_RE.search(fp_hit.stitle or "")
            and fp_hit.pident >= FP_VECTOR_ID and fp_hit.qcovhsp >= FP_VECTOR_COV):
        return "synthetic vector / plasmid BLASTn hit"
    if viral_bn is None:
        if fp_hit.pident >= FP_HOST_BROAD_ID and fp_hit.qcovhsp >= FP_HOST_BROAD_COV:
            return "broad non-viral host BLASTn hit (no viral BLASTn support)"
        if fp_hit.pident >= FP_HOST_HIGH_ID and fp_hit.qcovhsp >= FP_HOST_HIGH_COV:
            return "high-identity non-viral host BLASTn hit (no viral BLASTn support)"
    return None


def _is_full_non_viral_eve(eve_result: EveResult | None) -> bool:
    """True when a sequence is a high-confidence full host-integrated EVE."""
    return (
        eve_result is not None
        and eve_result.status == "EVE"
        and eve_result.best_identity >= EVE_NON_VIRAL_ID
        and eve_result.best_coverage >= EVE_NON_VIRAL_COV
    )


def _classify(
    present: dict[str, float],
    viral_bn: BlastnResult | None,
    bx: BlastxResult | None,
    fp_penalty: float,
    vq_score: int | None = None,
    eve_result: EveResult | None = None,
) -> str:
    """Binary viral call (Proposal B): 'viral' when viral evidence holds, else 'non-viral'.

    Forces 'non-viral' when any of the following hold:
      1. A false-positive non-viral BLASTn rule triggered (host or vector).
      2. No viral evidence of any kind (BLASTx, viral BLASTn, or HMM).
      3. Full host-integrated EVE (status == 'EVE' at >=90% id and >=80% cov).
      4. Final VQ-score falls below VIRAL_SCORE_FLOOR (15).

    Distance to known viruses is expressed orthogonally by ``novelty``
    (known / variant / novel-species / divergent / highly-divergent).
    """
    if fp_penalty < 1.0:
        return "non-viral"
    if not present:
        return "non-viral"
    if _is_full_non_viral_eve(eve_result):
        return "non-viral"
    if vq_score is not None and vq_score < VIRAL_SCORE_FLOOR:
        return "non-viral"
    return "viral"


# ===========================================================================
# Scorer
# ===========================================================================

class HeuristicScorer:
    """Scores NucSequence objects deterministically, attaching a HeuristicScore."""

    def score(self, nuc_seqs: list[NucSequence]) -> list[HeuristicScore]:
        """
        Scores each sequence, sets seq.heuristic_output, and returns the
        HeuristicScore list in the same order.
        """
        outputs: list[HeuristicScore] = []
        for i, seq in enumerate(nuc_seqs):
            result = self._score_one(seq)
            seq.heuristic_output = result
            outputs.append(result)
            logger.info(
                f"[{i+1}/{len(nuc_seqs)}] {seq.id}: "
                f"vq_score={result.vq_score}, class={result.classification}"
            )
        return outputs

    def _score_one(self, seq: NucSequence) -> HeuristicScore:
        bx       = seq.best_blastx                       # viral by construction
        viral_bn = _best_viral_blastn(seq)               # positive BLASTn signal
        fp_hit   = _best_blastn_overall(seq)             # dominant hit for FP check

        # --- components (None = absent → excluded from the weighted average) ---
        present: dict[str, float] = {}
        if bx is not None:
            present["blastx"] = _alignment_component(
                bx.pct_identity, bx.query_coverage, BX_ID_LO, BX_ID_HI, COV_LO, COV_HI
            )
        if viral_bn is not None:
            present["blastn"] = _alignment_component(
                viral_bn.pident, viral_bn.qcovhsp, BN_ID_LO, BN_ID_HI, COV_LO, COV_HI
            )
        hmm_comp = _hmm_component(seq)
        if hmm_comp is not None:
            present["hmm"] = hmm_comp

        # --- weighted average with renormalisation over present components ---
        if present:
            total_w = sum(WEIGHTS[k] for k in present)
            applied = {k: WEIGHTS[k] / total_w for k in present}
            raw_score = sum(present[k] * applied[k] for k in present)
        else:
            applied = {}
            raw_score = 0.0

        # --- penalties applied AFTER the weighted sum (multiplicative) ---
        # (the low-coverage penalty is already baked into the BLAST components.)
        #
        # false-positive: dominant BLASTn hit is non-viral host or cloning vector
        # (Proposal B tiered rules). Forces the "non-viral" classification.
        fp_reason = _non_viral_blastn_reason(fp_hit, viral_bn)
        fp_penalty = NON_VIRAL_PENALTY if fp_reason is not None else 1.0
        # single-evidence: score rests on a single component (no corroboration).
        single_penalty = SINGLE_EVIDENCE_PENALTY if len(present) == 1 else 1.0
        # host-genome EVE alignment: continuous damping based on identity + coverage.
        eve_penalty = _eve_penalty(seq.eve_result)
        # short-contig penalty: smooth log damping below 1000 nt.
        length_penalty = _length_penalty(seq.length)
        # components.penalty stores the combined post-sum dampers (1.0 = none).
        penalty = round(fp_penalty * single_penalty * eve_penalty * length_penalty, 4)

        # completeness bonus: additive reward for exogenous viral contigs >= 1000 nt
        # that recover a large fraction of their viral BLASTn / BLASTx reference.
        if present:
            completeness_bonus, scov_nt, scov_aa = _completeness_bonus(
                seq, viral_bn, bx, fp_penalty, eve_penalty
            )
        else:
            completeness_bonus, scov_nt, scov_aa = 0.0, None, None

        vq_score = int(max(0, min(100, round(raw_score * penalty + completeness_bonus))))
        classification = _classify(
            present, viral_bn, bx, fp_penalty,
            vq_score=vq_score, eve_result=seq.eve_result,
        )
        novelty, novelty_flags = _novelty(classification, viral_bn, bx)
        blastn_species = _extract_species(viral_bn.stitle) if viral_bn else ""
        analysis = _build_analysis(
            seq, present, applied, fp_penalty, single_penalty, fp_hit, viral_bn, bx,
            eve_penalty=eve_penalty,
            length_penalty=length_penalty,
            completeness_bonus=completeness_bonus,
            scov_nt=scov_nt,
            scov_aa=scov_aa,
        )
        if classification == "non-viral":
            nv_reasons: list[str] = []
            if fp_reason:
                nv_reasons.append(fp_reason)
            if _is_full_non_viral_eve(seq.eve_result):
                nv_reasons.append(
                    f"full host-integrated EVE ({seq.eve_result.best_identity:.1f}% id / "
                    f"{seq.eve_result.best_coverage:.0f}% cov)"
                )
            if vq_score < VIRAL_SCORE_FLOOR and present:
                nv_reasons.append(f"VQ-score {vq_score} < {VIRAL_SCORE_FLOOR}")
            if nv_reasons:
                analysis += f" Classified non-viral ({'; '.join(nv_reasons)})."
        analysis += (f" Novelty: {novelty}"
                     + (f" ({', '.join(novelty_flags)})" if novelty_flags else "") + ".")

        return HeuristicScore(
            seq_id=seq.id,
            vq_score=vq_score,
            classification=classification,
            blastn_species=blastn_species,
            analysis=analysis,
            components=ScoreComponents(
                blastn=round(present["blastn"], 2) if "blastn" in present else None,
                blastx=round(present["blastx"], 2) if "blastx" in present else None,
                hmm=round(present["hmm"], 2) if "hmm" in present else None,
                weights={k: round(v, 4) for k, v in applied.items()},
                penalty=penalty,
                eve_penalty=eve_penalty,
                length_penalty=length_penalty,
                completeness_bonus=completeness_bonus,
                scov_nt=scov_nt,
                scov_aa=scov_aa,
            ),
            novelty=novelty,
            novelty_flags=novelty_flags,
        )


def rescore_report(report: dict) -> bool:
    """
    Re-run ``HeuristicScorer`` in place over an exported ViralQuest JSON report
    (used by ``--reload`` so older reports inherit the length-penalty and
    completeness-bonus heuristic scoring model).

    Preserves any existing ``eve_result`` annotations. Returns True if at least
    one sequence's ``heuristic_output`` changed.
    """
    from viralquest.eves import reconstruct_sequences_from_report
    from viralquest.exporter import _to_serializable

    raw_seqs = report.get("sequences") or []
    if not raw_seqs:
        return False

    seqs = reconstruct_sequences_from_report(report)
    logger.disable("viralquest.score_heuristic")
    try:
        HeuristicScorer().score(seqs)
    finally:
        logger.enable("viralquest.score_heuristic")

    seq_by_id = {s.id: s for s in seqs}
    changed = False
    for sd in raw_seqs:
        obj = seq_by_id.get(sd.get("id", ""))
        if obj is None or obj.heuristic_output is None:
            continue
        new_out = _to_serializable(obj.heuristic_output)
        if sd.get("heuristic_output") != new_out:
            sd["heuristic_output"] = new_out
            changed = True

    heur = [s for s in seqs if s.heuristic_output]
    heur_scores = [s.heuristic_output.vq_score for s in heur]
    ps = report.setdefault("pipeline_stats", {})
    new_hstats = {
        "present":   bool(heur),
        "scored":    len(heur),
        "viral":     sum(1 for s in heur if s.heuristic_output.classification in ("viral", "viral-known", "viral-unknown")),
        "non_viral": sum(1 for s in heur if s.heuristic_output.classification == "non-viral"),
        "avg_score": round(sum(heur_scores) / len(heur_scores), 1) if heur_scores else None,
        "novelty":   {t: sum(1 for s in heur if s.heuristic_output.novelty == t)
                      for t in NOVELTY_TIERS},
    }
    if ps.get("heuristic") != new_hstats:
        ps["heuristic"] = new_hstats
        changed = True

    return changed
