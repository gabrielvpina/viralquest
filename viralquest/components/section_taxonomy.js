/* This file's private helpers live in an IIFE so they don't collide across sections. */
// __VQ_WRAPPED__
(function () {
'use strict';

/* ============================================================
   section_taxonomy.js — Virome Taxonomy Atlas
   Shared single-source component for both single-sample and
   multi-sample (viralquest-report) HTML reports, and fully
   compatible with --reload (derives everything from VQ_REPORT).

   Three horizontally aligned panels sharing the exact same rows:
     1. Left   — Taxonomy Sankey flow (Genome / Phylum / Order →
                 Family → Genus → Cluster / Species / Genus /
                 Family / Contig), colored by top-level group.
     2. Center — Quantification indicator:
                 • Single-sample: 1D log-scaled bar + swatch + value
                 • Multi-sample:  Sample × Row log10 heatmap
                 Controls for RPM / TPM / Reads + Best VQ-score badge.
     3. Right  — ORF & HMM domain architecture of the best VQ-score
                 contig in each row, with shared kb scale bar and
                 functional colouring (Replication / Structural /
                 Polyprotein / Other).
   ============================================================ */

// ── Baltimore / Genome class palette & ICTV inference ──────────────────────

const GENOME_ORDER = [
  'ssDNA', 'dsDNA', 'dsRNA', 'ssRNA(+)', 'ssRNA(-)', 'ssRNA-RT', 'dsDNA-RT', 'Unclassified',
];

const GENOME_STYLE = {
  'ssDNA':        { solid: '#4c4476', ribbon: 'rgba(76, 68, 118, 0.30)',  text: '#39325c' },
  'dsDNA':        { solid: '#34738f', ribbon: 'rgba(52, 115, 143, 0.28)', text: '#24566d' },
  'dsRNA':        { solid: '#c26fa3', ribbon: 'rgba(194, 111, 163, 0.30)', text: '#99477c' },
  'ssRNA(+)':     { solid: '#6c5ba8', ribbon: 'rgba(108, 91, 168, 0.28)', text: '#51418c' },
  'ssRNA(-)':     { solid: '#649e7e', ribbon: 'rgba(100, 158, 126, 0.30)', text: '#3d7458' },
  'ssRNA-RT':     { solid: '#c07f34', ribbon: 'rgba(192, 127, 52, 0.28)', text: '#8d591d' },
  'dsDNA-RT':     { solid: '#9f5d3e', ribbon: 'rgba(159, 93, 62, 0.28)',  text: '#743e25' },
  'Unclassified': { solid: '#7c8799', ribbon: 'rgba(124, 135, 153, 0.24)', text: '#525d70' },
};

const FALLBACK_GROUP_PALETTE = [
  { solid: '#4c4476', ribbon: 'rgba(76, 68, 118, 0.28)',  text: '#39325c' },
  { solid: '#34738f', ribbon: 'rgba(52, 115, 143, 0.28)', text: '#24566d' },
  { solid: '#c26fa3', ribbon: 'rgba(194, 111, 163, 0.28)', text: '#99477c' },
  { solid: '#6c5ba8', ribbon: 'rgba(108, 91, 168, 0.28)', text: '#51418c' },
  { solid: '#649e7e', ribbon: 'rgba(100, 158, 126, 0.28)', text: '#3d7458' },
  { solid: '#c07f34', ribbon: 'rgba(192, 127, 52, 0.28)', text: '#8d591d' },
  { solid: '#4e79a7', ribbon: 'rgba(78, 121, 167, 0.28)', text: '#33557a' },
  { solid: '#b05a65', ribbon: 'rgba(176, 90, 101, 0.28)', text: '#843b45' },
];

const PHYLUM_TO_GENOME = {
  negarnaviricota:   'ssRNA(-)',
  lenarviricota:     'ssRNA(+)',
  kitrinoviricota:   'ssRNA(+)',
  artverviricota:    'ssRNA-RT',
  cossaviricota:     'ssDNA',
  cressdnaviricota:  'ssDNA',
  hofneiviricota:    'ssDNA',
  phixviricota:      'ssDNA',
  saleviricota:      'ssDNA',
  nucleocytoviricota:'dsDNA',
  preplasmiviricota: 'dsDNA',
  uroviriocota:      'dsDNA',
  uroviricota:       'dsDNA',
  peploviricota:     'dsDNA',
  dividoviricota:    'dsDNA',
  taleaviricota:     'dsDNA',
};

const CLASS_TO_GENOME = {
  pisoniviricetes:   'ssRNA(+)',
  stelpaviricetes:   'ssRNA(+)',
  amabiliviricetes:  'ssRNA(+)',
  howeltoviricetes:  'ssRNA(+)',
  miaviricetes:      'ssRNA(+)',
  alsuviricetes:     'ssRNA(+)',
  flasuviricetes:    'ssRNA(+)',
  magsaviricetes:    'ssRNA(+)',
  tolucaviricetes:   'ssRNA(+)',
  duplopiviricetes:  'dsRNA',
  resentoviricetes:  'dsRNA',
  chrymotiviricetes: 'dsRNA',
  vidaverviricetes:  'dsRNA',
  monjiviricetes:    'ssRNA(-)',
  ellioviricetes:    'ssRNA(-)',
  insthoviricetes:   'ssRNA(-)',
  milneviricetes:    'ssRNA(-)',
  revtraviricetes:   'ssRNA-RT',
  quintoviricetes:   'ssDNA',
  arfiviricetes:     'ssDNA',
  repensiviricetes:  'ssDNA',
  megaviricetes:     'dsDNA',
  polintoviricetes:  'dsDNA',
  pokkesviricetes:   'dsDNA',
  naldaviricetes:    'dsDNA',
};

const FAMILY_TO_GENOME = {
  // ssDNA
  parvoviridae: 'ssDNA', circoviridae: 'ssDNA', geminiviridae: 'ssDNA',
  nanoviridae: 'ssDNA', genomoviridae: 'ssDNA', smacoviridae: 'ssDNA',
  anelloviridae: 'ssDNA', microviridae: 'ssDNA', inoviridae: 'ssDNA',
  bacilladnaviridae: 'ssDNA', redondoviridae: 'ssDNA',
  // dsDNA
  adintoviridae: 'dsDNA', ascoviridae: 'dsDNA', baculoviridae: 'dsDNA',
  iridoviridae: 'dsDNA', poxviridae: 'dsDNA', herpesviridae: 'dsDNA',
  adenoviridae: 'dsDNA', nudiviridae: 'dsDNA', polydnaviriformidae: 'dsDNA',
  mimiviridae: 'dsDNA', phycodnaviridae: 'dsDNA', asfarviridae: 'dsDNA',
  papillomaviridae: 'dsDNA', polyomaviridae: 'dsDNA', hytrosaviridae: 'dsDNA',
  // dsRNA
  partitiviridae: 'dsRNA', amalgaviridae: 'dsRNA', totiviridae: 'dsRNA',
  reoviridae: 'dsRNA', spinareoviridae: 'dsRNA', sedoreoviridae: 'dsRNA',
  birnaviridae: 'dsRNA', chrysoviridae: 'dsRNA', endornaviridae: 'dsRNA',
  picobirnaviridae: 'dsRNA', quadriviridae: 'dsRNA', cystoviridae: 'dsRNA',
  // ssRNA(+)
  narnaviridae: 'ssRNA(+)', mitoviridae: 'ssRNA(+)', botourmiaviridae: 'ssRNA(+)',
  iflaviridae: 'ssRNA(+)', dicistroviridae: 'ssRNA(+)', picornaviridae: 'ssRNA(+)',
  nodaviridae: 'ssRNA(+)', flaviviridae: 'ssRNA(+)', togaviridae: 'ssRNA(+)',
  coronaviridae: 'ssRNA(+)', tombusviridae: 'ssRNA(+)', virgaviridae: 'ssRNA(+)',
  solemoviridae: 'ssRNA(+)', astroviridae: 'ssRNA(+)', caliciviridae: 'ssRNA(+)',
  potyviridae: 'ssRNA(+)', bromoviridae: 'ssRNA(+)', closteroviridae: 'ssRNA(+)',
  alphaflexiviridae: 'ssRNA(+)', betaflexiviridae: 'ssRNA(+)', tymoviridae: 'ssRNA(+)',
  secoviridae: 'ssRNA(+)', luteoviridae: 'ssRNA(+)', mesnidoviridae: 'ssRNA(+)',
  mesoniviridae: 'ssRNA(+)', permutotetraviridae: 'ssRNA(+)', solinviviridae: 'ssRNA(+)',
  polycipiviridae: 'ssRNA(+)', negeviridae: 'ssRNA(+)', kitaviridae: 'ssRNA(+)',
  // ssRNA(-)
  rhabdoviridae: 'ssRNA(-)', phenuiviridae: 'ssRNA(-)', phasmaviridae: 'ssRNA(-)',
  peribunyaviridae: 'ssRNA(-)', nairoviridae: 'ssRNA(-)', hantaviridae: 'ssRNA(-)',
  orthomyxoviridae: 'ssRNA(-)', paramyxoviridae: 'ssRNA(-)', filoviridae: 'ssRNA(-)',
  pneumoviridae: 'ssRNA(-)', arenaviridae: 'ssRNA(-)', bornaviridae: 'ssRNA(-)',
  nyamiviridae: 'ssRNA(-)', chuviridae: 'ssRNA(-)', qinviridae: 'ssRNA(-)',
  yueviridae: 'ssRNA(-)', aspiviridae: 'ssRNA(-)', fimoviridae: 'ssRNA(-)',
  tospoviridae: 'ssRNA(-)', xinmoviridae: 'ssRNA(-)', lispiwiridae: 'ssRNA(-)',
  lispiviridae: 'ssRNA(-)', artoviridae: 'ssRNA(-)',
  // RT
  retroviridae: 'ssRNA-RT', metaviridae: 'ssRNA-RT', pseudoviridae: 'ssRNA-RT',
  belpaoviridae: 'ssRNA-RT',
  hepadnaviridae: 'dsDNA-RT', caulimoviridae: 'dsDNA-RT',
};

function _inferGenomeClass(tax) {
  if (!tax) return 'Unclassified';
  const raw = (tax.genome || '').trim();
  if (raw) {
    const low = raw.toLowerCase().replace(/\s+/g, '');
    if (low === 'ssdna') return 'ssDNA';
    if (low === 'dsdna') return 'dsDNA';
    if (low === 'dsrna') return 'dsRNA';
    if (low === 'ssrna(+)' || low === 'ssrna+' || low === '+ssrna') return 'ssRNA(+)';
    if (low === 'ssrna(-)' || low === 'ssrna-' || low === '-ssrna') return 'ssRNA(-)';
    if (low === 'ssrna-rt' || low === 'rt-ssrna') return 'ssRNA-RT';
    if (low === 'dsdna-rt' || low === 'rt-dsdna') return 'dsDNA-RT';
    return raw;
  }
  const fam = (tax.family || '').toLowerCase();
  if (fam && FAMILY_TO_GENOME[fam]) return FAMILY_TO_GENOME[fam];
  const cls = (tax.class || '').toLowerCase();
  if (cls && CLASS_TO_GENOME[cls]) return CLASS_TO_GENOME[cls];
  const phy = (tax.phylum || '').toLowerCase();
  if (phy && PHYLUM_TO_GENOME[phy]) return PHYLUM_TO_GENOME[phy];
  const k = (tax.kingdom || '').toLowerCase();
  if (k === 'pararnavirae') return 'ssRNA-RT';
  if (k === 'shotokuvirae') return 'ssDNA';
  if (k === 'bamfordvirae' || k === 'heunggongvirae') return 'dsDNA';
  const c = (tax.clade || '').toLowerCase();
  if (c === 'monodnaviria') return 'ssDNA';
  if (c === 'varidnaviria' || c === 'duplodnaviria') return 'dsDNA';
  return 'Unclassified';
}

// ── ORF functional classification (inspired by publication palette) ────────

const ORF_CAT = {
  replication: { label: 'Replication', fill: '#8780b4', stroke: '#4c4476', dom: '#524b7d' },
  structural:  { label: 'Structural',  fill: '#7fb095', stroke: '#3f6f57', dom: '#47725b' },
  polyprotein: { label: 'Polyprotein', fill: '#e4bed6', stroke: '#9a5a85', dom: '#9d6a8c' },
  other:       { label: 'Other',       fill: '#f8fafc', stroke: '#64748b', dom: '#475569' },
};

const _POLY_RE = /\b(polyprotein|gag-pol|orf1ab)\b/i;
const _REPL_RE = /\b(rdrp|rna[- ]dependent|polymerase|replicase|helicase|methyltransferase|mtase|ftsj|reverse transcriptase|integrase|endonuclease|primase|protease|peptidase|capping|guanylyltransferase|ribonuclease|rnase|ntpase|atpase|rep\b|ns1\b|non[- ]?structural|l[- ]protein|large protein|pol\b|rnapol|dnapol|topoisomerase|ligase|kinase|exonuclease)\b/i;
const _STRU_RE = /\b(capsid|coat|nucleocapsid|nucleoprotein|glycoprotein|matrix|envelope|spike|structural|vp1|vp2|vp3|vp4|gag\b|env\b|sp24|virion|membrane|fiber|tail|head|portal|major capsid|minor capsid|shell|tubule|movement)\b/i;

function _classifyOrf(orf) {
  const doms = orf.domains || [];
  if (!doms.length) return 'other';
  const blob = doms.map(d => `${d.description || ''} ${d.target || ''} ${d.type || ''}`).join(' ');
  const isPoly = _POLY_RE.test(blob);
  const isRepl = _REPL_RE.test(blob);
  const isStru = _STRU_RE.test(blob);
  if (isPoly && (orf.length_aa || 0) >= 600) return 'polyprotein';
  if (isRepl) return 'replication';
  if (isStru) return 'structural';
  if (isPoly) return 'polyprotein';
  return 'other';
}

const _SHORT_MOTIFS = [
  [/rna[- ]dependent|rdrp/i, 'RdRp'],
  [/reverse transcriptase|\brt\b/i, 'RT'],
  [/helicase/i, 'Hel'],
  [/methyltransferase|mtase/i, 'MTase'],
  [/ftsj/i, 'FtsJ'],
  [/integrase/i, 'Int'],
  [/protease|peptidase/i, 'Pro'],
  [/nucleocapsid|nucleoprotein/i, 'N'],
  [/glycoprotein/i, 'G'],
  [/matrix/i, 'M'],
  [/capsid|coat/i, 'CP'],
  [/envelope|\benv\b/i, 'Env'],
  [/\bgag\b/i, 'Gag'],
  [/\bpol\b|polyprotein/i, 'Pol'],
  [/polymerase/i, 'Pol'],
  [/rnase|ribonuclease/i, 'RNase'],
  [/endonuclease/i, 'Endo'],
  [/primase/i, 'Prim'],
  [/\brep\b|replicase/i, 'Rep'],
  [/sp24/i, 'SP24'],
  [/spike/i, 'S'],
  [/\bvp(\d)\b/i, (_, n) => 'VP' + n],
];

function _shortDomainLabel(dom) {
  const txt = `${dom.description || ''} ${dom.target || ''}`;
  for (const [re, out] of _SHORT_MOTIFS) {
    const m = txt.match(re);
    if (m) return typeof out === 'function' ? out(...m) : out;
  }
  const tgt = (dom.target || '').trim();
  if (tgt && tgt.length <= 10 && !/^(FAM|VFAM|ENOG)/i.test(tgt)) return tgt;
  return '';
}

// Collapse overlapping HMM hits on the same ORF (different DBs often annotate
// the same motif) into clean visual intervals keeping the best-scoring hit.
function _collapseDomains(doms) {
  if (!doms || !doms.length) return [];
  const sorted = [...doms]
    .filter(d => d.start != null && d.stop != null && d.stop > d.start)
    .sort((a, b) => (b.score || 0) - (a.score || 0));
  const kept = [];
  for (const d of sorted) {
    const s = +d.start, e = +d.stop;
    const len = e - s;
    const overlap = kept.some(k => {
      const ov = Math.min(e, k.stop) - Math.max(s, k.start);
      return ov > 0 && ov / Math.min(len, k.stop - k.start) > 0.55;
    });
    if (!overlap) {
      kept.push({ ...d, start: s, stop: e, shortLabel: _shortDomainLabel(d) });
    }
  }
  return kept.sort((a, b) => a.start - b.start);
}

// ── Quantification perceptual log10 colour scale (reference-inspired) ──────

const QUANT_STOPS = [
  { v: 1,     c: '#dce8f6' },
  { v: 10,    c: '#9ec0df' },
  { v: 100,   c: '#5c7eb8' },
  { v: 1000,  c: '#56408f' },
  { v: 10000, c: '#3b1d6b' },
];
const QUANT_ZERO = '#eef1f5';

const _quantColorScale = typeof d3 !== 'undefined'
  ? d3.scaleLinear()
      .domain(QUANT_STOPS.map(s => Math.log10(s.v)))
      .range(QUANT_STOPS.map(s => s.c))
      .clamp(true)
  : () => '#5c7eb8';

function _quantColor(val) {
  if (val == null || val <= 0 || isNaN(val)) return QUANT_ZERO;
  // Values between (0, 1) get a gentle ice-blue tint so detection is still visible
  if (val < 1) return '#e7f0fa';
  return _quantColorScale(Math.log10(val));
}

function _fmtQuant(v) {
  if (v == null || isNaN(v)) return '—';
  if (v === 0) return '0';
  if (v >= 1e6) return (v / 1e6).toFixed(1) + 'M';
  if (v >= 1e4) return (v / 1e3).toFixed(0) + 'k';
  if (v >= 1e3) return (v / 1e3).toFixed(1) + 'k';
  if (v >= 100) return v.toFixed(0);
  if (v >= 10)  return v.toFixed(1);
  if (v >= 1)   return v.toFixed(1);
  return v.toFixed(2);
}

function _vqScore(seq) {
  if (!seq) return null;
  const h = seq.heuristic_output;
  if (h && h.vq_score != null && !isNaN(+h.vq_score)) return +h.vq_score;
  const l = seq.llm_output;
  if (l && l.vq_score != null && !isNaN(+l.vq_score)) return +l.vq_score;
  return null;
}

function _vqBadgeColors(score) {
  if (score == null) return { bg: '#f1f5f9', fg: '#64748b', bd: '#cbd5e1' };
  if (score >= 70)   return { bg: '#dcfce7', fg: '#166534', bd: '#86efac' };
  if (score >= 45)   return { bg: '#e0f2fe', fg: '#075985', bd: '#7dd3fc' };
  if (score >= 25)   return { bg: '#fef3c7', fg: '#92400e', bd: '#fcd34d' };
  return { bg: '#fee2e2', fg: '#991b1b', bd: '#fca5a5' };
}

// ── Module state ───────────────────────────────────────────────────────────

let _ctx = {
  multi: false,
  sequences: [],
  clusters: [],
  samples: [],        // [{ name, inputReads, hasSalmon }]
  seqQuant: new Map(),// single-sample seqId → { tpm, reads, rpm }
  hasQuant: false,
  hasRpm: false,
  hasTpm: false,
  hasReads: false,
  hasClusters: false,
  groupColors: new Map(),
};

let _st = {
  groupBy: 'species',     // 'clusters' | 'species' | 'genus' | 'family' | 'contigs'
  metric: 'rpm',          // 'rpm' | 'tpm' | 'reads'
  hierarchy: 'genome',    // 'genome' | 'phylum' | 'order'
  sortBy: 'taxonomy',     // 'taxonomy' | 'vq' | 'quant'
  genome: 'all',
  family: 'all',
  limit: 40,              // 25 | 40 | 80 | 0 (all)
  scaleMode: 'shared',    // 'shared' | 'fit'
  minSamples: 1,          // multi-sample only (1 = all, 2 = ≥2 samples)
  q: '',
};

let _rowsCache = [];      // currently displayed rows (for CSV export)

// ── Initialization ─────────────────────────────────────────────────────────

function vqInitTaxonomy(arg1, arg2, arg3) {
  const el = document.getElementById('section-taxonomy');
  if (!el) return;

  // Accept both new vqInitTaxonomy(report, opts) and legacy vqInitTaxonomy(tree, sequences)
  let report = null;
  let opts = {};
  if (arg1 && (Array.isArray(arg1.sequences) || Array.isArray(arg1.samples))) {
    report = arg1;
    opts = arg2 || {};
  } else {
    report = (typeof VQ_REPORT !== 'undefined' && VQ_REPORT) ? VQ_REPORT : { sequences: arg2 || [] };
    opts = arg3 || {};
  }

  const sequences = report.sequences || [];
  if (!sequences.length) {
    el.innerHTML = '<div class="vq-empty">No viral sequences available for taxonomy visualization.</div>';
    return;
  }

  const isMulti = Boolean(opts.multi || Array.isArray(report.samples));
  const clusters = report.clusters || [];

  // Pre-annotate each sequence cleanly (non-destructive helper fields on lightweight wrappers)
  const seqQuant = new Map();
  let samples = [];
  let hasTpm = false, hasReads = false, hasRpm = false;

  if (isMulti) {
    samples = (report.samples || []).map(s => {
      const sal = s.salmon || null;
      return {
        name: s.sample,
        inputReads: sal && sal.input_reads ? +sal.input_reads : null,
        hasSalmon: Boolean(sal),
      };
    });
    sequences.forEach(s => {
      if (s.sample && !samples.some(x => x.name === s.sample)) {
        samples.push({ name: s.sample, inputReads: null, hasSalmon: false });
      }
      if (s.tpm != null) hasTpm = true;
      if (s.reads != null) hasReads = true;
    });
    hasRpm = hasReads && samples.some(s => s.inputReads > 0);
  } else {
    const sq = report.salmon_quant || null;
    const inputReads = (sq && sq.total_reads && sq.mapping_rate)
      ? Math.round(sq.total_reads / (sq.mapping_rate / 100.0))
      : null;
    if (sq && Array.isArray(sq.viral_quant)) {
      sq.viral_quant.forEach(entry => {
        const raw = entry.name || '';
        const clean = raw.startsWith('VQ_VIRAL_') ? raw.slice('VQ_VIRAL_'.length) : raw;
        const tpm = entry.tpm != null ? +entry.tpm : null;
        const reads = entry.num_reads != null ? +entry.num_reads : null;
        const rpm = (reads != null && inputReads) ? (reads / inputReads) * 1e6 : null;
        const rec = { tpm, reads, rpm };
        seqQuant.set(raw, rec);
        seqQuant.set(clean, rec);
        if (tpm != null) hasTpm = true;
        if (reads != null) hasReads = true;
        if (rpm != null) hasRpm = true;
      });
    }
  }

  const hasQuant = hasRpm || hasTpm || hasReads;
  const hasClusters = clusters.length > 0;

  _ctx = {
    multi: isMulti,
    sequences,
    clusters,
    samples,
    seqQuant,
    hasQuant,
    hasRpm,
    hasTpm,
    hasReads,
    hasClusters,
    groupColors: new Map(),
  };

  // Sensible defaults for each report type
  _st = {
    groupBy: hasClusters ? 'clusters' : 'species',
    metric: hasRpm ? 'rpm' : (hasTpm ? 'tpm' : (hasReads ? 'reads' : 'rpm')),
    hierarchy: 'genome',
    sortBy: 'taxonomy',
    genome: 'all',
    family: 'all',
    limit: 40,
    scaleMode: 'shared',
    minSamples: 1,
    q: '',
  };

  _renderShell(el);
  _wireControls(el);
  _rerender();
  VQ.redrawOnResize(document.getElementById('tax-atlas-wrap'), _drawAtlas);
}

// ── Taxonomy extraction helpers ────────────────────────────────────────────

function _seqTaxonomy(seq) {
  const t = seq.taxonomy || (seq.blastn_taxonomy && seq.blastn_taxonomy.taxonomy) || {};
  const genome = _inferGenomeClass(t);
  const phylum = t.phylum || 'Unclassified';
  const order  = t.order  || 'Unclassified';
  const family = t.family || 'Unclassified';
  const genus  = t.genus  || 'unassigned';
  const species = t.species || t.scientific_name || _bestHitSpecies(seq) || 'Unclassified';
  return { genome, phylum, order, family, genus, species };
}

function _bestHitSpecies(seq) {
  for (const key of ['blastx_nr_hits', 'blastx_hits']) {
    const h = seq[key];
    if (h && h.length && h[0].species) return h[0].species;
  }
  return '';
}

function _groupStyle(level1Name) {
  if (GENOME_STYLE[level1Name]) return GENOME_STYLE[level1Name];
  if (!_ctx.groupColors.has(level1Name)) {
    const idx = _ctx.groupColors.size % FALLBACK_GROUP_PALETTE.length;
    _ctx.groupColors.set(level1Name, FALLBACK_GROUP_PALETTE[idx]);
  }
  return _ctx.groupColors.get(level1Name);
}

function _level1Value(tax) {
  if (_st.hierarchy === 'phylum') return tax.phylum;
  if (_st.hierarchy === 'order')  return tax.order;
  return tax.genome;
}

function _level1Order(a, b) {
  if (_st.hierarchy === 'genome') {
    const ia = GENOME_ORDER.indexOf(a), ib = GENOME_ORDER.indexOf(b);
    if (ia !== -1 || ib !== -1) return (ia === -1 ? 99 : ia) - (ib === -1 ? 99 : ib);
  }
  if (a === 'Unclassified') return 1;
  if (b === 'Unclassified') return -1;
  return a.localeCompare(b);
}

// ── Row construction (Clusters / Species / Genus / Family / Contigs) ───────

function _pickBestSeq(seqs) {
  let best = seqs[0] || null;
  let bestScore = _vqScore(best);
  for (let i = 1; i < seqs.length; i++) {
    const s = seqs[i];
    const sc = _vqScore(s);
    const better =
      (sc != null && bestScore == null) ||
      (sc != null && bestScore != null && sc > bestScore) ||
      (sc === bestScore && (s.length || 0) > (best.length || 0));
    if (better) { best = s; bestScore = sc; }
  }
  return best;
}

function _computeRowQuant(seqs) {
  if (!_ctx.multi) {
    let tpm = 0, reads = 0, rpm = 0;
    let hasT = false, hasR = false, hasM = false;
    seqs.forEach(s => {
      const q = _ctx.seqQuant.get(s.id);
      if (!q) return;
      if (q.tpm != null)   { tpm += q.tpm; hasT = true; }
      if (q.reads != null) { reads += q.reads; hasR = true; }
      if (q.rpm != null)   { rpm += q.rpm; hasM = true; }
    });
    return {
      total: {
        tpm: hasT ? tpm : null,
        reads: hasR ? reads : null,
        rpm: hasM ? rpm : null,
      },
      bySample: null,
      nSamples: 1,
    };
  }

  const bySample = new Map();
  _ctx.samples.forEach(s => bySample.set(s.name, { tpm: 0, reads: 0, rpm: null, n: 0, hasT: false, hasR: false }));
  const sampleMap = new Map(_ctx.samples.map(s => [s.name, s]));
  seqs.forEach(seq => {
    const sname = seq.sample || seq.sample_name || '';
    if (!bySample.has(sname)) bySample.set(sname, { tpm: 0, reads: 0, rpm: null, n: 0, hasT: false, hasR: false });
    const b = bySample.get(sname);
    b.n += 1;
    if (seq.tpm != null)   { b.tpm += +seq.tpm; b.hasT = true; }
    if (seq.reads != null) { b.reads += +seq.reads; b.hasR = true; }
  });

  let sumT = 0, sumR = 0, sumM = 0;
  let anyT = false, anyR = false, anyM = false;
  let nSamples = 0;
  bySample.forEach((b, sname) => {
    if (b.n > 0) nSamples += 1;
    const sm = sampleMap.get(sname);
    if (b.hasR && sm && sm.inputReads) {
      b.rpm = (b.reads / sm.inputReads) * 1e6;
      sumM += b.rpm; anyM = true;
    } else if (b.n === 0 && sm && sm.hasSalmon) {
      b.rpm = 0;
    }
    if (b.hasT) { sumT += b.tpm; anyT = true; }
    if (b.hasR) { sumR += b.reads; anyR = true; }
  });

  return {
    total: {
      tpm: anyT ? sumT : null,
      reads: anyR ? sumR : null,
      rpm: anyM ? sumM : null,
    },
    bySample,
    nSamples,
  };
}

function _buildAllRows() {
  const seqByKey = new Map();
  _ctx.sequences.forEach(s => {
    if (s.gid) seqByKey.set(s.gid, s);
    if (s.id && !seqByKey.has(s.id)) seqByKey.set(s.id, s);
  });

  const rawGroups = [];

  if (_st.groupBy === 'clusters' && _ctx.hasClusters) {
    _ctx.clusters.forEach(c => {
      const members = (c.members || []).map(m => seqByKey.get(m.gid || m.seq_id)).filter(Boolean);
      if (!members.length) return;
      const best = _pickBestSeq(members);
      const rep = seqByKey.get(c.representative) || best;
      const tax = _seqTaxonomy(rep);
      const cluId = c.gid || c.cluster_id || '';
      const sp = c.species || tax.species;
      rawGroups.push({
        id: cluId,
        label: sp && sp !== 'Unclassified' ? `${cluId} · ${sp}` : cluId,
        shortLabel: cluId,
        subLabel: sp && sp !== 'Unclassified' ? sp : '',
        members,
        best,
        tax,
        isCluster: true,
      });
    });
  } else if (_st.groupBy === 'contigs') {
    _ctx.sequences.forEach(s => {
      const tax = _seqTaxonomy(s);
      const key = _ctx.multi ? (s.gid || s.id) : s.id;
      const lbl = _ctx.multi ? `${s.id} (${s.sample || ''})` : s.id;
      rawGroups.push({
        id: key,
        label: lbl,
        shortLabel: s.id,
        subLabel: _ctx.multi ? (s.sample || '') : (tax.species !== 'Unclassified' ? tax.species : ''),
        members: [s],
        best: s,
        tax,
        isCluster: false,
      });
    });
  } else {
    // species | genus | family
    const buckets = new Map();
    _ctx.sequences.forEach(s => {
      const tax = _seqTaxonomy(s);
      let key, label;
      if (_st.groupBy === 'family') {
        key = `${tax.genome}|${tax.family}`;
        label = tax.family;
      } else if (_st.groupBy === 'genus') {
        key = `${tax.genome}|${tax.family}|${tax.genus}`;
        label = tax.genus === 'unassigned' ? `${tax.family} (unassigned)` : tax.genus;
      } else {
        key = `${tax.genome}|${tax.family}|${tax.genus}|${tax.species}`;
        label = tax.species;
      }
      if (!buckets.has(key)) buckets.set(key, { key, label, members: [], tax });
      buckets.get(key).members.push(s);
    });
    buckets.forEach(b => {
      const best = _pickBestSeq(b.members);
      const tax = _seqTaxonomy(best);
      rawGroups.push({
        id: b.key,
        label: b.label,
        shortLabel: b.label,
        subLabel: `${b.members.length} contig${b.members.length > 1 ? 's' : ''}`,
        members: b.members,
        best,
        tax,
        isCluster: false,
      });
    });
  }

  return rawGroups.map(g => {
    const quant = _computeRowQuant(g.members);
    const bestVq = _vqScore(g.best);
    const jumpId = _ctx.multi ? (g.best.gid || g.best.id) : g.best.id;
    const l1 = _level1Value(g.tax);
    const l2 = g.tax.family;
    const l3 = _st.groupBy === 'family' ? '' : g.tax.genus;
    return {
      ...g,
      l1, l2, l3,
      bestVq,
      jumpId,
      nContigs: g.members.length,
      quant,
      metricVal: quant.total[_st.metric],
    };
  });
}

function _filterAndSortRows(allRows) {
  const q = _st.q;
  let rows = allRows.filter(r => {
    if (_st.genome !== 'all' && r.tax.genome !== _st.genome) return false;
    if (_st.family !== 'all' && r.tax.family !== _st.family) return false;
    if (_ctx.multi && _st.minSamples > 1 && r.quant.nSamples < _st.minSamples) return false;
    if (q) {
      const hay = `${r.label} ${r.subLabel} ${r.l1} ${r.tax.family} ${r.tax.genus} ${r.tax.species} ${r.best.id}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  // Always keep Sankey ribbons untangled: Level 1 → Level 2 → Level 3, then sort leaf order
  const leafCmp = (a, b) => {
    if (_st.sortBy === 'vq') {
      const d = (b.bestVq ?? -1) - (a.bestVq ?? -1);
      if (d) return d;
    } else if (_st.sortBy === 'quant') {
      const d = (b.metricVal ?? -1) - (a.metricVal ?? -1);
      if (d) return d;
    }
    return a.label.localeCompare(b.label);
  };

  // Optional Top N truncation BEFORE taxonomic ordering (keep highest-impact rows)
  const totalMatching = rows.length;
  if (_st.limit > 0 && rows.length > _st.limit) {
    rows = [...rows].sort((a, b) => {
      if (_st.sortBy === 'quant') return (b.metricVal ?? -1) - (a.metricVal ?? -1) || (b.bestVq ?? -1) - (a.bestVq ?? -1);
      return (b.bestVq ?? -1) - (a.bestVq ?? -1) || (b.metricVal ?? -1) - (a.metricVal ?? -1);
    }).slice(0, _st.limit);
  }

  // Group-contiguous sort for zero-crossing Sankey ribbons
  rows.sort((a, b) => {
    const c1 = _level1Order(a.l1, b.l1);
    if (c1) return c1;
    const famA = a.l2 === 'Unclassified' ? '\uffff' : a.l2;
    const famB = b.l2 === 'Unclassified' ? '\uffff' : b.l2;
    const c2 = famA.localeCompare(famB);
    if (c2) return c2;
    const genA = a.l3 === 'unassigned' ? '\uffff' : a.l3;
    const genB = b.l3 === 'unassigned' ? '\uffff' : b.l3;
    const c3 = genA.localeCompare(genB);
    if (c3) return c3;
    return leafCmp(a, b);
  });

  return { rows, totalMatching };
}

// ── Shell HTML & Controls ──────────────────────────────────────────────────

function _renderShell(el) {
  const esc = VQ.esc;
  const genomes = [...new Set(_ctx.sequences.map(s => _seqTaxonomy(s).genome))].sort(_level1Order);
  const families = [...new Set(_ctx.sequences.map(s => _seqTaxonomy(s).family))].sort((a, b) =>
    a === 'Unclassified' ? 1 : b === 'Unclassified' ? -1 : a.localeCompare(b));

  const groupBtns = [
    _ctx.hasClusters ? ['clusters', 'Clusters'] : null,
    ['species', 'Species'],
    ['genus', 'Genus'],
    ['family', 'Family'],
    ['contigs', 'Contigs'],
  ].filter(Boolean);

  const metricBtns = [
    ['rpm',   'RPM',   _ctx.hasRpm,   'Reads per million input reads — comparable across samples'],
    ['tpm',   'TPM',   _ctx.hasTpm,   'Transcripts per million (within sample index)'],
    ['reads', 'Reads', _ctx.hasReads, 'Estimated mapped viral reads (Salmon NumReads)'],
  ];

  el.innerHTML = `
    <div class="vq-section-header">
      <div>
        <div class="vq-section-title">Taxonomy</div>
        <div class="vq-section-sub">
          Integrated virome overview · Sankey classification, ${
            _ctx.multi ? 'cross-sample abundance heatmap' : 'quantification'
          }, best VQ-score &amp; representative ORF architecture
        </div>
      </div>
      <div class="vq-section-actions">
        <div class="vq-menu" id="tax-export-menu">
          <button class="vq-btn vq-btn--sm vq-btn--ghost" data-menu-toggle type="button">
            Export
            <svg width="10" height="10" viewBox="0 0 24 24" fill="none"
                 stroke="currentColor" stroke-width="2.5">
              <polyline points="6 9 12 15 18 9"/>
            </svg>
          </button>
          <div class="vq-menu__panel" role="menu">
            <button class="vq-menu__item" data-fmt="svg" role="menuitem" type="button">SVG vector</button>
            <button class="vq-menu__item" data-fmt="png" role="menuitem" type="button">PNG image</button>
            <button class="vq-menu__item" data-fmt="csv" role="menuitem" type="button">Summary CSV</button>
          </div>
        </div>
      </div>
    </div>

    <div class="vq-stats-page">
      <div class="vq-stats-row vq-stats-row--top" id="tax-kpis"></div>

      <div class="vq-chart-card tax-controls" style="min-height:auto">
        <div class="vq-chart-card__head tax-controls__head">
          <div>
            <div class="vq-chart-card__title">Taxonomy Atlas Controls</div>
            <div class="vq-chart-card__sub">Switch row aggregation, quantification metric, Sankey hierarchy, or filter taxa</div>
          </div>
          <div class="tax-controls__head-right">
            <span class="tax-controls__readout" id="tax-readout"></span>
            <button class="vq-btn vq-btn--sm tax-controls__reset" type="button" id="tax-reset" disabled>Reset</button>
          </div>
        </div>

        <div class="tax-controls__body">
          <div class="tax-controls__primary">
            <div class="tax-ctrl-box">
              <span class="vq-filter-field__label">Group rows by</span>
              <div class="vq-toggle" id="tax-groupby" role="tablist" aria-label="Group rows by">
                ${groupBtns.map(([k, lbl]) => `
                  <button class="vq-toggle__btn${_st.groupBy === k ? ' active' : ''}" type="button" data-group="${k}">${lbl}</button>
                `).join('')}
              </div>
            </div>

            <div class="tax-ctrl-box">
              <span class="vq-filter-field__label">Quantification metric</span>
              <div class="vq-toggle" id="tax-metric" role="tablist" aria-label="Quantification metric">
                ${metricBtns.map(([k, lbl, ok, tip]) => `
                  <button class="vq-toggle__btn${_st.metric === k && ok ? ' active' : ''}"
                          type="button" data-metric="${k}" title="${esc(tip)}"
                          ${ok ? '' : 'disabled'}>${lbl}</button>
                `).join('')}
              </div>
            </div>

            <div class="tax-ctrl-box">
              <span class="vq-filter-field__label">ORF genome scale</span>
              <div class="vq-toggle" id="tax-scale" role="tablist" aria-label="ORF scale mode">
                <button class="vq-toggle__btn active" type="button" data-scale="shared" title="All contigs drawn on a common kb scale">Shared kb</button>
                <button class="vq-toggle__btn" type="button" data-scale="fit" title="Normalize each contig to full track width">Fit width</button>
              </div>
            </div>
          </div>

          <div class="tax-controls__filters">
            <div class="vq-filter-field tax-filter-field" data-tax-field="hierarchy">
              <label class="vq-filter-field__label" for="tax-hierarchy">Sankey root level</label>
              <select class="vq-select tax-select" id="tax-hierarchy">
                <option value="genome">Genome class (Baltimore)</option>
                <option value="phylum">Phylum (ICTV)</option>
                <option value="order">Order (ICTV)</option>
              </select>
            </div>

            <div class="vq-filter-field tax-filter-field" data-tax-field="genome">
              <label class="vq-filter-field__label" for="tax-genome">Genome class</label>
              <select class="vq-select tax-select" id="tax-genome">
                <option value="all">All genome classes</option>
                ${genomes.map(g => `<option value="${esc(g)}">${esc(g)}</option>`).join('')}
              </select>
            </div>

            <div class="vq-filter-field tax-filter-field" data-tax-field="family">
              <label class="vq-filter-field__label" for="tax-family">Family</label>
              <select class="vq-select tax-select" id="tax-family">
                <option value="all">All families</option>
                ${families.map(f => `<option value="${esc(f)}">${esc(f)}</option>`).join('')}
              </select>
            </div>

            <div class="vq-filter-field tax-filter-field" data-tax-field="sortBy">
              <label class="vq-filter-field__label" for="tax-sort">Order within taxon</label>
              <select class="vq-select tax-select" id="tax-sort">
                <option value="taxonomy">Alphabetical</option>
                <option value="vq">Best VQ-score</option>
                ${_ctx.hasQuant ? '<option value="quant">Quantification</option>' : ''}
              </select>
            </div>

            ${_ctx.multi ? `
            <div class="vq-filter-field tax-filter-field" data-tax-field="minSamples">
              <label class="vq-filter-field__label" for="tax-minsamples">Sample presence</label>
              <select class="vq-select tax-select" id="tax-minsamples">
                <option value="1">All (≥ 1 sample)</option>
                ${_ctx.samples.slice(1).map((_, i) => `<option value="${i + 2}">Shared (≥ ${i + 2} samples)</option>`).join('')}
              </select>
            </div>` : ''}

            <div class="vq-filter-field tax-filter-field" data-tax-field="limit">
              <label class="vq-filter-field__label" for="tax-limit">Rows limit</label>
              <select class="vq-select tax-select" id="tax-limit">
                <option value="25">Top 25</option>
                <option value="40" selected>Top 40</option>
                <option value="80">Top 80</option>
                <option value="0">Show all</option>
              </select>
            </div>

            <div class="vq-filter-field tax-filter-field" data-tax-field="q">
              <label class="vq-filter-field__label" for="tax-search">Search taxon / contig</label>
              <input class="vq-input tax-input" type="search" id="tax-search"
                     placeholder="Family, genus, species, ID…" aria-label="Search taxonomy">
            </div>
          </div>
        </div>
      </div>

      <div class="vq-chart-card tax-atlas-card" style="min-height:auto">
        <div class="vq-chart-card__head">
          <div>
            <div class="vq-chart-card__title" id="tax-atlas-title">Virome Taxonomy Atlas</div>
            <div class="vq-chart-card__sub" id="tax-atlas-sub">Click any row or genome diagram to inspect the best-VQ contig in Sequence Viewer · click any family/genome bar to filter</div>
          </div>
        </div>
        <div class="vq-chart-card__body tax-atlas-body">
          <div id="tax-atlas-wrap" class="tax-atlas-wrap"></div>
        </div>
      </div>
    </div>
  `;
}

function _wireControls(el) {
  el.querySelectorAll('#tax-groupby [data-group]').forEach(btn => {
    btn.addEventListener('click', () => {
      _st.groupBy = btn.dataset.group;
      el.querySelectorAll('#tax-groupby [data-group]').forEach(b => b.classList.toggle('active', b === btn));
      _rerender();
    });
  });

  el.querySelectorAll('#tax-metric [data-metric]').forEach(btn => {
    btn.addEventListener('click', () => {
      if (btn.disabled) return;
      _st.metric = btn.dataset.metric;
      el.querySelectorAll('#tax-metric [data-metric]').forEach(b => b.classList.toggle('active', b === btn));
      _rerender();
    });
  });

  el.querySelectorAll('#tax-scale [data-scale]').forEach(btn => {
    btn.addEventListener('click', () => {
      _st.scaleMode = btn.dataset.scale;
      el.querySelectorAll('#tax-scale [data-scale]').forEach(b => b.classList.toggle('active', b === btn));
      _drawAtlas();
    });
  });

  const bindSel = (id, key, cast = String) => {
    document.getElementById(id)?.addEventListener('change', e => {
      _st[key] = cast(e.target.value);
      _rerender();
    });
  };
  bindSel('tax-hierarchy', 'hierarchy');
  bindSel('tax-genome', 'genome');
  bindSel('tax-family', 'family');
  bindSel('tax-sort', 'sortBy');
  bindSel('tax-minsamples', 'minSamples', Number);
  bindSel('tax-limit', 'limit', Number);

  document.getElementById('tax-search')?.addEventListener('input', e => {
    _st.q = e.target.value.trim().toLowerCase();
    _rerender();
  });

  document.getElementById('tax-reset')?.addEventListener('click', () => {
    _st.hierarchy = 'genome';
    _st.genome = 'all';
    _st.family = 'all';
    _st.sortBy = 'taxonomy';
    _st.minSamples = 1;
    _st.limit = 40;
    _st.q = '';
    const setVal = (id, val) => { const n = document.getElementById(id); if (n) n.value = String(val); };
    setVal('tax-hierarchy', 'genome');
    setVal('tax-genome', 'all');
    setVal('tax-family', 'all');
    setVal('tax-sort', 'taxonomy');
    setVal('tax-minsamples', 1);
    setVal('tax-limit', 40);
    setVal('tax-search', '');
    _rerender();
  });

  // Export menu
  const exportMenu = document.getElementById('tax-export-menu');
  const exportTog  = exportMenu?.querySelector('[data-menu-toggle]');
  exportTog?.addEventListener('click', e => {
    e.stopPropagation();
    document.querySelectorAll('.vq-menu.open').forEach(m => {
      if (m !== exportMenu) m.classList.remove('open');
    });
    exportMenu.classList.toggle('open');
  });
  exportMenu?.querySelectorAll('[data-fmt]').forEach(item => {
    item.addEventListener('click', e => {
      e.stopPropagation();
      exportMenu.classList.remove('open');
      const fmt = item.dataset.fmt;
      if (fmt === 'csv') {
        VQ.downloadText(_buildCsv(_rowsCache), 'viralquest_taxonomy.csv');
        return;
      }
      const svg = document.querySelector('#tax-atlas-wrap svg');
      if (!svg) return;
      if (fmt === 'png') VQ.exportPNG(svg, 'viralquest_taxonomy.png');
      else               VQ.exportSVG(svg, 'viralquest_taxonomy.svg');
    });
  });
}

// ── Re-render orchestration ────────────────────────────────────────────────

function _syncFilterChrome(shown, totalMatching, totalAll) {
  const activeFlags = {
    hierarchy:  _st.hierarchy !== 'genome',
    genome:     _st.genome !== 'all',
    family:     _st.family !== 'all',
    sortBy:     _st.sortBy !== 'taxonomy',
    minSamples: _st.minSamples !== 1,
    limit:      _st.limit !== 40,
    q:          Boolean(_st.q),
  };
  const nActive = Object.values(activeFlags).filter(Boolean).length;
  Object.entries(activeFlags).forEach(([k, on]) => {
    const field = document.querySelector(`.tax-controls [data-tax-field="${k}"]`);
    if (field) field.classList.toggle('is-active', on);
  });
  const readout = document.getElementById('tax-readout');
  if (readout) {
    const unitName = { clusters: 'clusters', species: 'species', genus: 'genera', family: 'families', contigs: 'contigs' }[_st.groupBy] || 'rows';
    const trunc = shown < totalMatching ? ` (top ${shown} of ${totalMatching})` : '';
    readout.textContent = `${shown} / ${totalAll} ${unitName}${trunc}`;
    readout.classList.toggle('is-filtered', nActive > 0 || shown < totalAll);
  }
  const resetBtn = document.getElementById('tax-reset');
  if (resetBtn) resetBtn.disabled = nActive === 0;
}

function _renderKpis(rows) {
  const host = document.getElementById('tax-kpis');
  if (!host) return;
  const fmt = VQ.fmtNum;
  const genomes = new Set(rows.map(r => r.tax.genome));
  const families = new Set(rows.map(r => r.tax.family).filter(f => f && f !== 'Unclassified'));
  const genera = new Set(rows.map(r => r.tax.genus).filter(g => g && g !== 'unassigned'));
  const topVqRow = rows.reduce((a, r) => ((r.bestVq ?? -1) > (a?.bestVq ?? -1) ? r : a), null);
  const withDom = rows.filter(r => (r.best?.orfs || []).some(o => (o.domains || []).length > 0)).length;
  const sumQuant = _ctx.hasQuant
    ? rows.reduce((acc, r) => acc + (r.metricVal || 0), 0)
    : null;
  const metricLabel = _st.metric.toUpperCase();
  const unitLabel = { clusters: 'Clusters', species: 'Species', genus: 'Genera', family: 'Families', contigs: 'Contigs' }[_st.groupBy] || 'Rows';

  host.innerHTML = [
    VQ.statChip('Genome Classes', fmt(genomes.size), 'accent',
      [...genomes].sort(_level1Order).slice(0, 4).join(' · ') || '—'),
    VQ.statChip('Families / Genera', `${fmt(families.size)} / ${fmt(genera.size)}`, '',
      'classified taxonomic ranks'),
    VQ.statChip(`${unitLabel} Shown`, fmt(rows.length), '',
      `${fmt(rows.reduce((a, r) => a + r.nContigs, 0))} viral contigs represented`),
    VQ.statChip('Highest VQ-Score', topVqRow && topVqRow.bestVq != null ? String(topVqRow.bestVq) : '—', 'success',
      topVqRow ? topVqRow.shortLabel : 'no score'),
    _ctx.hasQuant
      ? VQ.statChip(`Total ${metricLabel}`, _fmtQuant(sumQuant), '',
          `${fmt(withDom)}/${fmt(rows.length)} reps with HMM domains`)
      : VQ.statChip('Annotated ORFs', `${fmt(withDom)}/${fmt(rows.length)}`, '',
          'best-VQ contigs with HMM domains'),
  ].join('');
}

function _rerender() {
  const allRows = _buildAllRows();
  const { rows, totalMatching } = _filterAndSortRows(allRows);
  _rowsCache = rows;
  _syncFilterChrome(rows.length, totalMatching, allRows.length);
  _renderKpis(rows);
  const titleEl = document.getElementById('tax-atlas-title');
  if (titleEl) {
    const modeLabel = { clusters: 'Clusters', species: 'Species', genus: 'Genera', family: 'Families', contigs: 'Contigs' }[_st.groupBy];
    const quantNote = _ctx.hasQuant ? ` · ${_st.metric.toUpperCase()}` : '';
    titleEl.textContent = `Virome Taxonomy Atlas — ${modeLabel}${quantNote}`;
  }
  _drawAtlas();
}

// ── Main 3-Panel Publication SVG Renderer ──────────────────────────────────

function _drawAtlas() {
  const wrap = document.getElementById('tax-atlas-wrap');
  if (!wrap) return;
  wrap.innerHTML = '';

  const rows = _rowsCache;
  if (!rows.length) {
    wrap.innerHTML = '<div class="vq-empty">No taxa match the current filters.</div>';
    return;
  }

  const W_AVAIL = Math.max(wrap.clientWidth || 0, 1020);
  const N = rows.length;
  const ROW_H = N <= 16 ? 40 : N <= 30 ? 34 : 30;
  const ROW_GAP = N <= 16 ? 8 : 6;
  const STEP = ROW_H + ROW_GAP;
  const BAR_W = 8;

  const isMulti = _ctx.multi;
  const samples = _ctx.samples;
  const showGenusCol = _st.groupBy !== 'family';

  // Top header height (needs extra room for rotated sample names in multi-sample)
  const longestSample = isMulti ? Math.max(0, ...samples.map(s => s.name.length)) : 0;
  const TOP_H = isMulti ? Math.min(118, Math.max(66, longestSample * 4.4 + 28)) : 46;
  const BODY_H = N * STEP - ROW_GAP;
  const LEGEND_H = 74;
  const H = TOP_H + BODY_H + LEGEND_H;

  // Horizontal layout geometry (responsive across container width)
  const L1_LBL_W = 82;   // e.g. "ssRNA(+)"
  const SANKEY_GAP1 = showGenusCol ? 104 : 136; // space for Family label pill
  const SANKEY_GAP2 = showGenusCol ? 104 : 0;   // space for Genus label pill
  const ROW_LBL_W = _st.groupBy === 'clusters' ? 168 : 158;

  const xL1 = L1_LBL_W;
  const xL2 = xL1 + BAR_W + SANKEY_GAP1;
  const xL3 = showGenusCol ? (xL2 + BAR_W + SANKEY_GAP2) : xL2;
  const xEnd = xL3 + BAR_W;
  const xRowLbl = xEnd + 10;

  // Center panel: Quantification + Best VQ-score
  const xQuantStart = xRowLbl + ROW_LBL_W + 14;
  let quantW = 0;
  let cellW = 0;
  const cellGap = 3;
  if (_ctx.hasQuant) {
    if (isMulti) {
      const nS = Math.max(1, samples.length);
      cellW = nS <= 4 ? 36 : nS <= 8 ? 26 : nS <= 16 ? 18 : 14;
      quantW = nS * cellW + (nS - 1) * cellGap;
    } else {
      quantW = 128; // swatch + 1D bar + numeric text
    }
  }
  const VQ_COL_W = 46;
  const xVq = _ctx.hasQuant ? (xQuantStart + quantW + 12) : xQuantStart;

  // Right panel: ORF & HMM domain architecture
  const xOrfStart = xVq + VQ_COL_W + 22;
  const PAD_R = 20;
  const orfW = Math.max(240, W_AVAIL - xOrfStart - PAD_R);
  const W = xOrfStart + orfW + PAD_R;

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg tax-atlas-svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('width', W)
    .attr('height', H)
    .style('width', W > W_AVAIL ? `${W}px` : '100%')
    .style('height', 'auto')
    .style('display', 'block');

  // Subtle column header labels
  const headG = svg.append('g').attr('class', 'tax-head');
  const rootColTitle = { genome: 'Genome', phylum: 'Phylum', order: 'Order' }[_st.hierarchy];
  const drawColHead = (x, text, anchor = 'middle') => {
    headG.append('text')
      .attr('x', x).attr('y', TOP_H - 14)
      .attr('text-anchor', anchor)
      .attr('font-size', 10.5)
      .attr('font-weight', 700)
      .attr('letter-spacing', '0.04em')
      .attr('fill', '#64748b')
      .text(text.toUpperCase());
  };
  drawColHead(xL1 - 8, rootColTitle, 'end');
  drawColHead((xL1 + BAR_W + xL2) / 2, 'Family', 'middle');
  if (showGenusCol) drawColHead((xL2 + BAR_W + xL3) / 2, 'Genus', 'middle');
  const unitTitle = { clusters: 'Cluster', species: 'Species', genus: 'Genus', family: 'Family', contigs: 'Contig' }[_st.groupBy];
  drawColHead(xRowLbl, unitTitle, 'start');
  drawColHead(xVq + VQ_COL_W / 2, 'Best VQ', 'middle');
  drawColHead(xOrfStart, 'Best-VQ Contig ORF & Domain Architecture', 'start');

  // Sample / Metric header for Quantification panel
  if (_ctx.hasQuant) {
    const mTitle = _st.metric.toUpperCase();
    if (!isMulti) {
      drawColHead(xQuantStart + quantW / 2, mTitle, 'middle');
    } else {
      // Top metric bracket above sample labels
      headG.append('line')
        .attr('x1', xQuantStart).attr('x2', xQuantStart + quantW)
        .attr('y1', TOP_H - 8).attr('y2', TOP_H - 8)
        .attr('stroke', '#cbd5e1').attr('stroke-width', 1);
      samples.forEach((s, si) => {
        const cx = xQuantStart + si * (cellW + cellGap) + cellW / 2;
        const lbl = s.name.length > 22 ? s.name.slice(0, 20) + '…' : s.name;
        headG.append('text')
          .attr('transform', `translate(${cx},${TOP_H - 14}) rotate(-38)`)
          .attr('text-anchor', 'start')
          .attr('font-size', 10.5)
          .attr('font-weight', 600)
          .attr('fill', '#334155')
          .text(lbl)
          .append('title').text(s.name);
      });
    }
  }

  // Row y-ranges
  const rowRects = rows.map((r, i) => ({
    row: r,
    i,
    y0: TOP_H + i * STEP,
    y1: TOP_H + i * STEP + ROW_H,
    ym: TOP_H + i * STEP + ROW_H / 2,
  }));

  // ── 1. SANKEY PANEL ──────────────────────────────────────────────────────
  const sankeyG = svg.append('g').attr('class', 'tax-sankey');

  // Helper to group contiguous runs (guaranteed contiguous by our group sort)
  function buildSpans(keyFn) {
    const spans = [];
    rowRects.forEach(rr => {
      const k = keyFn(rr.row);
      const prev = spans[spans.length - 1];
      if (prev && prev.key === k) {
        prev.y1 = rr.y1;
        prev.items.push(rr);
      } else {
        spans.push({
          key: k,
          label: rr.row,
          l1: rr.row.l1,
          y0: rr.y0,
          y1: rr.y1,
          items: [rr],
        });
      }
    });
    return spans;
  }

  const l1Spans = buildSpans(r => r.l1);
  const l2Spans = buildSpans(r => `${r.l1}\0${r.l2}`);
  const l3Spans = showGenusCol ? buildSpans(r => `${r.l1}\0${r.l2}\0${r.l3}`) : [];

  // Smooth cubic-bezier Sankey ribbon between vertical segments
  function ribbonPath(xa, ya0, ya1, xb, yb0, yb1) {
    const mx = (xa + xb) / 2;
    return `M${xa},${ya0} C${mx},${ya0} ${mx},${yb0} ${xb},${yb0}` +
           ` L${xb},${yb1} C${mx},${yb1} ${mx},${ya1} ${xa},${ya1} Z`;
  }

  // Ribbon L1 → L2 (allocate vertical slices cleanly inside each L1 bar)
  l1Spans.forEach(sp1 => {
    const st = _groupStyle(sp1.l1);
    const totalRows = sp1.items.length;
    const h1 = sp1.y1 - sp1.y0;
    const children = l2Spans.filter(sp2 => sp2.l1 === sp1.l1);
    let cursor = sp1.y0;
    children.forEach(sp2 => {
      const frac = sp2.items.length / totalRows;
      const sy0 = cursor;
      const sy1 = cursor + h1 * frac;
      cursor = sy1;

      sankeyG.append('path')
        .attr('d', ribbonPath(xL1 + BAR_W, sy0, sy1, xL2, sp2.y0, sp2.y1))
        .attr('fill', st.ribbon)
        .attr('class', 'tax-ribbon')
        .on('mousemove', evt => VQ.tooltipShow(
          `<div class="vq-tooltip__title">${VQ.esc(sp1.l1)} → ${VQ.esc(sp2.items[0].row.l2)}</div>
           <div class="vq-tooltip__row"><span class="vq-tooltip__key">Rows</span><span>${sp2.items.length}</span></div>
           <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${_maxVqOf(sp2.items)}</span></div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
    });
  });

  // Ribbon L2 → L3 (when Genus column is shown)
  if (showGenusCol) {
    l2Spans.forEach(sp2 => {
      const st = _groupStyle(sp2.l1);
      const totalRows = sp2.items.length;
      const h2 = sp2.y1 - sp2.y0;
      const children = l3Spans.filter(sp3 =>
        sp3.l1 === sp2.l1 && sp3.items[0].row.l2 === sp2.items[0].row.l2);
      let cursor = sp2.y0;
      children.forEach(sp3 => {
        const frac = sp3.items.length / totalRows;
        const sy0 = cursor;
        const sy1 = cursor + h2 * frac;
        cursor = sy1;

        sankeyG.append('path')
          .attr('d', ribbonPath(xL2 + BAR_W, sy0, sy1, xL3, sp3.y0, sp3.y1))
          .attr('fill', st.ribbon)
          .attr('class', 'tax-ribbon')
          .on('mousemove', evt => VQ.tooltipShow(
            `<div class="vq-tooltip__title">${VQ.esc(sp2.items[0].row.l2)} → ${VQ.esc(sp3.items[0].row.l3)}</div>
             <div class="vq-tooltip__row"><span class="vq-tooltip__key">Rows</span><span>${sp3.items.length}</span></div>
             <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${_maxVqOf(sp3.items)}</span></div>`, evt))
          .on('mouseleave', VQ.tooltipHide);
      });
    });
  }

  // Draw Level 1 bars + bold colored labels (left side, just like reference!)
  l1Spans.forEach(sp1 => {
    const st = _groupStyle(sp1.l1);
    const ym = (sp1.y0 + sp1.y1) / 2;
    const isClickableGenome = _st.hierarchy === 'genome';
    const g1 = sankeyG.append('g')
      .attr('cursor', isClickableGenome ? 'pointer' : 'default')
      .on('click', () => {
        if (!isClickableGenome) return;
        _st.genome = _st.genome === sp1.l1 ? 'all' : sp1.l1;
        const sel = document.getElementById('tax-genome');
        if (sel) sel.value = _st.genome;
        _rerender();
      })
      .on('mousemove', evt => VQ.tooltipShow(
        `<div class="vq-tooltip__title">${VQ.esc(sp1.l1)}</div>
         <div class="vq-tooltip__row"><span class="vq-tooltip__key">Rows</span><span>${sp1.items.length}</span></div>
         <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${_maxVqOf(sp1.items)}</span></div>
         ${isClickableGenome ? '<div class="vq-tooltip__hint">Click to toggle filter</div>' : ''}`, evt))
      .on('mouseleave', VQ.tooltipHide);

    g1.append('rect')
      .attr('x', xL1).attr('y', sp1.y0)
      .attr('width', BAR_W).attr('height', Math.max(2, sp1.y1 - sp1.y0))
      .attr('rx', 2).attr('fill', st.solid);

    const lbl = sp1.l1.length > 13 ? sp1.l1.slice(0, 12) + '…' : sp1.l1;
    g1.append('text')
      .attr('x', xL1 - 8).attr('y', ym + 4)
      .attr('text-anchor', 'end')
      .attr('font-size', 12)
      .attr('font-weight', 700)
      .attr('fill', st.text)
      .text(lbl);
  });

  // Helper to draw centered crisp pill label on top of a ribbon
  function drawRibbonLabel(cx, cy, text, italic, maxW) {
    const clean = text || 'Unclassified';
    const maxChars = Math.max(8, Math.floor((maxW - 14) / 6.1));
    const shown = clean.length > maxChars ? clean.slice(0, maxChars - 1) + '…' : clean;
    const estW = Math.min(maxW - 6, shown.length * 6.0 + 12);
    const pillH = 17;
    sankeyG.append('rect')
      .attr('x', cx - estW / 2).attr('y', cy - pillH / 2)
      .attr('width', estW).attr('height', pillH)
      .attr('rx', 3)
      .attr('fill', 'rgba(255,255,255,0.88)')
      .attr('pointer-events', 'none');
    sankeyG.append('text')
      .attr('x', cx).attr('y', cy + 3.8)
      .attr('text-anchor', 'middle')
      .attr('font-size', 10.5)
      .attr('font-style', italic ? 'italic' : 'normal')
      .attr('font-weight', italic ? 500 : 400)
      .attr('fill', italic ? '#1e293b' : '#64748b')
      .attr('pointer-events', 'none')
      .text(shown);
  }

  // Draw Level 2 (Family) bars + labels centered in the L1→L2 ribbon
  l2Spans.forEach(sp2 => {
    const st = _groupStyle(sp2.l1);
    const fam = sp2.items[0].row.l2;
    const ym = (sp2.y0 + sp2.y1) / 2;
    const g2 = sankeyG.append('g')
      .attr('cursor', 'pointer')
      .on('click', () => {
        _st.family = _st.family === fam ? 'all' : fam;
        const sel = document.getElementById('tax-family');
        if (sel) sel.value = _st.family;
        _rerender();
      })
      .on('mousemove', evt => VQ.tooltipShow(
        `<div class="vq-tooltip__title">${VQ.esc(fam)}</div>
         <div class="vq-tooltip__row"><span class="vq-tooltip__key">Rows</span><span>${sp2.items.length}</span></div>
         <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${_maxVqOf(sp2.items)}</span></div>
         <div class="vq-tooltip__hint">Click to toggle family filter</div>`, evt))
      .on('mouseleave', VQ.tooltipHide);

    g2.append('rect')
      .attr('x', xL2).attr('y', sp2.y0)
      .attr('width', BAR_W).attr('height', Math.max(2, sp2.y1 - sp2.y0))
      .attr('rx', 2).attr('fill', st.solid);

    drawRibbonLabel((xL1 + BAR_W + xL2) / 2, ym, fam, fam !== 'Unclassified', SANKEY_GAP1);
  });

  // Draw Level 3 (Genus) bars + labels centered in the L2→L3 ribbon
  if (showGenusCol) {
    l3Spans.forEach(sp3 => {
      const st = _groupStyle(sp3.l1);
      const gen = sp3.items[0].row.l3;
      const ym = (sp3.y0 + sp3.y1) / 2;
      sankeyG.append('rect')
        .attr('x', xL3).attr('y', sp3.y0)
        .attr('width', BAR_W).attr('height', Math.max(2, sp3.y1 - sp3.y0))
        .attr('rx', 2).attr('fill', st.solid);

      drawRibbonLabel((xL2 + BAR_W + xL3) / 2, ym, gen, gen !== 'unassigned' && gen !== 'Unclassified', SANKEY_GAP2);
    });
  }

  // Right-side row labels (aligned with each row)
  const labelG = svg.append('g').attr('class', 'tax-row-labels');
  rowRects.forEach(rr => {
    const r = rr.row;
    const maxChars = Math.floor(ROW_LBL_W / 6.3);
    const mainTxt = r.shortLabel.length > maxChars ? r.shortLabel.slice(0, maxChars - 1) + '…' : r.shortLabel;
    const subTxt = r.subLabel
      ? (r.subLabel.length > maxChars + 3 ? r.subLabel.slice(0, maxChars + 2) + '…' : r.subLabel)
      : '';

    const gRow = labelG.append('g')
      .attr('class', 'tax-row-label')
      .attr('cursor', 'pointer')
      .on('click', () => { if (r.jumpId) VQ.jumpToViewer(r.jumpId); })
      .on('mousemove', evt => VQ.tooltipShow(_rowTooltip(r), evt))
      .on('mouseleave', VQ.tooltipHide);

    // Hover background strip across label
    gRow.append('rect')
      .attr('x', xRowLbl - 4).attr('y', rr.y0)
      .attr('width', ROW_LBL_W + 6).attr('height', ROW_H)
      .attr('rx', 4).attr('fill', 'transparent');

    if (subTxt && ROW_H >= 32) {
      gRow.append('text')
        .attr('x', xRowLbl).attr('y', rr.ym - 2)
        .attr('font-size', 11.5)
        .attr('font-weight', 700)
        .attr('fill', '#0f172a')
        .text(mainTxt);
      gRow.append('text')
        .attr('x', xRowLbl).attr('y', rr.ym + 11)
        .attr('font-size', 9.8)
        .attr('font-style', r.isCluster ? 'italic' : 'normal')
        .attr('fill', '#64748b')
        .text(subTxt);
    } else {
      gRow.append('text')
        .attr('x', xRowLbl).attr('y', rr.ym + 4)
        .attr('font-size', 11.5)
        .attr('font-weight', 700)
        .attr('fill', '#0f172a')
        .text(mainTxt);
    }
  });

  // ── 2. QUANTIFICATION PANEL + BEST VQ-SCORE ──────────────────────────────
  const quantG = svg.append('g').attr('class', 'tax-quant');

  if (_ctx.hasQuant) {
    if (!isMulti) {
      // Single-sample: 1D log-scaled heat swatch + horizontal proportional bar + numeric readout
      const maxVal = Math.max(1, ...rows.map(r => r.metricVal || 0));
      const logMax = Math.log10(maxVal + 1);
      const swatchW = 14;
      const barMaxW = quantW - swatchW - 48;

      rowRects.forEach(rr => {
        const r = rr.row;
        const val = r.metricVal;
        const col = _quantColor(val);
        const frac = (val != null && val > 0 && logMax > 0) ? Math.log10(val + 1) / logMax : 0;
        const bw = val > 0 ? Math.max(3, frac * barMaxW) : 0;

        const gq = quantG.append('g')
          .on('mousemove', evt => VQ.tooltipShow(_quantTooltipSingle(r), evt))
          .on('mouseleave', VQ.tooltipHide);

        // Log-scaled color swatch
        gq.append('rect')
          .attr('x', xQuantStart).attr('y', rr.y0 + 3)
          .attr('width', swatchW).attr('height', ROW_H - 6)
          .attr('rx', 3)
          .attr('fill', col)
          .attr('stroke', 'rgba(15,23,42,0.08)').attr('stroke-width', 0.8);

        // Background track + proportional bar
        const bx = xQuantStart + swatchW + 6;
        const barH = Math.min(12, ROW_H - 14);
        const by = rr.ym - barH / 2;
        gq.append('rect')
          .attr('x', bx).attr('y', by)
          .attr('width', barMaxW).attr('height', barH)
          .attr('rx', 3).attr('fill', '#f1f5f9');
        if (bw > 0) {
          gq.append('rect')
            .attr('x', bx).attr('y', by)
            .attr('width', bw).attr('height', barH)
            .attr('rx', 3).attr('fill', col);
        }

        // Exact formatted value
        gq.append('text')
          .attr('x', xQuantStart + quantW).attr('y', rr.ym + 4)
          .attr('text-anchor', 'end')
          .attr('font-family', 'var(--vq-font-mono)')
          .attr('font-size', 10.5)
          .attr('font-weight', val > 0 ? 600 : 400)
          .attr('fill', val > 0 ? '#1e293b' : '#94a3b8')
          .text(_fmtQuant(val));
      });
    } else {
      // Multi-sample: Sample × Row log10 heatmap (reference figure centerpiece!)
      rowRects.forEach(rr => {
        const r = rr.row;
        samples.forEach((s, si) => {
          const b = r.quant.bySample.get(s.name);
          const val = b ? (
            _st.metric === 'rpm' ? b.rpm
            : _st.metric === 'tpm' ? (b.hasT ? b.tpm : 0)
            : (b.hasR ? b.reads : 0)
          ) : 0;
          const nHere = b ? b.n : 0;
          const cx = xQuantStart + si * (cellW + cellGap);
          const col = nHere > 0 ? _quantColor(val) : QUANT_ZERO;

          const gc = quantG.append('g')
            .attr('cursor', nHere > 0 ? 'pointer' : 'default')
            .on('click', () => {
              if (!nHere) return;
              const sampleSeqs = r.members.filter(m => (m.sample || m.sample_name) === s.name);
              const bestHere = _pickBestSeq(sampleSeqs);
              if (bestHere) VQ.jumpToViewer(bestHere.gid || bestHere.id);
            })
            .on('mousemove', evt => VQ.tooltipShow(_quantTooltipCell(r, s.name, b, val), evt))
            .on('mouseleave', VQ.tooltipHide);

          gc.append('rect')
            .attr('x', cx).attr('y', rr.y0 + 1)
            .attr('width', cellW).attr('height', ROW_H - 2)
            .attr('rx', 2.5)
            .attr('fill', col)
            .attr('stroke', nHere > 0 && (!val || val <= 0) ? '#cbd5e1' : 'none')
            .attr('stroke-width', 0.8);

          // Reference-style white dot when multiple contigs contribute in this sample
          if (nHere > 1) {
            gc.append('circle')
              .attr('cx', cx + cellW / 2)
              .attr('cy', rr.ym)
              .attr('r', Math.min(3.4, cellW * 0.16))
              .attr('fill', '#ffffff')
              .attr('stroke', '#334155')
              .attr('stroke-width', 0.9)
              .attr('pointer-events', 'none');
          }
        });
      });
    }
  }

  // Best VQ-score column (always visible in both single and multi-sample!)
  const vqG = svg.append('g').attr('class', 'tax-vq');
  rowRects.forEach(rr => {
    const r = rr.row;
    const sc = r.bestVq;
    const pal = _vqBadgeColors(sc);
    const pillW = 36, pillH = 20;
    const px = xVq + (VQ_COL_W - pillW) / 2;
    const py = rr.ym - pillH / 2;

    const gv = vqG.append('g')
      .attr('cursor', 'pointer')
      .on('click', () => { if (r.jumpId) VQ.jumpToViewer(r.jumpId); })
      .on('mousemove', evt => VQ.tooltipShow(_rowTooltip(r), evt))
      .on('mouseleave', VQ.tooltipHide);

    gv.append('rect')
      .attr('x', px).attr('y', py)
      .attr('width', pillW).attr('height', pillH)
      .attr('rx', 10)
      .attr('fill', pal.bg)
      .attr('stroke', pal.bd).attr('stroke-width', 1);

    gv.append('text')
      .attr('x', px + pillW / 2).attr('y', rr.ym + 3.8)
      .attr('text-anchor', 'middle')
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('font-size', 10.5)
      .attr('font-weight', 700)
      .attr('fill', pal.fg)
      .text(sc != null ? String(sc) : '—');
  });

  // ── 3. ORF & HMM DOMAIN ARCHITECTURE PANEL (Best-VQ Contig) ─────────────
  const orfG = svg.append('g').attr('class', 'tax-orfs');
  const maxLen = Math.max(500, ...rows.map(r => r.best?.length || 0));
  const usableOrfW = orfW - 44; // leave right room for contig length tag (e.g. 12.8k)

  rowRects.forEach(rr => {
    const r = rr.row;
    const seq = r.best;
    const seqLen = Math.max(1, seq?.length || 1);
    const trackW = _st.scaleMode === 'shared'
      ? Math.max(26, (seqLen / maxLen) * usableOrfW)
      : usableOrfW;
    const pxPerNt = trackW / seqLen;
    const cy = rr.ym - 2;
    const arrowH = Math.min(16, ROW_H - 16);

    const gSeq = orfG.append('g')
      .attr('cursor', 'pointer')
      .on('click', () => { if (r.jumpId) VQ.jumpToViewer(r.jumpId); });

    // Contig backbone line
    gSeq.append('line')
      .attr('x1', xOrfStart).attr('x2', xOrfStart + trackW)
      .attr('y1', cy).attr('y2', cy)
      .attr('stroke', '#334155').attr('stroke-width', 1.4);

    // Draw ORFs sorted shortest-last or longest-first so small nested ORFs stay clickable
    const orfs = [...(seq?.orfs || [])]
      .filter(o => o.start_position != null && o.stop_position != null)
      .sort((a, b) => (b.length_nt || 0) - (a.length_nt || 0));

    // Track placed domain labels so they never collide on the same row
    const placedLabels = [];

    orfs.forEach(orf => {
      const sNt = Math.max(0, Math.min(seqLen, (+orf.start_position || 1) - 1));
      const eNt = Math.max(sNt + 1, Math.min(seqLen, +orf.stop_position || seqLen));
      const ox = xOrfStart + sNt * pxPerNt;
      const ow = Math.max(4, (eNt - sNt) * pxPerNt);
      const rev = orf.strand === '-' || (orf.frame != null && orf.frame < 0);
      const cat = _classifyOrf(orf);
      const sty = ORF_CAT[cat];

      const yTop = cy - arrowH / 2;
      const yBot = cy + arrowH / 2;
      const tip = Math.min(6, ow * 0.35);

      const pts = !rev
        ? `${ox},${yTop} ${ox + ow - tip},${yTop} ${ox + ow},${cy} ${ox + ow - tip},${yBot} ${ox},${yBot}`
        : `${ox + ow},${yTop} ${ox + tip},${yTop} ${ox},${cy} ${ox + tip},${yBot} ${ox + ow},${yBot}`;

      const gOrf = gSeq.append('g')
        .on('mousemove', evt => {
          evt.stopPropagation();
          VQ.tooltipShow(_orfTooltip(r, seq, orf, cat), evt);
        })
        .on('mouseleave', VQ.tooltipHide);

      gOrf.append('polygon')
        .attr('points', pts)
        .attr('fill', sty.fill)
        .attr('stroke', sty.stroke)
        .attr('stroke-width', 1);

      // Inner dark HMM domain blocks (just like Hel / RdRp / MTase in reference!)
      const doms = _collapseDomains(orf.domains || []);
      const orfAa = Math.max(1, orf.length_aa || Math.floor((eNt - sNt) / 3));
      const domPad = 2.5;
      const domH = Math.max(4, arrowH - domPad * 2);

      doms.forEach(dom => {
        const f0 = Math.max(0, Math.min(1, (dom.start - 1) / orfAa));
        const f1 = Math.max(f0, Math.min(1, dom.stop / orfAa));
        const dx = rev
          ? ox + ow * (1 - f1)
          : ox + ow * f0;
        const dw = Math.max(2.5, ow * (f1 - f0));
        // Clip safely inside arrow body
        const cx0 = Math.max(ox + 1.5, dx);
        const cx1 = Math.min(ox + ow - 1.5, dx + dw);
        if (cx1 > cx0) {
          gOrf.append('rect')
            .attr('x', cx0).attr('y', cy - domH / 2)
            .attr('width', cx1 - cx0).attr('height', domH)
            .attr('rx', 1.2)
            .attr('fill', sty.dom)
            .attr('opacity', 0.85);

          // Short motif label underneath when row height & horizontal space permit
          if (dom.shortLabel && ROW_H >= 32 && (cx1 - cx0) >= 10) {
            const lx = (cx0 + cx1) / 2;
            const lw = dom.shortLabel.length * 5.2 + 4;
            const collides = placedLabels.some(([a, b]) => !(lx + lw / 2 < a || lx - lw / 2 > b));
            if (!collides) {
              placedLabels.push([lx - lw / 2, lx + lw / 2]);
              gOrf.append('text')
                .attr('x', lx).attr('y', yBot + 9.5)
                .attr('text-anchor', 'middle')
                .attr('font-size', 8.8)
                .attr('font-style', 'italic')
                .attr('fill', '#475569')
                .attr('pointer-events', 'none')
                .text(dom.shortLabel);
            }
          }
        }
      });
    });

    // Subtle length readout to the right of the contig backbone
    const lenTxt = seqLen >= 1000 ? (seqLen / 1000).toFixed(1) + ' kb' : seqLen + ' nt';
    gSeq.append('text')
      .attr('x', xOrfStart + trackW + 6).attr('y', cy + 3.5)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('font-size', 9.5)
      .attr('fill', '#64748b')
      .text(lenTxt);
  });

  // ── 4. BOTTOM LEGEND STRIP (Self-contained for SVG/PNG export!) ──────────
  const legY = TOP_H + BODY_H + 18;
  const legG = svg.append('g').attr('class', 'tax-legend');

  legG.append('line')
    .attr('x1', xL1).attr('x2', W - PAD_R)
    .attr('y1', legY - 8).attr('y2', legY - 8)
    .attr('stroke', '#e2e8f0').attr('stroke-width', 1);

  // Left legend: Quantification color ramp
  if (_ctx.hasQuant) {
    let lx = xL1;
    legG.append('text')
      .attr('x', lx).attr('y', legY + 13)
      .attr('font-size', 10.5).attr('font-weight', 700).attr('fill', '#334155')
      .text(_st.metric.toUpperCase());
    lx += 42;

    const rampItems = [
      { lbl: '0', c: QUANT_ZERO },
      ...QUANT_STOPS.map(s => ({ lbl: s.v >= 1000 ? (s.v / 1000) + 'k' : String(s.v), c: s.c })),
    ];
    rampItems.forEach(item => {
      legG.append('rect')
        .attr('x', lx).attr('y', legY + 3)
        .attr('width', 13).attr('height', 13).attr('rx', 2.5)
        .attr('fill', item.c).attr('stroke', 'rgba(15,23,42,0.12)').attr('stroke-width', 0.7);
      legG.append('text')
        .attr('x', lx + 16).attr('y', legY + 13)
        .attr('font-size', 10).attr('font-family', 'var(--vq-font-mono)').attr('fill', '#64748b')
        .text(item.lbl);
      lx += 16 + item.lbl.length * 6.5 + 10;
    });

    if (isMulti) {
      legG.append('circle')
        .attr('cx', lx + 5).attr('cy', legY + 9.5).attr('r', 3.4)
        .attr('fill', '#fff').attr('stroke', '#334155').attr('stroke-width', 1);
      legG.append('text')
        .attr('x', lx + 13).attr('y', legY + 13)
        .attr('font-size', 10).attr('fill', '#475569')
        .text('>1 contig in sample');
    }
  }

  // Right legend: Scale bar (when shared scale) aligned to the ORF track
  if (_st.scaleMode === 'shared') {
    const niceKb = _niceScaleKb(maxLen);
    const sbW = (niceKb * 1000 / maxLen) * usableOrfW;
    const rx = xOrfStart;
    legG.append('line')
      .attr('x1', rx).attr('x2', rx + sbW)
      .attr('y1', legY + 9).attr('y2', legY + 9)
      .attr('stroke', '#0f172a').attr('stroke-width', 2);
    legG.append('line').attr('x1', rx).attr('x2', rx).attr('y1', legY + 5).attr('y2', legY + 13).attr('stroke', '#0f172a').attr('stroke-width', 1.2);
    legG.append('line').attr('x1', rx + sbW).attr('x2', rx + sbW).attr('y1', legY + 5).attr('y2', legY + 13).attr('stroke', '#0f172a').attr('stroke-width', 1.2);
    legG.append('text')
      .attr('x', rx + sbW + 8).attr('y', legY + 13)
      .attr('text-anchor', 'start')
      .attr('font-size', 10.5).attr('font-family', 'var(--vq-font-mono)').attr('font-weight', 600).attr('fill', '#334155')
      .text(niceKb >= 1 ? `${niceKb} kb` : `${Math.round(niceKb * 1000)} nt`);
  }

  // Bottom row: ORF functional classes + HMM domain key
  let orfLegX = xL1;
  const orfLegY = legY + 30;
  const orfCats = ['replication', 'structural', 'polyprotein', 'other'];
  legG.append('text')
    .attr('x', orfLegX).attr('y', orfLegY + 10)
    .attr('font-size', 10.5).attr('font-weight', 700).attr('fill', '#334155')
    .text('ORFs');
  orfLegX += 42;
  orfCats.forEach(k => {
    const c = ORF_CAT[k];
    legG.append('rect')
      .attr('x', orfLegX).attr('y', orfLegY)
      .attr('width', 13).attr('height', 12).attr('rx', 2)
      .attr('fill', c.fill).attr('stroke', c.stroke).attr('stroke-width', 1);
    legG.append('text')
      .attr('x', orfLegX + 17).attr('y', orfLegY + 10)
      .attr('font-size', 10.5).attr('fill', '#475569')
      .text(c.label);
    orfLegX += 17 + c.label.length * 6.2 + 14;
  });
  // Dark inner bar legend item
  legG.append('rect')
    .attr('x', orfLegX).attr('y', orfLegY + 2)
    .attr('width', 13).attr('height', 8).attr('rx', 1.5)
    .attr('fill', '#524b7d');
  legG.append('text')
    .attr('x', orfLegX + 17).attr('y', orfLegY + 10)
    .attr('font-size', 10.5).attr('fill', '#475569')
    .text('HMM domain');

  wrap.appendChild(svg.node());
}

function _niceScaleKb(maxLenNt) {
  const target = (maxLenNt / 1000) * 0.22;
  const steps = [0.25, 0.5, 1, 2, 5, 10, 20, 50, 100];
  let best = steps[0];
  for (const s of steps) {
    if (s <= target * 1.4) best = s;
  }
  return best;
}

function _maxVqOf(items) {
  let m = null;
  items.forEach(it => {
    const v = it.row.bestVq;
    if (v != null && (m == null || v > m)) m = v;
  });
  return m != null ? String(m) : '—';
}

// ── Rich Tooltips ──────────────────────────────────────────────────────────

function _rowTooltip(r) {
  const esc = VQ.esc;
  const seq = r.best;
  return `
    <div class="vq-tooltip__title">${esc(r.label)}</div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Taxonomy</span><span>${esc(r.tax.genome)} · ${esc(r.tax.family)} · ${esc(r.tax.genus)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Contigs</span><span>${r.nContigs}${_ctx.multi ? ` across ${r.quant.nSamples} sample${r.quant.nSamples > 1 ? 's' : ''}` : ''}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ-score</span><span>${r.bestVq != null ? r.bestVq : '—'}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best contig</span><span>${esc(seq.id)} (${VQ.fmtNum(seq.length)} nt)</span></div>
    ${_ctx.hasQuant ? `<div class="vq-tooltip__row"><span class="vq-tooltip__key">${_st.metric.toUpperCase()}</span><span>${_fmtQuant(r.metricVal)}</span></div>` : ''}
    <div class="vq-tooltip__hint">Click to inspect best-VQ contig in Sequence Viewer</div>
  `;
}

function _quantTooltipSingle(r) {
  const esc = VQ.esc;
  const t = r.quant.total;
  return `
    <div class="vq-tooltip__title">${esc(r.label)}</div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">RPM</span><span>${_fmtQuant(t.rpm)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">TPM</span><span>${_fmtQuant(t.tpm)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Reads</span><span>${_fmtQuant(t.reads)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${r.bestVq != null ? r.bestVq : '—'}</span></div>
  `;
}

function _quantTooltipCell(r, sampleName, b, activeVal) {
  const esc = VQ.esc;
  if (!b || !b.n) {
    return `
      <div class="vq-tooltip__title">${esc(r.shortLabel)}</div>
      <div class="vq-tooltip__row"><span class="vq-tooltip__key">Sample</span><span>${esc(sampleName)}</span></div>
      <div class="vq-tooltip__row"><span class="vq-tooltip__key">Status</span><span>Not detected</span></div>
    `;
  }
  return `
    <div class="vq-tooltip__title">${esc(r.shortLabel)} · ${esc(sampleName)}</div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Contigs</span><span>${b.n}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">RPM</span><span>${_fmtQuant(b.rpm)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">TPM</span><span>${_fmtQuant(b.hasT ? b.tpm : null)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Reads</span><span>${_fmtQuant(b.hasR ? b.reads : null)}</span></div>
    <div class="vq-tooltip__hint">Click to inspect in Sequence Viewer</div>
  `;
}

function _orfTooltip(r, seq, orf, cat) {
  const esc = VQ.esc;
  const doms = _collapseDomains(orf.domains || []);
  const domHtml = doms.length
    ? doms.slice(0, 4).map(d =>
        `<div class="vq-tooltip__row"><span class="vq-tooltip__key">${esc(d.database || 'HMM')}</span><span>${esc(d.description || d.target || '—')} (${d.start}–${d.stop} aa)</span></div>`
      ).join('')
    : '<div class="vq-tooltip__row"><span class="vq-tooltip__key">Domains</span><span>None detected</span></div>';
  return `
    <div class="vq-tooltip__title">${esc(seq.id)} · ${esc(ORF_CAT[cat].label)} ORF</div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Coords</span><span>${VQ.fmtNum(orf.start_position)}–${VQ.fmtNum(orf.stop_position)} nt (${orf.strand || '+'}, ${orf.length_aa || '?'} aa)</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${r.bestVq != null ? r.bestVq : '—'}</span></div>
    ${domHtml}
    <div class="vq-tooltip__hint">Click to inspect contig in Sequence Viewer</div>
  `;
}

// ── CSV Export ─────────────────────────────────────────────────────────────

function _buildCsv(rows) {
  const q = v => `"${String(v ?? '').replace(/"/g, '""')}"`;
  const baseCols = ['group', 'genome_class', 'phylum', 'order', 'family', 'genus', 'species', 'n_contigs', 'best_vq_score', 'best_contig_id', 'best_contig_length_nt', 'n_orfs', 'n_hmm_domains'];
  const quantCols = _ctx.multi
    ? _ctx.samples.map(s => `${s.name}_${_st.metric}`)
    : ['rpm', 'tpm', 'reads'];
  const lines = [[...baseCols, ...quantCols].join(',')];

  rows.forEach(r => {
    const seq = r.best;
    const nOrfs = (seq?.orfs || []).length;
    const nDoms = (seq?.orfs || []).reduce((acc, o) => acc + (o.domains || []).length, 0);
    const base = [
      r.label, r.tax.genome, r.tax.phylum, r.tax.order, r.tax.family, r.tax.genus, r.tax.species,
      r.nContigs, r.bestVq ?? '', seq?.id || '', seq?.length || '', nOrfs, nDoms,
    ];
    const qVals = _ctx.multi
      ? _ctx.samples.map(s => {
          const b = r.quant.bySample.get(s.name);
          if (!b || !b.n) return 0;
          if (_st.metric === 'rpm') return b.rpm != null ? b.rpm.toFixed(3) : '';
          if (_st.metric === 'tpm') return b.hasT ? b.tpm.toFixed(3) : '';
          return b.hasR ? b.reads.toFixed(1) : '';
        })
      : [
          r.quant.total.rpm != null ? r.quant.total.rpm.toFixed(3) : '',
          r.quant.total.tpm != null ? r.quant.total.tpm.toFixed(3) : '',
          r.quant.total.reads != null ? r.quant.total.reads.toFixed(1) : '',
        ];
    lines.push([...base, ...qVals].map(q).join(','));
  });
  return lines.join('\n') + '\n';
}

window.vqInitTaxonomy = vqInitTaxonomy;
})();
