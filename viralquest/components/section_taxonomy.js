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

const MINLEN_STEP = 1000;   // nt moved by the −/+ buttons of "Min contig length"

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

const _POLY_RE = /\b(polyprotein|gag-pol|orf1ab|replicase polyprotein)\b/i;
const _REPL_RE = /\b(rdrp|rna[- ]dependent|polymerase|dnapol|rnapol|replicase|helicase|methyltransferase|mtase|ftsj|reverse transcriptase|integrase|endonuclease|primase|protease|peptidase|proteinase|capping|guanylyltransferase|ribonuclease|rnase|ntpase|atpase|ribonucleotide reductase|thymidine kinase|topoisomerase|ligase|kinase|exonuclease|phosphoprotein|polymerase-associated|lef-?\d+|rep\b|ns\d\b|non[- ]?structural|l[- ]protein|large protein|pol\b)\b/i;
const _STRU_RE = /\b(capsid|major capsid|minor capsid|coat|nucleocapsid|nucleoprotein|glycoprotein|gp\d+|matrix|envelope|spike|surface glycoprotein|structural|polyhedrin|granulin|p74\b|pif-?\d*|vp\d+|gag\b|env\b|sp24|virion|membrane|fiber|tail|head|portal|shell|tubule|tegument|movement|occlusion)\b/i;

function _classifyOrf(orf, synGene) {
  const synProd = synGene ? (synGene.product || '') : '';
  const doms = orf.domains || [];
  const domBlob = doms.map(d => `${d.description || ''} ${d.target || ''} ${d.type || ''}`).join(' ');
  const blob = `${synProd} ${domBlob}`.trim();
  if (!blob) return 'other';
  const isPoly = _POLY_RE.test(blob);
  const isRepl = _REPL_RE.test(blob);
  const isStru = _STRU_RE.test(blob);
  // Check synteny product specifically first so e.g. 'glycoprotein' isn't shadowed
  if (synProd) {
    if (_POLY_RE.test(synProd)) return 'polyprotein';
    if (_REPL_RE.test(synProd) && !_STRU_RE.test(synProd)) return 'replication';
    if (_STRU_RE.test(synProd) && !_REPL_RE.test(synProd)) return 'structural';
  }
  if (isPoly && (orf.length_aa || 0) >= 600) return 'polyprotein';
  if (isRepl) return 'replication';
  if (isStru) return 'structural';
  if (isPoly) return 'polyprotein';
  return 'other';
}

const _SHORT_MOTIFS = [
  [/rna[- ]dependent|rdrp/i, 'RdRp'],
  [/dna[- ]directed dna polymerase|\bdna polymerase\b|\bdnapol\b/i, 'DNAPol'],
  [/\b(lef[- ]?\d+)\b/i, (_, s) => s.toUpperCase().replace(/\s+/g, '-')],
  [/dna[- ]directed rna polymerase|\brna polymerase\b|\brnapol\b/i, 'RNAPol'],
  [/reverse transcriptase|\brt\b/i, 'RT'],
  [/major capsid|\bmcp\b/i, 'MCP'],
  [/helicase/i, 'Hel'],
  [/methyltransferase|mtase/i, 'MTase'],
  [/ftsj/i, 'FtsJ'],
  [/integrase/i, 'Int'],
  [/caspase/i, 'Casp'],
  [/protease|peptidase|proteinase/i, 'Pro'],
  [/ribonucleotide reductase|\brnr\b/i, 'RNR'],
  [/thymidine kinase|\btk\b/i, 'TK'],
  [/polyhedrin|granulin/i, 'Polh'],
  [/\b(pif[- ]?\d+)\b/i, (_, s) => s.toUpperCase().replace(/\s+/g, '-')],
  [/\b(gp\d+)\b/i, (_, s) => s.toUpperCase()],
  [/\b(p74)\b/i, 'P74'],
  [/\b(vp\d+)\b/i, (_, s) => s.toUpperCase()],
  [/\b(ns\d[a-z]?)\b/i, (_, s) => s.toUpperCase()],
  [/\b(pp3)\b/i, 'PP3'],
  [/\b(bro[- ]?[a-z0-9]*)\b/i, 'BRO'],
  [/\b(orf1ab)\b/i, 'ORF1ab'],
  [/\b(orf\d+[a-z]?)\b/i, (_, s) => s.toUpperCase()],
  [/polyprotein/i, 'Poly'],
  [/polymerase-associated|phosphoprotein/i, 'P'],
  [/nucleocapsid|nucleoprotein/i, 'N'],
  [/spike|surface glycoprotein/i, 'S'],
  [/matrix|membrane/i, 'M'],
  [/glycoprotein/i, 'G'],
  [/capsid|coat/i, 'CP'],
  [/envelope|\benv\b/i, 'E'],
  [/\bgag\b/i, 'Gag'],
  [/\bpol\b/i, 'Pol'],
  [/polymerase/i, 'Pol'],
  [/rnase|ribonuclease/i, 'RNase'],
  [/endonuclease/i, 'Endo'],
  [/primase/i, 'Prim'],
  [/atpase|ntpase/i, 'ATPase'],
  [/ubiquitin/i, 'Ubi'],
  [/\brep\b|replicase/i, 'Rep'],
  [/sp24/i, 'SP24'],
];

const _UNINFORMATIVE_PROD_RE = /^(hypothetical|uncharacterized|unknown|unnamed|putative|predicted)?\s*(viral\s*)?(protein|orf|cds)?\s*$/i;

function _shortSyntenyLabel(product) {
  const clean = (product || '').trim();
  if (!clean) return '';
  if (/^\d+$/.test(clean) || _UNINFORMATIVE_PROD_RE.test(clean)) return '';
  for (const [re, out] of _SHORT_MOTIFS) {
    const m = clean.match(re);
    if (m) return typeof out === 'function' ? out(...m) : out;
  }
  // Preserve short informative gene symbols like "E", "X", "V", "Tat", "UL30"
  if (clean.length <= 8 && /[a-zA-Z]/.test(clean) && !/\s/.test(clean)) return clean;
  return '';
}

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
  syntenyRefs: {},    // accession → { accession, title, organism, length, cds: [...] }
  hasQuant: false,
  hasRpm: false,
  hasTpm: false,
  hasReads: false,
  hasClusters: false,
  hasEve: false,
  groupColors: new Map(),
};

let _st = {
  groupBy: 'species',     // 'clusters' | 'species' | 'genus' | 'family' | 'contigs'
  metric: 'rpm',          // 'rpm' | 'tpm' | 'reads'
  hierarchy: 'genome',    // 'genome' | 'phylum' | 'order'
  sortBy: 'taxonomy',     // 'taxonomy' | 'vq' | 'quant'
  genome: 'all',
  family: 'all',
  eve: 'all',             // 'all' | 'exogenous' | 'any' | 'consensus' | 'conflict'
  minVq: 0,               // 0 | 25 | 45 | 70
  minLen: 0,              // min contig length (nt): any integer ≥ 0 (0 = all); −/+ step MINLEN_STEP
  limit: 40,              // 25 | 40 | 80 | 0 (all)
  scaleMode: 'smart',     // 'smart' | 'linear' | 'fit'
  orfMode: 'clean',       // 'clean' | 'annotated' | 'all'
  minSamples: 1,          // multi-sample only (1 = all, 2 = ≥2 samples)
  q: '',
  hiddenIds: new Set(),   // manually removed row IDs
  picked: new Map(),      // `${groupBy}::${rowId}` → contig key shown instead of the best-VQ one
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
  const hasEve = sequences.some(s => _seqEveInfo(s).status !== 'none');
  const syntenyRefs = Object.assign(
    {},
    report.synteny_references || {},
    (report.synteny && report.synteny.references) || {},
    (report.general_synteny && report.general_synteny.references) || {},
  );

  _ctx = {
    multi: isMulti,
    sequences,
    clusters,
    samples,
    seqQuant,
    syntenyRefs,
    hasQuant,
    hasRpm,
    hasTpm,
    hasReads,
    hasClusters,
    hasEve,
    groupColors: new Map(),
  };

  // Sensible defaults for each report type
  _st = {
    groupBy: 'species',
    metric: hasRpm ? 'rpm' : (hasTpm ? 'tpm' : (hasReads ? 'reads' : 'rpm')),
    hierarchy: 'genome',
    sortBy: 'taxonomy',
    genome: 'all',
    family: 'all',
    eve: 'all',
    minVq: 0,
    minLen: 0,
    limit: 40,
    scaleMode: 'smart',
    orfMode: 'clean',
    minSamples: 1,
    q: '',
    hiddenIds: new Set(),
    picked: new Map(),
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

function _seqEveInfo(seq) {
  const ev = seq && seq.eve_result && (seq.eve_result.hits || []).length ? seq.eve_result : null;
  if (!ev) return { status: 'none', host: '', id: null, cov: null };
  return {
    status: ev.status || 'EVE-partial',
    host:   ev.host_contig || ev.hits?.[0]?.sseqid || '',
    id:     ev.best_identity ?? ev.hits?.[0]?.pident ?? null,
    cov:    ev.best_coverage ?? ev.hits?.[0]?.qcovhsp ?? null,
  };
}

function _rowEveInfo(members) {
  const infos = (members || []).map(_seqEveInfo);
  const nEveFull = infos.filter(x => x.status === 'EVE').length;
  const nEvePartial = infos.filter(x => x.status === 'EVE-partial').length;
  const nEve = nEveFull + nEvePartial;
  const nExo = infos.length - nEve;
  const status = nEve === 0 ? 'none'
    : nExo > 0 ? 'conflict'
    : nEveFull === infos.length ? 'eve'
    : 'eve-partial';
  const firstHit = infos.find(x => x.status !== 'none');
  return {
    status, nEve, nEveFull, nEvePartial, nExo,
    host: firstHit ? firstHit.host : '',
  };
}

function _seqKey(s) {
  return s ? (s.gid || s.id || '') : '';
}

function _pickKey(rowId) {
  return `${_st.groupBy}::${rowId}`;
}

function _passesMinLen(s) {
  if (!_st.minLen) return true;
  const len = +(s && s.length);
  return Number.isFinite(len) && len >= _st.minLen;
}

function _buildAllRows() {
  // Contigs shorter than the "Min contig length" filter are dropped before grouping,
  // so species / genus / family / cluster rows only aggregate the remaining contigs.
  const seqs = _ctx.sequences.filter(_passesMinLen);
  const seqByKey = new Map();
  seqs.forEach(s => {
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
    seqs.forEach(s => {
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
    seqs.forEach(s => {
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
    // Group-level best VQ (filters, sorting) always comes from the automatic pick;
    // the contig drawn in the figure can be swapped by the user (_st.picked).
    const autoBest = g.best;
    const bestVq = _vqScore(autoBest);
    const pickKey = _seqKey(autoBest) && _st.picked.get(_pickKey(g.id));
    const chosen = pickKey ? g.members.find(s => _seqKey(s) === pickKey) : null;
    const shown = chosen || autoBest;
    const jumpId = _ctx.multi ? (shown.gid || shown.id) : shown.id;
    const l1 = _level1Value(g.tax);
    const l2 = g.tax.family;
    const l3 = _st.groupBy === 'family' ? '' : g.tax.genus;
    const eve = _rowEveInfo(g.members);
    return {
      ...g,
      best: shown,
      autoBest,
      picked: Boolean(chosen && chosen !== autoBest),
      shownVq: _vqScore(shown),
      l1, l2, l3,
      bestVq,
      jumpId,
      eve,
      nContigs: g.members.length,
      quant,
      metricVal: quant.total[_st.metric],
    };
  });
}

function _filterAndSortRows(allRows) {
  const q = _st.q;
  let rows = allRows.filter(r => {
    if (_st.hiddenIds.has(r.id)) return false;
    if (_st.genome !== 'all' && r.tax.genome !== _st.genome) return false;
    if (_st.family !== 'all' && r.tax.family !== _st.family) return false;
    if (_st.minVq > 0 && (r.bestVq == null || r.bestVq < _st.minVq)) return false;
    if (_st.eve !== 'all') {
      const es = r.eve.status;
      if (_st.eve === 'exogenous' && es !== 'none') return false;
      if (_st.eve === 'any' && es === 'none') return false;
      if (_st.eve === 'consensus' && es !== 'eve' && es !== 'eve-partial') return false;
      if (_st.eve === 'conflict' && es !== 'conflict') return false;
    }
    if (_ctx.multi && _st.minSamples > 1 && r.quant.nSamples < _st.minSamples) return false;
    if (q) {
      const hay = `${r.label} ${r.subLabel} ${r.l1} ${r.tax.family} ${r.tax.genus} ${r.tax.species} ${r.best.id} ${r.eve.status}`.toLowerCase();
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
                <button class="vq-toggle__btn active" type="button" data-scale="smart" title="Linear kb scale with automatic axis break (//) when giant genomes are present">Smart kb</button>
                <button class="vq-toggle__btn" type="button" data-scale="linear" title="Strict unbroken linear kb scale across all genomes">Linear</button>
                <button class="vq-toggle__btn" type="button" data-scale="fit" title="Normalize each contig to full track width to inspect dense/large genomes">Fit width</button>
              </div>
            </div>

            <div class="tax-ctrl-box">
              <span class="vq-filter-field__label">ORF display</span>
              <div class="vq-toggle" id="tax-orfmode" role="tablist" aria-label="ORF display mode">
                <button class="vq-toggle__btn active" type="button" data-orfmode="clean" title="Suppress overlapping antisense ORFs and condense unannotated ORFs on dense genomes">Clean</button>
                <button class="vq-toggle__btn" type="button" data-orfmode="annotated" title="Show only synteny- and HMM-annotated viral genes (longest ORF fallback if none)">Annotated</button>
                <button class="vq-toggle__btn" type="button" data-orfmode="all" title="Show all predicted ORFs">All</button>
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

            <div class="vq-filter-field tax-filter-field" data-tax-field="minVq">
              <label class="vq-filter-field__label" for="tax-minvq">Min VQ-score</label>
              <select class="vq-select tax-select" id="tax-minvq">
                <option value="0">All scores</option>
                <option value="25">≥ 25 (moderate+)</option>
                <option value="45">≥ 45 (high+)</option>
                <option value="70">≥ 70 (very high)</option>
              </select>
            </div>

            <div class="vq-filter-field tax-filter-field" data-tax-field="minLen">
              <label class="vq-filter-field__label" for="tax-minlen">Min contig length (nt)</label>
              <div class="tax-stepper">
                <button class="tax-stepper__btn" type="button" data-minlen-step="-1"
                        aria-label="Decrease minimum contig length by ${MINLEN_STEP.toLocaleString('en-US')} nt"
                        title="− ${MINLEN_STEP.toLocaleString('en-US')} nt" disabled>−</button>
                <input class="vq-input tax-input tax-stepper__input" id="tax-minlen" type="number"
                       inputmode="numeric" min="0" step="1" value="0" placeholder="0"
                       title="Any length in nucleotides · 0 = all lengths · ↑/↓ or −/+ change it by ${MINLEN_STEP.toLocaleString('en-US')} nt">
                <span class="tax-stepper__unit" aria-hidden="true">nt</span>
                <button class="tax-stepper__btn" type="button" data-minlen-step="1"
                        aria-label="Increase minimum contig length by ${MINLEN_STEP.toLocaleString('en-US')} nt"
                        title="+ ${MINLEN_STEP.toLocaleString('en-US')} nt">+</button>
              </div>
            </div>

            ${_ctx.hasEve ? `
            <div class="vq-filter-field tax-filter-field" data-tax-field="eve">
              <label class="vq-filter-field__label" for="tax-eve">EVE status</label>
              <select class="vq-select tax-select" id="tax-eve">
                <option value="all">All (incl. EVEs)</option>
                <option value="exogenous">Exogenous only (hide EVEs)</option>
                <option value="any">With EVE hits</option>
                <option value="consensus">EVE only (consensus)</option>
                <option value="conflict">EVE conflict (mixed)</option>
              </select>
            </div>` : ''}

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
        <div class="vq-chart-card__head tax-atlas-head">
          <div>
            <div class="vq-chart-card__title" id="tax-atlas-title">Virome Taxonomy Atlas</div>
            <div class="vq-chart-card__sub" id="tax-atlas-sub">Click any row or genome to inspect in Sequence Viewer · use ☰ at right of a row to choose which contig is drawn · × excludes the row from the figure</div>
          </div>
          <div class="tax-atlas-actions">
            <button class="vq-btn vq-btn--sm tax-restore-btn" type="button" id="tax-restore-hidden" hidden></button>
            <button class="vq-btn vq-btn--sm" type="button" id="tax-btn-svg" title="Export the entire figure as a publication-ready SVG vector">Export SVG</button>
            <button class="vq-btn vq-btn--sm" type="button" id="tax-btn-png" title="Export the entire figure as a high-resolution PNG image">Export PNG</button>
            <button class="vq-btn vq-btn--sm vq-btn--ghost" type="button" id="tax-btn-csv" title="Export displayed rows as CSV">CSV</button>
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

  el.querySelectorAll('#tax-orfmode [data-orfmode]').forEach(btn => {
    btn.addEventListener('click', () => {
      _st.orfMode = btn.dataset.orfmode;
      el.querySelectorAll('#tax-orfmode [data-orfmode]').forEach(b => b.classList.toggle('active', b === btn));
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
  bindSel('tax-minvq', 'minVq', Number);
  _wireMinLen();
  bindSel('tax-eve', 'eve');
  bindSel('tax-sort', 'sortBy');
  bindSel('tax-minsamples', 'minSamples', Number);
  bindSel('tax-limit', 'limit', Number);

  document.getElementById('tax-search')?.addEventListener('input', e => {
    _st.q = e.target.value.trim().toLowerCase();
    _rerender();
  });

  document.getElementById('tax-restore-hidden')?.addEventListener('click', () => {
    _st.hiddenIds.clear();
    _rerender();
  });

  document.getElementById('tax-reset')?.addEventListener('click', () => {
    _st.hierarchy = 'genome';
    _st.genome = 'all';
    _st.family = 'all';
    _st.minVq = 0;
    _st.minLen = 0;
    _st.eve = 'all';
    _st.sortBy = 'taxonomy';
    _st.minSamples = 1;
    _st.limit = 40;
    _st.q = '';
    _st.hiddenIds.clear();
    _st.picked.clear();
    const setVal = (id, val) => { const n = document.getElementById(id); if (n) n.value = String(val); };
    setVal('tax-hierarchy', 'genome');
    setVal('tax-genome', 'all');
    setVal('tax-family', 'all');
    setVal('tax-minvq', 0);
    setVal('tax-minlen', 0);
    _syncMinLenButtons();
    setVal('tax-eve', 'all');
    setVal('tax-sort', 'taxonomy');
    setVal('tax-minsamples', 1);
    setVal('tax-limit', 40);
    setVal('tax-search', '');
    _rerender();
  });

  // Direct Atlas header export buttons (full plot, excluding interactive × buttons)
  document.getElementById('tax-btn-svg')?.addEventListener('click', () => _exportTaxonomyPlot('svg'));
  document.getElementById('tax-btn-png')?.addEventListener('click', () => _exportTaxonomyPlot('png'));
  document.getElementById('tax-btn-csv')?.addEventListener('click', () =>
    VQ.downloadText(_buildCsv(_rowsCache), 'viralquest_taxonomy.csv'));

  // Section header Export menu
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
      } else {
        _exportTaxonomyPlot(fmt);
      }
    });
  });
}

// ── Min contig length stepper ──────────────────────────────────────────────
// Free numeric field (any whole number of nucleotides ≥ 0) with −/+ buttons
// that move in MINLEN_STEP increments, snapping to the step grid
// (1,234 → + → 2,000; − → 1,000). ↑/↓ in the field do the same.

function _parseMinLen(raw) {
  const n = Math.floor(Number(String(raw).replace(/[\s,._]/g, '')));
  return Number.isFinite(n) && n > 0 ? n : 0;
}

function _syncMinLenButtons() {
  const dec = document.querySelector('[data-minlen-step="-1"]');
  if (dec) dec.disabled = _st.minLen <= 0;
}

function _setMinLen(n, { rewrite = true } = {}) {
  const v = Math.max(0, Math.floor(n) || 0);
  const input = document.getElementById('tax-minlen');
  if (input && rewrite) input.value = String(v);
  const changed = v !== _st.minLen;
  _st.minLen = v;
  _syncMinLenButtons();
  if (changed) _rerender();
}

function _stepMinLen(dir) {
  const cur = _st.minLen;
  const next = dir > 0
    ? (Math.floor(cur / MINLEN_STEP) + 1) * MINLEN_STEP
    : (Math.ceil(cur / MINLEN_STEP) - 1) * MINLEN_STEP;
  _setMinLen(next);
}

function _wireMinLen() {
  const input = document.getElementById('tax-minlen');
  if (!input) return;
  document.querySelectorAll('[data-minlen-step]').forEach(btn =>
    btn.addEventListener('click', () => _stepMinLen(+btn.dataset.minlenStep)));
  let timer = null;
  // Typing applies after a short pause; the field is not rewritten so the cursor stays put.
  input.addEventListener('input', () => {
    clearTimeout(timer);
    timer = setTimeout(() => _setMinLen(_parseMinLen(input.value), { rewrite: false }), 350);
  });
  // Leaving the field / Enter commits at once and normalises what is shown (e.g. "" → 0).
  input.addEventListener('change', () => { clearTimeout(timer); _setMinLen(_parseMinLen(input.value)); });
  input.addEventListener('keydown', e => {
    if (e.key === 'ArrowUp' || e.key === 'ArrowDown') {
      e.preventDefault();
      clearTimeout(timer);
      _st.minLen = _parseMinLen(input.value);   // step from what is typed, even if not applied yet
      _stepMinLen(e.key === 'ArrowUp' ? 1 : -1);
    } else if (e.key === 'Enter') {
      clearTimeout(timer);
      _setMinLen(_parseMinLen(input.value));
    }
  });
  // A mouse wheel over a focused number field would silently change the filter.
  input.addEventListener('wheel', () => { if (document.activeElement === input) input.blur(); }, { passive: true });
  _syncMinLenButtons();
}

// ── Re-render orchestration ────────────────────────────────────────────────

function _syncFilterChrome(shown, totalMatching, totalAll) {
  const activeFlags = {
    hierarchy:  _st.hierarchy !== 'genome',
    genome:     _st.genome !== 'all',
    family:     _st.family !== 'all',
    minVq:      _st.minVq > 0,
    minLen:     _st.minLen > 0,
    eve:        _st.eve !== 'all',
    sortBy:     _st.sortBy !== 'taxonomy',
    minSamples: _st.minSamples !== 1,
    limit:      _st.limit !== 40,
    q:          Boolean(_st.q),
  };
  const nHidden = _st.hiddenIds.size;
  const nPicked = [..._st.picked.keys()].filter(k => k.startsWith(_st.groupBy + '::')).length;
  const nActive = Object.values(activeFlags).filter(Boolean).length + (nHidden > 0 ? 1 : 0) + (nPicked > 0 ? 1 : 0);
  Object.entries(activeFlags).forEach(([k, on]) => {
    const field = document.querySelector(`.tax-controls [data-tax-field="${k}"]`);
    if (field) field.classList.toggle('is-active', on);
  });
  const readout = document.getElementById('tax-readout');
  if (readout) {
    const unitName = { clusters: 'clusters', species: 'species', genus: 'genera', family: 'families', contigs: 'contigs' }[_st.groupBy] || 'rows';
    const trunc = shown < totalMatching ? ` (top ${shown} of ${totalMatching})` : '';
    const hidTxt = nHidden ? ` · ${nHidden} removed` : '';
    const pickTxt = nPicked ? ` · ${nPicked} custom contig${nPicked > 1 ? 's' : ''}` : '';
    readout.textContent = `${shown} / ${totalAll} ${unitName}${trunc}${hidTxt}${pickTxt}`;
    readout.classList.toggle('is-filtered', nActive > 0 || shown < totalAll);
  }
  const restoreBtn = document.getElementById('tax-restore-hidden');
  if (restoreBtn) {
    restoreBtn.hidden = nHidden === 0;
    if (nHidden > 0) restoreBtn.textContent = `Restore ${nHidden} removed`;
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
  const withSyn = rows.filter(r => _syntenyInfoForSeq(r.best).hasSynteny).length;
  const withDom = rows.filter(r => (r.best?.orfs || []).some(o => (o.domains || []).length > 0)).length;
  const sumQuant = _ctx.hasQuant
    ? rows.reduce((acc, r) => acc + (r.metricVal || 0), 0)
    : null;
  const metricLabel = _st.metric.toUpperCase();
  const unitLabel = { clusters: 'Clusters', species: 'Species', genus: 'Genera', family: 'Families', contigs: 'Contigs' }[_st.groupBy] || 'Rows';
  const annotSub = withSyn
    ? `${fmt(withSyn)} synteny · ${fmt(withDom)} HMM annotated`
    : `${fmt(withDom)}/${fmt(rows.length)} reps with HMM domains`;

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
      ? VQ.statChip(`Total ${metricLabel}`, _fmtQuant(sumQuant), '', annotSub)
      : VQ.statChip('Annotated Reps', `${fmt(Math.max(withSyn, withDom))}/${fmt(rows.length)}`, '', annotSub),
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
  _closeSeqPicker();
  // Measure before clearing, and hold the current height while the SVG is rebuilt:
  // otherwise the page collapses for a reflow and the browser clamps the scroll
  // position (e.g. jumping back up after removing a row with ×).
  const W_AVAIL = Math.max(wrap.clientWidth || 0, 1020);
  const prevScrollLeft = wrap.scrollLeft;
  if (wrap.offsetHeight) wrap.style.minHeight = wrap.offsetHeight + 'px';
  try {
    _drawAtlasInto(wrap, W_AVAIL);
  } finally {
    wrap.scrollLeft = prevScrollLeft;
    wrap.style.minHeight = '';
  }
}

function _drawAtlasInto(wrap, W_AVAIL) {
  wrap.innerHTML = '';

  const rows = _rowsCache;
  if (!rows.length) {
    wrap.innerHTML = '<div class="vq-empty">No taxa match the current filters.</div>';
    return;
  }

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
  const hasVisibleEve = rows.some(r => r.eve && r.eve.status !== 'none');
  const EVE_COL_W = hasVisibleEve ? 54 : 0;

  const xL1 = L1_LBL_W;
  const xL2 = xL1 + BAR_W + SANKEY_GAP1;
  const xL3 = showGenusCol ? (xL2 + BAR_W + SANKEY_GAP2) : xL2;
  const xEnd = xL3 + BAR_W;
  const xRowLbl = xEnd + 10;
  const xEveCol = xRowLbl + ROW_LBL_W + 6;

  // Center panel: Quantification + Best VQ-score
  const xQuantStart = xEveCol + EVE_COL_W + 12;
  let quantW = 0;
  let cellW = 0;
  const cellGap = 3;
  if (_ctx.hasQuant) {
    if (isMulti) {
      const nS = Math.max(1, samples.length);
      cellW = nS <= 4 ? 36 : nS <= 8 ? 26 : nS <= 16 ? 18 : 14;
      quantW = nS * cellW + (nS - 1) * cellGap;
    } else {
      quantW = 64; // single log-scaled heat tile with value inside
    }
  }
  const VQ_COL_W = 46;
  const xVq = _ctx.hasQuant ? (xQuantStart + quantW + 12) : xQuantStart;

  // Right panel: ORF & HMM domain architecture + interactive remove gutter
  const xOrfStart = xVq + VQ_COL_W + 20;
  const REMOVE_GUTTER = 50;   // contig picker (☰) + remove (×) buttons, excluded from exports
  const PAD_R = 14 + REMOVE_GUTTER;
  const orfW = Math.max(240, W_AVAIL - xOrfStart - PAD_R);
  const W = xOrfStart + orfW + PAD_R;
  const exportW = W - REMOVE_GUTTER;

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg tax-atlas-svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('data-export-w', exportW)
    .attr('data-export-h', H)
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
  if (hasVisibleEve) drawColHead(xEveCol + EVE_COL_W / 2, 'EVE', 'middle');
  const anyPicked = rows.some(r => r.picked);
  drawColHead(xVq + VQ_COL_W / 2, anyPicked ? 'VQ' : 'Best VQ', 'middle');
  drawColHead(xOrfStart, anyPicked ? 'Shown Contig ORF & Gene Architecture' : 'Best-VQ Contig ORF & Gene Architecture', 'start');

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

    // Dedicated EVE status pill badge when present on this row
    if (hasVisibleEve && r.eve && r.eve.status !== 'none') {
      const es = r.eve.status;
      const pillSpec = es === 'conflict'
        ? { txt: '⚠ EVE', bg: '#fef3c7', fg: '#9b4d09', bd: '#a855f7' }
        : es === 'eve'
          ? { txt: 'EVE', bg: '#f3e8ff', fg: '#6b21a8', bd: '#c084fc' }
          : { txt: 'EVE-p', bg: '#f5f3ff', fg: '#7c3aed', bd: '#ddd6fe' };
      const pw = Math.min(EVE_COL_W - 2, pillSpec.txt.length * 6.2 + 12);
      const ph = 17;
      const px = xEveCol + (EVE_COL_W - pw) / 2;
      const py = rr.ym - ph / 2;
      gRow.append('rect')
        .attr('x', px).attr('y', py)
        .attr('width', pw).attr('height', ph)
        .attr('rx', 8.5)
        .attr('fill', pillSpec.bg)
        .attr('stroke', pillSpec.bd)
        .attr('stroke-width', 1);
      gRow.append('text')
        .attr('x', px + pw / 2).attr('y', rr.ym + 3.4)
        .attr('text-anchor', 'middle')
        .attr('font-size', 9.2)
        .attr('font-weight', 700)
        .attr('fill', pillSpec.fg)
        .text(pillSpec.txt);
    }
  });

  // ── 2. QUANTIFICATION PANEL + BEST VQ-SCORE ──────────────────────────────
  const quantG = svg.append('g').attr('class', 'tax-quant');

  if (_ctx.hasQuant) {
    if (!isMulti) {
      // Single-sample: clean log-scaled heatmap tile with exact numeric value inside
      rowRects.forEach(rr => {
        const r = rr.row;
        const val = r.metricVal;
        const col = _quantColor(val);
        const isDark = val != null && val >= 45;
        const txtCol = (val == null || val <= 0) ? '#94a3b8' : (isDark ? '#ffffff' : '#0f172a');

        const gq = quantG.append('g')
          .on('mousemove', evt => VQ.tooltipShow(_quantTooltipSingle(r), evt))
          .on('mouseleave', VQ.tooltipHide);

        gq.append('rect')
          .attr('x', xQuantStart).attr('y', rr.y0 + 2)
          .attr('width', quantW).attr('height', ROW_H - 4)
          .attr('rx', 4)
          .attr('fill', col)
          .attr('stroke', 'rgba(15,23,42,0.10)').attr('stroke-width', 0.8);

        gq.append('text')
          .attr('x', xQuantStart + quantW / 2).attr('y', rr.ym + 3.8)
          .attr('text-anchor', 'middle')
          .attr('font-family', 'var(--vq-font-mono)')
          .attr('font-size', 10.5)
          .attr('font-weight', val > 0 ? 700 : 400)
          .attr('fill', txtCol)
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
    const sc = r.shownVq;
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

  // ── 3. ORF, SYNTENY GENE & HMM DOMAIN ARCHITECTURE (Best-VQ Contig) ──────
  const orfG = svg.append('g').attr('class', 'tax-orfs');
  const usableOrfW = orfW - 52; // leave right room for contig length tag (e.g. 186.2 kb)
  const gScale = _makeGenomeMapper(rows, usableOrfW, _st.scaleMode);

  // Subtle vertical axis-break guide behind rows when Smart kb break is active
  if (gScale.hasBreak) {
    const bx = xOrfStart + gScale.breakX;
    orfG.append('line')
      .attr('x1', bx).attr('x2', bx)
      .attr('y1', TOP_H - 4).attr('y2', TOP_H + BODY_H + 4)
      .attr('stroke', '#cbd5e1')
      .attr('stroke-width', 1)
      .attr('stroke-dasharray', '3,3');
    orfG.append('text')
      .attr('x', bx).attr('y', TOP_H - 14)
      .attr('text-anchor', 'middle')
      .attr('font-size', 9.5)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('fill', '#94a3b8')
      .text(`${_fmtKb(gScale.capLen)} //`);
  }

  rowRects.forEach(rr => {
    const r = rr.row;
    const seq = r.best;
    const seqLen = Math.max(1, seq?.length || 1);
    const trackEnd = gScale.mapNt(seqLen, seqLen);
    const cy = rr.ym - 2;
    const arrowH = Math.min(16, ROW_H - 16);
    const yTop = cy - arrowH / 2;
    const yBot = cy + arrowH / 2;

    const gSeq = orfG.append('g')
      .attr('cursor', 'pointer')
      .on('click', () => { if (r.jumpId) VQ.jumpToViewer(r.jumpId); });

    // Contig backbone line (with clean // break if contig extends past capLen)
    const exceedsCap = gScale.hasBreak && seqLen > gScale.capLen;
    if (exceedsCap) {
      const b0 = xOrfStart + gScale.breakX - 4;
      const b1 = xOrfStart + gScale.breakX + 4;
      gSeq.append('line')
        .attr('x1', xOrfStart).attr('x2', b0)
        .attr('y1', cy).attr('y2', cy)
        .attr('stroke', '#334155').attr('stroke-width', 1.4);
      gSeq.append('line')
        .attr('x1', b1).attr('x2', xOrfStart + trackEnd)
        .attr('y1', cy).attr('y2', cy)
        .attr('stroke', '#334155').attr('stroke-width', 1.4);
    } else {
      gSeq.append('line')
        .attr('x1', xOrfStart).attr('x2', xOrfStart + trackEnd)
        .attr('y1', cy).attr('y2', cy)
        .attr('stroke', '#334155').attr('stroke-width', 1.4);
    }

    // Resolve synteny genes + apply selected ORF decluttering mode (clean / annotated / all)
    const synInfo = _syntenyInfoForSeq(seq);
    const orfSel = _selectOrfsForDisplay(synInfo, _st.orfMode);
    const displayOrfs = orfSel.items;
    const dense = displayOrfs.length > 15;
    const minOrfPx = dense ? 1.6 : 3.8;
    const strokeW = dense ? 0.65 : 1.0;

    // Draw z-order: condensed/unannotated first, then HMM-annotated, then synteny-annotated on top
    const drawOrder = [...displayOrfs].sort((a, b) => {
      const pa = a.condensed ? -1 : ((a.synGene ? 2 : 0) + ((a.orf.domains || []).length ? 1 : 0));
      const pb = b.condensed ? -1 : ((b.synGene ? 2 : 0) + ((b.orf.domains || []).length ? 1 : 0));
      if (pa !== pb) return pa - pb;
      return (b.eNt - b.sNt) - (a.eNt - a.sNt);
    });

    // Collect candidate labels (synteny genes first, then HMM domains) so highest-value labels win
    const labelCandidates = [];

    drawOrder.forEach(item => {
      const { orf, sNt, eNt, synGene, rev, condensed } = item;
      const ox0 = xOrfStart + gScale.mapNt(sNt, seqLen);
      const ox1 = xOrfStart + gScale.mapNt(eNt, seqLen);
      const ox = ox0;
      const ow = Math.max(condensed ? 1.2 : minOrfPx, ox1 - ox0);
      const cat = _classifyOrf(orf, synGene);
      const sty = ORF_CAT[cat];

      const gOrf = gSeq.append('g')
        .on('mousemove', evt => {
          evt.stopPropagation();
          VQ.tooltipShow(_orfTooltip(r, seq, orf, cat, synGene), evt);
        })
        .on('mouseleave', VQ.tooltipHide);

      // Condensed unannotated hypothetical ORFs on dense genomes render as clean subtle ticks
      if (condensed) {
        const tickH = 5.5;
        gOrf.append('rect')
          .attr('x', ox).attr('y', cy - tickH / 2)
          .attr('width', ow).attr('height', tickH)
          .attr('rx', 1)
          .attr('fill', '#e2e8f0')
          .attr('stroke', '#cbd5e1')
          .attr('stroke-width', 0.45);
        return;
      }

      const tip = ow >= 5.5 ? Math.min(6, ow * 0.34) : 0;
      const pts = tip > 0
        ? (!rev
            ? `${ox},${yTop} ${ox + ow - tip},${yTop} ${ox + ow},${cy} ${ox + ow - tip},${yBot} ${ox},${yBot}`
            : `${ox + ow},${yTop} ${ox + tip},${yTop} ${ox},${cy} ${ox + tip},${yBot} ${ox + ow},${yBot}`)
        : `${ox},${yTop} ${ox + ow},${yTop} ${ox + ow},${yBot} ${ox},${yBot}`;

      gOrf.append('polygon')
        .attr('points', pts)
        .attr('fill', sty.fill)
        .attr('stroke', synGene && cat === 'other' ? '#334155' : sty.stroke)
        .attr('stroke-width', synGene ? Math.max(strokeW, 0.9) : strokeW);

      // Synteny gene label candidate (highest priority!)
      if (synGene && synGene.shortLabel && ROW_H >= 30 && ow >= 4) {
        labelCandidates.push({
          priority: 3,
          x: ox + ow / 2,
          text: synGene.shortLabel,
          isSynteny: true,
          span: ow,
        });
      }

      // Inner dark HMM domain blocks (just like Hel / RdRp / MTase in reference!)
      const doms = _collapseDomains(orf.domains || []);
      const orfAa = Math.max(1, orf.length_aa || Math.floor((eNt - sNt) / 3));
      const domPad = 2.5;
      const domH = Math.max(4, arrowH - domPad * 2);

      doms.forEach(dom => {
        const f0 = Math.max(0, Math.min(1, (dom.start - 1) / orfAa));
        const f1 = Math.max(f0, Math.min(1, dom.stop / orfAa));
        const dx = rev ? ox + ow * (1 - f1) : ox + ow * f0;
        const dw = Math.max(2.0, ow * (f1 - f0));
        const cx0 = Math.max(ox + 1.2, dx);
        const cx1 = Math.min(ox + ow - 1.2, dx + dw);
        if (cx1 > cx0) {
          gOrf.append('rect')
            .attr('x', cx0).attr('y', cy - domH / 2)
            .attr('width', cx1 - cx0).attr('height', domH)
            .attr('rx', 1.2)
            .attr('fill', sty.dom)
            .attr('opacity', 0.85);

          if (dom.shortLabel && ROW_H >= 30 && (cx1 - cx0) >= 8) {
            labelCandidates.push({
              priority: 1,
              x: (cx0 + cx1) / 2,
              text: dom.shortLabel,
              isSynteny: false,
              span: cx1 - cx0,
            });
          }
        }
      });
    });

    // Draw diagonal // axis-break slash cleanly on top of any giant genome backbone/ORF
    if (exceedsCap) {
      const bx = xOrfStart + gScale.breakX;
      gSeq.append('rect')
        .attr('x', bx - 4.5).attr('y', yTop - 2)
        .attr('width', 9).attr('height', arrowH + 4)
        .attr('fill', '#ffffff');
      gSeq.append('line')
        .attr('x1', bx - 4).attr('y1', yBot + 2)
        .attr('x2', bx - 0.5).attr('y2', yTop - 2)
        .attr('stroke', '#475569').attr('stroke-width', 1.3);
      gSeq.append('line')
        .attr('x1', bx + 0.5).attr('y1', yBot + 2)
        .attr('x2', bx + 4).attr('y2', yTop - 2)
        .attr('stroke', '#475569').attr('stroke-width', 1.3);
    }

    // Place non-overlapping gene / domain labels (synteny genes first, widest spans first)
    const placedLabels = [];
    labelCandidates
      .sort((a, b) => b.priority - a.priority || b.span - a.span)
      .forEach(cand => {
        const lw = cand.text.length * 5.2 + 5;
        const left = cand.x - lw / 2;
        const right = cand.x + lw / 2;
        if (left < xOrfStart - 4 || right > xOrfStart + usableOrfW + 4) return;
        const collides = placedLabels.some(([a, b]) => !(right < a || left > b));
        if (!collides) {
          placedLabels.push([left, right]);
          gSeq.append('text')
            .attr('x', cand.x).attr('y', yBot + 9.5)
            .attr('text-anchor', 'middle')
            .attr('font-size', cand.isSynteny ? 8.9 : 8.6)
            .attr('font-weight', cand.isSynteny ? 600 : 400)
            .attr('font-style', cand.isSynteny ? 'normal' : 'italic')
            .attr('fill', cand.isSynteny ? '#1e293b' : '#475569')
            .attr('pointer-events', 'none')
            .text(cand.text);
        }
      });

    // Subtle length readout to the right of the contig backbone
    const lenTxt = _fmtKb(seqLen);
    gSeq.append('text')
      .attr('x', xOrfStart + trackEnd + 6).attr('y', cy + 3.5)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('font-size', 9.5)
      .attr('font-weight', exceedsCap ? 700 : 400)
      .attr('fill', exceedsCap ? '#334155' : '#64748b')
      .text(lenTxt);

    // Interactive per-row contig picker (☰) — only when the row groups several contigs
    if (r.members.length > 1) {
      const pxBtn = W - 40;
      const gPick = svg.append('g')
        .attr('class', 'tax-row-pick tax-export-hide' + (r.picked ? ' is-picked' : ''))
        .attr('cursor', 'pointer')
        .on('click', evt => {
          evt.stopPropagation();
          VQ.tooltipHide();
          _openSeqPicker(r, evt);
        })
        .on('mousemove', evt => VQ.tooltipShow(
          `<div class="vq-tooltip__title">Choose contig to display</div>
           <div class="vq-tooltip__row"><span class="vq-tooltip__key">Item</span><span>${VQ.esc(r.shortLabel)}</span></div>
           <div class="vq-tooltip__row"><span class="vq-tooltip__key">Showing</span><span>${VQ.esc(r.best.id)}${r.picked ? ' (manual)' : ' (best VQ)'}</span></div>
           <div class="vq-tooltip__hint">Click to list the ${r.members.length} contigs of this row</div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
      gPick.append('circle')
        .attr('cx', pxBtn).attr('cy', rr.ym).attr('r', 8.5)
        .attr('fill', r.picked ? '#dbeafe' : '#f8fafc')
        .attr('stroke', r.picked ? '#3b82f6' : '#cbd5e1').attr('stroke-width', 1);
      [-3, 0, 3].forEach(dy => gPick.append('line')
        .attr('x1', pxBtn - 3.5).attr('y1', rr.ym + dy).attr('x2', pxBtn + 3.5).attr('y2', rr.ym + dy)
        .attr('stroke', r.picked ? '#1d4ed8' : '#64748b').attr('stroke-width', 1.3).attr('stroke-linecap', 'round'));
    }

    // Interactive per-row remove (×) button — hidden automatically on SVG/PNG export
    const rxBtn = W - 16;
    const gRem = svg.append('g')
      .attr('class', 'tax-row-remove tax-export-hide')
      .attr('cursor', 'pointer')
      .on('click', evt => {
        evt.stopPropagation();
        VQ.tooltipHide();
        _st.hiddenIds.add(r.id);
        _rerender();
      })
      .on('mousemove', evt => VQ.tooltipShow(
        `<div class="vq-tooltip__title">Remove from plot</div>
         <div class="vq-tooltip__row"><span class="vq-tooltip__key">Item</span><span>${VQ.esc(r.shortLabel)}</span></div>
         <div class="vq-tooltip__hint">Click to hide this row (reversible via Restore)</div>`, evt))
      .on('mouseleave', VQ.tooltipHide);

    gRem.append('circle')
      .attr('cx', rxBtn).attr('cy', rr.ym).attr('r', 8.5)
      .attr('fill', '#f8fafc').attr('stroke', '#cbd5e1').attr('stroke-width', 1);
    gRem.append('line')
      .attr('x1', rxBtn - 3).attr('y1', rr.ym - 3).attr('x2', rxBtn + 3).attr('y2', rr.ym + 3)
      .attr('stroke', '#64748b').attr('stroke-width', 1.5).attr('stroke-linecap', 'round');
    gRem.append('line')
      .attr('x1', rxBtn + 3).attr('y1', rr.ym - 3).attr('x2', rxBtn - 3).attr('y2', rr.ym + 3)
      .attr('stroke', '#64748b').attr('stroke-width', 1.5).attr('stroke-linecap', 'round');
  });

  // ── 4. BOTTOM LEGEND STRIP (Self-contained for SVG/PNG export!) ──────────
  const legY = TOP_H + BODY_H + 18;
  const legG = svg.append('g').attr('class', 'tax-legend');

  legG.append('line')
    .attr('x1', xL1).attr('x2', exportW - 14)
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

  // Right legend: Scale bar aligned to the ORF track
  if (_st.scaleMode !== 'fit') {
    const refCap = gScale.hasBreak ? gScale.capLen : gScale.maxLen;
    const refPxW = gScale.hasBreak ? gScale.linearW : usableOrfW;
    const niceKb = _niceScaleKb(refCap);
    const sbW = Math.max(16, (niceKb * 1000 / refCap) * refPxW);
    const rx = xOrfStart;
    legG.append('line')
      .attr('x1', rx).attr('x2', rx + sbW)
      .attr('y1', legY + 9).attr('y2', legY + 9)
      .attr('stroke', '#0f172a').attr('stroke-width', 2);
    legG.append('line').attr('x1', rx).attr('x2', rx).attr('y1', legY + 5).attr('y2', legY + 13).attr('stroke', '#0f172a').attr('stroke-width', 1.2);
    legG.append('line').attr('x1', rx + sbW).attr('x2', rx + sbW).attr('y1', legY + 5).attr('y2', legY + 13).attr('stroke', '#0f172a').attr('stroke-width', 1.2);
    const sbLbl = (niceKb >= 1 ? `${niceKb} kb` : `${Math.round(niceKb * 1000)} nt`)
      + (gScale.hasBreak ? `  ·  // compressed >${_fmtKb(gScale.capLen)} (max ${_fmtKb(gScale.maxLen)})` : '');
    legG.append('text')
      .attr('x', rx + sbW + 8).attr('y', legY + 13)
      .attr('text-anchor', 'start')
      .attr('font-size', 10.2).attr('font-family', 'var(--vq-font-mono)').attr('font-weight', 600).attr('fill', '#334155')
      .text(sbLbl);
  } else {
    legG.append('text')
      .attr('x', xOrfStart).attr('y', legY + 13)
      .attr('font-size', 10.2).attr('font-family', 'var(--vq-font-mono)').attr('fill', '#64748b')
      .text('Normalized width (0–100% of each contig)');
  }

  // Bottom row: ORF functional classes + HMM domain + Synteny label key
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
  legG.append('rect')
    .attr('x', orfLegX).attr('y', orfLegY + 2)
    .attr('width', 13).attr('height', 8).attr('rx', 1.5)
    .attr('fill', '#524b7d');
  legG.append('text')
    .attr('x', orfLegX + 17).attr('y', orfLegY + 10)
    .attr('font-size', 10.5).attr('fill', '#475569')
    .text('HMM domain');
  orfLegX += 17 + 72 + 14;
  legG.append('text')
    .attr('x', orfLegX).attr('y', orfLegY + 10)
    .attr('font-size', 10.2).attr('font-weight', 600).attr('fill', '#1e293b')
    .text('Gene');
  legG.append('text')
    .attr('x', orfLegX + 30).attr('y', orfLegY + 10)
    .attr('font-size', 10.2).attr('fill', '#64748b')
    .text('= synteny · ');
  legG.append('text')
    .attr('x', orfLegX + 91).attr('y', orfLegY + 10)
    .attr('font-size', 10.2).attr('font-style', 'italic').attr('fill', '#475569')
    .text('Motif');
  legG.append('text')
    .attr('x', orfLegX + 120).attr('y', orfLegY + 10)
    .attr('font-size', 10.2).attr('fill', '#64748b')
    .text('= HMM');
  if (hasVisibleEve) {
    const ex = orfLegX + 168;
    legG.append('rect')
      .attr('x', ex).attr('y', orfLegY - 1).attr('width', 28).attr('height', 14).attr('rx', 7)
      .attr('fill', '#f3e8ff').attr('stroke', '#c084fc').attr('stroke-width', 0.9);
    legG.append('text')
      .attr('x', ex + 14).attr('y', orfLegY + 9.2).attr('text-anchor', 'middle')
      .attr('font-size', 8.8).attr('font-weight', 700).attr('fill', '#6b21a8')
      .text('EVE');
    legG.append('text')
      .attr('x', ex + 33).attr('y', orfLegY + 10)
      .attr('font-size', 10.2).attr('fill', '#64748b')
      .text('= host-integrated hit');
  }

  wrap.appendChild(svg.node());
}

// ── ORF display decluttering (Clean / Annotated / All) ─────────────────────

function _selectOrfsForDisplay(synInfo, mode) {
  const all = synInfo.displayOrfs || [];
  if (!all.length) return { items: [], nCondensed: 0 };

  if (mode === 'all') {
    return { items: all.map(it => ({ ...it, condensed: false })), nCondensed: 0 };
  }

  const annotated = all.filter(it => it.synGene || (it.orf.domains || []).length > 0);
  if (mode === 'annotated') {
    if (annotated.length) {
      return { items: annotated.map(it => ({ ...it, condensed: false })), nCondensed: 0 };
    }
    // Never leave a contig track completely blank if it has ORFs without annotations
    const longest = [...all].sort((a, b) => (b.eNt - b.sNt) - (a.eNt - a.sNt))[0];
    return { items: longest ? [{ ...longest, condensed: false }] : [], nCondensed: 0 };
  }

  // 'clean' (default): greedy non-overlapping dominant ORF decluttering.
  // 1) Always keep synteny & HMM annotated ORFs.
  // 2) Add longest remaining unannotated ORFs that don't overlap >35% with any kept ORF.
  const kept = [...annotated];
  const unannotated = all
    .filter(it => !it.synGene && !(it.orf.domains || []).length)
    .sort((a, b) => (b.eNt - b.sNt) - (a.eNt - a.sNt));

  unannotated.forEach(cand => {
    const clen = Math.max(1, cand.eNt - cand.sNt);
    const overlaps = kept.some(k => {
      const ov = Math.min(cand.eNt, k.eNt) - Math.max(cand.sNt, k.sNt);
      return ov > 0 && ov / Math.min(clen, Math.max(1, k.eNt - k.sNt)) > 0.35;
    });
    if (!overlaps) kept.push(cand);
  });

  // 3) On ORF-rich / large genomes (>12 decluttered ORFs with annotated genes),
  //    condense unannotated hypothetical ORFs into clean subtle backbone ticks.
  const condenseHyp = kept.length > 12 && annotated.length > 0;
  let nCondensed = 0;
  const items = kept.map(it => {
    const isAnnot = Boolean(it.synGene || (it.orf.domains || []).length);
    const condensed = condenseHyp && !isAnnot;
    if (condensed) nCondensed += 1;
    return { ...it, condensed };
  });
  return { items, nCondensed };
}

// ── Full-plot SVG / PNG export (complete viewBox, strips UI × buttons) ─────

function _exportTaxonomyPlot(fmt) {
  const svgEl = document.querySelector('#tax-atlas-wrap svg');
  if (!svgEl) return;

  const exportW = +(svgEl.getAttribute('data-export-w') || svgEl.getAttribute('width') || 1100);
  const exportH = +(svgEl.getAttribute('data-export-h') || svgEl.getAttribute('height') || 500);

  const clone = svgEl.cloneNode(true);
  clone.querySelectorAll('.tax-export-hide').forEach(n => n.remove());
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  clone.setAttribute('viewBox', `0 0 ${exportW} ${exportH}`);
  clone.setAttribute('width', String(exportW));
  clone.setAttribute('height', String(exportH));
  clone.removeAttribute('style');

  // Solid crisp white background for standalone viewers & publication export
  const bg = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
  bg.setAttribute('x', '0');
  bg.setAttribute('y', '0');
  bg.setAttribute('width', String(exportW));
  bg.setAttribute('height', String(exportH));
  bg.setAttribute('fill', '#ffffff');
  clone.insertBefore(bg, clone.firstChild);

  // Resolve CSS font custom properties so external tools (Illustrator/Inkscape/Canvas) render cleanly
  const cs = getComputedStyle(document.documentElement);
  const monoFont = (cs.getPropertyValue('--vq-font-mono') || '').trim() || "'JetBrains Mono', ui-monospace, monospace";
  const sansFont = (cs.getPropertyValue('--vq-font') || '').trim() || "Manrope, -apple-system, BlinkMacSystemFont, sans-serif";
  clone.setAttribute('font-family', sansFont);

  let svgStr = new XMLSerializer().serializeToString(clone);
  svgStr = svgStr
    .replace(/var\(--vq-font-mono\)/g, monoFont.replace(/"/g, "'"))
    .replace(/var\(--vq-font\)/g, sansFont.replace(/"/g, "'"));

  const triggerDownload = (href, filename) => {
    const a = document.createElement('a');
    a.href = href;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
  };

  if (fmt === 'svg') {
    const blob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    triggerDownload(url, 'viralquest_taxonomy_atlas.svg');
    setTimeout(() => URL.revokeObjectURL(url), 4000);
    return;
  }

  // Hi-DPI 2x PNG covering the ENTIRE plot dimensions (no viewport clipping)
  const scale = 2;
  const blob = new Blob([svgStr], { type: 'image/svg+xml;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const img = new Image();
  img.onload = () => {
    const canvas = document.createElement('canvas');
    canvas.width = Math.round(exportW * scale);
    canvas.height = Math.round(exportH * scale);
    const ctx = canvas.getContext('2d');
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.scale(scale, scale);
    ctx.drawImage(img, 0, 0, exportW, exportH);
    URL.revokeObjectURL(url);
    triggerDownload(canvas.toDataURL('image/png'), 'viralquest_taxonomy_atlas.png');
  };
  img.onerror = () => {
    URL.revokeObjectURL(url);
    console.error('Taxonomy PNG export failed');
  };
  img.src = url;
}

// ── Synteny gene resolution & large-genome coordinate mapper ───────────────

function _syntenyInfoForSeq(seq) {
  if (!seq) return { hasSynteny: false, displayOrfs: [], geneProducts: [] };
  const seqLen = Math.max(1, seq.length || 1);
  const syn = (seq.general_synteny && (seq.general_synteny.hits || []).length)
    ? seq.general_synteny
    : (seq.synteny && (seq.synteny.hits || []).length ? seq.synteny : null);

  const rawOrfs = (seq.orfs || [])
    .filter(o => o.start_position != null && o.stop_position != null)
    .map(o => {
      const sNt = Math.max(0, Math.min(seqLen, (+o.start_position || 1) - 1));
      const eNt = Math.max(sNt + 1, Math.min(seqLen, +o.stop_position || seqLen));
      const rev = o.strand === '-' || (o.frame != null && o.frame < 0);
      return { orf: o, sNt, eNt, rev, synGene: null };
    });

  if (!syn) {
    return { hasSynteny: false, displayOrfs: rawOrfs, geneProducts: [] };
  }

  const ref = _ctx.syntenyRefs[syn.reference] || null;
  const cdsList = (ref && ref.cds) || [];
  const orfByName = new Map(rawOrfs.map(it => [it.orf.name, it]));
  const geneProducts = [];

  (syn.hits || []).forEach(hit => {
    const cds = (hit.cds_index != null && cdsList[hit.cds_index]) ? cdsList[hit.cds_index] : null;
    const product = (cds && cds.product) || hit.product || '';
    const geneInfo = {
      product,
      shortLabel: _shortSyntenyLabel(product),
      reference: syn.reference || '',
      organism: (ref && ref.organism) || '',
      proteinId: (cds && cds.protein_id) || '',
      pident: hit.pident,
      qCov: hit.q_cov,
      sCov: hit.s_cov,
      bitScore: hit.bit_score || 0,
    };
    if (product && !_UNINFORMATIVE_PROD_RE.test(product) && !/^\d+$/.test(product.trim())) {
      if (!geneProducts.includes(product)) geneProducts.push(product);
    }

    // 1) Exact match by ORF name
    let target = hit.orf_name ? orfByName.get(hit.orf_name) : null;
    // 2) Fallback by coordinate overlap with hit.orf_nt
    if (!target && Array.isArray(hit.orf_nt) && hit.orf_nt.length === 2) {
      const hs = Math.min(hit.orf_nt[0], hit.orf_nt[1]);
      const he = Math.max(hit.orf_nt[0], hit.orf_nt[1]);
      let bestOv = 0;
      rawOrfs.forEach(it => {
        const ov = Math.min(he, it.eNt) - Math.max(hs, it.sNt);
        if (ov > bestOv) { bestOv = ov; target = it; }
      });
      // 3) Synthesize a lightweight ORF entry if the hit wasn't in seq.orfs
      if (!target && he > hs) {
        const strand = hit.orf_name && hit.orf_name.endsWith('-') ? '-' : '+';
        const synth = {
          orf: {
            name: hit.orf_name || `synteny_${hs}_${he}`,
            start_position: hs + 1,
            stop_position: he,
            strand,
            length_aa: Math.floor((he - hs) / 3),
            domains: [],
          },
          sNt: Math.max(0, hs),
          eNt: Math.min(seqLen, he),
          rev: strand === '-',
          synGene: null,
        };
        rawOrfs.push(synth);
        target = synth;
      }
    }
    if (target) {
      if (!target.synGene || geneInfo.bitScore > target.synGene.bitScore) {
        target.synGene = geneInfo;
      }
    }
  });

  // Suppress unannotated shadow ORFs that heavily overlap (>55%) a synteny-confirmed gene
  const synItems = rawOrfs.filter(it => it.synGene);
  const displayOrfs = rawOrfs.filter(it => {
    if (it.synGene || (it.orf.domains || []).length > 0) return true;
    const len = Math.max(1, it.eNt - it.sNt);
    return !synItems.some(si => {
      const ov = Math.min(it.eNt, si.eNt) - Math.max(it.sNt, si.sNt);
      return ov > 0 && ov / Math.min(len, Math.max(1, si.eNt - si.sNt)) > 0.55;
    });
  });

  return { hasSynteny: synItems.length > 0, displayOrfs, geneProducts };
}

function _niceCapNt(valNt) {
  const kb = valNt / 1000;
  const stops = [5, 10, 15, 20, 25, 30, 40, 50];
  for (const s of stops) {
    if (s >= kb) return s * 1000;
  }
  return Math.ceil(kb / 10) * 10000;
}

function _makeGenomeMapper(rows, usableW, scaleMode) {
  const lens = rows.map(r => Math.max(1, r.best?.length || 1)).sort((a, b) => a - b);
  const maxLen = Math.max(500, lens[lens.length - 1] || 500);

  if (scaleMode === 'fit') {
    return {
      hasBreak: false, capLen: maxLen, maxLen, linearW: usableW, breakX: 0,
      mapNt: (nt, seqLen) => (Math.max(0, Math.min(seqLen, nt)) / Math.max(1, seqLen)) * usableW,
    };
  }

  // Detect mixed normal + giant genomes for Smart kb mode
  const p80 = lens[Math.min(lens.length - 1, Math.floor(lens.length * 0.80))] || maxLen;
  const shouldBreak = scaleMode === 'smart' && lens.length >= 3 && maxLen > 25000 && maxLen > p80 * 2.5;

  if (!shouldBreak) {
    return {
      hasBreak: false, capLen: maxLen, maxLen, linearW: usableW, breakX: 0,
      mapNt: (nt) => (Math.max(0, nt) / maxLen) * usableW,
    };
  }

  const capLen = Math.min(maxLen * 0.45, _niceCapNt(Math.max(p80 * 1.15, 10000)));
  const breakGap = 12;
  const linearW = Math.round((usableW - breakGap) * 0.68);
  const compW = usableW - linearW - breakGap;
  const breakX = linearW + breakGap / 2;
  const logDen = Math.log10(maxLen / capLen);

  return {
    hasBreak: true,
    capLen,
    maxLen,
    linearW,
    breakX,
    mapNt: (nt) => {
      const clamped = Math.max(0, nt);
      if (clamped <= capLen) {
        return (clamped / capLen) * linearW;
      }
      const frac = logDen > 0 ? Math.log10(clamped / capLen) / logDen : 1;
      return linearW + breakGap + Math.min(1, frac) * compW;
    },
  };
}

function _fmtKb(nt) {
  if (nt >= 100000) return (nt / 1000).toFixed(0) + ' kb';
  if (nt >= 1000) return (nt / 1000).toFixed(1) + ' kb';
  return nt + ' nt';
}

function _niceScaleKb(maxLenNt) {
  const target = (maxLenNt / 1000) * 0.24;
  const steps = [0.25, 0.5, 1, 2, 5, 10, 20, 50, 100, 200];
  let best = steps[0];
  for (const s of steps) {
    if (s <= target * 1.45) best = s;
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
  const synInfo = _syntenyInfoForSeq(seq);
  const synSummary = synInfo.geneProducts.length
    ? synInfo.geneProducts.slice(0, 5).join(', ') + (synInfo.geneProducts.length > 5 ? ` (+${synInfo.geneProducts.length - 5} more)` : '')
    : '';
  const eveText = r.eve && r.eve.status !== 'none'
    ? (r.eve.status === 'conflict'
        ? `⚠ Conflict (${r.eve.nEve}/${r.nContigs} EVE · ${r.eve.nExo} exogenous)`
        : `${r.eve.status === 'eve' ? 'EVE' : 'EVE-partial'} (${r.eve.nEve}/${r.nContigs}${r.eve.host ? ` · ${r.eve.host}` : ''})`)
    : '';
  return `
    <div class="vq-tooltip__title">${esc(r.label)}</div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Taxonomy</span><span>${esc(r.tax.genome)} · ${esc(r.tax.family)} · ${esc(r.tax.genus)}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Contigs</span><span>${r.nContigs}${_ctx.multi ? ` across ${r.quant.nSamples} sample${r.quant.nSamples > 1 ? 's' : ''}` : ''}</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ-score</span><span>${r.bestVq != null ? r.bestVq : '—'}</span></div>
    ${eveText ? `<div class="vq-tooltip__row"><span class="vq-tooltip__key">EVE status</span><span>${esc(eveText)}</span></div>` : ''}
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">${r.picked ? 'Shown contig' : 'Best contig'}</span><span>${esc(seq.id)} (${VQ.fmtNum(seq.length)} nt · ${(seq.orfs || []).length} ORFs${r.picked ? ` · VQ ${r.shownVq != null ? r.shownVq : '—'} · manual pick` : ''})</span></div>
    ${synSummary ? `<div class="vq-tooltip__row"><span class="vq-tooltip__key">Synteny genes</span><span>${esc(synSummary)}</span></div>` : ''}
    ${_ctx.hasQuant ? `<div class="vq-tooltip__row"><span class="vq-tooltip__key">${_st.metric.toUpperCase()}</span><span>${_fmtQuant(r.metricVal)}</span></div>` : ''}
    <div class="vq-tooltip__hint">Click to inspect the ${r.picked ? 'shown' : 'best-VQ'} contig in Sequence Viewer</div>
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

function _orfTooltip(r, seq, orf, cat, synGene) {
  const esc = VQ.esc;
  const doms = _collapseDomains(orf.domains || []);
  const synHtml = synGene
    ? `<div class="vq-tooltip__row"><span class="vq-tooltip__key">Synteny gene</span><span>${esc(synGene.product || 'matched CDS')}${synGene.pident != null ? ` (${Number(synGene.pident).toFixed(1)}% id)` : ''}</span></div>
       ${synGene.reference ? `<div class="vq-tooltip__row"><span class="vq-tooltip__key">Reference</span><span>${esc(synGene.reference)}${synGene.organism ? ` · ${esc(synGene.organism)}` : ''}</span></div>` : ''}`
    : '';
  const domHtml = doms.length
    ? doms.slice(0, 4).map(d =>
        `<div class="vq-tooltip__row"><span class="vq-tooltip__key">${esc(d.database || 'HMM')}</span><span>${esc(d.description || d.target || '—')} (${d.start}–${d.stop} aa)</span></div>`
      ).join('')
    : (!synGene ? '<div class="vq-tooltip__row"><span class="vq-tooltip__key">Annotation</span><span>Hypothetical / unannotated</span></div>' : '');
  const titleTag = synGene && synGene.shortLabel
    ? `${synGene.shortLabel} (${ORF_CAT[cat].label})`
    : `${ORF_CAT[cat].label} ORF`;
  return `
    <div class="vq-tooltip__title">${esc(seq.id)} · ${esc(titleTag)}</div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Coords</span><span>${VQ.fmtNum(orf.start_position)}–${VQ.fmtNum(orf.stop_position)} nt (${orf.strand || '+'}, ${orf.length_aa || '?'} aa)</span></div>
    <div class="vq-tooltip__row"><span class="vq-tooltip__key">Best VQ</span><span>${r.bestVq != null ? r.bestVq : '—'}</span></div>
    ${synHtml}
    ${domHtml}
    <div class="vq-tooltip__hint">Click to inspect contig in Sequence Viewer</div>
  `;
}

// ── CSV Export ─────────────────────────────────────────────────────────────

function _buildCsv(rows) {
  const q = v => `"${String(v ?? '').replace(/"/g, '""')}"`;
  const baseCols = ['group', 'genome_class', 'phylum', 'order', 'family', 'genus', 'species', 'n_contigs', 'best_vq_score', 'eve_status', 'n_eve_members', 'best_contig_id', 'best_contig_length_nt', 'n_orfs', 'n_hmm_domains', 'synteny_genes', 'contig_selection'];
  const quantCols = _ctx.multi
    ? _ctx.samples.map(s => `${s.name}_${_st.metric}`)
    : ['rpm', 'tpm', 'reads'];
  const lines = [[...baseCols, ...quantCols].join(',')];

  rows.forEach(r => {
    const seq = r.best;
    const nOrfs = (seq?.orfs || []).length;
    const nDoms = (seq?.orfs || []).reduce((acc, o) => acc + (o.domains || []).length, 0);
    const synGenes = _syntenyInfoForSeq(seq).geneProducts.join('; ');
    const base = [
      r.label, r.tax.genome, r.tax.phylum, r.tax.order, r.tax.family, r.tax.genus, r.tax.species,
      r.nContigs, r.bestVq ?? '', r.eve ? r.eve.status : 'none', r.eve ? r.eve.nEve : 0,
      seq?.id || '', seq?.length || '', nOrfs, nDoms, synGenes, r.picked ? 'manual' : 'best_vq',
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

// ── Contig picker popover (☰ button of each row) ───────────────────────────

let _picker = null;   // { el, onDoc, onKey }

function _closeSeqPicker() {
  if (!_picker) return;
  document.removeEventListener('mousedown', _picker.onDoc, true);
  document.removeEventListener('keydown', _picker.onKey, true);
  _picker.el.remove();
  _picker = null;
}

function _openSeqPicker(r, evt) {
  _closeSeqPicker();
  const esc = VQ.esc;
  const showSpecies = _st.groupBy !== 'species' && _st.groupBy !== 'contigs';
  const autoKey = _seqKey(r.autoBest);
  const shownKey = _seqKey(r.best);
  const items = r.members.map(s => ({ s, key: _seqKey(s), vq: _vqScore(s), len: +s.length || 0 }))
    .sort((a, b) => (b.vq ?? -1) - (a.vq ?? -1) || b.len - a.len || String(a.s.id).localeCompare(String(b.s.id)));

  const el = document.createElement('div');
  el.className = 'tax-pick';
  el.setAttribute('role', 'dialog');
  el.setAttribute('aria-label', `Choose contig for ${r.shortLabel}`);
  el.innerHTML = `
    <div class="tax-pick__head">
      <div>
        <div class="tax-pick__title">Choose contig to display</div>
        <div class="tax-pick__sub">${esc(r.label)} · ${items.length} contigs</div>
      </div>
      <button class="tax-pick__close" type="button" aria-label="Close">×</button>
    </div>
    ${items.length > 8 ? '<input class="vq-input vq-input--sm tax-pick__search" type="search" placeholder="Filter contigs…" aria-label="Filter contigs">' : ''}
    <div class="tax-pick__list">
      <table class="vq-table tax-pick__table">
        <thead><tr>
          <th scope="col">Contig</th>
          ${_ctx.multi ? '<th scope="col">Sample</th>' : ''}
          <th scope="col" class="vq-vt-num">Length (nt)</th>
          <th scope="col" class="vq-vt-num">VQ-score</th>
        </tr></thead>
        <tbody>
          ${items.map(it => {
            const sp = showSpecies ? _seqTaxonomy(it.s).species : '';
            const pal = _vqBadgeColors(it.vq);
            return `
            <tr data-key="${esc(it.key)}" tabindex="0" class="${it.key === shownKey ? 'is-current' : ''}"
                data-hay="${esc(`${it.s.id} ${it.s.sample || ''} ${sp}`.toLowerCase())}">
              <td>
                <span class="tax-pick__id">${esc(it.s.id)}</span>
                ${it.key === autoKey ? '<span class="tax-pick__tag">best VQ</span>' : ''}
                ${it.key === shownKey ? '<span class="tax-pick__tag tax-pick__tag--on">shown</span>' : ''}
                ${sp && sp !== 'Unclassified' ? `<div class="tax-pick__sp">${esc(sp)}</div>` : ''}
              </td>
              ${_ctx.multi ? `<td>${esc(it.s.sample || '—')}</td>` : ''}
              <td class="vq-vt-num">${it.len ? it.len.toLocaleString() : '—'}</td>
              <td class="vq-vt-num"><span class="tax-pick__vq" style="background:${pal.bg};border-color:${pal.bd};color:${pal.fg}">${it.vq != null ? it.vq : '—'}</span></td>
            </tr>`;
          }).join('')}
        </tbody>
      </table>
    </div>
    <div class="tax-pick__foot">
      <span>Click a contig to draw it in the figure</span>
      <button class="vq-btn vq-btn--sm vq-btn--ghost tax-pick__auto" type="button" ${r.picked ? '' : 'disabled'}>Reset to best VQ</button>
    </div>`;
  document.body.appendChild(el);

  // Position next to the clicked button, clamped to the viewport (page coordinates).
  const pw = el.offsetWidth, ph = el.offsetHeight;
  const vw = document.documentElement.clientWidth, vh = window.innerHeight;
  let left = evt.clientX - pw - 12;
  if (left < 8) left = Math.min(vw - pw - 8, evt.clientX + 12);
  let top = evt.clientY - 24;
  if (top + ph > vh - 8) top = Math.max(8, vh - ph - 8);
  el.style.left = (Math.max(8, left) + window.scrollX) + 'px';
  el.style.top  = (Math.max(8, top) + window.scrollY) + 'px';

  const choose = key => {
    const k = _pickKey(r.id);
    if (!key || key === autoKey) _st.picked.delete(k); else _st.picked.set(k, key);
    _closeSeqPicker();
    _rerender();
  };
  el.querySelectorAll('tbody tr[data-key]').forEach(tr => {
    tr.addEventListener('click', () => choose(tr.dataset.key));
    tr.addEventListener('keydown', e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); choose(tr.dataset.key); } });
  });
  el.querySelector('.tax-pick__auto')?.addEventListener('click', () => choose(null));
  el.querySelector('.tax-pick__close')?.addEventListener('click', _closeSeqPicker);
  const search = el.querySelector('.tax-pick__search');
  search?.addEventListener('input', () => {
    const q = search.value.trim().toLowerCase();
    el.querySelectorAll('tbody tr[data-key]').forEach(tr => { tr.hidden = Boolean(q) && !tr.dataset.hay.includes(q); });
  });

  const onDoc = e => { if (!el.contains(e.target)) _closeSeqPicker(); };
  const onKey = e => { if (e.key === 'Escape') _closeSeqPicker(); };
  document.addEventListener('mousedown', onDoc, true);
  document.addEventListener('keydown', onKey, true);
  _picker = { el, onDoc, onKey };
  (search || el.querySelector('tr.is-current') || el.querySelector('tbody tr'))?.focus({ preventScroll: true });
  el.querySelector('tr.is-current')?.scrollIntoView({ block: 'nearest' });
}

window.vqInitTaxonomy = vqInitTaxonomy;
})();
