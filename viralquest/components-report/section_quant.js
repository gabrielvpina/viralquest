/* This file's private helpers live in an IIFE so they don't collide across sections. */
// __VQ_WRAPPED__
(function () {
'use strict';

/* ============================================================
   section_quant.js — Section 4: RNA Quantification
   Three steps, from the whole dataset down to one virus:
     1 · Libraries — depth, mapping rate and viral load of each library
         (are the samples comparable?).
     2 · Abundance landscape — every virus × every sample heatmap; a row
         click (or Enter) makes it the target of step 3.
     3 · One virus in detail — pick a species, family or cross-sample
         cluster; every card describes that target only: its load in each
         sample (low-support detections, < _LOW_READS reads, flagged), its
         share of the sample's virome, its level against the host
         housekeeping baseline, what it is made of, its contigs (depth and
         breadth of coverage) and the viruses that co-occur with it.  A
         sticky bar keeps the target in view while these cards scroll.

   Metrics.  Each sample's Salmon index holds that sample's own contigs
   (plus the housekeeping panels / transcriptome), so TPM shares a
   denominator only within one sample.  Across samples the tab defaults
   to reads per million input reads (RPM, from NumReads and the library
   size) and offers TPM relative to the sample's housekeeping median
   (× HK) — both comparable between samples.  Raw TPM stays available,
   flagged as within-sample only.

   Fragments of one virus are summed per sample: Salmon splits reads
   between near-identical contigs, so their counts are parts of one whole.
   ============================================================ */

const _METRICS = {
  rpm: { label: 'RPM',  long: 'viral reads per million input reads — comparable across samples' },
  hk:  { label: '× HK', long: 'TPM relative to the sample’s housekeeping-gene median — comparable across samples' },
  tpm: { label: 'TPM',  long: 'TPM within each sample’s own index — compare within a sample only' },
};
const _GROUP_LABEL = { species: 'species', family: 'family', cluster: 'cluster' };
const _PART_COLORS = [
  '#2563eb', '#16a34a', '#db2777', '#d97706', '#7c3aed', '#0891b2',
  '#dc2626', '#65a30d', '#c026d3', '#0d9488', '#ea580c', '#4f46e5',
];
const _OTHER_COLOR = '#cbd5e1';
const _TOP_PARTS = 10;
const _NO_HIT = 'No BLASTx hit';
const _LOW_READS = 10;       // fewer reads than this in a sample = low support
const _int = v => (v == null || isNaN(v)) ? '—' : Math.round(v).toLocaleString('en-US');

let _S = { group: 'species', metric: 'rpm', target: null, q: '', pendingCluster: null };
let _samples  = [];          // [{name, input, mapped, rate, hkMed, viralReads, salmon}]
let _contigs  = [];          // one per quantified viral contig
let _clusterSpecies = new Map();
let _ents     = [];          // entities of the current grouping
let _order    = [];          // sample display order (indices into _samples)
let _hkGenes  = [];          // reference housekeeping panel: [{name, bySample: {sample: tpm}}]
let _kingdoms = [];          // conserved housekeeping kingdoms present in any sample
let _hm = {                  // heatmap card — independent of the target picker
  level: 'species', filter: 'all', q: '', metric: 'rpm', scale: 'log', sort: 'mean',
  top: 40, values: true, ref: false, refN: 5, cons: false,
  palSeq: 'blues', palDiv: 'rdbu', reverse: false,
};

function vqInitQuant(clusters, samples) {
  const el = document.getElementById('section-quant');
  if (!el) return;

  const qs = (samples || []).filter(s => s.salmon);
  if (!qs.length) {
    el.hidden = true;
    document.getElementById('tab-quant')?.style.setProperty('display', 'none');
    return;
  }

  _samples = qs.map(s => ({
    name:   s.sample,
    salmon: s.salmon,
    rate:   s.salmon.mapping_rate ?? null,
    mapped: s.salmon.total_reads ?? null,
    input:  s.salmon.input_reads
            ?? (s.salmon.total_reads && s.salmon.mapping_rate
                ? s.salmon.total_reads / (s.salmon.mapping_rate / 100) : null),
    hkMed:  s.salmon.ref_hk?.median || null,
    viralReads: s.salmon.viral_reads ?? null,
  }));
  const inQuant = new Set(_samples.map(s => s.name));

  const clusterOf = new Map();
  (clusters || []).forEach(c => {
    _clusterSpecies.set(c.gid, c.species || c.gid);
    c.members.forEach(m => clusterOf.set(m.gid, c.gid));
  });

  const NOV = window.vqNovelty;
  const seqs = (typeof VQ_REPORT !== 'undefined' ? VQ_REPORT.sequences : null) || [];
  _contigs = seqs
    .filter(q => inQuant.has(q.sample) && (q.reads != null || q.tpm != null))
    .map(q => {
      const hits = (q.blastx_nr_hits || []).length ? q.blastx_nr_hits : (q.blastx_hits || []);
      return {
        sample:  q.sample, gid: q.gid, id: q._orig_id || q.id, length: q.length || 0,
        reads:   q.reads ?? null, tpm: q.tpm ?? null,
        species: (hits[0] && (hits[0].species || _titleSpecies(hits[0].subject_title))) || _NO_HIT,
        family:  q.taxonomy?.family || 'Unclassified',
        nov:     NOV ? NOV.tier(q) : null,
        cluster: clusterOf.get(q.gid) || null,
        depth:   q.coverage?.mean_depth ?? null,
        breadth: q.coverage?.breadth_1x ?? null,     // 0–1, fraction of the contig at ≥1×
      };
    });

  _hkGenes = _collectHkGenes(qs);
  _kingdoms = [...new Set(qs.flatMap(s => Object.keys(s.salmon.conserved || {})))];
  const hasHk  = _samples.some(s => s.hkMed);
  const hasClu = _contigs.some(c => c.cluster);

  el.innerHTML = `
    <div class="vq-section-header">
      <div>
        <div class="vq-section-title">RNA Quantification</div>
        <div class="vq-section-sub">
          Salmon read support in ${_samples.length} sample${_samples.length > 1 ? 's' : ''}
          · choose a species, family or cluster — every card below follows it
        </div>
      </div>
    </div>

    <div class="vq-stats-page">
      <section class="vq-group">
        <div class="vq-group__head">
          <h3 class="vq-group__title">1 · Libraries</h3>
          <span class="vq-group__hint">are the samples comparable, and how much of each library is viral?</span>
        </div>
        <div class="vq-chart-card" id="qt-lib-card" style="min-height:auto">
          <div class="vq-chart-card__head">
            <div>
              <div class="vq-chart-card__title">Sequencing depth &amp; viral load per library</div>
              <div class="vq-chart-card__sub qt-sub-wrap" id="qt-lib-sub"></div>
            </div>
            <button class="vq-btn vq-btn--sm" id="qt-lib-csv" type="button"
                    title="Download the per-library values as CSV">Export CSV</button>
          </div>
          <div class="vq-chart-card__body" style="justify-content:flex-start">
            <div class="vq-vt-wrap qt-lib-wrap" id="qt-lib"></div>
          </div>
        </div>
      </section>

      <section class="vq-group" id="qt-landscape">
        <div class="vq-group__head">
          <h3 class="vq-group__title">2 · Abundance landscape</h3>
          <span class="vq-group__hint">every virus × every sample · click a row to inspect it in section 3</span>
        </div>
        <div class="vq-chart-card qt-hm-card" id="qt-hm-card" style="min-height:auto">
          <div class="vq-chart-card__head">
            <div>
              <div class="vq-chart-card__title">Abundance Heatmap</div>
              <div class="vq-chart-card__sub qt-sub-wrap" id="qt-hm-sub"></div>
            </div>
            <div class="vq-section-actions">
              <button class="vq-btn vq-btn--sm vq-btn--ghost" id="qt-hm-png" type="button">PNG</button>
              <button class="vq-btn vq-btn--sm vq-btn--ghost" id="qt-hm-svg" type="button">SVG</button>
              <button class="vq-btn vq-btn--sm" id="qt-hm-csv" type="button" title="Download the rows shown as CSV">Export CSV</button>
            </div>
          </div>

          <div class="qt-hm-controls">
            <div class="qt-hm-controls__row">
              <span class="qt-controls__label">Rows</span>
              <div class="vq-toggle" id="qt-hm-level" role="tablist" aria-label="Row level">
                <button class="vq-toggle__btn" type="button" data-level="family">Family</button>
                <button class="vq-toggle__btn active" type="button" data-level="species">Species</button>
                ${hasClu ? `<button class="vq-toggle__btn" type="button" data-level="cluster">Cluster</button>` : ''}
                <button class="vq-toggle__btn" type="button" data-level="contig">Contig</button>
              </div>
              <span class="qt-controls__label">Filter</span>
              <select class="vq-select qt-hm-filter" id="qt-hm-filter" aria-label="Restrict to"></select>
              <input class="vq-input vq-input--sm qt-hm-search" type="search" id="qt-hm-search"
                     placeholder="Search rows…" aria-label="Search rows">
            </div>
            <div class="qt-hm-controls__row">
              <span class="qt-controls__label">Metric</span>
              <div class="vq-toggle" id="qt-hm-metric" role="tablist" aria-label="Heatmap metric">
                <button class="vq-toggle__btn active" type="button" data-metric="rpm">RPM</button>
                ${hasHk ? `<button class="vq-toggle__btn" type="button" data-metric="hk">× HK</button>` : ''}
                <button class="vq-toggle__btn" type="button" data-metric="tpm">TPM</button>
              </div>
              <div class="vq-toggle" id="qt-hm-scale" role="tablist" aria-label="Colour scale">
                <button class="vq-toggle__btn active" type="button" data-scale="log">Log</button>
                <button class="vq-toggle__btn" type="button" data-scale="z">Row z-score</button>
              </div>
              <label class="qt-hm-check">Sort
                <select class="vq-select" id="qt-hm-sort">
                  <option value="mean">Mean abundance</option>
                  <option value="prev">Prevalence</option>
                  <option value="name">Name</option>
                </select>
              </label>
              <label class="qt-hm-check">Show
                <select class="vq-select" id="qt-hm-top">
                  <option value="20">Top 20</option>
                  <option value="40" selected>Top 40</option>
                  <option value="100">Top 100</option>
                  <option value="0">All</option>
                </select>
              </label>
              <label class="qt-hm-check"><input type="checkbox" id="qt-hm-vals" checked> Values</label>
            </div>
            <details class="qt-hm-more" id="qt-hm-more">
            <summary>Display options <span class="qt-hm-more__hint">colours${_hkGenes.length || _kingdoms.length ? ' · host reference rows' : ''}</span></summary>
            <div class="qt-hm-controls__row">
              <span class="qt-controls__label">Colours</span>
              <select class="vq-select qt-hm-pal" id="qt-hm-pal" aria-label="Colour scheme"></select>
              <span class="qt-hm-swatch" id="qt-hm-swatch" aria-hidden="true"></span>
              <label class="qt-hm-check"><input type="checkbox" id="qt-hm-rev"> Reverse</label>
              <span class="qt-controls__hint" id="qt-hm-palhint"></span>
            </div>
            ${_hkGenes.length || _kingdoms.length ? `
            <div class="qt-hm-controls__row">
              <span class="qt-controls__label">Add</span>
              ${_hkGenes.length ? `
              <label class="qt-hm-check"><input type="checkbox" id="qt-hm-ref"> Reference genes</label>
              <select class="vq-select" id="qt-hm-refn" aria-label="How many reference genes">
                <option value="5">top 5</option><option value="10">top 10</option>
                <option value="0">all ${_hkGenes.length}</option>
              </select>` : ''}
              ${_kingdoms.length ? `<label class="qt-hm-check"><input type="checkbox" id="qt-hm-cons"> Conserved housekeeping (kingdom totals)</label>` : ''}
              <span class="qt-controls__hint" id="qt-hm-addhint">host rows carry TPM only — shown with × HK or TPM</span>
            </div>` : ''}
            </details>
          </div>

          <div class="vq-chart-card__body qt-scroll" id="qt-hm"></div>
        </div>
      </section>

      <section class="vq-group" id="qt-drill">
        <div class="vq-group__head">
          <h3 class="vq-group__title">3 · One virus in detail</h3>
          <span class="vq-group__hint">choose a species, family or cluster — every card below follows it</span>
        </div>
      <div class="vq-chart-card qt-target" style="min-height:auto">
        <div class="qt-target__row">
          <span class="qt-controls__label">Target</span>
          <div class="vq-toggle" id="qt-group" role="tablist" aria-label="Target type">
            <button class="vq-toggle__btn active" type="button" data-group="species">Species</button>
            <button class="vq-toggle__btn" type="button" data-group="family">Family</button>
            ${hasClu ? `<button class="vq-toggle__btn" type="button" data-group="cluster">Cluster</button>` : ''}
          </div>
          <input class="vq-input vq-input--sm qt-target__search" type="search" id="qt-search"
                 placeholder="Search…" aria-label="Search targets">
          <select class="vq-select qt-target__select" id="qt-select" aria-label="Target"></select>
          <button class="vq-btn vq-btn--sm vq-btn--ghost" type="button" id="qt-prev" title="Previous target" aria-label="Previous target">‹</button>
          <button class="vq-btn vq-btn--sm vq-btn--ghost" type="button" id="qt-next" title="Next target" aria-label="Next target">›</button>
          <span class="qt-controls__label qt-controls__label--gap">Metric</span>
          <div class="vq-toggle" id="qt-metric" role="tablist" aria-label="Abundance metric">
            <button class="vq-toggle__btn active" type="button" data-metric="rpm">RPM</button>
            ${hasHk ? `<button class="vq-toggle__btn" type="button" data-metric="hk">× HK</button>` : ''}
            <button class="vq-toggle__btn" type="button" data-metric="tpm">TPM</button>
          </div>
        </div>
        <div class="qt-controls__hint qt-controls__hint--block" id="qt-metric-hint"></div>
        <div class="qt-target__head" id="qt-head"></div>
      </div>
      <div class="qt-ctx" id="qt-ctx" aria-hidden="true"></div>

      <div class="vq-stats-row vq-stats-row--top" id="qt-kpis"></div>

      <section class="vq-group">
        <div class="vq-group__head">
          <h3 class="vq-group__title">Abundance across samples</h3>
          <span class="vq-group__hint">how much of the target each library carries</span>
        </div>
        <div class="vq-chart-card" id="qt-load-card" style="min-height:auto">
          <div class="vq-chart-card__head">
            <div>
              <div class="vq-chart-card__title">Load per Sample</div>
              <div class="vq-chart-card__sub" id="qt-load-sub"></div>
            </div>
            <button class="vq-btn vq-btn--sm" id="qt-load-csv" type="button"
                    title="Download the per-sample values of the target as CSV">Export CSV</button>
          </div>
          <div class="qt-focus__grid">
            <div>
              <div class="qt-scroll" id="qt-load"></div>
              <div class="qt-legend-row">
                <span><svg width="12" height="12" aria-hidden="true"><circle cx="6" cy="6" r="4.5" class="qt-lollipop__dot"/></svg> detected</span>
                <span><svg width="12" height="12" aria-hidden="true"><circle cx="6" cy="6" r="4.5" class="qt-lollipop__dot qt-lollipop__dot--low"/></svg> low support (&lt; ${_LOW_READS} reads)</span>
                <span>— not detected</span>
              </div>
            </div>
            <div class="vq-vt-wrap qt-focus__table" id="qt-load-table"></div>
          </div>
        </div>
      </section>

      <section class="vq-group">
        <div class="vq-group__head">
          <h3 class="vq-group__title">Within each sample</h3>
          <span class="vq-group__hint">the target against the rest of the virome and against the host</span>
        </div>
        <div class="qt-pair">
          <div class="vq-chart-card" id="qt-share-card" style="min-height:auto">
            <div class="vq-chart-card__head">
              <div>
                <div class="vq-chart-card__title">Share of the Viral Reads</div>
                <div class="vq-chart-card__sub" id="qt-share-sub"></div>
              </div>
            </div>
            <div class="vq-chart-card__body qt-scroll" id="qt-share"></div>
          </div>
          ${hasHk ? `
          <div class="vq-chart-card" id="qt-hk-card" style="min-height:auto">
            <div class="vq-chart-card__head">
              <div>
                <div class="vq-chart-card__title">Target vs Host Housekeeping</div>
                <div class="vq-chart-card__sub">log₂(target TPM / housekeeping median) per sample · above 0 = out-transcribes the host baseline · grey = rest of the virome</div>
              </div>
            </div>
            <div class="vq-chart-card__body qt-scroll" id="qt-hk"></div>
          </div>` : ''}
        </div>
      </section>

      <section class="vq-group">
        <div class="vq-group__head">
          <h3 class="vq-group__title">Inside the target</h3>
          <span class="vq-group__hint">what the target’s reads are made of, and its contigs</span>
        </div>
        <div class="qt-stack">
          <div class="vq-chart-card" id="qt-parts-card" style="min-height:auto">
            <div class="vq-chart-card__head">
              <div>
                <div class="vq-chart-card__title" id="qt-parts-title">Composition</div>
                <div class="vq-chart-card__sub" id="qt-parts-sub"></div>
              </div>
            </div>
            <div class="vq-chart-card__body qt-scroll" id="qt-parts"></div>
            <div class="ov-legend qt-legend" id="qt-parts-legend"></div>
          </div>
          <div class="vq-chart-card" id="qt-contigs-card" style="min-height:auto">
            <div class="vq-chart-card__head">
              <div>
                <div class="vq-chart-card__title">Contigs</div>
                <div class="vq-chart-card__sub" id="qt-contigs-sub"></div>
              </div>
              <button class="vq-btn vq-btn--sm" id="qt-contigs-csv" type="button"
                      title="Download the target's contigs as CSV">Export CSV</button>
            </div>
            <div class="vq-chart-card__body" style="justify-content:flex-start">
              <div class="vq-vt-wrap qt-contigs-wrap" id="qt-contigs"></div>
            </div>
          </div>
        </div>
      </section>

      ${_samples.length >= 3 ? `
      <section class="vq-group">
        <div class="vq-group__head">
          <h3 class="vq-group__title">Co-occurrence</h3>
          <span class="vq-group__hint">viruses whose abundance rises and falls with the target across samples</span>
        </div>
        <div class="vq-chart-card" id="qt-co-card" style="min-height:auto">
          <div class="vq-chart-card__head">
            <div>
              <div class="vq-chart-card__title">Co-occurring Viruses</div>
              <div class="vq-chart-card__sub" id="qt-co-sub"></div>
            </div>
          </div>
          <div class="vq-chart-card__body qt-scroll" id="qt-co"></div>
        </div>
      </section>` : ''}

      </section>
    </div>
  `;

  // ── Controls ──
  el.querySelectorAll('#qt-group [data-group]').forEach(b => b.addEventListener('click', () => {
    if (_S.group === b.dataset.group) return;
    _S.group = b.dataset.group;
    el.querySelectorAll('#qt-group [data-group]').forEach(x => x.classList.toggle('active', x === b));
    _S.target = (_S.group === 'cluster' && _S.pendingCluster) || null;
    _S.q = ''; document.getElementById('qt-search').value = '';
    _rebuild();
  }));
  el.querySelectorAll('#qt-metric [data-metric]').forEach(b => b.addEventListener('click', () => {
    _S.metric = b.dataset.metric;
    el.querySelectorAll('#qt-metric [data-metric]').forEach(x => x.classList.toggle('active', x === b));
    VQ.tooltipHide();
    _fillSelect();
    _renderTarget();
  }));
  document.getElementById('qt-search').addEventListener('input', e => {
    _S.q = e.target.value.trim().toLowerCase(); _fillSelect();
  });
  document.getElementById('qt-select').addEventListener('change', e => _setTarget(e.target.value));
  document.getElementById('qt-prev').addEventListener('click', () => _step(-1));
  document.getElementById('qt-next').addEventListener('click', () => _step(1));
  document.getElementById('qt-load-csv').addEventListener('click', () =>
    VQ.downloadText(_loadCsv(), `viralquest_${_S.group}_${_safe(_target()?.label)}_per_sample.csv`));
  document.getElementById('qt-contigs-csv').addEventListener('click', () =>
    VQ.downloadText(_contigsCsv(), `viralquest_${_S.group}_${_safe(_target()?.label)}_contigs.csv`));
  document.getElementById('qt-contigs').addEventListener('click', e => {
    const tr = e.target.closest('tr[data-gid]');
    if (tr) VQ.jumpToViewer(tr.dataset.gid);
  });
  document.getElementById('qt-contigs').addEventListener('keydown', e => {
    const tr = e.target.closest('tr[data-gid]');
    if (tr && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); VQ.jumpToViewer(tr.dataset.gid); }
  });

  // ── Heatmap: its own controls, never touching the target above ──
  const hmToggle = (id, attr, key) => el.querySelectorAll(`#${id} [data-${attr}]`).forEach(b =>
    b.addEventListener('click', () => {
      _hm[key] = b.dataset[attr];
      el.querySelectorAll(`#${id} [data-${attr}]`).forEach(x => x.classList.toggle('active', x === b));
      VQ.tooltipHide();
      _drawHeatmap();
    }));
  hmToggle('qt-hm-level', 'level', 'level');
  hmToggle('qt-hm-metric', 'metric', 'metric');
  hmToggle('qt-hm-scale', 'scale', 'scale');
  const hmOn = (id, ev, fn) => document.getElementById(id)?.addEventListener(ev, e => { fn(e.target); _drawHeatmap(); });
  hmOn('qt-hm-filter', 'change', x => { _hm.filter = x.value; });
  hmOn('qt-hm-search', 'input',  x => { _hm.q = x.value.trim().toLowerCase(); });
  hmOn('qt-hm-sort',   'change', x => { _hm.sort = x.value; });
  hmOn('qt-hm-top',    'change', x => { _hm.top = +x.value; });
  hmOn('qt-hm-vals',   'change', x => { _hm.values = x.checked; });
  hmOn('qt-hm-pal',    'change', x => { _hm[_hmDiverging() ? 'palDiv' : 'palSeq'] = x.value; });
  hmOn('qt-hm-rev',    'change', x => { _hm.reverse = x.checked; });
  hmOn('qt-hm-ref',    'change', x => { _hm.ref = x.checked; });
  hmOn('qt-hm-refn',   'change', x => { _hm.refN = +x.value; });
  hmOn('qt-hm-cons',   'change', x => { _hm.cons = x.checked; });
  _fillHeatmapFilter();
  const hmFile = ext => `heatmap_${_hm.level}_${_safe(_hm.filter === 'all' ? 'all' : _hm.filter)}_${_hm.metric}.${ext}`;
  document.getElementById('qt-hm-png').addEventListener('click', () => {
    const svg = document.querySelector('#qt-hm svg'); if (svg) VQ.exportPNG(svg, hmFile('png'));
  });
  document.getElementById('qt-hm-svg').addEventListener('click', () => {
    const svg = document.querySelector('#qt-hm svg'); if (svg) VQ.exportSVG(svg, hmFile('svg'));
  });
  document.getElementById('qt-hm-csv').addEventListener('click', () => VQ.downloadText(_heatmapCsv(), hmFile('csv')));

  document.getElementById('qt-lib-csv')?.addEventListener('click', () => VQ.downloadText(_libCsv(), 'viralquest_libraries.csv'));
  _renderLibraries();
  _wireContextBar();

  // A cluster picked in General Clusters becomes the target (Cluster grouping).
  document.addEventListener('vq:cluster-select', e => {
    _S.pendingCluster = e.detail;
    if (_S.group === 'cluster' && _ents.some(x => x.key === e.detail)) _setTarget(e.detail);
  });

  _rebuild();
  VQ.redrawOnResize(document.getElementById('qt-load'), _renderTarget);
  _drawHeatmap();
  VQ.redrawOnResize(document.getElementById('qt-hm'), _drawHeatmap);
}

// ── Data ────────────────────────────────────────────────────────────────────

function _titleSpecies(title) {
  const m = /\[([^\]]+)\]\s*$/.exec(title || '');
  return m ? m[1] : null;
}

function _mostCommon(counts) {
  let best = null, n = -1;
  counts.forEach((k, v) => { if (k > n) { best = v; n = k; } });
  return best;
}

function _keyOf(c, group = _S.group) {
  if (group === 'family')  return c.family;
  if (group === 'cluster') return c.cluster;
  return c.species;
}

/* Group the contigs into entities (species / family / cluster). */
function _buildEntities() {
  const map = new Map();
  _contigs.forEach(c => {
    const key = _keyOf(c);
    if (!key) return;                                   // unclustered contig in Cluster mode
    if (!map.has(key)) map.set(key, {
      key,
      label: _S.group === 'cluster' ? (_clusterSpecies.get(key) || key) : key,
      sub:   _S.group === 'cluster' ? key : '',
      fam: new Map(), nov: new Map(), bySample: new Map(), contigs: [],
    });
    const e = map.get(key);
    e.contigs.push(c);
    e.fam.set(c.family, (e.fam.get(c.family) || 0) + 1);
    if (c.nov) e.nov.set(c.nov, (e.nov.get(c.nov) || 0) + 1);
    if (!e.bySample.has(c.sample)) e.bySample.set(c.sample, { reads: 0, tpm: 0, n: 0 });
    const b = e.bySample.get(c.sample);
    b.reads += c.reads || 0; b.tpm += c.tpm || 0; b.n += 1;
  });
  return [...map.values()].map(e => {
    e.family  = _mostCommon(e.fam) || '';
    e.novelty = _mostCommon(e.nov) || null;
    e.reads   = d3.sum([...e.bySample.values()], b => b.reads);
    e.prev    = e.bySample.size;
    return e;
  });
}

/* Value of an entity in a sample for a metric; null = not detected there. */
function _val(e, s, metric = _S.metric) {
  const b = e.bySample.get(s.name);
  if (!b) return null;
  if (metric === 'rpm') return s.input ? b.reads / s.input * 1e6 : null;
  if (metric === 'hk')  return s.hkMed ? b.tpm / s.hkMed : null;
  return b.tpm;
}

function _meanVal(e, metric = _S.metric) {
  return d3.mean(_samples, s => _val(e, s, metric) || 0) || 0;
}

const _target = () => _ents.find(e => e.key === _S.target) || null;
const _ranked = () => _ents.slice().sort((a, b) => _meanVal(b) - _meanVal(a) || b.reads - a.reads);

function _rebuild() {
  _ents  = _buildEntities();
  _order = _samples.map((_, i) => i);
  if (!_target()) _S.target = _ranked()[0]?.key || null;
  _fillSelect();
  _renderTarget();
}

function _fillSelect() {
  const sel = document.getElementById('qt-select');
  if (!sel) return;
  const esc = VQ.esc, unit = _METRICS[_S.metric].label;
  const q = _S.q;
  let list = _ranked().filter(e => !q || `${e.label} ${e.sub} ${e.family}`.toLowerCase().includes(q));
  const cur = _target();
  if (cur && !list.includes(cur)) list = [cur].concat(list);
  sel.innerHTML = list.map(e => `<option value="${esc(e.key)}"${e.key === _S.target ? ' selected' : ''}>${
    esc(`${_trunc(e.label, 48)}${e.sub ? ' · ' + e.sub : ''} — ${e.prev}/${_samples.length} samples · mean ${_fmtVal(_meanVal(e))} ${unit}`)}</option>`).join('')
    || '<option value="">no match</option>';
}

function _setTarget(key) {
  if (!key || key === _S.target || !_ents.some(e => e.key === key)) return;
  _S.target = key;
  VQ.tooltipHide();
  _fillSelect();
  _renderTarget();
}

function _step(dir) {
  const list = [...document.getElementById('qt-select').options].map(o => o.value).filter(Boolean);
  const i = list.indexOf(_S.target);
  if (i >= 0 && list[i + dir]) _setTarget(list[i + dir]);
}

// ── Target rendering ────────────────────────────────────────────────────────

function _renderTarget() {
  const hint = document.getElementById('qt-metric-hint');
  if (hint) {
    hint.textContent = _METRICS[_S.metric].long;
    hint.classList.toggle('is-warn', _S.metric === 'tpm');
  }
  const e = _target();
  _renderHead(e);
  _renderKpis(e);
  _drawLoad(e);
  _drawShare(e);
  _drawHk(e);
  _drawParts(e);
  _renderContigs(e);
  _drawCooccurrence(e);
  _renderContextBar(e);
  if (document.querySelector('#qt-hm svg')) _drawHeatmap();
}

function _renderHead(e) {
  const host = document.getElementById('qt-head');
  if (!host) return;
  const esc = VQ.esc, NOV = window.vqNovelty;
  if (!e) { host.innerHTML = '<div class="vq-empty">No target available for this grouping.</div>'; return; }
  host.innerHTML = `
    <div class="qt-target__name">${esc(e.label)}</div>
    <div class="clu-detail__pills">
      ${e.sub ? `<span class="vq-badge vq-badge--cluster">${esc(e.sub)}</span>` : ''}
      <span class="vq-wf-opt"><span class="vq-wf-opt__k">Type</span>${_GROUP_LABEL[_S.group]}</span>
      ${e.family && _S.group !== 'family' ? `<span class="vq-wf-opt"><span class="vq-wf-opt__k">Family</span>${esc(e.family)}</span>` : ''}
      ${e.novelty && NOV ? `<span class="vq-nov vq-nov--${e.novelty}" title="dominant novelty tier of its contigs">${esc(NOV.label[e.novelty])}</span>` : ''}
    </div>`;
}

function _shareOf(e, s) {
  const tot = d3.sum(_ents, x => x.bySample.get(s.name)?.reads || 0);
  const mine = e.bySample.get(s.name)?.reads || 0;
  const rank = mine > 0
    ? 1 + _ents.filter(x => (x.bySample.get(s.name)?.reads || 0) > mine).length : null;
  const of = _ents.filter(x => (x.bySample.get(s.name)?.reads || 0) > 0).length;
  return { tot, mine, share: tot > 0 ? mine / tot : 0, rank, of };
}

function _renderKpis(e) {
  const host = document.getElementById('qt-kpis');
  if (!host) return;
  if (!e) { host.innerHTML = ''; return; }
  const fmt = VQ.fmtNum, unit = _METRICS[_S.metric].label;
  const vals = _samples.map(s => ({ s, v: _val(e, s) })).filter(d => d.v != null);
  const peak = vals.reduce((a, d) => (!a || d.v > a.v ? d : a), null);
  const hk = _samples.map(s => _val(e, s, 'hk')).filter(v => v != null && v > 0).sort((a, b) => a - b);
  const hkMed = hk.length ? d3.quantileSorted(hk, 0.5) : null;
  const shares = _samples.filter(s => e.bySample.has(s.name)).map(s => _shareOf(e, s).share).sort((a, b) => a - b);
  const shMed = shares.length ? d3.quantileSorted(shares, 0.5) : null;
  const br = e.contigs.map(c => c.breadth).filter(v => v != null);
  const bestBr = br.length ? d3.max(br) : null;
  const dp = e.contigs.map(c => c.depth).filter(v => v != null).sort((a, b) => a - b);
  const lowS = _samples.filter(s => { const b = e.bySample.get(s.name); return b && b.reads < _LOW_READS; }).length;
  host.innerHTML = [
    VQ.statChip('Detected In', `${e.prev}/${_samples.length}`, lowS ? 'warn' : 'accent',
      lowS ? `${lowS} with < ${_LOW_READS} reads (low support)` : 'samples with Salmon reads'),
    VQ.statChip('Total Reads', _int(e.reads), '', `${fmt(e.contigs.length)} contig${e.contigs.length === 1 ? '' : 's'}`),
    VQ.statChip(`Peak ${unit}`, peak ? _fmtVal(peak.v) : '—', 'success', peak ? `in ${peak.s.name}` : ''),
    VQ.statChip('Share of Viral Reads', shMed == null ? '—' : _fmtPct(shMed), '', 'median where detected'),
    ...(hkMed != null ? [VQ.statChip('vs Host Baseline', _fmtVal(hkMed, 'hk'), hkMed >= 1 ? 'warn' : '',
      hkMed >= 1 ? 'median · above host housekeeping' : 'median · below host housekeeping')] : []),
    ...(bestBr != null ? [VQ.statChip('Genome Coverage', _fmtPct(bestBr), bestBr >= 0.8 ? 'success' : bestBr < 0.5 ? 'warn' : '',
      `best contig · median depth ${dp.length ? d3.quantileSorted(dp, 0.5).toFixed(1) + '×' : '—'}`)] : []),
  ].join('');
}

function _fmtVal(v, metric = _S.metric) {
  if (v == null || isNaN(v)) return '—';
  if (metric === 'hk') return v >= 10 ? v.toFixed(0) + '×' : v >= 0.01 ? v.toFixed(2) + '×' : v > 0 ? '<0.01×' : '0×';
  if (v === 0) return '0';
  if (v >= 1000) return Math.round(v).toLocaleString('en-US');
  if (v >= 10) return v.toFixed(1);
  if (v >= 0.1) return v.toFixed(2);
  return v.toExponential(1);
}

function _fmtPct(f) {
  if (f == null) return '—';
  const p = 100 * f;
  return p >= 10 ? p.toFixed(1) + '%' : p >= 0.1 ? p.toFixed(2) + '%' : p > 0 ? p.toExponential(1) + '%' : '0%';
}

function _fmtShort(v) {
  if (v == null || isNaN(v)) return '';
  if (Math.abs(v) < 1e-9) return '0';
  if (v >= 1e6) return (v / 1e6).toFixed(1) + 'M';
  if (v >= 1e3) return (v / 1e3).toFixed(v >= 1e4 ? 0 : 1) + 'k';
  if (v >= 10) return v.toFixed(0);
  if (v >= 1) return v.toFixed(1);
  return v.toFixed(2);
}

function _fmtTpm(v) {
  if (v == null || isNaN(v)) return '—';
  if (v === 0)   return '0';
  if (v >= 1000) return Math.round(v).toLocaleString('en-US');
  if (v >= 10)   return v.toFixed(1);
  return v.toFixed(2);
}

function _trunc(s, n) {
  s = String(s ?? '');
  return s.length > n ? s.slice(0, n - 1) + '…' : s;
}

const _safe = s => String(s || 'target').replace(/[^A-Za-z0-9._-]+/g, '_').slice(0, 60);

/* Width available to content: clientWidth includes the card body's padding,
   so sizing the SVG to it made every chart 32 px too wide (scrollbar). */
function _innerW(host) {
  const cs = getComputedStyle(host);
  return Math.max(0, (host.clientWidth || 0) - parseFloat(cs.paddingLeft || 0) - parseFloat(cs.paddingRight || 0));
}

/* Approximate rendered width of SVG text (11px UI / mono fonts). */
const _tw = (s, px = 6.6) => String(s ?? '').length * px;

function _pxSvg(host, minW, H) {
  const W = Math.max(_innerW(host), minW);
  host.innerHTML = '';
  const svg = d3.select(host).append('svg')
    .attr('width', W).attr('height', H).attr('viewBox', `0 0 ${W} ${H}`)
    .style('display', 'block');
  return { svg, W };
}

// ── Load per sample (lollipop + table) ──────────────────────────────────────

function _drawLoad(e) {
  const plot = document.getElementById('qt-load'), table = document.getElementById('qt-load-table');
  if (!plot) return;
  const esc = VQ.esc;
  const sub = document.getElementById('qt-load-sub');
  if (!e) { plot.innerHTML = ''; if (table) table.innerHTML = ''; return; }
  if (sub) sub.textContent = `${_METRICS[_S.metric].label} per sample, log scale · — = not detected in that sample`;
  const cols = _order.map(i => _samples[i]);
  const hasHk = _samples.some(s => s.hkMed);

  table.innerHTML = `
    <table class="vq-table vq-vt">
      <thead><tr><th>Sample</th><th class="vq-vt-num">Contigs</th><th class="vq-vt-num">Reads</th>
        <th class="vq-vt-num">RPM</th><th class="vq-vt-num">TPM</th>${hasHk ? '<th class="vq-vt-num">× HK</th>' : ''}
        <th class="vq-vt-num" title="best breadth of coverage (≥1×) among the target's contigs in the sample">Breadth</th></tr></thead>
      <tbody>${cols.map(s => {
        const b = e.bySample.get(s.name);
        if (!b) return `<tr class="qt-absent"><td>${esc(s.name)}</td><td class="vq-vt-num" colspan="${hasHk ? 6 : 5}"><span class="vq-vt-na">not detected</span></td></tr>`;
        const brs = e.contigs.filter(c => c.sample === s.name && c.breadth != null).map(c => c.breadth);
        const low = b.reads < _LOW_READS;
        return `<tr${low ? ' class="qt-low"' : ''}><td>${esc(s.name)}${low ? ' <span class="qt-low-tag" title="fewer than ' + _LOW_READS + ' reads — treat as tentative">low</span>' : ''}</td><td class="vq-vt-num">${b.n}</td>
          <td class="vq-vt-num">${_int(b.reads)}</td>
          <td class="vq-vt-num">${_fmtVal(_val(e, s, 'rpm'), 'rpm')}</td>
          <td class="vq-vt-num">${_fmtTpm(b.tpm)}</td>
          ${hasHk ? `<td class="vq-vt-num">${_fmtVal(_val(e, s, 'hk'), 'hk')}</td>` : ''}
          <td class="vq-vt-num">${brs.length ? _breadthCell(d3.max(brs)) : '<span class="vq-vt-na">—</span>'}</td></tr>`;
      }).join('')}</tbody>
    </table>`;

  const vals = cols.map(s => ({ s, v: _val(e, s) }));
  const present = vals.filter(d => d.v != null && d.v > 0);
  const padL = 58, padR = 14, padT = 16, padB = 74, H = 290;
  const { svg, W } = _pxSvg(plot, 320, H);
  const x = d3.scaleBand().domain(cols.map(s => s.name)).range([padL, W - padR]).padding(0.35);
  const isHk = _S.metric === 'hk';
  const lo = present.length ? d3.min(present, d => d.v) : 1, hi = present.length ? d3.max(present, d => d.v) : 10;
  const y = d3.scaleLog().domain(isHk ? [Math.min(lo, 0.5) / 1.5, Math.max(hi, 2) * 1.5]
                                      : [Math.max(1e-3, lo / 3), hi * 2]).range([H - padB, padT]).nice();
  const ticks = y.ticks(6).filter(t => Math.abs(Math.log10(t) % 1) < 1e-9);
  (ticks.length >= 2 ? ticks : y.ticks(4)).forEach(t => {
    svg.append('line').attr('class', isHk && Math.abs(t - 1) < 1e-9 ? 'qt-zero' : 'ov-grid')
      .attr('x1', padL).attr('x2', W - padR).attr('y1', y(t)).attr('y2', y(t));
    svg.append('text').attr('class', 'qt-axis').attr('x', padL - 6).attr('y', y(t))
      .attr('text-anchor', 'end').attr('dominant-baseline', 'central').text(_fmtShort(t) + (isHk ? '×' : ''));
  });
  svg.append('text').attr('class', 'qt-axis').attr('transform', `translate(12,${(padT + H - padB) / 2}) rotate(-90)`)
    .attr('text-anchor', 'middle').text(`${_METRICS[_S.metric].label} (log scale)`);
  const base = isHk ? y(1) : H - padB;
  vals.forEach(({ s, v }) => {
    const cx = x(s.name) + x.bandwidth() / 2;
    svg.append('text').attr('class', 'qt-axis')
      .attr('transform', `translate(${cx + 3},${H - padB + 12}) rotate(-40)`).attr('text-anchor', 'end').text(_trunc(s.name, 14))
      .append('title').text(s.name);
    if (v == null || v <= 0) {
      svg.append('text').attr('class', 'qt-axis').attr('x', cx).attr('y', H - padB - 6).attr('text-anchor', 'middle').text('—');
      return;
    }
    const rd = e.bySample.get(s.name).reads, low = rd < _LOW_READS;
    svg.append('line').attr('class', 'qt-lollipop').attr('x1', cx).attr('x2', cx).attr('y1', base).attr('y2', y(v));
    svg.append('circle').attr('class', 'qt-lollipop__dot' + (low ? ' qt-lollipop__dot--low' : '')).attr('cx', cx).attr('cy', y(v)).attr('r', 6.5)
      .on('mousemove', evt => VQ.tooltipShow(`<div class="vq-tooltip__title">${esc(s.name)}</div>
        <div class="vq-tooltip__row"><span class="vq-tooltip__key">${esc(_METRICS[_S.metric].label)}</span><span>${_fmtVal(v)}</span>
        <span class="vq-tooltip__key">Reads</span><span>${_int(rd)}${low ? ' · low support' : ''}</span></div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
    svg.append('text').attr('class', 'qt-num').attr('x', cx).attr('y', y(v) - 12).attr('text-anchor', 'middle').text(_fmtShort(v));
  });
}

// ── Share of the viral reads ────────────────────────────────────────────────

function _drawShare(e) {
  const host = document.getElementById('qt-share');
  if (!host) return;
  const esc = VQ.esc;
  const sub = document.getElementById('qt-share-sub');
  const plural = { species: 'species', family: 'families', cluster: 'clusters' }[_S.group];
  if (sub) sub.textContent = `fraction of each sample’s viral reads that belong to the target · rank among the sample’s ${plural}`;
  if (!e) { host.innerHTML = ''; return; }
  const cols = _order.map(i => _samples[i]);
  const rows = cols.map(s => ({ s, ..._shareOf(e, s) }));

  const rowH = 28;
  const rankTxt = r => r.rank ? `#${r.rank} of ${r.of}` : '';
  const padL = Math.min(150, 14 + d3.max(rows, r => _tw(_trunc(r.s.name, 18), 7)));
  const padR = 24 + _tw('00.00%', 7) + d3.max(rows, r => _tw(rankTxt(r), 6.6));
  const { svg, W } = _pxSvg(host, padL + padR + 120, rows.length * rowH + 8);
  const x = d3.scaleLinear().domain([0, 1]).range([padL, W - padR]);
  rows.forEach((r, j) => {
    const y = 4 + j * rowH;
    const g = svg.append('g').attr('class', 'qt-row');
    g.append('rect').attr('class', 'qt-row__bg').attr('x', 0).attr('y', y).attr('width', W).attr('height', rowH);
    g.append('text').attr('class', 'qt-axis-strong').attr('x', 6).attr('y', y + rowH / 2)
      .attr('dominant-baseline', 'central').text(_trunc(r.s.name, 18)).append('title').text(r.s.name);
    g.append('rect').attr('class', 'qt-track').attr('x', padL).attr('y', y + 8).attr('width', W - padR - padL)
      .attr('height', rowH - 16).attr('rx', 5);
    if (r.mine > 0) g.append('rect').attr('class', 'qt-share__bar').attr('x', padL).attr('y', y + 8)
      .attr('width', Math.max(3, x(r.share) - padL)).attr('height', rowH - 16).attr('rx', 5);
    g.append('text').attr('class', 'qt-num').attr('x', W - padR + 10).attr('y', y + rowH / 2)
      .attr('dominant-baseline', 'central').text(r.mine > 0 ? _fmtPct(r.share) : '—');
    g.append('text').attr('class', 'qt-num qt-num--muted').attr('x', W - 6).attr('y', y + rowH / 2)
      .attr('text-anchor', 'end').attr('dominant-baseline', 'central')
      .text(rankTxt(r));
    g.on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${esc(r.s.name)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Target reads</span><span>${_int(r.mine)}</span>
          <span class="vq-tooltip__key">Viral reads</span><span>${_int(r.tot)}</span>
          <span class="vq-tooltip__key">Share</span><span>${_fmtPct(r.share)}</span>
          ${r.rank ? `<span class="vq-tooltip__key">Rank</span><span>${r.rank} of ${r.of} ${plural}</span>` : ''}
        </div>`, evt))
     .on('mouseleave', VQ.tooltipHide);
  });
}

// ── Target vs host housekeeping ─────────────────────────────────────────────

function _drawHk(e) {
  const host = document.getElementById('qt-hk');
  if (!host) return;
  const esc = VQ.esc;
  if (!e) { host.innerHTML = ''; return; }
  const cols = _order.map(i => _samples[i]);
  const pts = [];
  _ents.forEach(x => cols.forEach(s => {
    const v = _val(x, s, 'hk');
    if (v != null && v > 0) pts.push({ e: x, s, l: Math.log2(v) });
  }));
  const mine = pts.filter(p => p.e === e);
  if (!mine.length) { host.innerHTML = '<div class="vq-empty">The target has no TPM against a housekeeping baseline.</div>'; return; }

  const padL = 60, padR = 14, padT = 18, padB = 70, H = 300;
  const { svg, W } = _pxSvg(host, 300, H);
  const lo = Math.min(-2, d3.min(pts, p => p.l)), hi = Math.max(2, d3.max(pts, p => p.l));
  const y = d3.scaleLinear().domain([lo, hi]).nice().range([H - padB, padT]);
  const x = d3.scalePoint().domain(cols.map(s => s.name)).range([padL, W - padR]).padding(0.5);
  const step = x.step();

  y.ticks(6).forEach(t => {
    svg.append('line').attr('class', t === 0 ? 'qt-zero' : 'ov-grid').attr('x1', padL).attr('x2', W - padR).attr('y1', y(t)).attr('y2', y(t));
    svg.append('text').attr('class', 'qt-axis').attr('x', padL - 6).attr('y', y(t))
      .attr('text-anchor', 'end').attr('dominant-baseline', 'central').text(t);
  });
  svg.append('text').attr('class', 'qt-axis').attr('transform', `translate(12,${(padT + H - padB) / 2}) rotate(-90)`)
    .attr('text-anchor', 'middle').text('log₂ (TPM / host HK median)');
  svg.append('text').attr('class', 'qt-axis qt-zero__lbl').attr('x', padL + 4).attr('y', padT - 6)
    .text('- - - 0 = host housekeeping median');
  cols.forEach(s => svg.append('text').attr('class', 'qt-axis')
    .attr('transform', `translate(${x(s.name) + 3},${H - padB + 12}) rotate(-40)`)
    .attr('text-anchor', 'end').text(_trunc(s.name, 14)).append('title').text(s.name));

  const jit = (k, s) => ((Math.sin((k.length * 31 + s.length) * 12.9898 + k.charCodeAt(0)) * 43758.5453) % 1 + 1) % 1 - 0.5;
  pts.filter(p => p.e !== e).forEach(p => svg.append('circle').attr('class', 'qt-hk-pt qt-hk-pt--rest')
    .attr('cx', x(p.s.name) + jit(p.e.key, p.s.name) * Math.min(step * 0.55, 30)).attr('cy', y(p.l)).attr('r', 2.6)
    .on('mousemove', evt => tip(evt, p)).on('mouseleave', VQ.tooltipHide)
    .on('click', () => _setTarget(p.e.key)));
  if (mine.length > 1) svg.append('path').attr('class', 'qt-hk-line')
    .attr('d', d3.line().x(p => x(p.s.name)).y(p => y(p.l))(mine));
  mine.forEach(p => svg.append('circle').attr('class', 'qt-hk-focus')
    .attr('cx', x(p.s.name)).attr('cy', y(p.l)).attr('r', 6)
    .on('mousemove', evt => tip(evt, p)).on('mouseleave', VQ.tooltipHide));

  function tip(evt, p) {
    VQ.tooltipShow(`
      <div class="vq-tooltip__title">${esc(p.e.label)}</div>
      <div class="vq-tooltip__row">
        <span class="vq-tooltip__key">Sample</span><span>${esc(p.s.name)}</span>
        <span class="vq-tooltip__key">TPM</span><span>${_fmtTpm(p.e.bySample.get(p.s.name).tpm)}</span>
        <span class="vq-tooltip__key">HK median</span><span>${_fmtTpm(p.s.hkMed)} TPM</span>
        <span class="vq-tooltip__key">Ratio</span><span>${_fmtVal(Math.pow(2, p.l), 'hk')} (log₂ ${p.l.toFixed(2)})</span>
        ${p.e !== e ? '<span class="vq-tooltip__key"></span><span>click to make it the target</span>' : ''}
      </div>`, evt);
  }
}

// ── Inside the target: what its reads are made of ───────────────────────────
// family → its species · species → the clusters its contigs fall in ·
// cluster → the species each member resolved to (species agreement).

function _partOf(c) {
  if (_S.group === 'family')  return c.species;
  if (_S.group === 'cluster') return c.species;
  return c.cluster ? `${c.cluster} · ${_clusterSpecies.get(c.cluster) || ''}` : 'not in a cross-sample cluster';
}

function _drawParts(e) {
  const host = document.getElementById('qt-parts');
  if (!host) return;
  const esc = VQ.esc;
  const title = document.getElementById('qt-parts-title');
  const sub = document.getElementById('qt-parts-sub');
  const what = { family: 'Species in the Family', species: 'Clusters of the Species', cluster: 'Species of the Cluster Members' }[_S.group];
  if (title) title.textContent = what;
  if (sub) sub.textContent = {
    family:  'share of the family’s reads per species in each sample',
    species: 'share of the species’ reads per cross-sample cluster in each sample — the same colour in two samples is the same genotype',
    cluster: 'share of the cluster’s reads by each member’s own best-hit species — one colour everywhere means the members agree',
  }[_S.group];
  const legend = document.getElementById('qt-parts-legend');
  if (!e) { host.innerHTML = ''; if (legend) legend.innerHTML = ''; return; }

  const totals = new Map();
  e.contigs.forEach(c => totals.set(_partOf(c), (totals.get(_partOf(c)) || 0) + (c.reads || 0)));
  const top = [...totals.entries()].sort((a, b) => b[1] - a[1]).slice(0, _TOP_PARTS).map(([k]) => k);
  const color = new Map(top.map((k, i) => [k, _PART_COLORS[i % _PART_COLORS.length]]));
  const cols = _order.map(i => _samples[i]).filter(s => e.bySample.has(s.name));
  const card = document.getElementById('qt-parts-card');
  card?.classList.toggle('qt-card--single', totals.size === 1);
  if (totals.size === 1) {
    const only = [...totals.keys()][0];
    host.innerHTML = `<div class="qt-single">All of the target’s reads in ${cols.length} sample${cols.length === 1 ? '' : 's'} fall in one part: <b>${esc(only)}</b> — nothing to break down.</div>`;
    if (legend) legend.innerHTML = '';
    return;
  }

  const rowH = 26;
  const padL = Math.min(150, 14 + d3.max(cols, s => _tw(_trunc(s.name, 18), 7)));
  const padR = 18 + d3.max(cols, s => _tw(_int(d3.sum(e.contigs.filter(c => c.sample === s.name), c => c.reads || 0)) + ' reads', 6.8));
  const { svg, W } = _pxSvg(host, padL + padR + 160, cols.length * rowH + 8);
  const x = d3.scaleLinear().domain([0, 1]).range([padL, W - padR]);
  cols.forEach((s, j) => {
    const y = 4 + j * rowH;
    const parts = new Map();
    e.contigs.filter(c => c.sample === s.name).forEach(c => {
      const k = top.includes(_partOf(c)) ? _partOf(c) : null;
      parts.set(k, (parts.get(k) || 0) + (c.reads || 0));
    });
    const tot = d3.sum([...parts.values()]);
    const g = svg.append('g').attr('class', 'qt-row');
    g.append('rect').attr('class', 'qt-row__bg').attr('x', 0).attr('y', y).attr('width', W).attr('height', rowH);
    g.append('text').attr('class', 'qt-axis-strong').attr('x', 6).attr('y', y + rowH / 2)
      .attr('dominant-baseline', 'central').text(_trunc(s.name, 18));
    g.append('rect').attr('class', 'qt-track').attr('x', padL).attr('y', y + 5).attr('width', W - padR - padL)
      .attr('height', rowH - 10).attr('rx', 4);
    let acc = 0;
    if (tot > 0) top.concat([null]).forEach(k => {
      const r = parts.get(k) || 0;
      if (r <= 0) return;
      const f = r / tot;
      g.append('rect').attr('class', 'qt-seg').attr('x', x(acc)).attr('y', y + 5)
        .attr('width', Math.max(0.5, x(acc + f) - x(acc))).attr('height', rowH - 10)
        .attr('fill', k ? color.get(k) : _OTHER_COLOR)
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${esc(k || 'Other')}</div>
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">Sample</span><span>${esc(s.name)}</span>
            <span class="vq-tooltip__key">Share</span><span>${_fmtPct(f)} of the target’s reads</span>
            <span class="vq-tooltip__key">Reads</span><span>${_int(r)}</span>
          </div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
      acc += f;
    });
    g.append('text').attr('class', 'qt-num').attr('x', W - 6).attr('y', y + rowH / 2)
      .attr('text-anchor', 'end').attr('dominant-baseline', 'central')
      .text(`${_int(tot)} reads`);
  });
  if (legend) legend.innerHTML = top.map(k =>
    `<span class="ov-legend__item"><span class="ov-legend__dot" style="background:${color.get(k)}"></span>${esc(_trunc(k, 48))}</span>`).join('')
    + (totals.size > top.length ? `<span class="ov-legend__item"><span class="ov-legend__dot" style="background:${_OTHER_COLOR}"></span>Other (${totals.size - top.length})</span>` : '');
}

// ── Contigs of the target ───────────────────────────────────────────────────

function _renderContigs(e) {
  const host = document.getElementById('qt-contigs');
  if (!host) return;
  const esc = VQ.esc, NOV = window.vqNovelty;
  const sub = document.getElementById('qt-contigs-sub');
  if (!e) { host.innerHTML = ''; return; }
  const byName = new Map(_samples.map(s => [s.name, s]));
  const rows = e.contigs.slice().sort((a, b) => (b.reads || 0) - (a.reads || 0));
  const hasHk = _samples.some(s => s.hkMed);
  const showSp = _S.group !== 'species', showClu = _S.group !== 'cluster' && rows.some(c => c.cluster);
  const nLow = rows.filter(c => c.reads != null && c.reads < _LOW_READS).length;
  if (sub) sub.textContent = `${rows.length} contig${rows.length === 1 ? '' : 's'}${nLow ? ` · ${nLow} with < ${_LOW_READS} reads` : ''} · sorted by reads · click (or Enter) to open in the Sequence Viewer`;
  host.innerHTML = `
    <table class="vq-table vq-vt">
      <thead><tr>
        <th>Sample</th><th>Contig</th>${showSp ? '<th>Species</th>' : ''}${showClu ? '<th>Cluster</th>' : ''}
        <th>Novelty</th><th class="vq-vt-num">Length (bp)</th><th class="vq-vt-num">Reads</th>
        <th class="vq-vt-num">RPM</th><th class="vq-vt-num">TPM</th>${hasHk ? '<th class="vq-vt-num">× HK</th>' : ''}
        <th class="vq-vt-num" title="mean read depth over the contig">Depth</th>
        <th class="vq-vt-num" title="fraction of the contig covered by ≥1 read">Breadth</th>
      </tr></thead>
      <tbody>${rows.map(c => {
        const s = byName.get(c.sample);
        const rpm = c.reads != null && s.input ? c.reads / s.input * 1e6 : null;
        const hk = c.tpm != null && s.hkMed ? c.tpm / s.hkMed : null;
        const low = c.reads != null && c.reads < _LOW_READS;
        return `<tr data-gid="${esc(c.gid)}" tabindex="0" title="Open ${esc(c.id)} in the Sequence Viewer"${low ? ' class="qt-low"' : ''}>
          <td>${esc(c.sample)}</td>
          <td class="vq-td--mono">${esc(c.id)}</td>
          ${showSp ? `<td class="vq-vt-species">${esc(c.species)}</td>` : ''}
          ${showClu ? `<td class="vq-td--mono">${c.cluster ? esc(c.cluster) : '<span class="vq-vt-na">—</span>'}</td>` : ''}
          <td>${c.nov && NOV ? `<span class="vq-nov vq-nov--${c.nov}">${esc(NOV.label[c.nov])}</span>` : '<span class="vq-vt-na">—</span>'}</td>
          <td class="vq-vt-num">${_int(c.length)}</td>
          <td class="vq-vt-num">${c.reads == null ? '—' : _int(c.reads)}${low ? ' <span class="qt-low-tag">low</span>' : ''}</td>
          <td class="vq-vt-num">${_fmtVal(rpm, 'rpm')}</td>
          <td class="vq-vt-num">${_fmtTpm(c.tpm)}</td>
          ${hasHk ? `<td class="vq-vt-num">${_fmtVal(hk, 'hk')}</td>` : ''}
          <td class="vq-vt-num">${c.depth == null ? '<span class="vq-vt-na">—</span>' : c.depth.toFixed(1) + '×'}</td>
          <td class="vq-vt-num">${c.breadth == null ? '<span class="vq-vt-na">—</span>' : _breadthCell(c.breadth)}</td>
        </tr>`;
      }).join('')}</tbody>
    </table>`;
}

// ── Co-occurrence ───────────────────────────────────────────────────────────
// Pearson correlation of log abundance across samples (absent = 0) between
// the target and every other entity seen in ≥ 2 samples.

function _drawCooccurrence(e) {
  const host = document.getElementById('qt-co');
  if (!host) return;
  const esc = VQ.esc;
  const sub = document.getElementById('qt-co-sub');
  if (!e) { host.innerHTML = ''; return; }
  if (sub) sub.textContent = `Pearson r of log(1 + ${_METRICS[_S.metric].label}) across ${_samples.length} samples (absent = 0) · strongest positive and negative · faded = fewer than 3 shared samples · click a bar to make it the target`
    + (_samples.length < 6 ? ' · with so few samples, treat r as exploratory' : '');
  if (e.prev < 2) {
    host.innerHTML = '<div class="vq-empty">The target occurs in a single sample — co-occurrence needs at least two.</div>';
    return;
  }
  const vec = x => _samples.map(s => Math.log10(1 + (_val(x, s) || 0)));
  const t = vec(e);
  const corr = (a, b) => {
    const ma = d3.mean(a), mb = d3.mean(b);
    let n = 0, da = 0, db = 0;
    a.forEach((v, i) => { n += (v - ma) * (b[i] - mb); da += (v - ma) ** 2; db += (b[i] - mb) ** 2; });
    return da && db ? n / Math.sqrt(da * db) : null;
  };
  const all = _ents.filter(x => x !== e && x.prev >= 2)
    .map(x => ({ x, r: corr(t, vec(x)), both: _samples.filter(s => x.bySample.has(s.name) && e.bySample.has(s.name)).length }))
    .filter(d => d.r != null);
  const pos = all.filter(d => d.r > 0).sort((a, b) => b.r - a.r).slice(0, 8);
  const neg = all.filter(d => d.r < 0).sort((a, b) => a.r - b.r).slice(0, 4);
  const rows = pos.concat(neg);
  if (!rows.length) { host.innerHTML = '<div class="vq-empty">No other virus varies with the target.</div>'; return; }

  const rowH = 24;
  const avail = _innerW(host);
  const padR = 24 + _tw('r = -0.00', 6.8) + _tw('00 shared', 6.6);
  const padL = Math.max(140, Math.min(300, avail * 0.34));
  const lblChars = Math.floor((padL - 16) / 6.4);
  const { svg, W } = _pxSvg(host, padL + padR + 160, rows.length * rowH + 34 + (neg.length && pos.length ? 10 : 0));
  const x = d3.scaleLinear().domain([-1, 1]).range([padL, W - padR]);
  [-1, -0.5, 0, 0.5, 1].forEach(v => {
    svg.append('line').attr('class', v === 0 ? 'qt-zero' : 'ov-grid').attr('x1', x(v)).attr('x2', x(v))
      .attr('y1', 4).attr('y2', rows.length * rowH + 14);
    svg.append('text').attr('class', 'qt-axis').attr('x', x(v)).attr('y', rows.length * rowH + 28 + (neg.length && pos.length ? 10 : 0))
      .attr('text-anchor', 'middle').text(v);
  });
  rows.forEach((d, j) => {
    const y = 6 + j * rowH + (j >= pos.length && pos.length ? 10 : 0);
    const g = svg.append('g').attr('class', 'qt-row').style('cursor', 'pointer').on('click', () => _setTarget(d.x.key));
    g.append('rect').attr('class', 'qt-row__bg').attr('x', 0).attr('y', y).attr('width', W).attr('height', rowH);
    g.append('text').attr('class', 'qt-co__lbl').attr('x', padL - 10).attr('y', y + rowH / 2)
      .attr('text-anchor', 'end').attr('dominant-baseline', 'central')
      .text(_trunc(d.x.label + (d.x.sub ? ` · ${d.x.sub}` : ''), lblChars)).append('title').text(d.x.label);
    if (d.both < 3) g.attr('opacity', 0.5);
    g.append('rect').attr('class', d.r > 0 ? 'qt-co__pos' : 'qt-co__neg')
      .attr('x', Math.min(x(0), x(d.r))).attr('y', y + 5).attr('width', Math.abs(x(d.r) - x(0))).attr('height', rowH - 10).attr('rx', 3);
    g.append('text').attr('class', 'qt-num').attr('x', W - padR + 10).attr('y', y + rowH / 2)
      .attr('dominant-baseline', 'central').text(`r = ${d.r.toFixed(2)}`);
    g.append('text').attr('class', 'qt-num qt-num--muted').attr('x', W - 6).attr('y', y + rowH / 2)
      .attr('text-anchor', 'end').attr('dominant-baseline', 'central').text(`${d.both} shared`);
    g.on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${esc(d.x.label)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Pearson r</span><span>${d.r.toFixed(3)}</span>
          <span class="vq-tooltip__key">Samples with both</span><span>${d.both} of ${_samples.length}</span>
          <span class="vq-tooltip__key">Its samples</span><span>${d.x.prev}</span>
        </div>`, evt))
     .on('mouseleave', VQ.tooltipHide);
  });
}

// ── Abundance heatmap (independent explorer) ────────────────────────────────
// Every viral contig with Salmon estimates, restricted by an optional filter
// (one family / species / cluster) and grouped into rows at the chosen level
// (family, species, cluster or single contig).  Host rows can be added: the
// user's reference genes (gene by gene) and the bundled conserved housekeeping
// genes (kingdom totals).  They carry TPM only, so they need × HK or TPM.

function _collectHkGenes(samples) {
  const byName = new Map();
  samples.forEach(s => ((s.salmon.ref_hk && s.salmon.ref_hk.genes) || []).forEach(g => {
    if (!byName.has(g.name)) byName.set(g.name, { name: g.name, bySample: {} });
    byName.get(g.name).bySample[s.sample] = g.tpm;
  }));
  return [...byName.values()];
}

/* Metric value from summed reads / TPM in one sample (null = absent). */
function _metricOf(reads, tpm, s, present, metric) {
  if (!present) return null;
  if (metric === 'rpm') return s.input ? reads / s.input * 1e6 : null;
  if (metric === 'hk')  return s.hkMed ? tpm / s.hkMed : null;
  return tpm;
}

function _fillHeatmapFilter() {
  const sel = document.getElementById('qt-hm-filter');
  if (!sel) return;
  const esc = VQ.esc;
  const count = key => {
    const m = new Map();
    _contigs.forEach(c => { const k = key(c); if (k) m.set(k, (m.get(k) || 0) + (c.reads || 0)); });
    return [...m.entries()].sort((a, b) => b[1] - a[1]).map(([k]) => k);
  };
  const group = (label, prefix, keys, show = k => k) => keys.length ? `<optgroup label="${label}">${
    keys.map(k => `<option value="${prefix}:${esc(k)}">${esc(_trunc(show(k), 70))}</option>`).join('')}</optgroup>` : '';
  sel.innerHTML = `<option value="all">All viral contigs (${_contigs.length})</option>`
    + group('Family', 'family', count(c => c.family))
    + group('Species', 'species', count(c => c.species))
    + group('Cluster', 'cluster', count(c => c.cluster), k => `${k} · ${_clusterSpecies.get(k) || ''}`);
}

function _heatmapRows() {
  const cols = _order.map(i => _samples[i]);
  const m = _hm.metric;
  const [fType, ...rest] = _hm.filter.split(':');
  const fVal = rest.join(':');
  const pool = _hm.filter === 'all' ? _contigs : _contigs.filter(c => String(c[fType] ?? '') === fVal);

  const groups = new Map();
  pool.forEach(c => {
    let key, label, sub = '';
    if (_hm.level === 'contig')       { key = c.gid; label = c.id; sub = c.sample; }
    else if (_hm.level === 'cluster') { if (!c.cluster) return; key = c.cluster; label = _clusterSpecies.get(c.cluster) || c.cluster; sub = c.cluster; }
    else                              { key = c[_hm.level]; label = key; }
    if (!groups.has(key)) groups.set(key, { key, label, sub, by: new Map() });
    const by = groups.get(key).by;
    if (!by.has(c.sample)) by.set(c.sample, { reads: 0, tpm: 0 });
    by.get(c.sample).reads += c.reads || 0; by.get(c.sample).tpm += c.tpm || 0;
  });

  const q = _hm.q;
  let viral = [...groups.values()]
    .filter(g => !q || `${g.label} ${g.sub}`.toLowerCase().includes(q))
    .map(g => {
      const vals = cols.map(s => { const b = g.by.get(s.name); return _metricOf(b?.reads, b?.tpm, s, !!b, m); });
      return { kind: 'viral', key: g.key, label: g.label, sub: g.sub, vals,
               mean: d3.mean(vals, v => v || 0) || 0, prev: g.by.size };
    });
  const cmp = { mean: (a, b) => b.mean - a.mean, prev: (a, b) => b.prev - a.prev || b.mean - a.mean,
                name: (a, b) => a.label.localeCompare(b.label) }[_hm.sort];
  viral.sort(cmp);
  const total = viral.length;
  if (_hm.top) viral = viral.slice(0, _hm.top);

  const host = [];
  if (m !== 'rpm') {
    const conv = (tpm, s) => tpm == null ? null : m === 'hk' ? (s.hkMed ? tpm / s.hkMed : null) : tpm;
    if (_hm.ref && _hkGenes.length) {
      const mean = g => d3.mean(_samples, s => g.bySample[s.name] || 0) || 0;
      let genes = _hkGenes.slice().sort((a, b) => mean(b) - mean(a));
      if (_hm.refN) genes = genes.slice(0, _hm.refN);
      genes.forEach(g => host.push({ kind: 'ref', label: g.name, sub: '', vals: cols.map(s => conv(g.bySample[s.name], s)) }));
    }
    if (_hm.cons && _kingdoms.length) _kingdoms.forEach(k => host.push({
      kind: 'cons', label: _kgLabel(k), sub: '',
      vals: cols.map(s => { const c = (s.salmon.conserved || {})[k]; return c && c.detected > 0 ? conv(c.tpm_sum, s) : null; }),
    }));
  }
  return { rows: viral.concat(host), total, shown: viral.length, pool: pool.length };
}

/* Kingdom keys arrive upper-case from the bundled FASTA prefixes. */
function _kgLabel(k) {
  return String(k || '').charAt(0) + String(k || '').slice(1).toLowerCase();
}

/* Colour schemes.  Sequential ramps colour Log values (0 → max); diverging
   ramps colour z-scores and × HK log₂ ratios around 0.  Every ramp takes
   t ∈ [0, 1] from low to high; the ends are trimmed where a scheme turns
   too pale (or too dark) to read a cell value on. */
const _HM_PALETTES = {
  seq: {
    viridis: { label: 'Viridis', fn: t => d3.interpolateViridis(0.05 + 0.92 * t) },
    magma:   { label: 'Magma',   fn: t => d3.interpolateMagma(0.08 + 0.88 * t) },
    inferno: { label: 'Inferno', fn: t => d3.interpolateInferno(0.08 + 0.86 * t) },
    plasma:  { label: 'Plasma',  fn: t => d3.interpolatePlasma(0.05 + 0.9 * t) },
    cividis: { label: 'Cividis (colour-blind safe)', fn: t => d3.interpolateCividis(0.05 + 0.92 * t) },
    blues:   { label: 'Blues',   fn: t => d3.interpolateBlues(0.12 + 0.86 * t) },
    greens:  { label: 'Greens',  fn: t => d3.interpolateGreens(0.12 + 0.86 * t) },
    ylorrd:  { label: 'Yellow–Red', fn: t => d3.interpolateYlOrRd(0.08 + 0.9 * t) },
    ylgnbu:  { label: 'Yellow–Blue', fn: t => d3.interpolateYlGnBu(0.08 + 0.9 * t) },
    greys:   { label: 'Greys',   fn: t => d3.interpolateGreys(0.1 + 0.85 * t) },
  },
  div: {
    rdbu:     { label: 'Blue–Red',      fn: t => d3.interpolateRdBu(1 - t) },
    rdylbu:   { label: 'Blue–Yellow–Red', fn: t => d3.interpolateRdYlBu(1 - t) },
    puor:     { label: 'Purple–Orange', fn: t => d3.interpolatePuOr(1 - t) },
    brbg:     { label: 'Teal–Brown',    fn: t => d3.interpolateBrBG(1 - t) },
    piyg:     { label: 'Green–Pink',    fn: t => d3.interpolatePiYG(1 - t) },
    spectral: { label: 'Spectral',      fn: t => d3.interpolateSpectral(1 - t) },
  },
};

const _hmDiverging = () => _hm.scale === 'z' || _hm.metric === 'hk';

function _hmRamp(diverging) {
  const set = diverging ? _HM_PALETTES.div : _HM_PALETTES.seq;
  const p = set[diverging ? _hm.palDiv : _hm.palSeq] || Object.values(set)[0];
  return _hm.reverse ? t => p.fn(1 - t) : p.fn;
}

/* The picker lists the schemes that suit the current scale; each kind keeps
   its own choice, so switching Log ↔ z-score restores the previous pick. */
function _syncPalette(diverging) {
  const sel = document.getElementById('qt-hm-pal');
  if (!sel) return;
  const kind = diverging ? 'div' : 'seq';
  if (sel.dataset.kind !== kind) {
    sel.innerHTML = Object.entries(_HM_PALETTES[kind]).map(([k, p]) =>
      `<option value="${k}">${VQ.esc(p.label)}</option>`).join('');
    sel.dataset.kind = kind;
  }
  sel.value = diverging ? _hm.palDiv : _hm.palSeq;
  const ramp = _hmRamp(diverging);
  const sw = document.getElementById('qt-hm-swatch');
  if (sw) sw.style.background = `linear-gradient(90deg, ${d3.range(0, 1.01, 0.125).map(ramp).join(', ')})`;
  const hint = document.getElementById('qt-hm-palhint');
  if (hint) hint.textContent = diverging
    ? 'diverging scheme — centred on 0 (z-score / host baseline)'
    : 'sequential scheme — low → high';
}

function _drawHeatmap() {
  const host = document.getElementById('qt-hm');
  if (!host) return;
  const esc = VQ.esc;
  const cols = _order.map(i => _samples[i]);
  const { rows, total, shown, pool } = _heatmapRows();
  const m = _hm.metric;
  const levelName = { family: 'families', species: 'species', cluster: 'clusters', contig: 'contigs' }[_hm.level];
  const sub = document.getElementById('qt-hm-sub');
  if (sub) sub.textContent = `${shown} of ${total} ${levelName} from ${pool} contig${pool === 1 ? '' : 's'} · ${_METRICS[m].label}`
    + (_hm.scale === 'z' ? ' · colour = row z-score of log values' : m === 'hk' ? ' · colour = log₂ ratio, 0 = host housekeeping median' : ' · colour = log₁₀(1 + value)')
    + (m === 'tpm' ? ' · TPM compares within a sample only' : '');
  const hint = document.getElementById('qt-hm-addhint');
  if (hint) hint.classList.toggle('is-warn', m === 'rpm' && (_hm.ref || _hm.cons));
  if (!rows.length) { host.innerHTML = '<div class="vq-empty">No rows match the filter.</div>'; return; }

  const tx = v => v == null ? null : m === 'hk' ? (v > 0 ? Math.log2(v) : null) : Math.log10(1 + v);
  const Z = rows.map(r => {
    const v = r.vals.map(tx);
    if (_hm.scale !== 'z') return v;
    const f = v.filter(x => x != null);
    const mu = d3.mean(f) ?? 0, sd = f.length > 1 ? (d3.deviation(f) || 0) : 0;
    return v.map(x => x == null ? null : (sd ? (x - mu) / sd : 0));
  });
  const flat = Z.flat().filter(v => v != null);
  const diverging = _hmDiverging();
  _syncPalette(diverging);
  const pal = _hmRamp(diverging);
  let color, dom;
  if (diverging) {
    const mx = Math.max(1, d3.max(flat, v => Math.abs(v)) || 1);
    dom = [-mx, mx]; color = v => pal(0.5 + 0.5 * v / mx);
  } else {
    dom = [0, d3.max(flat) || 1]; color = v => pal(v / dom[1]);
  }

  const avail = _innerW(host) || 900;
  const labW = Math.min(340, Math.max(150, avail * 0.24)), padR = 48, rowH = 24;
  const longest = d3.max(cols, s => s.name.length) || 6;
  let cell = Math.max(28, Math.min(110, (avail - labW - padR) / cols.length));
  const rotate = cell < longest * 7 + 10;
  // A -45° label leans right: the last columns need room past the grid.
  const lean = rotate ? Math.min(20, longest) * 6.2 * 0.75 + 6 : 0;
  if (rotate && labW + cols.length * cell + Math.max(padR, lean) > avail)
    cell = Math.max(28, (avail - labW - Math.max(padR, lean)) / cols.length);
  const headH = (rotate ? Math.min(110, longest * 5.2 + 20) : 26) + (rows.some(x => x.kind !== 'viral') ? 12 : 0);
  const gaps = rows.map((r, i) => (i && r.kind !== rows[i - 1].kind ? 16 : 0));
  const yOf = i => headH + i * rowH + d3.sum(gaps.slice(0, i + 1));
  const H = yOf(rows.length - 1) + rowH + 48;
  const { svg, W } = _pxSvg(host, labW + Math.max(padR, lean) + cols.length * cell, H);
  svg.append('rect').attr('width', W).attr('height', H).attr('fill', 'var(--vq-surface)');
  const labChars = Math.floor((labW - 16) / 6.6);

  cols.forEach((s, c) => {
    const x = labW + c * cell + cell / 2;
    const t = svg.append('text').attr('class', 'qt-axis-strong').text(_trunc(s.name, 20));
    if (rotate) t.attr('transform', `translate(${x + 3},${headH - 6}) rotate(-45)`);
    else t.attr('x', x).attr('y', headH - 9).attr('text-anchor', 'middle');
  });
  svg.append('text').attr('class', 'qt-axis').attr('x', labW + cols.length * cell + 8).attr('y', headH - 9).text('in');

  const section = { viral: `viral ${levelName}`, ref: 'reference genes (user panel)', cons: 'conserved housekeeping · kingdom totals' };
  rows.forEach((r, i) => {
    const y = yOf(i);
    if ((gaps[i] || i === 0) && rows.some(x => x.kind !== 'viral')) svg.append('text').attr('class', 'qt-hm-section')
      .attr('x', 6).attr('y', y - 4).text(section[r.kind]);
    const lab = r.kind === 'viral' && _hm.level === 'contig' ? `${r.sub} · ${r.label}`
              : r.kind === 'viral' && _hm.level === 'cluster' ? `${r.sub} · ${r.label}` : r.label;
    const lt = svg.append('text').attr('class', `qt-hm-lbl qt-hm-lbl--${r.kind}${_hm.level === 'contig' || _hm.level === 'cluster' ? ' qt-hm-lbl--mono' : ''}${r.kind === 'viral' ? ' qt-hm-lbl--link' : ''}`)
      .attr('x', 6).attr('y', y + rowH / 2).attr('dominant-baseline', 'central')
      .text(_trunc(lab, labChars));
    lt.append('title').text(r.kind === 'viral' ? `${lab} — click to inspect in section 3` : lab);
    if (r.kind === 'viral') {
      const go = () => _inspectFromHeatmap(r);
      lt.attr('tabindex', 0).attr('role', 'button').on('click', go)
        .on('keydown', ev => { if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); go(); } });
      if (_isCurrentTarget(r)) svg.insert('rect', ':first-child').attr('class', 'qt-hm-rowsel')
        .attr('x', 0).attr('y', y).attr('width', labW + cols.length * cell + 40).attr('height', rowH).attr('rx', 4);
    }
    cols.forEach((s, c) => {
      const x = labW + c * cell, z = Z[i][c], raw = r.vals[c];
      if (z == null) {
        svg.append('rect').attr('class', 'qt-hm-na').attr('x', x + 1.5).attr('y', y + 1.5)
          .attr('width', cell - 3).attr('height', rowH - 3).attr('rx', 3);
        return;
      }
      const fill = color(z);
      svg.append('rect').attr('x', x + 1.5).attr('y', y + 1.5).attr('width', cell - 3).attr('height', rowH - 3).attr('rx', 3)
        .attr('fill', fill).attr('class', 'qt-hm-cell')
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${esc(lab)}</div>
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">Sample</span><span>${esc(s.name)}</span>
            <span class="vq-tooltip__key">${esc(_METRICS[m].label)}</span><span>${_fmtVal(raw, m)}</span>
          </div>`, evt))
        .on('mouseleave', VQ.tooltipHide)
        .on('click', () => { if (r.kind === 'viral') _inspectFromHeatmap(r); })
        .style('cursor', r.kind === 'viral' ? 'pointer' : null);
      if (_hm.values && cell >= 40) svg.append('text').attr('class', 'qt-hm-v')
        .attr('x', x + cell / 2).attr('y', y + rowH / 2).attr('text-anchor', 'middle').attr('dominant-baseline', 'central')
        .attr('fill', d3.hsl(d3.color(fill)).l < 0.55 ? '#fff' : '#1e293b')
        .text(m === 'hk' ? _fmtVal(raw, 'hk') : _fmtShort(raw));
    });
    const prev = r.vals.filter(v => v != null && v > 0).length;   // detected with a non-zero estimate
    svg.append('text').attr('class', 'qt-num qt-num--muted').attr('x', labW + cols.length * cell + 8).attr('y', y + rowH / 2)
      .attr('dominant-baseline', 'central').text(`${prev}/${cols.length}`);
  });

  const ly = H - 26, lw = Math.min(220, cols.length * cell);
  const grad = svg.append('defs').append('linearGradient').attr('id', 'qt-hm-grad');
  d3.range(0, 1.01, 0.1).forEach(f => grad.append('stop').attr('offset', f).attr('stop-color', color(dom[0] + f * (dom[1] - dom[0]))));
  svg.append('rect').attr('x', labW).attr('y', ly).attr('width', lw).attr('height', 8).attr('rx', 4).attr('fill', 'url(#qt-hm-grad)');
  const lbl = v => _hm.scale === 'z' ? (v > 0 ? '+' : '') + v.toFixed(1) + ' z'
    : m === 'hk' ? (v > 0 ? '+' : '') + v.toFixed(1) + ' log₂' : _fmtShort(Math.pow(10, v) - 1) + ' ' + _METRICS[m].label;
  svg.append('text').attr('class', 'qt-axis').attr('x', labW).attr('y', ly + 20).text(lbl(dom[0]));
  svg.append('text').attr('class', 'qt-axis').attr('x', labW + lw).attr('y', ly + 20).attr('text-anchor', 'end').text(lbl(dom[1]));
  svg.append('rect').attr('class', 'qt-hm-na').attr('x', labW + lw + 22).attr('y', ly - 1).attr('width', 14).attr('height', 10).attr('rx', 2);
  svg.append('text').attr('class', 'qt-axis').attr('x', labW + lw + 42).attr('y', ly + 7).text('not detected');
}

function _heatmapCsv() {
  const cols = _order.map(i => _samples[i]);
  const { rows } = _heatmapRows();
  return _csv(['row_type', 'level', 'row', 'id', ...cols.map(s => `${s.name}_${_hm.metric}`)],
    rows.map(r => [r.kind === 'viral' ? 'viral' : r.kind === 'ref' ? 'reference_gene' : 'conserved_kingdom',
                   r.kind === 'viral' ? _hm.level : '', r.label, r.sub, ...r.vals.map(v => _num(v))]));
}

// ── Libraries card · heatmap row → target · sticky context bar ─────────────

function _breadthCell(b) {
  const p = 100 * b, cls = b >= 0.8 ? 'hi' : b >= 0.5 ? 'mid' : 'lo';
  return `<span class="vq-q vq-q--${cls}" title="${p.toFixed(1)}% of the contig covered by ≥1 read">${p >= 99.95 ? '100' : p.toFixed(0)}%</span>`;
}

function _libRows() {
  const species = new Map();
  _contigs.forEach(c => {
    if (!species.has(c.sample)) species.set(c.sample, { all: new Set(), low: new Map() });
    const sp = species.get(c.sample);
    sp.all.add(c.species);
    sp.low.set(c.species, (sp.low.get(c.species) || 0) + (c.reads || 0));
  });
  const order = _order.length ? _order.map(i => _samples[i]) : _samples;   // may run before _rebuild()
  return order.map(s => {
    const sp = species.get(s.name);
    const viral = s.viralReads ?? d3.sum(_contigs.filter(c => c.sample === s.name), c => c.reads || 0);
    return {
      s, input: s.input, rate: s.rate, viral,
      vrpm: s.input ? viral / s.input * 1e6 : null,
      nSp: sp ? sp.all.size : 0,
      nLow: sp ? [...sp.low.values()].filter(r => r < _LOW_READS).length : 0,
      hk: s.hkMed,
    };
  });
}

function _renderLibraries() {
  const host = document.getElementById('qt-lib');
  if (!host) return;
  const esc = VQ.esc;
  const rows = _libRows();
  const maxV = d3.max(rows, r => r.vrpm) || 1;
  const medIn = d3.median(rows, r => r.input) || 0;
  const hasHk = rows.some(r => r.hk);
  const sub = document.getElementById('qt-lib-sub');
  if (sub) sub.textContent = `${rows.length} libraries · viral load = viral reads per million input reads (bar, log scale) · `
    + `depth flagged when < ⅓ of the median library (${_int(medIn)} reads) · low-support species have < ${_LOW_READS} reads`;
  const lg = v => v > 0 ? Math.log10(1 + v) / Math.log10(1 + maxV) : 0;
  host.innerHTML = `
    <table class="vq-table vq-vt qt-lib">
      <thead><tr>
        <th>Sample</th>
        <th class="vq-vt-num">Input reads</th>
        <th class="vq-vt-num">Mapped</th>
        <th class="vq-vt-num">Viral reads</th>
        <th class="qt-lib__barcol">Viral load (RPM)</th>
        <th class="vq-vt-num" title="distinct best-hit species with Salmon reads">Viral species</th>
        ${hasHk ? '<th class="vq-vt-num" title="median TPM of the reference housekeeping genes — the × HK baseline">HK median</th>' : ''}
      </tr></thead>
      <tbody>${rows.map(r => {
        const shallow = medIn && r.input && r.input < medIn / 3;
        const lowMap = r.rate != null && r.rate < 50;
        return `<tr>
          <td>${esc(r.s.name)}</td>
          <td class="vq-vt-num">${_int(r.input)}${shallow ? ' <span class="qt-low-tag" title="much shallower than the other libraries — absences here are weak evidence">shallow</span>' : ''}</td>
          <td class="vq-vt-num">${r.rate == null ? '—' : r.rate.toFixed(1) + '%'}${lowMap ? ' <span class="qt-low-tag" title="under half of the reads mapped to the index">low</span>' : ''}</td>
          <td class="vq-vt-num">${_int(r.viral)}</td>
          <td class="qt-lib__barcol"><span class="qt-lib__bar"><span style="width:${(100 * lg(r.vrpm)).toFixed(1)}%"></span></span>
              <span class="qt-lib__val">${r.vrpm == null ? '—' : _fmtShort(r.vrpm)}</span></td>
          <td class="vq-vt-num">${r.nSp}${r.nLow ? ` <span class="vq-vt-na" title="${r.nLow} of them with < ${_LOW_READS} reads">(${r.nLow} low)</span>` : ''}</td>
          ${hasHk ? `<td class="vq-vt-num">${r.hk ? _fmtTpm(r.hk) + ' TPM' : '—'}</td>` : ''}
        </tr>`;
      }).join('')}</tbody>
    </table>`;
}

function _libCsv() {
  return _csv(['sample', 'input_reads', 'mapping_rate', 'viral_reads', 'viral_rpm', 'viral_species', 'low_support_species', 'hk_median_tpm'],
    _libRows().map(r => [r.s.name, _num(r.input), _num(r.rate), _num(r.viral), _num(r.vrpm), r.nSp, r.nLow, _num(r.hk)]));
}

/* Heatmap row → target of section 3 (contig rows open their species). */
function _isCurrentTarget(r) {
  const lvl = _hm.level === 'contig' ? null : _hm.level;
  return lvl === _S.group && r.key === _S.target;
}

function _inspectFromHeatmap(r) {
  let group = _hm.level, key = r.key;
  if (group === 'contig') { const c = _contigs.find(x => x.gid === r.key); group = 'species'; key = c?.species; }
  if (!key) return;
  if (_S.group !== group) {
    _S.group = group;
    document.querySelectorAll('#qt-group [data-group]').forEach(x => x.classList.toggle('active', x.dataset.group === group));
    _S.q = ''; const sIn = document.getElementById('qt-search'); if (sIn) sIn.value = '';
    _ents = _buildEntities();
  }
  _S.target = null;
  if (_ents.some(e => e.key === key)) { _S.target = key; _fillSelect(); _renderTarget(); }
  document.getElementById('qt-drill')?.scrollIntoView({ behavior: 'smooth', block: 'start' });
}

/* Slim bar that keeps the current target and metric in view while the
   drill-down cards scroll (they all describe this one target). */
function _renderContextBar(e) {
  const bar = document.getElementById('qt-ctx');
  if (!bar) return;
  const esc = VQ.esc;
  bar.innerHTML = e ? `<span class="qt-ctx__k">Inspecting</span><span class="qt-ctx__name">${esc(e.label)}</span>
    ${e.sub ? `<span class="vq-badge vq-badge--cluster">${esc(e.sub)}</span>` : ''}
    <span class="qt-ctx__meta">${_GROUP_LABEL[_S.group]} · ${e.prev}/${_samples.length} samples · ${_METRICS[_S.metric].label}</span>
    <button class="vq-btn vq-btn--sm vq-btn--ghost qt-ctx__up" type="button">Change target ↑</button>` : '';
  bar.querySelector('.qt-ctx__up')?.addEventListener('click', () =>
    document.getElementById('qt-drill')?.scrollIntoView({ behavior: 'smooth', block: 'start' }));
}

function _wireContextBar() {
  // A scroll listener, not an IntersectionObserver: a jump (heatmap click,
  // Home/End, anchor) can move the target card from below the viewport to
  // above it without ever intersecting, and the observer would never fire.
  const card = document.querySelector('#section-quant .qt-target');
  const bar = document.getElementById('qt-ctx');
  const drill = document.getElementById('qt-drill');
  if (!card || !bar || !drill) return;
  if (window.__qtCtxScroll) window.removeEventListener('scroll', window.__qtCtxScroll);
  let queued = false;
  const sync = () => {
    queued = false;
    const navH = parseFloat(getComputedStyle(document.documentElement).getPropertyValue('--vq-nav-h')) || 58;
    const on = !document.getElementById('section-quant').hidden
      && card.getBoundingClientRect().bottom < navH
      && drill.getBoundingClientRect().bottom > navH + 140;
    if (on !== bar.classList.contains('is-on')) {
      bar.classList.toggle('is-on', on);
      bar.setAttribute('aria-hidden', on ? 'false' : 'true');
    }
  };
  window.__qtCtxScroll = () => { if (!queued) { queued = true; requestAnimationFrame(sync); } };
  window.addEventListener('scroll', window.__qtCtxScroll, { passive: true });
  sync();
}

// ── CSV exports (plain numbers, RFC 4180 quoting) ───────────────────────────

function _csv(head, rows) {
  const cell = v => {
    if (v == null || (typeof v === 'number' && isNaN(v))) return '';
    const s = String(v);
    return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  return [head.map(cell).join(','), ...rows.map(r => r.map(cell).join(','))].join('\r\n') + '\r\n';
}

const _num = (v, p = 6) => (v == null || isNaN(v)) ? null : +(+v).toPrecision(p);

function _loadCsv() {
  const e = _target();
  if (!e) return _csv(['sample'], []);
  return _csv(
    ['target_type', 'target', 'sample', 'detected', 'contigs', 'reads', 'rpm', 'tpm', 'hk_ratio', 'share_of_viral_reads', 'rank_in_sample'],
    _order.map(i => _samples[i]).map(s => {
      const b = e.bySample.get(s.name), sh = _shareOf(e, s);
      return [_S.group, e.sub || e.label, s.name, b ? 1 : 0, b ? b.n : 0, b ? _num(b.reads) : 0,
              _num(_val(e, s, 'rpm')), b ? _num(b.tpm) : null, _num(_val(e, s, 'hk')), _num(sh.share), sh.rank];
    }));
}

function _contigsCsv() {
  const e = _target();
  if (!e) return _csv(['contig_id'], []);
  const byName = new Map(_samples.map(s => [s.name, s]));
  return _csv(
    ['sample', 'contig_id', 'species', 'family', 'cluster', 'novelty', 'length_bp', 'reads', 'rpm', 'tpm', 'hk_ratio', 'mean_depth', 'breadth_1x'],
    e.contigs.slice().sort((a, b) => (b.reads || 0) - (a.reads || 0)).map(c => {
      const s = byName.get(c.sample);
      return [c.sample, c.id, c.species, c.family, c.cluster, c.nov, c.length, _num(c.reads),
              c.reads != null && s.input ? _num(c.reads / s.input * 1e6) : null, _num(c.tpm),
              c.tpm != null && s.hkMed ? _num(c.tpm / s.hkMed) : null, _num(c.depth), _num(c.breadth)];
    }));
}

window.vqInitQuant = vqInitQuant;
})();
