/* This file's private helpers live in an IIFE so they don't collide across sections. */
// __VQ_WRAPPED__
(function () {
'use strict';

/* ============================================================
   section_salmon.js — Section 5: Salmon Quantification

   Two pathways:
     reference  — viral + bundled HK + ref-HK + transcriptome
     de_novo    — assembled contigs with viral/HK-matched prefixes

   Features:
     • KPI summary strip (mapping rate, total reads, viral load, host kingdom)
     • Clean control bar: search, Linear/Log scale, TPM/Reads, Cluster/Sequence,
       sort order, EVE origin filter (when EVEs exist), min/max thresholds,
       housekeeping overlay toggle, reset & PNG/SVG/CSV export
     • Lollipop + boxplot viral chart with zebra striping, EVE colour-coding,
       value labels, and click-to-inspect in Sequence Viewer
     • Per-kingdom housekeeping breakdown, Ref-HK and Pfam-HK charts
   ============================================================ */

const _SQ = {
  data:      null,
  clusters:  null,
  metric:    'tpm',
  scale:     'linear',     // 'linear' | 'log'
  pathway:   'reference',
  showHK:    false,
  groupMode: 'cluster',
  sortBy:    'desc',       // 'desc' | 'asc' | 'name'
  eveScope:  'all',        // 'all' | 'exogenous' | 'eve'
  search:    '',
  minVal:    0,
  maxVal:    null,
  resizeT:   null,
  seqMeta:   new Map(),    // seq_id → { eve, species, family, length }
};

const _KG_LABEL = {
  MAMMALS:    'Mammals',
  ARTHROPODS: 'Arthropods',
  PLANTS:     'Plants',
  FISH:       'Fish',
  FUNGI:      'Fungi',
  BACTERIA:   'Bacteria',
  NEMATODES:  'Nematodes',
  HUMAN:      'Human',
  MOUSE:      'Mouse',
};

const _KG_ABBR = {
  MAMMALS:    'MAM',
  ARTHROPODS: 'ART',
  PLANTS:     'PLT',
  FISH:       'FSH',
  FUNGI:      'FNG',
  BACTERIA:   'BAC',
  NEMATODES:  'NEM',
  HUMAN:      'HSA',
  MOUSE:      'MMU',
};

function _kgLabel(k) { return _KG_LABEL[k] || (k.charAt(0) + k.slice(1).toLowerCase()); }
function _kgAbbr(k)  { return _KG_ABBR[k]  || k.slice(0, 3).toUpperCase(); }

function _buildSeqMeta() {
  const m = new Map();
  const seqs = (typeof VQ_REPORT !== 'undefined' && VQ_REPORT && VQ_REPORT.sequences) ? VQ_REPORT.sequences : [];
  seqs.forEach(s => {
    const ev = s.eve_result && (s.eve_result.hits || []).length ? s.eve_result.status : 'exogenous';
    const hits = (s.blastx_nr_hits && s.blastx_nr_hits.length) ? s.blastx_nr_hits : (s.blastx_hits || []);
    const sp = hits.length ? (hits[0].species || hits[0].subject_title || '') : '';
    m.set(s.id, {
      eve: ev,
      species: sp,
      family: s.taxonomy?.family || '',
      length: s.length || 0,
    });
  });
  return m;
}

function _isEveName(name) {
  const meta = _SQ.seqMeta.get(name);
  return meta && meta.eve !== 'exogenous' ? meta.eve : null;
}

function vqInitSalmon(salmonQuant, clusters) {
  const el = document.getElementById('section-salmon');
  if (!el) return;

  _SQ.data     = salmonQuant;
  _SQ.clusters = clusters || [];
  _SQ.pathway  = salmonQuant.pathway || 'reference';
  _SQ.seqMeta  = _buildSeqMeta();

  const viralRaw = salmonQuant.viral_quant || [];
  const hasClusters = _SQ.clusters.length > 0;
  if (!hasClusters) _SQ.groupMode = 'individual';

  const hasEve = viralRaw.some(v => _isEveName(v.name) !== null);
  const isRef  = _SQ.pathway === 'reference';
  const hkTitle = isRef ? 'Housekeeping Genes' : 'HK-Matched Contigs';
  const refHkData = salmonQuant.ref_hk_quant || [];
  const showRefHk = isRef && refHkData.length > 0;

  const pathwayBadge = isRef
    ? '<span class="vq-badge vq-badge--cluster">Reference pathway</span>'
    : '<span class="vq-badge vq-badge--viral">De Novo pathway</span>';

  el.innerHTML = `
    <div class="vq-section-header">
      <div>
        <div class="vq-section-title">Salmon Quantification ${pathwayBadge}</div>
        <div class="vq-section-sub">
          Read-level expression of viral contigs &amp; host housekeeping benchmarks
        </div>
      </div>
      <div class="vq-section-actions">
        <div class="vq-menu" id="sq-export-menu">
          <button class="vq-btn vq-btn--sm vq-btn--ghost" data-menu-toggle type="button">
            Export
            <svg width="10" height="10" viewBox="0 0 24 24" fill="none"
                 stroke="currentColor" stroke-width="2.5">
              <polyline points="6 9 12 15 18 9"/>
            </svg>
          </button>
          <div class="vq-menu__panel" role="menu">
            <button class="vq-menu__item" data-fmt="png" role="menuitem" type="button">PNG image</button>
            <button class="vq-menu__item" data-fmt="svg" role="menuitem" type="button">SVG vector</button>
            <button class="vq-menu__item" data-fmt="csv" role="menuitem" type="button">CSV table</button>
          </div>
        </div>
      </div>
    </div>

    <div class="vq-stats-row vq-stats-row--top" id="sq-kpis" style="margin-bottom:var(--vq-space-3)"></div>

    <div class="vq-sq-controls">
      <div class="vq-sq-controls__row">
        <div class="vq-search-wrap vq-sq-search">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none"
               stroke="currentColor" stroke-width="2" aria-hidden="true">
            <circle cx="11" cy="11" r="8"/><line x1="21" y1="21" x2="16.65" y2="16.65"/>
          </svg>
          <input class="vq-input" id="sq-search" type="search"
                 placeholder="Filter sequence, species, family…" aria-label="Filter quantified sequences">
        </div>

        <div class="vq-toggle" role="tablist" aria-label="Metric">
          <button class="vq-toggle__btn ${_SQ.metric === 'tpm' ? 'active' : ''}"
                  id="sq-btn-tpm" data-metric="tpm" type="button"
                  role="tab" aria-selected="${_SQ.metric === 'tpm'}">TPM</button>
          <button class="vq-toggle__btn ${_SQ.metric === 'num_reads' ? 'active' : ''}"
                  id="sq-btn-reads" data-metric="num_reads" type="button"
                  role="tab" aria-selected="${_SQ.metric === 'num_reads'}">Reads</button>
        </div>

        <div class="vq-toggle" role="tablist" aria-label="Axis scale">
          <button class="vq-toggle__btn ${_SQ.scale === 'linear' ? 'active' : ''}"
                  id="sq-scale-linear" data-scale="linear" type="button"
                  role="tab" aria-selected="${_SQ.scale === 'linear'}">Linear</button>
          <button class="vq-toggle__btn ${_SQ.scale === 'log' ? 'active' : ''}"
                  id="sq-scale-log" data-scale="log" type="button"
                  role="tab" aria-selected="${_SQ.scale === 'log'}">Log scale</button>
        </div>

        <div class="vq-toggle" role="tablist" aria-label="Group mode"${hasClusters ? '' : ' style="display:none"'}>
          <button class="vq-toggle__btn ${_SQ.groupMode === 'cluster' ? 'active' : ''}"
                  id="sq-btn-cluster" data-group="cluster" type="button"
                  role="tab" aria-selected="${_SQ.groupMode === 'cluster'}">By Cluster</button>
          <button class="vq-toggle__btn ${_SQ.groupMode === 'individual' ? 'active' : ''}"
                  id="sq-btn-individual" data-group="individual" type="button"
                  role="tab" aria-selected="${_SQ.groupMode === 'individual'}">By Sequence</button>
        </div>

        ${hasEve ? `
        <div class="vq-toggle" role="tablist" aria-label="Origin filter">
          <button class="vq-toggle__btn active" data-sq-eve="all" type="button">All</button>
          <button class="vq-toggle__btn" data-sq-eve="exogenous" type="button">Hide EVEs</button>
          <button class="vq-toggle__btn" data-sq-eve="eve" type="button">EVEs only</button>
        </div>` : ''}
      </div>

      <div class="vq-sq-controls__row vq-sq-controls__row--sub">
        <div class="vq-filter-group">
          <span class="vq-filter-label">Sort</span>
          <select class="vq-select vq-sq-select" id="sq-sort" aria-label="Sort viral sequences">
            <option value="desc">Highest expression</option>
            <option value="asc">Lowest expression</option>
            <option value="name">Sequence ID (A→Z)</option>
          </select>
        </div>

        <div class="vq-filter-group">
          <span class="vq-filter-label" id="sq-min-label">TPM range</span>
          <div class="vq-range">
            <input class="vq-input vq-input--sm" type="number" id="sq-min-val"
                   min="0" step="0.01" placeholder="min" aria-label="Minimum value threshold">
            <span class="vq-filter-sep">–</span>
            <input class="vq-input vq-input--sm" type="number" id="sq-max-val"
                   min="0" step="0.01" placeholder="max" aria-label="Maximum value threshold">
          </div>
        </div>

        <label class="vq-filter-check">
          <input type="checkbox" id="sq-show-hk">
          Overlay HK maxima
        </label>

        <button class="vq-btn vq-btn--ghost vq-btn--sm" id="sq-reset" type="button" style="margin-left:auto">
          Reset
        </button>
      </div>
    </div>

    <div class="vq-sq-grid" id="sq-grid">
      <div class="vq-card" style="display:flex;flex-direction:column;min-width:0">
        <div class="vq-card__header">
          <div>
            <div class="vq-card__title">Viral Sequences</div>
            <div class="vq-chart-card__sub" id="sq-viral-sub">click any row to inspect in Sequence Viewer</div>
          </div>
          <span class="vq-panel__count" id="sq-viral-count">0</span>
        </div>
        <div class="vq-card__body" style="padding:12px 14px;flex:1;overflow-x:auto">
          <div id="sq-viral-wrap" style="width:100%"></div>
        </div>
      </div>

      <div class="vq-card" style="display:flex;flex-direction:column;min-width:0">
        <div class="vq-card__header">
          <div>
            <div class="vq-card__title">${hkTitle}</div>
            <div class="vq-chart-card__sub">host provenance benchmark (log)</div>
          </div>
          <span class="vq-panel__count" id="sq-cons-count">0</span>
        </div>
        <div class="vq-card__body" id="sq-cons-wrap" style="padding:12px 14px;flex:1"></div>
      </div>
    </div>

    ${showRefHk ? `
    <div class="vq-card" style="margin-top:var(--vq-space-3)">
      <div class="vq-card__header">
        <div class="vq-card__title">Reference Housekeeping Genes</div>
        <span class="vq-panel__count" id="sq-refhk-count">0</span>
      </div>
      <div class="vq-card__body" id="sq-refhk-wrap" style="padding:12px 14px"></div>
    </div>` : ''}

    ${_SQ.pathway === 'reference' ? _renderHostHits(salmonQuant.host_viral_hits || []) : ''}

    ${(salmonQuant.pfam_hk_quant || []).length ? `
    <div class="vq-card" style="margin-top:var(--vq-space-3)">
      <div class="vq-card__header">
        <div class="vq-card__title">Housekeeping Domains (Pfam)</div>
        <span class="vq-panel__count" id="sq-pfamhk-count">0</span>
      </div>
      <div class="vq-card__body" style="padding:12px 14px;overflow-x:auto">
        <div id="sq-pfamhk-wrap" style="width:100%"></div>
      </div>
    </div>` : ''}
  `;

  // Wire search, min/max, sort, scale, metric, group, EVE scope, HK overlay & reset
  document.getElementById('sq-search')?.addEventListener('input', e => {
    _SQ.search = (e.target.value || '').trim().toLowerCase();
    _drawViralPanel();
    _drawPfamHkPanel();
  });
  document.getElementById('sq-min-val')?.addEventListener('input', e => {
    const v = parseFloat(e.target.value);
    _SQ.minVal = isNaN(v) || v < 0 ? 0 : v;
    _drawViralPanel();
    _drawPfamHkPanel();
  });
  document.getElementById('sq-max-val')?.addEventListener('input', e => {
    const v = parseFloat(e.target.value);
    _SQ.maxVal = isNaN(v) || v <= 0 ? null : v;
    _drawViralPanel();
    _drawPfamHkPanel();
  });
  document.getElementById('sq-sort')?.addEventListener('change', e => {
    _SQ.sortBy = e.target.value;
    _drawViralPanel();
    _drawPfamHkPanel();
  });
  document.querySelectorAll('[data-group]').forEach(btn => {
    btn.addEventListener('click', () => _setGroupMode(btn.dataset.group));
  });
  document.querySelectorAll('[data-metric]').forEach(btn => {
    btn.addEventListener('click', () => _setMetric(btn.dataset.metric));
  });
  document.querySelectorAll('[data-scale]').forEach(btn => {
    btn.addEventListener('click', () => _setScale(btn.dataset.scale));
  });
  document.querySelectorAll('[data-sq-eve]').forEach(btn => {
    btn.addEventListener('click', () => {
      _SQ.eveScope = btn.dataset.sqEve;
      document.querySelectorAll('[data-sq-eve]').forEach(b => b.classList.toggle('active', b === btn));
      _drawKpis();
      _drawViralPanel();
    });
  });
  document.getElementById('sq-show-hk')?.addEventListener('change', e => {
    _SQ.showHK = e.target.checked;
    _drawViralPanel();
  });
  document.getElementById('sq-reset')?.addEventListener('click', () => {
    _SQ.search = '';
    _SQ.minVal = 0;
    _SQ.maxVal = null;
    _SQ.sortBy = 'desc';
    _SQ.eveScope = 'all';
    _SQ.scale = 'linear';
    _SQ.showHK = false;
    const s = document.getElementById('sq-search'); if (s) s.value = '';
    const mn = document.getElementById('sq-min-val'); if (mn) mn.value = '';
    const mx = document.getElementById('sq-max-val'); if (mx) mx.value = '';
    const so = document.getElementById('sq-sort'); if (so) so.value = 'desc';
    const hk = document.getElementById('sq-show-hk'); if (hk) hk.checked = false;
    document.querySelectorAll('[data-sq-eve]').forEach(b => b.classList.toggle('active', b.dataset.sqEve === 'all'));
    _setScale('linear');
    _draw();
  });

  // Export menu (PNG / SVG / CSV)
  const exportMenu = document.getElementById('sq-export-menu');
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
      if (item.dataset.fmt === 'csv') {
        _exportSalmonCsv();
        return;
      }
      const svg = document.querySelector('#sq-viral-wrap svg');
      if (!svg) return;
      if (item.dataset.fmt === 'png') VQ.exportPNG(svg, 'salmon_viral.png');
      else                            VQ.exportSVG(svg, 'salmon_viral.svg');
    });
  });

  window.addEventListener('resize', () => {
    clearTimeout(_SQ.resizeT);
    _SQ.resizeT = setTimeout(_draw, 140);
  });

  let lastW = 0;
  const ro = new ResizeObserver(() => {
    const w = document.getElementById('sq-viral-wrap')?.clientWidth || 0;
    if (!w || w === lastW) return;
    lastW = w;
    clearTimeout(_SQ.resizeT);
    _SQ.resizeT = setTimeout(_draw, 60);
  });
  const viralWrap = document.getElementById('sq-viral-wrap');
  if (viralWrap) ro.observe(viralWrap);

  _draw();
}

function _setGroupMode(mode) {
  _SQ.groupMode = mode;
  document.querySelectorAll('[data-group]').forEach(btn => {
    const active = btn.dataset.group === mode;
    btn.classList.toggle('active', active);
    btn.setAttribute('aria-selected', String(active));
  });
  _drawViralPanel();
  _drawPfamHkPanel();
}

function _setMetric(metric) {
  _SQ.metric = metric;
  document.querySelectorAll('[data-metric]').forEach(btn => {
    const active = btn.dataset.metric === metric;
    btn.classList.toggle('active', active);
    btn.setAttribute('aria-selected', String(active));
  });
  const lbl  = document.getElementById('sq-min-label');
  const inp  = document.getElementById('sq-min-val');
  const inp2 = document.getElementById('sq-max-val');
  if (lbl)  lbl.textContent = metric === 'tpm' ? 'TPM range' : 'Reads range';
  if (inp)  inp.step  = metric === 'tpm' ? '0.01' : '1';
  if (inp2) inp2.step = metric === 'tpm' ? '0.01' : '1';
  _draw();
}

function _setScale(scale) {
  _SQ.scale = scale;
  document.querySelectorAll('[data-scale]').forEach(btn => {
    const active = btn.dataset.scale === scale;
    btn.classList.toggle('active', active);
    btn.setAttribute('aria-selected', String(active));
  });
  _drawViralPanel();
  _drawPfamHkPanel();
}

function _draw() {
  _drawKpis();
  _drawViralPanel();
  _drawConsPanel();
  if (_SQ.pathway === 'reference') _drawRefHkPanel();
  _drawPfamHkPanel();
}

function _drawKpis() {
  const wrap = document.getElementById('sq-kpis');
  if (!wrap || !_SQ.data) return;
  const metric = _SQ.metric;
  const label  = metric === 'tpm' ? 'TPM' : 'Reads';
  const viral  = (_SQ.data.viral_quant || []).filter(v => {
    const ev = _isEveName(v.name);
    if (_SQ.eveScope === 'exogenous') return !ev;
    if (_SQ.eveScope === 'eve')       return !!ev;
    return true;
  });
  const expressed = viral.filter(v => (v[metric] ?? 0) > 0);
  const viralSum  = d3.sum(viral, v => v[metric] ?? 0);
  const topViral  = viral.length ? viral.reduce((a, b) => ((b[metric] ?? 0) > (a[metric] ?? 0) ? b : a)) : null;

  const kingdoms = _hkSummary();
  const topKg    = kingdoms.find(k => k.detected > 0) || null;

  wrap.innerHTML = `
    ${VQ.statChip('Mapping Rate', `${(_SQ.data.mapping_rate ?? 0).toFixed(1)}%`, 'accent',
        `${(_SQ.data.total_reads ?? 0).toLocaleString()} mapped reads`)}
    ${VQ.statChip(`Viral ${label}`, _fmtVal(viralSum), 'success',
        `${expressed.length} / ${viral.length} contigs expressed`)}
    ${VQ.statChip('Top Viral Contig', topViral ? _fmtVal(topViral[metric] ?? 0) + ' ' + label : '—', '',
        topViral ? topViral.name : 'no expressed viral contigs')}
    ${VQ.statChip('Dominant Host HK', topKg ? _kgLabel(topKg.kingdom) : '—', 'success',
        topKg ? `${topKg.detected}/${topKg.total} genes · ${_fmtVal(topKg.sum)} ${label}` : 'no conserved HK detected')}
  `;
}

function _exportSalmonCsv() {
  const rows = _SQ.data?.viral_quant || [];
  const cols = ['sequence_id', 'eve_status', 'species', 'family', 'tpm', 'num_reads'];
  const escCsv = v => {
    const s = String(v == null ? '' : v);
    return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const lines = [cols.join(',')];
  rows.forEach(r => {
    const meta = _SQ.seqMeta.get(r.name) || {};
    lines.push([
      r.name, meta.eve || 'exogenous', meta.species || '', meta.family || '',
      r.tpm ?? 0, r.num_reads ?? 0,
    ].map(escCsv).join(','));
  });
  VQ.downloadText(lines.join('\r\n') + '\r\n', 'salmon_viral_quantification.csv');
}

// ── Housekeeping summary per kingdom ───────────────────────────────────────

function _hkSummary() {
  const cons   = (_SQ.data.conserved_quant || []);
  const metric = _SQ.metric;
  const byKingdom = {};
  cons.forEach(c => {
    const k = c.kingdom || 'Unknown';
    (byKingdom[k] ??= []).push(c[metric] ?? 0);
  });
  return Object.keys(byKingdom).map(k => {
    const values = byKingdom[k];
    const nz     = values.filter(v => v > 0).sort(d3.ascending);
    return {
      kingdom:  k,
      values,
      detected: nz.length,
      total:    values.length,
      sum:      d3.sum(values),
      max:      d3.max(values) ?? 0,
      median:   nz.length ? (d3.quantile(nz, 0.5) ?? 0) : 0,
    };
  }).sort((a, b) => b.sum - a.sum);
}

const _hkOverlayRows = () => _hkSummary().filter(h => h.detected > 0);

function _fmtVal(v) {
  if (v == null || isNaN(v)) return '—';
  if (v === 0)    return '0';
  if (v >= 1e6)   return (v / 1e6).toFixed(1) + 'M';
  if (v >= 1000)  return v.toFixed(0);
  if (v >= 10)    return v.toFixed(1);
  return v.toFixed(2);
}

function _makeXScale(scaleMax, drawW) {
  return _SQ.scale === 'log'
    ? d3.scaleSymlog([0, scaleMax], [0, drawW]).constant(1)
    : d3.scaleLinear([0, scaleMax], [0, drawW]);
}

// ── Viral panel ────────────────────────────────────────────────────────────

function _drawViralPanel() {
  const wrap = document.getElementById('sq-viral-wrap');
  if (!wrap) return;
  wrap.innerHTML = '';

  const viral  = (_SQ.data.viral_quant || []);
  const metric = _SQ.metric;
  const label  = metric === 'tpm' ? 'TPM' : 'Reads';

  const minVal    = _SQ.minVal || 0;
  const maxFilter = _SQ.maxVal;
  const q         = _SQ.search;

  const viralFiltered = viral.filter(v => {
    const val = v[metric] ?? 0;
    if (val < minVal || (maxFilter != null && val > maxFilter)) return false;
    const ev = _isEveName(v.name);
    if (_SQ.eveScope === 'exogenous' && ev) return false;
    if (_SQ.eveScope === 'eve' && !ev)      return false;
    if (q) {
      const meta = _SQ.seqMeta.get(v.name) || {};
      const hay = `${v.name} ${meta.species || ''} ${meta.family || ''} ${meta.eve || ''}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  const countEl = document.getElementById('sq-viral-count');
  if (countEl) {
    const filtered = viralFiltered.length !== viral.length;
    countEl.textContent = filtered
      ? `${viralFiltered.length} of ${viral.length}`
      : `${viral.length} sequence${viral.length !== 1 ? 's' : ''}`;
  }
  const subEl = document.getElementById('sq-viral-sub');
  if (subEl) {
    const hasAnyEve = viralFiltered.some(v => _isEveName(v.name));
    subEl.textContent = `${label} · ${_SQ.scale === 'log' ? 'symlog scale' : 'linear scale'}${hasAnyEve ? ' · purple = EVE' : ''} · click to inspect`;
  }

  if (!viralFiltered.length) {
    wrap.innerHTML = viral.length
      ? `<div class="vq-empty" style="padding:28px">No sequences match the active ${label} / origin filter.</div>`
      : '<div class="vq-empty" style="padding:28px">No viral quantification data.</div>';
    return;
  }

  // Build groups depending on view mode
  const groups = {};
  if (_SQ.groupMode === 'individual' || !_SQ.clusters.length) {
    viralFiltered.forEach(v => {
      const key = v.name;
      groups[key] = { label: key, values: [v[metric] ?? 0], seqIds: [v.name], eve: _isEveName(v.name) };
    });
  } else {
    const seqCluster = {};
    (_SQ.clusters || []).forEach(c => {
      c.members.forEach(m => { seqCluster[m.seq_id] = c.cluster_id; });
    });
    viralFiltered.forEach(v => {
      const cid = seqCluster[v.name];
      const key = cid != null ? 'cluster_' + cid : v.name;
      (groups[key] ??= { label: key, values: [], seqIds: [], eve: null }).values.push(v[metric] ?? 0);
      groups[key].seqIds.push(v.name);
      if (_isEveName(v.name)) groups[key].eve = _isEveName(v.name);
    });
  }

  const medianOf = k => d3.quantile(groups[k].values.slice().sort(d3.ascending), 0.5) ?? 0;
  const keys = Object.keys(groups).sort((a, b) => {
    if (_SQ.sortBy === 'name') return a.localeCompare(b);
    const diff = medianOf(b) - medianOf(a);
    return _SQ.sortBy === 'asc' ? -diff : diff;
  });

  const containerW = wrap.clientWidth || 700;
  const W     = Math.max(containerW, 540);
  const PAD_L = 190;
  const PAD_R = 64;
  const PAD_T = 28;
  const ROW_H = 28;
  const drawW = W - PAD_L - PAD_R;

  const HK = _SQ.showHK ? _hkOverlayRows() : [];

  const allVals = viralFiltered.map(v => v[metric] ?? 0).slice();
  HK.forEach(h => allVals.push(h.max));
  const dataMax  = d3.max(allVals) || 1;
  const scaleMax = maxFilter != null ? maxFilter : dataMax;

  const xScale = _makeXScale(scaleMax, drawW);

  const overlayH = HK.length ? 26 : 0;
  const PAD_B    = 46 + overlayH;
  const H        = PAD_T + keys.length * ROW_H + PAD_B;

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg vq-genome-svg--fluid')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const gridH = H - PAD_T - PAD_B;

  // Subtle zebra striping for fast horizontal eye tracking
  keys.forEach((key, i) => {
    if (i % 2 === 0) {
      svg.append('rect')
        .attr('x', 0).attr('y', PAD_T + i * ROW_H)
        .attr('width', W).attr('height', ROW_H)
        .attr('fill', 'var(--vq-surface-2)').attr('opacity', 0.65);
    }
  });

  // Top X axis + vertical grid
  const axG = svg.append('g')
    .attr('transform', `translate(${PAD_L},${PAD_T})`)
    .call(d3.axisTop(xScale).ticks(Math.max(4, Math.round(drawW / 120))).tickSize(0).tickFormat(d => _fmtVal(d)));
  axG.selectAll('.tick line')
    .attr('y1', 0).attr('y2', gridH)
    .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,3');
  axG.select('.domain').remove();
  axG.selectAll('.tick text')
    .style('font-size', '10px').style('fill', 'var(--vq-c-tick)');

  // Zero baseline
  svg.append('line')
    .attr('x1', PAD_L).attr('x2', PAD_L)
    .attr('y1', PAD_T).attr('y2', PAD_T + gridH)
    .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);

  // X axis label
  svg.append('text')
    .attr('x', PAD_L + drawW / 2)
    .attr('y', H - 10 - overlayH)
    .attr('text-anchor', 'middle')
    .attr('font-size', 10.5).attr('font-weight', 600)
    .attr('fill', 'var(--vq-text-2)')
    .text(`${label}${_SQ.scale === 'log' ? ' (symlog scale)' : ''}`);

  // Rows
  keys.forEach((key, i) => {
    const grp  = groups[key];
    const vals = grp.values.slice().sort(d3.ascending);
    const y    = PAD_T + i * ROW_H + ROW_H / 2;
    const isSingleton = vals.length === 1;
    const meta = _SQ.seqMeta.get(grp.seqIds[0]) || {};
    const color = grp.eve ? (grp.eve === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-eve-partial)') : 'var(--vq-accent)';

    const rowG = svg.append('g');
    const gEl  = rowG.append('g').attr('transform', `translate(${PAD_L},0)`);

    const fullLabel = grp.label;
    const truncated = fullLabel.length > 26 ? fullLabel.slice(0, 25) + '…' : fullLabel;
    const lbl = rowG.append('text')
      .attr('x', PAD_L - 10).attr('y', y + 3.5)
      .attr('text-anchor', 'end').attr('font-size', 10.5)
      .attr('font-weight', grp.eve ? 600 : 500)
      .attr('fill', grp.eve ? 'var(--vq-eve)' : 'var(--vq-text-2)')
      .attr('font-family', 'var(--vq-font-mono)')
      .style('cursor', isSingleton ? 'pointer' : 'default')
      .text(truncated);
    if (isSingleton) {
      lbl.on('click', () => VQ.jumpToViewer(grp.seqIds[0]));
    }

    if (isSingleton) {
      const val = vals[0];
      const cx  = xScale(val);

      // Lollipop stem from 0 → value so the eye tracks label → value effortlessly
      if (cx > 1) {
        gEl.append('line')
          .attr('x1', 0).attr('x2', cx)
          .attr('y1', y).attr('y2', y)
          .attr('stroke', color).attr('stroke-width', 2.4)
          .attr('stroke-opacity', 0.45).attr('stroke-linecap', 'round');
      }
      gEl.append('circle')
        .attr('cx', cx).attr('cy', y).attr('r', 5)
        .attr('fill', color)
        .attr('stroke', 'var(--vq-surface)').attr('stroke-width', 1.5);

      gEl.append('text')
        .attr('x', cx + 9).attr('y', y + 3.5)
        .attr('font-size', 10).attr('font-weight', 600)
        .attr('font-variant-numeric', 'tabular-nums')
        .attr('fill', 'var(--vq-text-2)')
        .text(_fmtVal(val));

      // Full-row interactive hit target
      rowG.append('rect')
        .attr('x', 0).attr('y', PAD_T + i * ROW_H)
        .attr('width', W).attr('height', ROW_H)
        .attr('fill', 'transparent').style('cursor', 'pointer')
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${VQ.esc(grp.seqIds[0])}${grp.eve ? ' · ' + VQ.esc(grp.eve) : ''}</div>
          ${meta.species ? `<div style="margin-bottom:4px;font-style:italic">${VQ.esc(meta.species)}</div>` : ''}
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">${label}</span><span>${val.toFixed(2)}</span>
            ${meta.family ? `<span class="vq-tooltip__key">Family</span><span>${VQ.esc(meta.family)}</span>` : ''}
            ${meta.length ? `<span class="vq-tooltip__key">Length</span><span>${meta.length.toLocaleString()} nt</span>` : ''}
          </div>
          <div style="margin-top:4px;font-size:10px;color:rgba(255,255,255,.6)">Click to open in Sequence Viewer</div>`, evt))
        .on('mouseleave', VQ.tooltipHide)
        .on('click', () => { VQ.tooltipHide(); VQ.jumpToViewer(grp.seqIds[0]); });
    } else {
      const q1  = d3.quantile(vals, 0.25);
      const med = d3.quantile(vals, 0.5);
      const q3  = d3.quantile(vals, 0.75);
      const iqr = q3 - q1;
      const lo  = Math.max(d3.min(vals), q1 - 1.5 * iqr);
      const hi  = Math.min(d3.max(vals), q3 + 1.5 * iqr);
      const bh  = 14;

      gEl.append('line')
        .attr('x1', xScale(lo)).attr('x2', xScale(hi))
        .attr('y1', y).attr('y2', y)
        .attr('stroke', color).attr('stroke-width', 1.6);
      [lo, hi].forEach(xv => {
        gEl.append('line')
          .attr('x1', xScale(xv)).attr('x2', xScale(xv))
          .attr('y1', y - bh / 2).attr('y2', y + bh / 2)
          .attr('stroke', color).attr('stroke-width', 1.6);
      });
      gEl.append('rect')
        .attr('x', xScale(q1)).attr('width', Math.max(xScale(q3) - xScale(q1), 3))
        .attr('y', y - bh / 2).attr('height', bh)
        .attr('rx', 3)
        .attr('fill', color).attr('opacity', 0.24)
        .attr('stroke', color).attr('stroke-width', 1.6)
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${VQ.esc(grp.label)}</div>
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">Median ${label}</span><span>${med.toFixed(2)}</span>
            <span class="vq-tooltip__key">Q1–Q3</span><span>${q1.toFixed(2)}–${q3.toFixed(2)}</span>
            <span class="vq-tooltip__key">Range</span><span>${vals[0].toFixed(1)}–${vals[vals.length - 1].toFixed(1)}</span>
            <span class="vq-tooltip__key">Members</span><span>${vals.length}</span>
          </div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
      gEl.append('line')
        .attr('x1', xScale(med)).attr('x2', xScale(med))
        .attr('y1', y - bh / 2).attr('y2', y + bh / 2)
        .attr('stroke', 'var(--vq-primary)').attr('stroke-width', 2.2);

      vals.filter(v => v < lo || v > hi).forEach(v => {
        gEl.append('circle')
          .attr('cx', xScale(v)).attr('cy', y).attr('r', 3.2)
          .attr('fill', 'var(--vq-danger)').attr('stroke', 'var(--vq-surface)').attr('stroke-width', 1);
      });
    }
  });

  // Housekeeping overlay: vertical reference lines + crisp legend
  if (HK.length) {
    const overlayY = H - PAD_B + 38;
    HK.forEach(h => {
      const x = PAD_L + xScale(h.max);
      svg.append('line')
        .attr('x1', x).attr('x2', x)
        .attr('y1', PAD_T).attr('y2', H - PAD_B)
        .attr('stroke', 'var(--vq-success)')
        .attr('stroke-dasharray', '4,3')
        .attr('stroke-width', 1.4)
        .attr('opacity', 0.8)
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${VQ.esc(_kgLabel(h.kingdom))} housekeeping</div>
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">Max ${label}</span><span>${h.max.toFixed(2)}</span>
            <span class="vq-tooltip__key">Median ${label}</span><span>${h.median.toFixed(2)}</span>
            <span class="vq-tooltip__key">Total ${label}</span><span>${h.sum.toFixed(2)}</span>
            <span class="vq-tooltip__key">Detected</span><span>${h.detected} / ${h.total}</span>
          </div>`, evt))
        .on('mouseleave', VQ.tooltipHide);

      svg.append('text')
        .attr('x', x).attr('y', PAD_T - 12)
        .attr('text-anchor', 'middle')
        .attr('font-size', 9.5).attr('font-weight', 700)
        .attr('fill', 'var(--vq-success)')
        .text(_kgAbbr(h.kingdom));
    });

    svg.append('text')
      .attr('x', PAD_L).attr('y', overlayY)
      .attr('font-size', 10.5).attr('font-weight', 600).attr('fill', 'var(--vq-text-2)')
      .text(`HK max ${label}: ` + HK.map(h => `${_kgLabel(h.kingdom)} (${_fmtVal(h.max)})`).join(' · '));
  }

  wrap.appendChild(svg.node());
}

// ── Housekeeping / HK-matched contigs panel ────────────────────────────────

function _drawConsPanel() {
  const wrap = document.getElementById('sq-cons-wrap');
  if (!wrap) return;
  wrap.innerHTML = '';

  const cons   = (_SQ.data.conserved_quant || []);
  const metric = _SQ.metric;
  const label  = metric === 'tpm' ? 'TPM' : 'Reads';

  const kingdoms  = _hkSummary();
  const detected  = d3.sum(kingdoms, k => k.detected);

  const countEl = document.getElementById('sq-cons-count');
  if (countEl) countEl.textContent = cons.length
    ? `${detected} / ${cons.length} detected`
    : '0 genes';

  if (!cons.length) {
    const msg = _SQ.pathway === 'de_novo'
      ? 'No HK-matched contigs found.'
      : 'No housekeeping data.';
    wrap.innerHTML = `<div class="vq-empty" style="font-size:12px">${msg}</div>`;
    return;
  }

  const maxVal = d3.max(kingdoms, x => x.sum) || 1;
  const W      = Math.max(wrap.clientWidth || 280, 250);
  const PAD_L  = 92;
  const PAD_R  = 54;
  const ROW_H  = 36;
  const BAR_H  = 11;
  const H      = kingdoms.length * ROW_H + 30;

  const xScale = d3.scaleSymlog([0, maxVal], [0, W - PAD_L - PAD_R]);

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg vq-genome-svg--fluid')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  svg.append('text')
    .attr('x', PAD_L).attr('y', 12)
    .attr('font-size', 10).attr('fill', 'var(--vq-text-3)')
    .text(`Total ${label} per kingdom · log`);

  kingdoms.forEach((row, i) => {
    const y    = 22 + i * ROW_H;
    const isOn = row.detected > 0;
    const isTop = i === 0 && isOn;

    svg.append('text')
      .attr('x', PAD_L - 8).attr('y', y + BAR_H / 2 + 3.5)
      .attr('text-anchor', 'end')
      .attr('font-size', 11).attr('font-weight', isTop ? 700 : 500)
      .attr('fill', isTop ? 'var(--vq-primary)' : (isOn ? 'var(--vq-text-2)' : 'var(--vq-text-3)'))
      .text(_kgLabel(row.kingdom));

    svg.append('rect')
      .attr('x', PAD_L).attr('y', y)
      .attr('width', W - PAD_L - PAD_R).attr('height', BAR_H)
      .attr('rx', BAR_H / 2)
      .attr('fill', 'var(--vq-bg)');

    const bw = isOn ? Math.max(xScale(row.sum), 4) : 0;
    if (bw) {
      svg.append('rect')
        .attr('x', PAD_L).attr('y', y)
        .attr('width', bw).attr('height', BAR_H)
        .attr('rx', BAR_H / 2)
        .attr('fill', isTop ? 'var(--vq-success)' : 'var(--vq-primary-light)')
        .attr('opacity', isTop ? 0.92 : 0.65);
    }

    svg.append('rect')
      .attr('x', 0).attr('y', y - 4)
      .attr('width', W).attr('height', ROW_H - 2)
      .attr('fill', 'transparent')
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(_kgLabel(row.kingdom))}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Total ${label}</span><span>${_fmtVal(row.sum)}</span>
          <span class="vq-tooltip__key">Detected</span><span>${row.detected} / ${row.total}</span>
          <span class="vq-tooltip__key">Median ${label}</span><span>${isOn ? _fmtVal(row.median) : '—'}</span>
          <span class="vq-tooltip__key">Max ${label}</span><span>${_fmtVal(row.max)}</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);

    svg.append('text')
      .attr('x', W - PAD_R + 6).attr('y', y + BAR_H / 2 + 3.5)
      .attr('font-size', 10.5).attr('font-weight', isTop ? 700 : 500)
      .attr('fill', isOn ? 'var(--vq-text)' : 'var(--vq-text-3)')
      .attr('font-variant-numeric', 'tabular-nums')
      .text(_fmtVal(row.sum));

    svg.append('text')
      .attr('x', PAD_L).attr('y', y + BAR_H + 11)
      .attr('font-size', 9.5)
      .attr('fill', 'var(--vq-text-3)')
      .attr('font-variant-numeric', 'tabular-nums')
      .text(`${row.detected}/${row.total} detected`);
  });

  wrap.appendChild(svg.node());
}

// ── Reference HK genes panel ───────────────────────────────────────────────

function _drawRefHkPanel() {
  const wrap = document.getElementById('sq-refhk-wrap');
  if (!wrap) return;
  wrap.innerHTML = '';

  const refHk  = (_SQ.data.ref_hk_quant || []);
  const metric = _SQ.metric;
  const label  = metric === 'tpm' ? 'TPM' : 'Reads';

  const countEl = document.getElementById('sq-refhk-count');
  if (countEl) countEl.textContent = `${refHk.length} gene${refHk.length !== 1 ? 's' : ''}`;

  if (!refHk.length) {
    wrap.innerHTML = '<div class="vq-empty" style="font-size:12px">No reference HK data.</div>';
    return;
  }

  const sorted = [...refHk].sort((a, b) => (b[metric] ?? 0) - (a[metric] ?? 0));
  const maxVal = (sorted[0]?.[metric] ?? 0) || 1;

  const W     = Math.max(wrap.clientWidth || 600, 400);
  const PAD_L = 180;
  const PAD_R = 64;
  const ROW_H = 26;
  const BAR_H = 10;
  const H     = sorted.length * ROW_H + 34;

  const xScale = _makeXScale(maxVal, W - PAD_L - PAD_R);

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg vq-genome-svg--fluid')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  svg.append('text')
    .attr('x', PAD_L).attr('y', 14)
    .attr('font-size', 10).attr('fill', 'var(--vq-text-3)')
    .text(`${label} per reference HK gene`);

  sorted.forEach((entry, i) => {
    const y     = 24 + i * ROW_H;
    const val   = entry[metric] ?? 0;
    const gName = entry.name.replace(/^VQ_REFHK_/, '');
    const truncated = gName.length > 26 ? gName.slice(0, 25) + '…' : gName;

    svg.append('text')
      .attr('x', PAD_L - 8).attr('y', y + BAR_H / 2 + 3.5)
      .attr('text-anchor', 'end')
      .attr('font-size', 10).attr('fill', 'var(--vq-text-2)')
      .attr('font-family', 'var(--vq-font-mono)')
      .text(truncated);

    svg.append('rect')
      .attr('x', PAD_L).attr('y', y)
      .attr('width', W - PAD_L - PAD_R).attr('height', BAR_H)
      .attr('rx', BAR_H / 2).attr('fill', 'var(--vq-bg)');

    const bw = Math.max(xScale(val), val > 0 ? 3 : 0);
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y)
      .attr('width', bw).attr('height', BAR_H)
      .attr('rx', BAR_H / 2)
      .attr('fill', 'var(--vq-primary)').attr('opacity', 0.78)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(gName)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">${label}</span><span>${val.toFixed(2)}</span>
          <span class="vq-tooltip__key">Reads</span><span>${(entry.num_reads ?? 0).toFixed(0)}</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);

    svg.append('text')
      .attr('x', PAD_L + bw + 8).attr('y', y + BAR_H / 2 + 3.5)
      .attr('font-size', 10).attr('fill', 'var(--vq-text-2)')
      .attr('font-variant-numeric', 'tabular-nums')
      .text(_fmtVal(val));
  });

  wrap.appendChild(svg.node());
}

// ── Pfam HK panel ──────────────────────────────────────────────────────────

function _stripHtml(html) {
  return (html || '').replace(/<[^>]+>/g, ' ').replace(/\s+/g, ' ').trim();
}

function _drawPfamHkPanel() {
  const wrap = document.getElementById('sq-pfamhk-wrap');
  if (!wrap) return;
  wrap.innerHTML = '';

  const raw    = (_SQ.data.pfam_hk_quant || []);
  const metric = _SQ.metric;
  const label  = metric === 'tpm' ? 'TPM' : 'Reads';

  const minVal    = _SQ.minVal || 0;
  const maxFilter = _SQ.maxVal;
  const q         = _SQ.search;
  const filtered  = raw.filter(e => {
    const val = e[metric] ?? 0;
    if (val < minVal || (maxFilter != null && val > maxFilter)) return false;
    if (q) {
      const hay = `${e.seq_id || ''} ${e.pfam_target || ''} ${e.pfam_desc || ''}`.toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });

  const countEl = document.getElementById('sq-pfamhk-count');
  if (countEl) {
    const isFiltered = filtered.length !== raw.length;
    countEl.textContent = isFiltered
      ? `${filtered.length} of ${raw.length} domain${raw.length !== 1 ? 's' : ''}`
      : `${raw.length} domain${raw.length !== 1 ? 's' : ''}`;
  }

  if (!filtered.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:20px;font-size:12px">No Pfam housekeeping domains match the current filter.</div>';
    return;
  }

  const groups = {};
  if (_SQ.groupMode === 'individual') {
    filtered.forEach(e => {
      groups[e.seq_id] = {
        label: e.seq_id, values: [e[metric] ?? 0],
        pfam_target: e.pfam_target, pfam_desc: e.pfam_desc, pfam_details: e.pfam_details,
        seqIds: [e.seq_id],
      };
    });
  } else {
    filtered.forEach(e => {
      const key = e.pfam_target;
      if (!groups[key]) {
        groups[key] = {
          label: key, values: [],
          pfam_target: e.pfam_target, pfam_desc: e.pfam_desc, pfam_details: e.pfam_details,
          seqIds: [],
        };
      }
      groups[key].values.push(e[metric] ?? 0);
      groups[key].seqIds.push(e.seq_id);
    });
  }

  const medianOf = k => d3.quantile(groups[k].values.slice().sort(d3.ascending), 0.5) ?? 0;
  const keys = Object.keys(groups).sort((a, b) => {
    if (_SQ.sortBy === 'name') return a.localeCompare(b);
    const diff = medianOf(b) - medianOf(a);
    return _SQ.sortBy === 'asc' ? -diff : diff;
  });

  const containerW = wrap.clientWidth || 700;
  const W     = Math.max(containerW, 540);
  const PAD_L = 190;
  const PAD_R = 64;
  const PAD_T = 26;
  const ROW_H = 28;
  const PAD_B = 42;
  const drawW = W - PAD_L - PAD_R;

  const allVals  = filtered.map(e => e[metric] ?? 0);
  const dataMax  = d3.max(allVals) || 1;
  const scaleMax = maxFilter != null ? maxFilter : dataMax;
  const xScale   = _makeXScale(scaleMax, drawW);
  const H        = PAD_T + keys.length * ROW_H + PAD_B;

  const COLOR = 'var(--vq-success)';

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg vq-genome-svg--fluid')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const gridH = H - PAD_T - PAD_B;
  keys.forEach((key, i) => {
    if (i % 2 === 0) {
      svg.append('rect')
        .attr('x', 0).attr('y', PAD_T + i * ROW_H)
        .attr('width', W).attr('height', ROW_H)
        .attr('fill', 'var(--vq-surface-2)').attr('opacity', 0.65);
    }
  });

  const axG = svg.append('g')
    .attr('transform', `translate(${PAD_L},${PAD_T})`)
    .call(d3.axisTop(xScale).ticks(Math.max(4, Math.round(drawW / 120))).tickSize(0).tickFormat(d => _fmtVal(d)));
  axG.selectAll('.tick line')
    .attr('y1', 0).attr('y2', gridH)
    .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,3');
  axG.select('.domain').remove();
  axG.selectAll('.tick text')
    .style('font-size', '10px').style('fill', 'var(--vq-c-tick)');

  svg.append('text')
    .attr('x', PAD_L + drawW / 2).attr('y', H - 10)
    .attr('text-anchor', 'middle').attr('font-size', 10.5).attr('font-weight', 600)
    .attr('fill', 'var(--vq-text-2)').text(label);

  keys.forEach((key, i) => {
    const grp  = groups[key];
    const vals = grp.values.slice().sort(d3.ascending);
    const y    = PAD_T + i * ROW_H + ROW_H / 2;
    const gEl  = svg.append('g').attr('transform', `translate(${PAD_L},0)`);

    const truncated = grp.label.length > 26 ? grp.label.slice(0, 25) + '…' : grp.label;
    const detailText = _stripHtml(grp.pfam_details);
    svg.append('text')
      .attr('x', PAD_L - 10).attr('y', y + 3.5)
      .attr('text-anchor', 'end').attr('font-size', 10.5).attr('font-weight', 600)
      .attr('fill', COLOR).attr('font-family', 'var(--vq-font-mono)')
      .style('cursor', 'help')
      .text(truncated)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(grp.pfam_target)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Description</span>
          <span>${VQ.esc(grp.pfam_desc)}</span>
        </div>
        ${detailText ? `<div style="margin-top:6px;padding-top:6px;border-top:1px solid rgba(255,255,255,.15);
                                    font-size:10px;color:rgba(255,255,255,.8);max-width:260px;line-height:1.45">
          ${VQ.esc(detailText.slice(0, 240))}${detailText.length > 240 ? '…' : ''}
        </div>` : ''}`, evt))
      .on('mouseleave', VQ.tooltipHide);

    if (vals.length === 1) {
      const cx = xScale(vals[0]);
      if (cx > 1) {
        gEl.append('line')
          .attr('x1', 0).attr('x2', cx).attr('y1', y).attr('y2', y)
          .attr('stroke', COLOR).attr('stroke-width', 2.2).attr('stroke-opacity', 0.45);
      }
      gEl.append('circle')
        .attr('cx', cx).attr('cy', y).attr('r', 4.8)
        .attr('fill', COLOR).attr('stroke', 'var(--vq-surface)').attr('stroke-width', 1.4)
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${VQ.esc(grp.seqIds[0])}</div>
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">${label}</span><span>${vals[0].toFixed(2)}</span>
          </div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
      gEl.append('text')
        .attr('x', cx + 9).attr('y', y + 3.5)
        .attr('font-size', 10).attr('font-weight', 600).attr('fill', 'var(--vq-text-2)')
        .attr('font-variant-numeric', 'tabular-nums').text(_fmtVal(vals[0]));
    } else {
      const q1  = d3.quantile(vals, 0.25);
      const med = d3.quantile(vals, 0.5);
      const q3  = d3.quantile(vals, 0.75);
      const iqr = q3 - q1;
      const lo  = Math.max(d3.min(vals), q1 - 1.5 * iqr);
      const hi  = Math.min(d3.max(vals), q3 + 1.5 * iqr);
      const bh  = 14;

      gEl.append('line')
        .attr('x1', xScale(lo)).attr('x2', xScale(hi))
        .attr('y1', y).attr('y2', y)
        .attr('stroke', COLOR).attr('stroke-width', 1.5);
      [lo, hi].forEach(xv => {
        gEl.append('line')
          .attr('x1', xScale(xv)).attr('x2', xScale(xv))
          .attr('y1', y - bh / 2).attr('y2', y + bh / 2)
          .attr('stroke', COLOR).attr('stroke-width', 1.5);
      });
      gEl.append('rect')
        .attr('x', xScale(q1)).attr('width', Math.max(xScale(q3) - xScale(q1), 3))
        .attr('y', y - bh / 2).attr('height', bh).attr('rx', 3)
        .attr('fill', COLOR).attr('opacity', 0.24)
        .attr('stroke', COLOR).attr('stroke-width', 1.5)
        .on('mousemove', evt => VQ.tooltipShow(`
          <div class="vq-tooltip__title">${VQ.esc(grp.label)}</div>
          <div class="vq-tooltip__row">
            <span class="vq-tooltip__key">Median ${label}</span><span>${med.toFixed(2)}</span>
            <span class="vq-tooltip__key">Q1–Q3</span><span>${q1.toFixed(2)}–${q3.toFixed(2)}</span>
            <span class="vq-tooltip__key">Sequences</span><span>${vals.length}</span>
          </div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
      gEl.append('line')
        .attr('x1', xScale(med)).attr('x2', xScale(med))
        .attr('y1', y - bh / 2).attr('y2', y + bh / 2)
        .attr('stroke', 'var(--vq-primary)').attr('stroke-width', 2);

      vals.filter(v => v < lo || v > hi).forEach(v => {
        gEl.append('circle')
          .attr('cx', xScale(v)).attr('cy', y).attr('r', 3)
          .attr('fill', 'var(--vq-danger)').attr('opacity', 0.75);
      });
    }
  });

  wrap.appendChild(svg.node());
}

// ── Host–viral hits table ──────────────────────────────────────────────────

function _renderHostHits(hits) {
  if (!hits.length) return '';
  const esc = VQ.esc;

  const rows = hits.map(h => `
    <tr>
      <td class="vq-td--mono">${esc(h.transcript?.name ?? '—')}</td>
      <td class="vq-td--mono">${esc(h.blast_hits?.[0]?.viral_seq_id ?? '—')}</td>
      <td class="vq-td--num">${h.blast_hits?.[0]?.pident?.toFixed(1) ?? '—'}%</td>
      <td class="vq-td--num">${h.blast_hits?.[0]?.qcovhsp ?? '—'}%</td>
      <td class="vq-td--num">${h.transcript?.tpm?.toFixed(2) ?? '—'}</td>
    </tr>`).join('');

  return `
    <div class="vq-card" style="margin-top:var(--vq-space-3)">
      <div class="vq-card__header">
        <div class="vq-card__title">Host–Viral Transcriptome Hits</div>
        <span class="vq-panel__count">${hits.length}</span>
      </div>
      <div class="vq-card__body" style="overflow-x:auto;padding:0">
        <table class="vq-table">
          <thead>
            <tr>
              ${['Host Transcript','Viral Match','Identity','Coverage','TPM']
                .map(h => `<th>${h}</th>`).join('')}
            </tr>
          </thead>
          <tbody>${rows}</tbody>
        </table>
      </div>
    </div>`;
}

window.vqInitSalmon = vqInitSalmon;
})();
