/* This file's private helpers live in an IIFE so they don't collide across sections. */
// __VQ_WRAPPED__
(function () {
'use strict';

/* ============================================================
   eve_section.js — Endogenous Viral Elements (EVEs) tab
   Shared single-source component for BOTH single-sample and
   multi-sample ViralQuest HTML reports.

   Shows:
     • Run / dataset EVE summary KPIs
     • Optional sample filter bar (multi-sample reports)
     • Linear host-genome & viral-sequence alignment maps (D3 SVG)
       with PNG / SVG / PDF export and click-to-jump to Viewer
     • Sortable, searchable, CSV-exportable alignments table
   Hidden automatically when no viral sequences aligned to the host.
   ============================================================ */

const _STATE = {
  isMulti:      false,
  hostGenomes:  [],
  allSeqs:      [],
  eveSeqs:      [],
  samples:      [],
  selSamples:   new Set(),
  statusFilter: 'all',      // 'all' | 'EVE' | 'EVE-partial'
  viewMode:     'host',     // 'host' | 'viral'
  tableMode:    'all',      // 'all' | 'best'
  search:       '',
  sortCol:      'bit_score',
  sortDir:      'desc',
};

// ── Public entry point ─────────────────────────────────────────────────────

function vqInitEve(report) {
  const el  = document.getElementById('section-eve');
  const tab = document.getElementById('tab-eve');
  if (!el) return;

  const rawSeqs = (report && report.sequences) || [];
  const isMulti = Array.isArray(report && report.samples) && report.samples.length > 0;

  // Normalise display/lookup ID (in multi-sample reports the viewer keys cards by gid).
  const normSeqs = rawSeqs.map(s => ({
    ...s,
    _lookupId: isMulti ? (s.gid || s.id) : s.id,
    _displayId: s.id,
    _sample: s.sample || s.sample_name || '',
  }));

  const eveSeqs = normSeqs.filter(s => s.eve_result && (s.eve_result.hits || []).length > 0);

  if (!eveSeqs.length) {
    el.setAttribute('hidden', '');
    if (tab) tab.style.display = 'none';
    return;
  }

  if (tab) tab.style.display = '';

  const genomes = [];
  if (report.eve_report && report.eve_report.host_genome) {
    genomes.push(report.eve_report.host_genome);
  }
  if (report.eve_stats && report.eve_stats.host_genome && !genomes.includes(report.eve_stats.host_genome)) {
    genomes.push(report.eve_stats.host_genome);
  }
  (report.eve_genomes || []).forEach(g => {
    if (g && !genomes.includes(g)) genomes.push(g);
  });

  _STATE.isMulti     = isMulti;
  _STATE.hostGenomes = genomes;
  _STATE.allSeqs     = normSeqs;
  _STATE.eveSeqs     = eveSeqs;
  _STATE.samples     = [...new Set(eveSeqs.map(s => s._sample).filter(Boolean))].sort();
  _STATE.selSamples  = new Set(_STATE.samples);

  _renderShell(el);
  _renderContent();
}

// ── Shell scaffolding ──────────────────────────────────────────────────────

function _renderShell(el) {
  const esc = VQ.esc;
  const genomeLabel = _STATE.hostGenomes.length
    ? _STATE.hostGenomes.join(', ')
    : 'host genome';

  const sampleBar = (_STATE.isMulti && _STATE.samples.length > 1) ? `
    <div class="vr-sample-bar" style="margin-bottom:var(--vq-space-4)">
      <span class="vr-sample-bar__label">Samples</span>
      <div class="vr-sample-bar__items" id="eve-sample-checks">
        ${_STATE.samples.map(sm => {
          const n = _STATE.eveSeqs.filter(s => s._sample === sm).length;
          return `<label class="vr-sample">
            <input type="checkbox" value="${esc(sm)}" checked> ${esc(sm)}
            <span class="vr-sample__n">${n}</span>
          </label>`;
        }).join('')}
      </div>
      <div class="vr-sample-bar__actions">
        <button class="vq-btn vq-btn--ghost vq-btn--sm" id="eve-sample-all" type="button">All</button>
        <button class="vq-btn vq-btn--ghost vq-btn--sm" id="eve-sample-none" type="button">None</button>
      </div>
    </div>` : '';

  el.innerHTML = `
    <div class="vq-section-header">
      <div>
        <div class="vq-section-title">
          Endogenous Viral Elements (EVEs)
          <span class="vq-count-label" id="eve-header-count"></span>
        </div>
        <div class="vq-section-sub">
          Host genome: <strong>${esc(genomeLabel)}</strong>
          &nbsp;·&nbsp; linear host-genome alignments &amp; hit statistics
        </div>
      </div>
    </div>

    ${sampleBar}

    <div class="vq-stats-row vq-stats-row--top" id="eve-kpis" style="margin-bottom:var(--vq-space-4)"></div>

    <div class="vq-toolbar" style="margin-bottom:var(--vq-space-4)">
      <div class="vq-search-wrap">
        <svg width="14" height="14" viewBox="0 0 24 24" fill="none"
             stroke="currentColor" stroke-width="2" aria-hidden="true">
          <circle cx="11" cy="11" r="8"/><line x1="21" y1="21" x2="16.65" y2="16.65"/>
        </svg>
        <input class="vq-input" id="eve-search" type="search"
               placeholder="Search viral ID, host contig, family, species…"
               aria-label="Search EVE alignments">
      </div>
      <select class="vq-select" id="eve-status-filter" aria-label="Filter by EVE flag">
        <option value="all">All EVE flags</option>
        <option value="EVE">EVE only</option>
        <option value="EVE-partial">EVE-partial only</option>
      </select>
      <div class="vq-toggle" id="eve-view-toggle" role="tablist" aria-label="Linear alignment view">
        <button class="vq-toggle__btn active" type="button" data-mode="host">Host genome view</button>
        <button class="vq-toggle__btn"        type="button" data-mode="viral">Viral sequence view</button>
      </div>
    </div>

    <div id="eve-linear-wrap"></div>

    <div class="vq-card" id="eve-table-card" style="margin-top:var(--vq-space-4)">
      <div class="vq-card__header">
        <div>
          <div class="vq-card__title">
            Host Genome Alignments
            <span class="vq-count-label" id="eve-table-count"></span>
          </div>
        </div>
        <div class="vq-section-actions">
          <div class="vq-toggle" id="eve-table-mode" role="tablist" aria-label="Table rows">
            <button class="vq-toggle__btn active" type="button" data-tmode="all">All HSPs</button>
            <button class="vq-toggle__btn"        type="button" data-tmode="best">Best per sequence</button>
          </div>
          <button class="vq-btn vq-btn--sm vq-btn--ghost" id="eve-csv-btn" type="button">
            Export CSV
          </button>
        </div>
      </div>
      <div class="vq-card__body" style="padding:0;overflow-x:auto" id="eve-table-wrap"></div>
    </div>
  `;

  // Wire controls
  document.getElementById('eve-search')?.addEventListener('input', e => {
    _STATE.search = (e.target.value || '').trim().toLowerCase();
    _renderContent();
  });

  document.getElementById('eve-status-filter')?.addEventListener('change', e => {
    _STATE.statusFilter = e.target.value;
    _renderContent();
  });

  document.querySelectorAll('#eve-view-toggle .vq-toggle__btn').forEach(btn => {
    btn.addEventListener('click', () => {
      _STATE.viewMode = btn.dataset.mode;
      document.querySelectorAll('#eve-view-toggle .vq-toggle__btn')
        .forEach(b => b.classList.toggle('active', b === btn));
      _renderLinear();
    });
  });

  document.querySelectorAll('#eve-table-mode .vq-toggle__btn').forEach(btn => {
    btn.addEventListener('click', () => {
      _STATE.tableMode = btn.dataset.tmode;
      document.querySelectorAll('#eve-table-mode .vq-toggle__btn')
        .forEach(b => b.classList.toggle('active', b === btn));
      _renderTable();
    });
  });

  document.getElementById('eve-csv-btn')?.addEventListener('click', _exportCsv);

  // Sample checkboxes (multi-sample)
  document.getElementById('eve-sample-checks')?.addEventListener('change', e => {
    if (e.target.matches('input[type="checkbox"]')) {
      if (e.target.checked) _STATE.selSamples.add(e.target.value);
      else _STATE.selSamples.delete(e.target.value);
      _renderContent();
    }
  });
  document.getElementById('eve-sample-all')?.addEventListener('click', () => {
    _STATE.selSamples = new Set(_STATE.samples);
    document.querySelectorAll('#eve-sample-checks input[type="checkbox"]').forEach(c => { c.checked = true; });
    _renderContent();
  });
  document.getElementById('eve-sample-none')?.addEventListener('click', () => {
    _STATE.selSamples = new Set();
    document.querySelectorAll('#eve-sample-checks input[type="checkbox"]').forEach(c => { c.checked = false; });
    _renderContent();
  });
}

// ── Filtering helpers ──────────────────────────────────────────────────────

function _filteredSeqs() {
  const q = _STATE.search;
  return _STATE.eveSeqs.filter(s => {
    if (_STATE.isMulti && _STATE.samples.length > 1 && !_STATE.selSamples.has(s._sample)) {
      return false;
    }
    const eve = s.eve_result;
    if (!eve || !(eve.hits || []).length) return false;
    if (_STATE.statusFilter !== 'all' && eve.status !== _STATE.statusFilter) return false;
    if (q) {
      const t = s.taxonomy || {};
      const parts = [
        s._displayId, s._sample, eve.status, eve.host_contig,
        t.family, t.genus, t.species, t.scientific_name,
        ...(eve.hits || []).flatMap(h => [h.sseqid, h.stitle]),
      ];
      const hay = parts.filter(Boolean).join(' ').toLowerCase();
      if (!hay.includes(q)) return false;
    }
    return true;
  });
}

function _renderContent() {
  const seqs = _filteredSeqs();
  const headerCount = document.getElementById('eve-header-count');
  if (headerCount) {
    headerCount.textContent = `${seqs.length} of ${_STATE.eveSeqs.length} flagged sequence${_STATE.eveSeqs.length !== 1 ? 's' : ''}`;
  }
  _renderKpis(seqs);
  _renderLinear(seqs);
  _renderTable(seqs);
}

// ── KPI chips ──────────────────────────────────────────────────────────────

function _renderKpis(seqs) {
  const wrap = document.getElementById('eve-kpis');
  if (!wrap) return;

  const nFull    = seqs.filter(s => s.eve_result.status === 'EVE').length;
  const nPartial = seqs.filter(s => s.eve_result.status === 'EVE-partial').length;
  const contigs  = new Set();
  let totalHits  = 0;
  seqs.forEach(s => {
    (s.eve_result.hits || []).forEach(h => {
      contigs.add(h.sseqid);
      totalHits++;
    });
  });

  const meanId = seqs.length
    ? (seqs.reduce((a, s) => a + (s.eve_result.best_identity || 0), 0) / seqs.length).toFixed(1) + '%'
    : '—';
  const meanCov = seqs.length
    ? (seqs.reduce((a, s) => a + (s.eve_result.merged_query_coverage || 0), 0) / seqs.length).toFixed(1) + '%'
    : '—';

  const totalConfirmed = _STATE.allSeqs.length;

  wrap.innerHTML = `
    ${VQ.statChip('Flagged EVEs', VQ.fmtNum(seqs.length), 'eve',
        `${VQ.pct(seqs.length, totalConfirmed)} of ${VQ.fmtNum(totalConfirmed)} sequences · ${totalHits} HSP${totalHits !== 1 ? 's' : ''}`)}
    ${VQ.statChip('Full EVE', VQ.fmtNum(nFull), 'eve',
        '≥70% merged cov & ≥80% identity')}
    ${VQ.statChip('EVE-partial', VQ.fmtNum(nPartial), 'warn',
        'partial or divergent host match')}
    ${VQ.statChip('Host Contigs Hit', VQ.fmtNum(contigs.size), 'accent',
        _STATE.hostGenomes[0] || 'host genome')}
    ${VQ.statChip('Mean Best Identity', meanId, '',
        `mean merged coverage ${meanCov}`)}
  `;
}

// ── Linear alignment visualisations ────────────────────────────────────────

function _renderLinear(seqs) {
  seqs = seqs || _filteredSeqs();
  const wrap = document.getElementById('eve-linear-wrap');
  if (!wrap) return;

  if (!seqs.length) {
    wrap.innerHTML = '<div class="vq-card"><div class="vq-empty">No EVE alignments match the current filters.</div></div>';
    return;
  }

  wrap.innerHTML = '';
  if (_STATE.viewMode === 'host') {
    _renderHostGenomeView(wrap, seqs);
  } else {
    _renderViralSeqView(wrap, seqs);
  }
}

/* Format nucleotide length compactly (bp / kb / Mb). */
function _fmtBp(n) {
  if (n == null || isNaN(n)) return '—';
  if (n >= 1e6) return (n / 1e6).toFixed(2) + ' Mb';
  if (n >= 1e3) return (n / 1e3).toFixed(1) + ' kb';
  return Math.round(n).toLocaleString() + ' bp';
}

/* Group alignments by host contig and render one linear card per host contig. */
function _renderHostGenomeView(container, seqs) {
  const esc = VQ.esc;
  const byHost = new Map();

  seqs.forEach(s => {
    const eve = s.eve_result;
    (eve.hits || []).forEach((h, idx) => {
      if (!byHost.has(h.sseqid)) {
        byHost.set(h.sseqid, {
          id:     h.sseqid,
          title:  h.stitle || h.sseqid,
          length: h.slen || 0,
          entries: [],
          seqIds:  new Set(),
        });
      }
      const g = byHost.get(h.sseqid);
      if (h.slen > g.length) g.length = h.slen;
      g.seqIds.add(s._lookupId);
      g.entries.push({ seq: s, eve, hit: h, isBest: idx === 0 });
    });
  });

  const groups = [...byHost.values()].sort(
    (a, b) => b.seqIds.size - a.seqIds.size || b.entries.length - a.entries.length || a.id.localeCompare(b.id)
  );

  groups.forEach((group, gi) => {
    const safe = VQ.safeId(group.id + '_' + gi);
    const card = document.createElement('div');
    card.className = 'vq-card';
    card.style.marginBottom = 'var(--vq-space-4)';

    const titleExtra = group.title && group.title !== group.id
      ? `<span class="vq-eve-contig-desc" title="${esc(group.title)}">${esc(group.title)}</span>`
      : '';

    card.innerHTML = `
      <div class="vq-card__header">
        <div class="vq-card__title" style="min-width:0;flex:1">
          <span class="vq-badge vq-badge--eve">Host</span>
          <span class="vq-td--mono" style="font-weight:700">${esc(group.id)}</span>
          ${titleExtra}
        </div>
        <div class="vq-section-actions">
          <span style="font-size:var(--vq-text-xs);color:var(--vq-text-3)">
            ${group.length ? _fmtBp(group.length) + ' · ' : ''}${group.seqIds.size} viral seq${group.seqIds.size !== 1 ? 's' : ''} · ${group.entries.length} alignment${group.entries.length !== 1 ? 's' : ''}
          </span>
          ${_exportMenu('eve-host-menu-' + safe)}
        </div>
      </div>
      <div class="vq-card__body">
        <div class="vq-genome-wrap" id="eve-host-svg-${safe}"></div>
      </div>
    `;

    const svgWrap = card.querySelector('#eve-host-svg-' + safe);
    _wireExportMenu(
      card, 'eve-host-menu-' + safe,
      () => svgWrap.querySelector('svg'),
      `eve_host_${VQ.safeId(group.id)}`,
    );

    const draw = () => {
      const w = svgWrap.clientWidth || 760;
      svgWrap.innerHTML = '';
      svgWrap.appendChild(_hostContigSVG(group, w));
    };
    VQ.redrawOnResize(svgWrap, draw);
    requestAnimationFrame(draw);
    container.appendChild(card);
  });
}

/* Linear SVG for one host contig:
   1. Top track: full host contig coordinate axis (0..slen) with visible
      integration markers at every aligned [sstart, send].
   2. Alignment rows below: each viral hit drawn showing its viral span
      (0..qlen) and the exact aligned region [qstart, qend] coloured by % id,
      with host coordinates, strand, identity and coverage. */
function _hostContigSVG(group, containerWidth) {
  const PAD_L  = 190;
  const PAD_R  = 160;
  const W      = Math.max(containerWidth || 0, 740);
  const drawW  = W - PAD_L - PAD_R;

  const maxSend = d3.max(group.entries, e => Math.max(e.hit.sstart, e.hit.send)) || 1;
  const hostLen = Math.max(group.length || 0, maxSend, 1);
  const xHost   = d3.scaleLinear([0, hostLen], [0, drawW]);

  // Sort rows by host start coordinate so loci read left-to-right.
  const rows = [...group.entries].sort(
    (a, b) => a.hit.sstart - b.hit.sstart || b.hit.bit_score - a.hit.bit_score
  );

  const HOST_Y = 30;
  const HOST_H = 16;
  const ROW_Y0 = HOST_Y + HOST_H + 34;
  const ROW_H  = 24;
  const ROW_G  = 8;
  const TRACK  = 14;
  const totalH = ROW_Y0 + rows.length * (ROW_H + ROW_G) + 18;

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg vq-genome-svg--fluid')
    .attr('viewBox', `0 0 ${W} ${totalH}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%')
    .style('height', 'auto')
    .attr('height', totalH);

  // ── Host contig top coordinate axis ──────────────────────────────────────
  const tickFmt = v => hostLen >= 1e6 ? (v / 1e6).toFixed(1) + 'M'
                     : hostLen >= 1e4 ? (v / 1e3).toFixed(0) + 'k'
                     : d3.format(',')(v);

  const axisG = svg.append('g')
    .attr('transform', `translate(${PAD_L}, ${HOST_Y - 6})`)
    .call(d3.axisTop(xHost).ticks(7).tickSize(4).tickFormat(tickFmt));
  axisG.select('.domain').attr('stroke', 'var(--vq-border-dark)');
  axisG.selectAll('.tick line').attr('stroke', 'var(--vq-border-dark)');
  axisG.selectAll('.tick text').style('font-size', '9.5px').style('fill', 'var(--vq-text-3)');

  // ── Host contig bar ──────────────────────────────────────────────────────
  const hostG = svg.append('g').attr('transform', `translate(${PAD_L}, ${HOST_Y})`);
  hostG.append('text')
    .attr('x', -10).attr('y', HOST_H / 2 + 4)
    .attr('text-anchor', 'end').attr('font-size', 11).attr('font-weight', 700)
    .attr('font-family', 'var(--vq-font-mono)')
    .attr('fill', 'var(--vq-primary)')
    .text(_trunc(group.id, 20));

  hostG.append('rect')
    .attr('x', 0).attr('y', 0)
    .attr('width', drawW).attr('height', HOST_H)
    .attr('rx', 4)
    .attr('fill', '#e9eef5')
    .attr('stroke', 'var(--vq-border-dark)')
    .attr('stroke-width', 1);

  hostG.append('text')
    .attr('x', drawW + 10).attr('y', HOST_H / 2 + 4)
    .attr('font-size', 10).attr('fill', 'var(--vq-text-3)')
    .text('Host · ' + _fmtBp(hostLen));

  // Draw locus markers on the host contig bar (minimum 6px width so Mb chromosomes stay legible).
  rows.forEach(entry => {
    const h   = entry.hit;
    const rx1 = xHost(Math.max(0, h.sstart - 1));
    const rx2 = xHost(Math.min(hostLen, h.send));
    const rawW = rx2 - rx1;
    const bw   = Math.max(rawW, 6);
    const bx   = Math.min(Math.max(0, rx1 - (bw - rawW) / 2), drawW - bw);
    const col  = _eveBarColor(h.pident, entry.eve.status);

    hostG.append('rect')
      .attr('x', bx).attr('y', 1)
      .attr('width', bw).attr('height', HOST_H - 2)
      .attr('rx', 2.5)
      .attr('fill', col)
      .attr('stroke', '#fff').attr('stroke-width', 0.8)
      .attr('opacity', 0.92)
      .style('cursor', 'pointer')
      .on('mousemove', evt => VQ.tooltipShow(_hitTooltipHTML(entry.seq, entry.eve, h), evt))
      .on('mouseleave', VQ.tooltipHide)
      .on('click', () => VQ.jumpToViewer(entry.seq._lookupId));
  });

  // ── Sub-header between host bar and viral rows ───────────────────────────
  svg.append('line')
    .attr('x1', PAD_L).attr('x2', PAD_L + drawW)
    .attr('y1', ROW_Y0 - 16).attr('y2', ROW_Y0 - 16)
    .attr('stroke', 'var(--vq-border)').attr('stroke-dasharray', '3,3');

  svg.append('text')
    .attr('x', PAD_L).attr('y', ROW_Y0 - 20)
    .attr('font-size', 9.5).attr('font-weight', 600)
    .attr('fill', 'var(--vq-text-3)')
    .text('Aligned viral sequences (full contig outline · coloured block = host-aligned viral region)');

  // Scale viral sequences against the longest viral sequence in this card so proportions compare cleanly.
  const maxViralLen = d3.max(rows, r => r.seq.length || r.hit.qlen || 1) || 1;
  const xViral = d3.scaleLinear([0, maxViralLen], [0, drawW]);

  rows.forEach((entry, i) => {
    const { seq, eve, hit } = entry;
    const y   = ROW_Y0 + i * (ROW_H + ROW_G);
    const g   = svg.append('g').attr('transform', `translate(${PAD_L}, ${y})`);
    const col = _identityColor(hit.pident);
    const qlen = seq.length || hit.qlen || 1;

    // Subtle connector tick on host bar center → viral row
    const hostMidX = xHost((hit.sstart + hit.send) / 2);
    svg.append('circle')
      .attr('cx', PAD_L + hostMidX).attr('cy', HOST_Y + HOST_H + 4)
      .attr('r', 2)
      .attr('fill', 'var(--vq-eve)');

    // Left label: viral ID (+ sample in multi-sample)
    const rawLbl = _STATE.isMulti && seq._sample
      ? `${seq._sample} · ${seq._displayId}`
      : seq._displayId;
    const lbl = g.append('text')
      .attr('x', -10).attr('y', TRACK / 2 + 4)
      .attr('text-anchor', 'end').attr('font-size', 10.5)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('font-weight', eve.status === 'EVE' ? 600 : 400)
      .attr('fill', eve.status === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-text-2)')
      .style('cursor', 'pointer')
      .text(_trunc(rawLbl, 24))
      .on('click', () => VQ.jumpToViewer(seq._lookupId));

    if (rawLbl.length > 24) {
      lbl.on('mousemove', evt => VQ.tooltipShow(
        `<div class="vq-tooltip__title">${VQ.esc(rawLbl)}</div>`, evt))
        .on('mouseleave', VQ.tooltipHide);
    }

    // Full viral contig outline (0..qlen)
    const fullW = Math.max(xViral(qlen), 4);
    g.append('rect')
      .attr('x', 0).attr('y', 0)
      .attr('width', fullW).attr('height', TRACK)
      .attr('rx', 3)
      .attr('fill', 'var(--vq-surface-2)')
      .attr('stroke', 'var(--vq-border-dark)')
      .attr('stroke-width', 1);

    // Aligned viral region [qstart..qend]
    const ax1 = xViral(Math.max(0, hit.qstart - 1));
    const ax2 = xViral(Math.min(qlen, hit.qend));
    const aw  = Math.max(ax2 - ax1, 4);

    g.append('rect')
      .attr('x', ax1).attr('y', 0)
      .attr('width', aw).attr('height', TRACK)
      .attr('rx', 3)
      .attr('fill', col)
      .attr('stroke', eve.status === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-eve-partial)')
      .attr('stroke-width', 1.2)
      .attr('opacity', 0.92)
      .style('cursor', 'pointer')
      .on('mousemove', evt => VQ.tooltipShow(_hitTooltipHTML(seq, eve, hit), evt))
      .on('mouseleave', VQ.tooltipHide)
      .on('click', () => VQ.jumpToViewer(seq._lookupId));

    // In-bar text if wide enough
    const strandArrow = hit.strand === '-' ? '◂' : '▸';
    const inBar = `${strandArrow} ${hit.pident.toFixed(1)}% · ${hit.qcovhsp.toFixed(0)}% cov`;
    if (aw > inBar.length * 6.2 + 8) {
      g.append('text')
        .attr('x', ax1 + aw / 2).attr('y', TRACK / 2 + 3.5)
        .attr('text-anchor', 'middle').attr('font-size', 9.5)
        .attr('font-weight', 600)
        .attr('fill', '#fff')
        .attr('pointer-events', 'none')
        .text(inBar);
    }

    // Right-side summary caption: host locus & status
    g.append('text')
      .attr('x', drawW + 10).attr('y', TRACK / 2 + 3.5)
      .attr('font-size', 9.5).attr('font-family', 'var(--vq-font-mono)')
      .attr('fill', 'var(--vq-text-2)')
      .text(`${hit.sstart.toLocaleString()}–${hit.send.toLocaleString()} (${hit.strand})`);
  });

  return svg.node();
}

/* Viral sequence view: one consolidated card showing every EVE-flagged viral
   sequence as a linear row (0..seqLen) with all its host alignments overlaid. */
function _renderViralSeqView(container, seqs) {
  const card = document.createElement('div');
  card.className = 'vq-card';
  card.style.marginBottom = 'var(--vq-space-4)';

  card.innerHTML = `
    <div class="vq-card__header">
      <div class="vq-card__title">
        Viral Sequences Aligned to Host Genome
        <span class="vq-count-label">${seqs.length} sequence${seqs.length !== 1 ? 's' : ''}</span>
      </div>
      <div class="vq-section-actions">
        ${_exportMenu('eve-viral-menu')}
      </div>
    </div>
    <div class="vq-card__body">
      <div class="vq-genome-wrap" id="eve-viral-svg"></div>
    </div>
  `;

  const svgWrap = card.querySelector('#eve-viral-svg');
  _wireExportMenu(
    card, 'eve-viral-menu',
    () => svgWrap.querySelector('svg'),
    'eve_viral_alignments',
  );

  const draw = () => {
    const w = svgWrap.clientWidth || 760;
    svgWrap.innerHTML = '';
    svgWrap.appendChild(_viralOverviewSVG(seqs, w));
  };
  VQ.redrawOnResize(svgWrap, draw);
  requestAnimationFrame(draw);
  container.appendChild(card);
}

function _viralOverviewSVG(seqs, containerWidth) {
  const PAD_L = 195;
  const PAD_R = 175;
  const W     = Math.max(containerWidth || 0, 740);
  const drawW = W - PAD_L - PAD_R;
  const ROW_H = 26;
  const GAP   = 8;
  const TRACK = 15;

  const sorted = [...seqs].sort(
    (a, b) => (b.eve_result.merged_query_coverage - a.eve_result.merged_query_coverage)
           || (b.eve_result.best_identity - a.eve_result.best_identity)
  );
  const maxLen = d3.max(sorted, s => s.length || 1) || 1;
  const xScale = d3.scaleLinear([0, maxLen], [0, drawW]);
  const totalH = 34 + sorted.length * (ROW_H + GAP) + 14;

  const svg = d3.create('svg')
    .attr('class', 'vq-genome-svg vq-genome-svg--fluid')
    .attr('viewBox', `0 0 ${W} ${totalH}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%')
    .style('height', 'auto')
    .attr('height', totalH);

  const axisG = svg.append('g')
    .attr('transform', `translate(${PAD_L}, 22)`)
    .call(d3.axisTop(xScale).ticks(8).tickSize(-(totalH - 34)));
  axisG.select('.domain').remove();
  axisG.selectAll('.tick line').attr('stroke', '#dde3ec').attr('stroke-dasharray', '3,3');
  axisG.selectAll('.tick text').style('font-size', '9.5px').style('fill', 'var(--vq-text-3)');

  sorted.forEach((seq, i) => {
    const eve  = seq.eve_result;
    const hits = eve.hits || [];
    const y    = 32 + i * (ROW_H + GAP);
    const g    = svg.append('g').attr('transform', `translate(${PAD_L}, ${y})`);
    const qlen = seq.length || 1;

    const rawLbl = _STATE.isMulti && seq._sample
      ? `${seq._sample} · ${seq._displayId}`
      : seq._displayId;
    g.append('text')
      .attr('x', -10).attr('y', TRACK / 2 + 4)
      .attr('text-anchor', 'end').attr('font-size', 10.5)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('font-weight', eve.status === 'EVE' ? 600 : 400)
      .attr('fill', eve.status === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-text-2)')
      .style('cursor', 'pointer')
      .text(_trunc(rawLbl, 24))
      .on('click', () => VQ.jumpToViewer(seq._lookupId));

    // Viral sequence full-length track
    g.append('rect')
      .attr('x', 0).attr('y', 0)
      .attr('width', Math.max(xScale(qlen), 4)).attr('height', TRACK)
      .attr('rx', 3)
      .attr('fill', 'var(--vq-surface-2)')
      .attr('stroke', 'var(--vq-border-dark)')
      .attr('stroke-width', 1);

    // Draw hits bottom-to-top so best hit (index 0) paints on top
    [...hits].reverse().forEach((h, revIdx) => {
      const isBest = revIdx === hits.length - 1;
      const x1 = xScale(Math.max(0, h.qstart - 1));
      const x2 = xScale(Math.min(qlen, h.qend));
      const bw = Math.max(x2 - x1, 4);

      g.append('rect')
        .attr('x', x1).attr('y', 0)
        .attr('width', bw).attr('height', TRACK)
        .attr('rx', 3)
        .attr('fill', _identityColor(h.pident))
        .attr('stroke', isBest ? 'var(--vq-eve)' : 'none')
        .attr('stroke-width', isBest ? 1.4 : 0)
        .attr('opacity', isBest ? 0.94 : 0.65)
        .style('cursor', 'pointer')
        .on('mousemove', evt => VQ.tooltipShow(_hitTooltipHTML(seq, eve, h), evt))
        .on('mouseleave', VQ.tooltipHide)
        .on('click', () => VQ.jumpToViewer(seq._lookupId));
    });

    g.append('text')
      .attr('x', drawW + 10).attr('y', TRACK / 2 + 3.5)
      .attr('font-size', 9.5).attr('font-family', 'var(--vq-font-mono)')
      .attr('fill', 'var(--vq-text-2)')
      .text(`${eve.status} · ${eve.best_identity.toFixed(1)}% id · ${eve.merged_query_coverage.toFixed(0)}% cov`);
  });

  return svg.node();
}

// ── Alignments table ───────────────────────────────────────────────────────

function _tableRows(seqs) {
  const rows = [];
  seqs.forEach(s => {
    const eve = s.eve_result;
    const hits = eve.hits || [];
    const subset = _STATE.tableMode === 'best' ? hits.slice(0, 1) : hits;
    const tax = s.taxonomy || {};
    const vqScore = s.heuristic_output?.vq_score ?? null;
    subset.forEach(h => {
      rows.push({
        sample:     s._sample,
        lookupId:   s._lookupId,
        seqId:      s._displayId,
        status:     eve.status,
        family:     tax.family || 'Unclassified',
        species:    tax.species || tax.scientific_name || '—',
        qlen:       s.length || h.qlen || 0,
        hostContig: h.sseqid,
        hostTitle:  h.stitle || h.sseqid,
        slen:       h.slen || 0,
        qstart:     h.qstart,
        qend:       h.qend,
        sstart:     h.sstart,
        send:       h.send,
        strand:     h.strand || '+',
        pident:     h.pident,
        qcovhsp:    h.qcovhsp,
        mergedCov:  eve.merged_query_coverage,
        alnLength:  h.aln_length,
        evalue:     h.evalue,
        bit_score:  h.bit_score,
        vqScore:    vqScore,
      });
    });
  });

  const col = _STATE.sortCol;
  const dir = _STATE.sortDir === 'asc' ? 1 : -1;
  rows.sort((a, b) => {
    const va = a[col], vb = b[col];
    if (va == null && vb == null) return 0;
    if (va == null) return 1;
    if (vb == null) return -1;
    if (typeof va === 'number' && typeof vb === 'number') return (va - vb) * dir;
    return String(va).localeCompare(String(vb)) * dir;
  });
  return rows;
}

function _renderTable(seqs) {
  seqs = seqs || _filteredSeqs();
  const wrap  = document.getElementById('eve-table-wrap');
  const count = document.getElementById('eve-table-count');
  if (!wrap) return;

  const esc  = VQ.esc;
  const rows = _tableRows(seqs);
  if (count) {
    count.textContent = `${rows.length} alignment${rows.length !== 1 ? 's' : ''}`;
  }

  if (!rows.length) {
    wrap.innerHTML = '<div class="vq-empty">No alignments to display.</div>';
    return;
  }

  const cols = [
    ...(_STATE.isMulti ? [{ key: 'sample', label: 'Sample' }] : []),
    { key: 'seqId',      label: 'Viral Sequence' },
    { key: 'status',     label: 'Flag' },
    { key: 'family',     label: 'Family' },
    { key: 'hostContig', label: 'Host Contig' },
    { key: 'qstart',     label: 'Viral Region (nt)', num: true },
    { key: 'sstart',     label: 'Host Region (nt)',  num: true },
    { key: 'strand',     label: 'Strand' },
    { key: 'pident',     label: 'Identity %',        num: true },
    { key: 'qcovhsp',    label: 'HSP Cov %',         num: true },
    { key: 'mergedCov',  label: 'Merged Cov %',      num: true },
    { key: 'alnLength',  label: 'Aln Len',           num: true },
    { key: 'evalue',     label: 'E-value',           num: true },
    { key: 'bit_score',  label: 'Bit Score',         num: true },
    { key: 'vqScore',    label: 'VQ Score',          num: true },
  ];

  const ths = cols.map(c => {
    const active = _STATE.sortCol === c.key;
    const arrow  = active ? (_STATE.sortDir === 'asc' ? ' ▲' : ' ▼') : '';
    return `<th class="vq-eve-th${c.num ? ' vq-td--num' : ''}" data-sort="${esc(c.key)}">${esc(c.label)}${arrow}</th>`;
  }).join('');

  const trs = rows.map(r => {
    const badgeCls = r.status === 'EVE' ? 'vq-badge--eve' : 'vq-badge--eve-partial';
    const idBarW   = Math.max(0, Math.min(100, r.pident || 0));
    const covBarW  = Math.max(0, Math.min(100, r.mergedCov || 0));
    return `
      <tr>
        ${_STATE.isMulti ? `<td class="vq-td--mono">${esc(r.sample)}</td>` : ''}
        <td class="vq-td--mono">
          <button type="button" class="vq-eve-link" data-jump="${esc(r.lookupId)}" title="Open in Sequence Viewer">
            ${esc(r.seqId)}
          </button>
        </td>
        <td><span class="vq-badge ${badgeCls}">${esc(r.status)}</span></td>
        <td title="${esc(r.species)}">${esc(r.family)}</td>
        <td class="vq-td--mono" title="${esc(r.hostTitle)}">${esc(r.hostContig)}</td>
        <td class="vq-td--num vq-td--mono">${r.qstart.toLocaleString()}–${r.qend.toLocaleString()}</td>
        <td class="vq-td--num vq-td--mono">${r.sstart.toLocaleString()}–${r.send.toLocaleString()}</td>
        <td style="text-align:center">${esc(r.strand)}</td>
        <td class="vq-td--num">
          <span class="vq-eve-metric">
            <span>${r.pident.toFixed(1)}%</span>
            <span class="vq-eve-bar"><span style="width:${idBarW}%;background:${_identityColor(r.pident)}"></span></span>
          </span>
        </td>
        <td class="vq-td--num">${r.qcovhsp.toFixed(1)}%</td>
        <td class="vq-td--num">
          <span class="vq-eve-metric">
            <span>${r.mergedCov.toFixed(1)}%</span>
            <span class="vq-eve-bar"><span style="width:${covBarW}%;background:var(--vq-eve)"></span></span>
          </span>
        </td>
        <td class="vq-td--num">${r.alnLength.toLocaleString()}</td>
        <td class="vq-td--num">${r.evalue != null ? r.evalue.toExponential(1) : '—'}</td>
        <td class="vq-td--num">${r.bit_score != null ? Math.round(r.bit_score).toLocaleString() : '—'}</td>
        <td class="vq-td--num">${r.vqScore != null ? r.vqScore : '—'}</td>
      </tr>`;
  }).join('');

  wrap.innerHTML = `
    <table class="vq-table vq-eve-table">
      <thead><tr>${ths}</tr></thead>
      <tbody>${trs}</tbody>
    </table>`;

  wrap.querySelectorAll('th[data-sort]').forEach(th => {
    th.addEventListener('click', () => {
      const k = th.dataset.sort;
      if (_STATE.sortCol === k) {
        _STATE.sortDir = _STATE.sortDir === 'asc' ? 'desc' : 'asc';
      } else {
        _STATE.sortCol = k;
        _STATE.sortDir = ['seqId', 'sample', 'family', 'hostContig', 'status', 'evalue'].includes(k) ? 'asc' : 'desc';
      }
      _renderTable();
    });
  });

  wrap.querySelectorAll('[data-jump]').forEach(btn => {
    btn.addEventListener('click', () => VQ.jumpToViewer(btn.dataset.jump));
  });
}

function _exportCsv() {
  const rows = _tableRows(_filteredSeqs());
  if (!rows.length) return;
  const csvCell = v => {
    const s = v == null ? '' : String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const header = [
    ...(_STATE.isMulti ? ['sample'] : []),
    'viral_seq_id', 'eve_flag', 'family', 'species', 'viral_length',
    'host_contig', 'host_title', 'host_length',
    'qstart', 'qend', 'sstart', 'send', 'strand',
    'pident', 'qcovhsp', 'merged_query_coverage', 'aln_length',
    'evalue', 'bit_score', 'vq_score',
  ];
  const lines = [header.join(',')];
  rows.forEach(r => {
    const vals = [
      ...(_STATE.isMulti ? [r.sample] : []),
      r.seqId, r.status, r.family, r.species, r.qlen,
      r.hostContig, r.hostTitle, r.slen,
      r.qstart, r.qend, r.sstart, r.send, r.strand,
      r.pident, r.qcovhsp, r.mergedCov, r.alnLength,
      r.evalue, r.bit_score, r.vqScore,
    ];
    lines.push(vals.map(csvCell).join(','));
  });
  VQ.downloadText(lines.join('\n') + '\n', 'viralquest_eves.csv');
}

// ── Shared UI helpers ──────────────────────────────────────────────────────

function _hitTooltipHTML(seq, eve, h) {
  const esc = VQ.esc;
  const score = seq.heuristic_output?.vq_score;
  const pen   = seq.heuristic_output?.components?.eve_penalty;
  return `
    <div class="vq-tooltip__title">${esc(seq._displayId)} · ${esc(eve.status)}</div>
    <div class="vq-tooltip__row">
      ${_STATE.isMulti && seq._sample ? `<span class="vq-tooltip__key">Sample</span><span>${esc(seq._sample)}</span>` : ''}
      <span class="vq-tooltip__key">Host contig</span><span>${esc(h.sseqid)}</span>
      <span class="vq-tooltip__key">Viral region</span><span>${h.qstart.toLocaleString()}–${h.qend.toLocaleString()} / ${(seq.length || h.qlen || 0).toLocaleString()} nt</span>
      <span class="vq-tooltip__key">Host region</span><span>${h.sstart.toLocaleString()}–${h.send.toLocaleString()} (${esc(h.strand)})</span>
      <span class="vq-tooltip__key">Identity</span><span>${h.pident.toFixed(1)}%</span>
      <span class="vq-tooltip__key">HSP coverage</span><span>${h.qcovhsp.toFixed(1)}%</span>
      <span class="vq-tooltip__key">Merged coverage</span><span>${eve.merged_query_coverage.toFixed(1)}%</span>
      <span class="vq-tooltip__key">Aln length</span><span>${h.aln_length.toLocaleString()} bp</span>
      <span class="vq-tooltip__key">E-value</span><span>${h.evalue != null ? h.evalue.toExponential(1) : '—'}</span>
      <span class="vq-tooltip__key">Bit score</span><span>${h.bit_score != null ? Math.round(h.bit_score) : '—'}</span>
      ${score != null ? `<span class="vq-tooltip__key">VQ score</span><span>${score}${pen != null && pen < 1 ? ` (EVE ×${pen.toFixed(2)})` : ''}</span>` : ''}
    </div>
    <div style="margin-top:5px;padding-top:5px;border-top:1px solid rgba(255,255,255,.12);font-size:10px;color:rgba(255,255,255,.6)">
      Click to inspect in Sequence Viewer
    </div>`;
}

function _identityColor(pct) {
  const t = Math.max(0, Math.min(1, (pct - 60) / 40));
  return d3.interpolateRdYlGn(t);
}

function _eveBarColor(pct, status) {
  return status === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-eve-partial)';
}

function _trunc(s, max) {
  s = String(s || '');
  return s.length > max ? s.slice(0, max - 1) + '…' : s;
}

function _exportMenu(id) {
  return `
    <div class="vq-menu" id="${id}">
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
        <button class="vq-menu__item" data-fmt="pdf" role="menuitem" type="button">PDF (print)</button>
      </div>
    </div>`;
}

function _wireExportMenu(root, menuId, getSvg, baseName) {
  const menu = root.querySelector('#' + menuId);
  if (!menu) return;
  const toggle = menu.querySelector('[data-menu-toggle]');
  toggle?.addEventListener('click', e => {
    e.stopPropagation();
    document.querySelectorAll('.vq-menu.open').forEach(m => {
      if (m !== menu) m.classList.remove('open');
    });
    menu.classList.toggle('open');
  });
  menu.querySelectorAll('[data-fmt]').forEach(item => {
    item.addEventListener('click', e => {
      e.stopPropagation();
      menu.classList.remove('open');
      const svg = getSvg();
      if (!svg) return;
      const fmt = item.dataset.fmt;
      if (fmt === 'png') VQ.exportPNG(svg, baseName + '.png');
      if (fmt === 'svg') VQ.exportSVG(svg, baseName + '.svg');
      if (fmt === 'pdf') VQ.exportPDF(svg, baseName);
    });
  });
}

window.vqInitEve = vqInitEve;
})();
