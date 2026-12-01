/* This file's private helpers live in an IIFE so they don't collide across sections. */
// __VQ_WRAPPED__
(function () {
'use strict';

/* ============================================================
   section_viruses.js — Virome tab: what was found
   Virome KPIs, the detected-viruses table, then grouped cards
   (Taxonomy · Similarity to known viruses · Sequences & proteins).
   The Run tab (pipeline / technical) lives in section_stats.js.
   ============================================================ */

/* `mountId` lets viralquest-report mount the tab inside its own wrapper
   (sample filter bar + host div); the per-sample report uses #section-virome. */
function vqInitViruses(report, mountId) {
  _initViromeTab(report, mountId);
}

// Overview helpers shared with the other overview tab (defined in export.js).
const _chip           = VQ.statChip;
const _fmtNum         = VQ.fmtNum;
const _group          = VQ.cardGroup;
const _pct            = VQ.pct;
const _redrawOnResize = VQ.redrawOnResize;

/* Chart height that fills its card body. Grid rows stretch a card to its
   tallest neighbour; drawing at a fixed height would leave a blank band above
   the chart. Call after clearing the wrap, so the body's height reflects the
   row rather than the previous drawing. */
function _fillHeight(wrap, minH) {
  const body = wrap.parentElement;
  const h = body ? body.clientHeight - 8 : 0;
  return Math.max(minH, Math.floor(h));
}

// ════════════════════════════════════════════════════════════════════════
//  VIROME — what was found: viruses, taxonomy, similarity, sequences
// ════════════════════════════════════════════════════════════════════════

let _lastEveScope = 'all';

function _initViromeTab(report, mountId) {
  const el = document.getElementById(mountId || 'section-virome');
  if (!el) return;

  const esc       = VQ.esc;
  const allSeqs   = report.sequences || [];
  const allViral  = allSeqs.filter(s => s.is_viral);
  const hasBlastn = allViral.some(s => (s.blastn_hits || []).length > 0);
  const domainDbs = _domainDatabases(allSeqs);

  const nFullEve = allViral.filter(s => _eveStatus(s) === 'EVE').length;
  const nPartEve = allViral.filter(s => _eveStatus(s) === 'EVE-partial').length;
  const nAnyEve  = nFullEve + nPartEve;
  const nExo     = allViral.length - nAnyEve;
  const hasEve   = nAnyEve > 0;
  const hasBoth  = nFullEve > 0 && nPartEve > 0;

  const validScopes = ['all', 'exogenous', ...(hasBoth ? ['no-full-eve'] : []), 'eve'];
  let eveScope = (hasEve && validScopes.includes(_lastEveScope)) ? _lastEveScope : 'all';
  let curSeqs  = allSeqs;
  let curViral = allViral;
  let contigs  = _contigRows(curViral);

  const eveTags = [
    nFullEve ? `<span class="vq-badge vq-badge--eve">${_fmtNum(nFullEve)} EVE</span>` : '',
    nPartEve ? `<span class="vq-badge vq-badge--eve-partial">${_fmtNum(nPartEve)} EVE-partial</span>` : '',
  ].filter(Boolean).join('');

  const scopeBar = hasEve ? `
    <div class="vq-eve-scope-bar" id="virome-eve-bar">
      <div class="vq-eve-scope-bar__meta">
        <span class="vq-eve-scope-bar__label">Origin / EVEs</span>
        <span class="vq-eve-scope-bar__tags">${eveTags}</span>
        <span class="vq-eve-scope-bar__hint">filters all Virome cards</span>
      </div>
      <div class="vq-toggle" id="virome-eve-toggle" role="tablist" aria-label="Filter virome by EVE origin">
        <button class="vq-toggle__btn${eveScope === 'all' ? ' active' : ''}" type="button" data-eve-scope="all">All (${_fmtNum(allViral.length)})</button>
        <button class="vq-toggle__btn${eveScope === 'exogenous' ? ' active' : ''}" type="button" data-eve-scope="exogenous">Hide EVEs (${_fmtNum(nExo)})</button>
        ${hasBoth ? `<button class="vq-toggle__btn${eveScope === 'no-full-eve' ? ' active' : ''}" type="button" data-eve-scope="no-full-eve">Hide full EVEs (${_fmtNum(nExo + nPartEve)})</button>` : ''}
        <button class="vq-toggle__btn${eveScope === 'eve' ? ' active' : ''}" type="button" data-eve-scope="eve">EVEs only (${_fmtNum(nAnyEve)})</button>
      </div>
    </div>` : '';

  const table = `
    <div class="vq-chart-card vq-span-3" id="stats-viruses-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Detected Viruses</div>
          <div class="vq-chart-card__sub" id="stats-viruses-sub"></div>
        </div>
        <div class="vq-vt-tools">
          <input class="vq-input vq-input--sm" type="search" id="stats-viruses-search"
                 placeholder="Filter contig, species, family…" aria-label="Filter detected viruses">
          <select class="vq-select" id="stats-viruses-novelty" aria-label="Filter by novelty tier"></select>
          ${hasEve ? '<select class="vq-select" id="stats-viruses-eve" aria-label="Filter by EVE origin"></select>' : ''}
          <button class="vq-btn vq-btn--sm" type="button" id="stats-viruses-csv"
                  title="Download visible rows as CSV">Export CSV</button>
        </div>
      </div>
      <div class="vq-chart-card__body" style="justify-content:flex-start">
        <div class="vq-vt-wrap" id="stats-viruses-table"></div>
        <div class="vq-vt-legend">
          <span>Match:</span>
          <span><span class="vq-q vq-q--hi">high</span> ≥90% aa · ≥95% nt</span>
          <span><span class="vq-q vq-q--ok">good</span> 70–90% aa</span>
          <span><span class="vq-q vq-q--mid">partial</span> 40–70% aa</span>
          <span><span class="vq-q vq-q--lo">weak</span> &lt;40% aa</span>
          ${hasEve ? '<span><span class="vq-badge vq-badge--eve">EVE</span> <span class="vq-badge vq-badge--eve-partial">EVE-partial</span> host hit</span>' : ''}
        </div>
      </div>
    </div>`;

  const taxonomy = `
    <div class="vq-chart-card" id="stats-tax-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Viral Family Distribution</div>
          <div class="vq-chart-card__sub" id="stats-tax-sub">confirmed contigs</div>
        </div>
        <div class="vq-toggle" role="tablist" aria-label="Taxonomy rank">
          <button class="vq-toggle__btn active" type="button" data-rank="family">Family</button>
          <button class="vq-toggle__btn"        type="button" data-rank="phylum">Phylum</button>
        </div>
      </div>
      <div class="vq-chart-card__body">
        <div class="vq-tax-split">
          <div id="stats-tax-svg" style="display:flex;justify-content:center;align-items:center;min-width:0"></div>
          <div id="stats-tax-legend" class="vq-chart-legend" style="min-width:0"></div>
        </div>
      </div>
    </div>
    <div class="vq-chart-card" id="stats-genome-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Genome Types</div>
          <div class="vq-chart-card__sub" id="stats-genome-sub">genome composition</div>
        </div>
      </div>
      <div class="vq-chart-card__body">
        <div id="stats-genome-svg" style="width:100%"></div>
      </div>
    </div>
    <div class="vq-chart-card" id="stats-nrclass-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title" id="stats-nrclass-title">NR Classification</div>
          <div class="vq-chart-card__sub" id="stats-nrclass-sub">virus · phage</div>
        </div>
      </div>
      <div class="vq-chart-card__body" style="justify-content:flex-start">
        <div id="stats-nrclass-legend" style="width:100%"></div>
      </div>
    </div>`;

  const similarity = `
    <div class="vq-chart-card vq-span-2" id="stats-scatter-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Identity × Coverage</div>
          <div class="vq-chart-card__sub" id="stats-scatter-sub">best hit per contig</div>
        </div>
        ${hasBlastn ? `
        <div class="vq-toggle" id="stats-scatter-toggle" role="tablist" aria-label="Search">
          <button class="vq-toggle__btn active" type="button" data-scatter="blastx">BLASTx</button>
          <button class="vq-toggle__btn"        type="button" data-scatter="blastn">BLASTn</button>
        </div>` : ''}
      </div>
      <div class="vq-chart-card__body">
        <div id="stats-scatter-svg" style="width:100%"></div>
      </div>
    </div>
    <div class="vq-stack">
      <div class="vq-chart-card" id="stats-novelty-card">
        <div class="vq-chart-card__head">
          <div>
            <div class="vq-chart-card__title">Novelty Profile</div>
            <div class="vq-chart-card__sub" id="stats-novelty-sub">per tier</div>
          </div>
        </div>
        <div class="vq-chart-card__body">
          <div id="stats-novelty-svg" style="width:100%"></div>
        </div>
      </div>
      <div class="vq-chart-card" id="stats-identity-card">
        <div class="vq-chart-card__head">
          <div class="vq-chart-card__title" id="stats-blastx-title">BLASTx Identity</div>
          <div class="vq-toggle" id="blast-toggle-x" role="tablist">
            <button class="vq-toggle__btn active" type="button" data-blast-metric="identity">Identity</button>
            <button class="vq-toggle__btn"        type="button" data-blast-metric="coverage">Coverage</button>
          </div>
        </div>
        <div class="vq-chart-card__body" style="padding-top:4px">
          <div id="stats-identity-svg" style="width:100%"></div>
        </div>
      </div>
      ${hasBlastn ? `
      <div class="vq-chart-card" id="stats-blastn-card">
        <div class="vq-chart-card__head">
          <div class="vq-chart-card__title" id="stats-blastn-title">BLASTn Identity</div>
          <div class="vq-toggle" id="blast-toggle-n" role="tablist">
            <button class="vq-toggle__btn active" type="button" data-blast-metric="identity">Identity</button>
            <button class="vq-toggle__btn"        type="button" data-blast-metric="coverage">Coverage</button>
          </div>
        </div>
        <div class="vq-chart-card__body" style="padding-top:4px">
          <div id="stats-blastn-svg" style="width:100%"></div>
        </div>
      </div>` : ''}
    </div>`;

  const sequences = `
    <div class="vq-chart-card${domainDbs.length ? ' vq-wide-narrow' : ''}" id="stats-length-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Viral Length Distribution</div>
          <div class="vq-chart-card__sub" id="stats-length-sub">contig lengths</div>
        </div>
      </div>
      <div class="vq-chart-card__body">
        <div id="stats-length-svg" style="width:100%"></div>
      </div>
    </div>
    ${domainDbs.length ? `
    <div class="vq-chart-card vq-span-2" id="stats-domains-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Top Domains</div>
          <div class="vq-chart-card__sub" id="stats-domains-sub">HMM models</div>
        </div>
        <div class="vq-toggle" id="stats-domains-toggle" role="tablist" aria-label="HMM database">
          ${domainDbs.map((db, i) => `
            <button class="vq-toggle__btn${i === 0 ? ' active' : ''}" type="button"
                    data-domain-db="${esc(db)}">${esc(db)}</button>`).join('')}
        </div>
      </div>
      <div class="vq-chart-card__body">
        <div id="stats-domains-svg" style="width:100%"></div>
      </div>
    </div>` : ''}`;

  el.innerHTML = `
    <div class="vq-stats-page">
      ${scopeBar}
      <div class="vq-stats-row vq-stats-row--top" id="virome-kpi-row"></div>
      <div id="virome-comp-strip-wrap"></div>
      <div id="virome-novguide-wrap"></div>

      ${_group('Viruses', 'per-contig hits & novelty', table)}
      ${_group('Taxonomy', 'family, genome & host class', taxonomy)}
      ${_group('Similarity', 'reference identity & novelty', similarity)}
      ${_group('Sequences & proteins', 'lengths & HMM domains',
               sequences, 1 + (domainDbs.length ? 2 : 0))}
    </div>`;

  // ── Detected viruses table (search + novelty/EVE filter + sorting) ──
  const tableState = { q: '', status: 'all', eve: 'all', sort: 'novRank', dir: 1 };
  const drawTable = () => _renderVirusTable(contigs, tableState);
  document.getElementById('stats-viruses-search')?.addEventListener('input', e => {
    tableState.q = e.target.value.trim().toLowerCase(); drawTable();
  });
  document.getElementById('stats-viruses-novelty')?.addEventListener('change', e => {
    tableState.status = e.target.value;
    document.querySelectorAll('#vq-novguide-box [data-nov-card]').forEach(c =>
      c.classList.toggle('active', c.dataset.novCard === tableState.status));
    drawTable();
  });
  document.getElementById('stats-viruses-eve')?.addEventListener('change', e => {
    tableState.eve = e.target.value; drawTable();
  });
  document.getElementById('stats-viruses-table')?.addEventListener('click', e => {
    const th = e.target.closest('th[data-sort]');
    if (th) {
      const key = th.dataset.sort;
      const ascFirst = ['contig', 'sample', 'species', 'novRank', 'eveRank', 'family', 'genome', 'bxAcc', 'bnAcc'];
      tableState.dir = tableState.sort === key ? -tableState.dir : (ascFirst.includes(key) ? 1 : -1);
      tableState.sort = key;
      drawTable();
      return;
    }
    if (e.target.closest('a')) return;                      // accession link
    const row = e.target.closest('tr[data-seq]');
    if (row) VQ.jumpToViewer(row.dataset.seq);
  });
  document.getElementById('stats-viruses-csv')?.addEventListener('click', () => {
    const samples = [...new Set(contigs.map(r => r.sample).filter(Boolean))];
    const base = samples.length > 1 ? 'viralquest_multisample'
      : (samples[0] || (report.meta?.input_file?.name || 'viralquest').replace(/\.[^.]+$/, ''));
    VQ.downloadText(_virusTableCsv(contigs, tableState), `${base}_viral_contigs.csv`);
  });

  // ── Taxonomy donut ──
  let currentRank = 'family';
  const renderTax = () => _renderTaxDonut(curSeqs, currentRank);
  document.querySelectorAll('#stats-tax-card [data-rank]').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('#stats-tax-card [data-rank]').forEach(b =>
        b.classList.toggle('active', b === btn));
      currentRank = btn.dataset.rank;
      renderTax();
    });
  });

  // ── Identity × coverage scatter ──
  let scatterSrc = 'blastx';
  const scatterBtns = document.querySelectorAll('#stats-scatter-toggle [data-scatter]');
  scatterBtns.forEach(btn => btn.addEventListener('click', () => {
    scatterBtns.forEach(b => b.classList.toggle('active', b === btn));
    scatterSrc = btn.dataset.scatter;
    _renderSimilarityScatter(curViral, scatterSrc);
  }));

  // ── BLAST histograms: each card has its own Identity / Coverage toggle ──
  const blastMetric = { x: 'identity', n: 'identity' };
  const blastCards = {
    x: { toggle: 'blast-toggle-x', title: 'stats-blastx-title', label: 'BLASTx',
         draw: m => _renderIdentityHistogram(curSeqs, m) },
    n: { toggle: 'blast-toggle-n', title: 'stats-blastn-title', label: 'BLASTn',
         draw: m => _renderBLAstnHistogram(curSeqs, m) },
  };
  const drawBlast = () => {
    blastCards.x.draw(blastMetric.x);
    blastCards.n.draw(blastMetric.n);
  };
  Object.entries(blastCards).forEach(([key, card]) => {
    const btns = document.querySelectorAll(`#${card.toggle} [data-blast-metric]`);
    btns.forEach(btn => btn.addEventListener('click', () => {
      blastMetric[key] = btn.dataset.blastMetric;
      btns.forEach(b => b.classList.toggle('active', b === btn));
      const title = document.getElementById(card.title);
      if (title) title.textContent =
        `${card.label} ${blastMetric[key] === 'coverage' ? 'Coverage' : 'Identity'}`;
      card.draw(blastMetric[key]);
    }));
  });

  // ── Top domains ──
  let domainDb = domainDbs[0];
  const domainBtns = document.querySelectorAll('#stats-domains-toggle [data-domain-db]');
  domainBtns.forEach(btn => btn.addEventListener('click', () => {
    domainBtns.forEach(b => b.classList.toggle('active', b === btn));
    domainDb = btn.dataset.domainDb;
    _renderTopDomains(curSeqs, domainDb);
  }));

  // Fixed-height charts first; the scatter and length histogram then fill
  // the row height their neighbours set.
  const draw = () => {
    renderTax();
    _renderGenomeTypes(curViral);
    _renderNRClassification(curSeqs);
    drawBlast();
    _renderNoveltyProfile(curViral);
    if (domainDb) _renderTopDomains(curSeqs, domainDb);
    _renderSimilarityScatter(curViral, scatterSrc);
    _renderLengthHistogram(curSeqs);
  };

  function _inScope(s) {
    if (eveScope === 'exogenous')   return _eveStatus(s) === 'exogenous';
    if (eveScope === 'no-full-eve') return _eveStatus(s) !== 'EVE';
    if (eveScope === 'eve')         return _eveStatus(s) !== 'exogenous';
    return true;
  }

  function applyScope() {
    curSeqs  = allSeqs.filter(_inScope);
    curViral = allViral.filter(_inScope);
    const viruses  = _virusRows(curViral);
    const families = new Set(curViral.map(s => s.taxonomy?.family).filter(Boolean));
    const known    = viruses.filter(v => !v.noHit && v.known > 0).length;
    const novelty    = Object.fromEntries(_NOV_ORDER.map(t => [t, 0]));
    const novEve     = Object.fromEntries(_NOV_ORDER.map(t => [t, 0]));
    curViral.forEach(s => {
      const t = _seqNovelty(s).tier;
      novelty[t]++;
      if (_eveStatus(s) !== 'exogenous') novEve[t]++;
    });

    const curFullEve = curViral.filter(s => _eveStatus(s) === 'EVE').length;
    const curPartEve = curViral.filter(s => _eveStatus(s) === 'EVE-partial').length;
    const curAnyEve  = curFullEve + curPartEve;

    const allNovel     = _NOVEL_TIERS.reduce((a, t) => a + novelty[t], 0);
    const novelFullEve = (hasEve && eveScope === 'all')
      ? curViral.filter(s => _NOVEL_TIERS.includes(_seqNovelty(s).tier) && _eveStatus(s) === 'EVE').length
      : 0;
    const putativeNovel = allNovel - novelFullEve;

    const viralSub = !hasEve ? 'confirmed contigs'
      : eveScope === 'exogenous' ? `exogenous only · ${_fmtNum(nAnyEve)} EVE hidden`
      : eveScope === 'no-full-eve' ? `${_fmtNum(nExo)} exogenous · ${_fmtNum(nPartEve)} partial · ${_fmtNum(nFullEve)} EVE hidden`
      : eveScope === 'eve' ? `${_fmtNum(nFullEve)} EVE · ${_fmtNum(nPartEve)} EVE-partial`
      : `${_fmtNum(nExo)} exogenous · ${_fmtNum(nFullEve)} EVE${nPartEve ? ` · ${_fmtNum(nPartEve)} partial` : ''}`;
    const novelSub = 'novel species · divergent · highly divergent' +
      (novelFullEve ? ` · ${novelFullEve} EVE excluded` : '');

    // Novelty guide (rebuilt so counts reflect the active origin scope)
    const guideWrap = document.getElementById('virome-novguide-wrap');
    if (guideWrap) {
      guideWrap.innerHTML = _noveltyGuide(novelty, novEve);
      const guideBox = document.getElementById('vq-novguide-box');
      const guideDet = document.getElementById('vq-novguide');
      guideDet?.addEventListener('toggle', () => {
        try { localStorage.setItem('vq-nov-guide', guideDet.open ? 'open' : 'closed'); } catch (e) { /* storage off */ }
      });
      guideBox?.querySelectorAll('[data-nov-card]').forEach(card => {
        card.classList.toggle('active', card.dataset.novCard === tableState.status);
        card.addEventListener('click', () => {
          const tier = card.dataset.novCard;
          const sel  = document.getElementById('stats-viruses-novelty');
          tableState.status = tableState.status === tier ? 'all' : tier;   // second click clears
          if (sel) sel.value = tableState.status;
          guideBox.querySelectorAll('[data-nov-card]').forEach(c =>
            c.classList.toggle('active', c.dataset.novCard === tableState.status));
          drawTable();
          document.getElementById('stats-viruses-card')?.scrollIntoView({ behavior: 'smooth', block: 'start' });
        });
      });
    }

    // KPI row
    const kpiRow = document.getElementById('virome-kpi-row');
    if (kpiRow) {
      const eveChipSub = eveScope === 'exogenous'
        ? `${_fmtNum(nAnyEve)} hidden by filter`
        : eveScope === 'no-full-eve'
          ? `${_fmtNum(curPartEve)} EVE-partial · ${_fmtNum(nFullEve)} EVE hidden`
          : `${_fmtNum(curFullEve)} EVE · ${_fmtNum(curPartEve)} EVE-partial`;
      kpiRow.innerHTML = `
        ${_chip('Viral Sequences', _fmtNum(curViral.length), 'success', viralSub)}
        ${_chip('Species', _fmtNum(viruses.filter(v => !v.noHit).length), 'accent', 'distinct best-hit species')}
        ${_chip('Families', _fmtNum(families.size), '', 'with resolved taxonomy')}
        ${_chip('Known Viruses', _fmtNum(known), 'success',
                'species with ≥1 known or variant contig')}
        ${_chip('Putative Novel', _fmtNum(putativeNovel), 'accent', novelSub)}
        ${hasEve ? _chip('EVEs Flagged', _fmtNum(curAnyEve), 'eve', eveChipSub) : ''}`;
    }

    // Proportional Virome Novelty Composition Strip
    const stripWrap = document.getElementById('virome-comp-strip-wrap');
    if (stripWrap) {
      const tot = curViral.length || 1;
      const segs = _NOV_ORDER.filter(t => novelty[t] > 0).map(t => ({
        t, label: _NOV_LABEL[t], n: novelty[t], pct: (novelty[t] / tot) * 100, color: _NOV_COLOR[t],
      }));
      stripWrap.innerHTML = curViral.length ? `
        <div class="vq-comp-strip">
          <div class="vq-comp-strip__head">
            <span class="vq-comp-strip__title">Virome Novelty Composition</span>
            <span>${_fmtNum(curViral.length)} contigs · ${hasEve ? _fmtNum(curAnyEve) + ' EVE flagged' : 'all exogenous'}</span>
          </div>
          <div class="vq-comp-strip__bar">
            ${segs.map(g => `<div class="vq-comp-strip__seg" data-strip-tier="${g.t}" style="flex:${g.n} 1 0;background:${g.color}" title="${esc(g.label)}: ${g.n} (${g.pct.toFixed(1)}%) — click to filter"></div>`).join('')}
          </div>
          <div class="vq-comp-strip__legend">
            ${segs.map(g => `<span class="vq-comp-strip__item"><span class="vq-comp-strip__dot" style="background:${g.color}"></span>${esc(g.label)} <strong>${g.n}</strong> (${g.pct.toFixed(0)}%)</span>`).join('')}
          </div>
        </div>` : '';
      stripWrap.querySelectorAll('[data-strip-tier]').forEach(seg => seg.addEventListener('click', () => {
        const tier = seg.dataset.stripTier;
        tableState.status = tableState.status === tier ? 'all' : tier;
        const sel = document.getElementById('stats-viruses-novelty');
        if (sel) sel.value = tableState.status;
        document.querySelectorAll('#vq-novguide-box [data-nov-card]').forEach(c =>
          c.classList.toggle('active', c.dataset.novCard === tableState.status));
        drawTable();
        document.getElementById('stats-viruses-card')?.scrollIntoView({ behavior: 'smooth', block: 'start' });
      }));
    }

    // Refresh table rows & dropdowns
    contigs = _contigRows(curViral);
    const novSel = document.getElementById('stats-viruses-novelty');
    if (novSel) novSel.dataset.built = '';
    const eveSel = document.getElementById('stats-viruses-eve');
    if (eveSel) eveSel.dataset.built = '';
    if (tableState.status !== 'all' && !contigs.some(r => r.nov === tableState.status)) tableState.status = 'all';
    if (tableState.eve !== 'all' && !contigs.some(r => r.eve === tableState.eve)) tableState.eve = 'all';

    drawTable();
    draw();
  }

  document.querySelectorAll('#virome-eve-toggle [data-eve-scope]').forEach(btn => {
    btn.addEventListener('click', () => {
      const next = btn.dataset.eveScope;
      if (next === eveScope) return;
      eveScope = next;
      _lastEveScope = next;
      document.querySelectorAll('#virome-eve-toggle [data-eve-scope]').forEach(b =>
        b.classList.toggle('active', b === btn));
      applyScope();
    });
  });

  applyScope();
  _redrawOnResize(el, draw);
}

// ────────────────────────────────────────────────────────────────────────
//  Virome helpers — per-contig classes, per-species rows, genome types, scatter
// ────────────────────────────────────────────────────────────────────────

// Per-contig general classification is binary (score_heuristic._classify):
// "viral" or "non-viral". Legacy "viral-known" / "viral-unknown" values from
// older JSON reports normalize cleanly to "viral"; novelty granularity lives in
// the orthogonal novelty tiers (_NOV_ORDER), and host-genome integration lives
// in the orthogonal EVE status (_eveStatus).
const _KNOWN_ID  = 90;
const _KNOWN_COV = 70;
const _CLASS_LABEL = {
  'viral':     'Viral',
  'non-viral': 'Non-viral',
};
// Viral-subject matcher — mirrors score_heuristic._VIRAL_RE.
const _VIRAL_RE = /vir(?:us|al|idae|ales|inae|oid|ion|aceae)|phage|bacteriophage/i;

/* Orthogonal EVE object & status of one contig: 'EVE' | 'EVE-partial' | 'exogenous'.
   Reads the serialized `eve_result` field (and falls back to `eve` if present). */
function _eveObj(s) {
  const ev = s?.eve_result || s?.eve || null;
  if (!ev) return null;
  if (ev.status === 'EVE' || ev.status === 'EVE-partial') return ev;
  return null;
}

function _eveStatus(s) {
  const ev = _eveObj(s);
  return ev ? ev.status : 'exogenous';
}

/* Best BLASTx hit of a sequence: NR first, RefSeq as fallback (= best_blastx). */
function _bestBlastx(s) {
  const hits = (s.blastx_nr_hits && s.blastx_nr_hits.length) ? s.blastx_nr_hits : (s.blastx_hits || []);
  return hits.length ? hits.reduce((a, h) => (h.bit_score > a.bit_score ? h : a)) : null;
}

function _bestBlastn(s) {
  const hits = s.blastn_hits || [];
  return hits.length ? hits.reduce((a, h) => ((h.bit_score ?? 0) > (a.bit_score ?? 0) ? h : a)) : null;
}

function _bestViralBlastn(s) {
  const hits = (s.blastn_hits || []).filter(h => _VIRAL_RE.test(h.stitle || ''));
  return hits.length ? hits.reduce((a, h) => ((h.bit_score ?? 0) > (a.bit_score ?? 0) ? h : a)) : null;
}

/* General classification of one contig ('viral' | 'non-viral'). Normalizes
   legacy 'viral-known' / 'viral-unknown' to 'viral'. */
function _seqClass(s) {
  const c = s.heuristic_output?.classification;
  if (c === 'viral' || c === 'viral-known' || c === 'viral-unknown') return 'viral';
  if (c === 'non-viral') return 'non-viral';
  return s.is_viral === false ? 'non-viral' : 'viral';
}

// Novelty tiers (score_heuristic._novelty): closest → farthest from known viruses.
const _NOV_ORDER = ['known', 'variant', 'novel-species', 'divergent', 'highly-divergent', 'non-viral'];
const _NOV_LABEL = {
  'known': 'Known', 'variant': 'Variant', 'novel-species': 'Novel species',
  'divergent': 'Divergent', 'highly-divergent': 'Highly divergent', 'non-viral': 'Non-viral',
};
const _NOV_LONG = {
  'known':            'Known · ≥95% nt identity (≥70% coverage)',
  'variant':          'Known species, variant · ≥85% nt (≥70% cov) or ≥90% aa',
  'novel-species':    'Putative novel species · 70–90% aa',
  'divergent':        'Divergent (new genus or above) · 40–70% aa',
  'highly-divergent': 'Highly divergent · <40% aa or HMM evidence only',
  'non-viral':        'Non-viral · host / contaminant or no viral evidence',
};
const _NOV_COLOR = {
  'known': '#1f7a3c', 'variant': '#6aae78', 'novel-species': '#2f86d6',
  'divergent': '#7a5bb0', 'highly-divergent': '#3d2a66', 'non-viral': '#a8302b',
};
const _NOVEL_TIERS = ['novel-species', 'divergent', 'highly-divergent'];

/* What each tier means and the rule behind it (same cut-offs as
   score_heuristic._novelty / _seqNovelty). Rules are checked top to bottom and
   the first one met wins; "best hit" = highest bit score. */
const _NOV_INFO = {
  'known': {
    meaning: 'Likely the same species as a sequenced virus, probably the same or a close strain.',
    rule:    ['best viral BLASTn ≥ 95% nt identity', 'covering ≥ 70% of the contig'],
  },
  'variant': {
    meaning: 'Likely a known species, as a divergent strain or variant of it.',
    rule:    ['BLASTn ≥ 85% nt over ≥ 70% of the contig', 'or best BLASTx ≥ 90% aa (flag low-coverage if it covers < 70%)'],
  },
  'novel-species': {
    meaning: 'Possibly a new species, probably in the same genus as its best hit.',
    rule:    ['best BLASTx 70–90% aa', 'or, with no BLASTx hit, BLASTn ≥ 70% nt (flag nt-only)'],
  },
  'divergent': {
    meaning: 'Possibly a new genus or higher rank — a distant relative of known viruses.',
    rule:    ['best BLASTx 40–70% aa', 'or, with no BLASTx hit, BLASTn < 70% nt (flag nt-only)'],
  },
  'highly-divergent': {
    meaning: 'Remote homology only — likely viral, but its placement is uncertain.',
    rule:    ['best BLASTx < 40% aa', 'or no BLAST hit at all, viral HMM domains only (flag hmm-only)'],
  },
  'non-viral': {
    meaning: 'Not a novelty level: the contig was called non-viral (host, vector, full EVE, or VQ-score < 15).',
    rule:    [
      'non-viral host/vector BLASTn hit dominates (≥ 90%/80%, vector ≥ 90%/25%, or host ≥ 70%/50% or ≥ 85%/25% with no viral BLASTn)',
      'full host-integrated EVE (≥ 90% id, ≥ 80% cov), VQ-score < 15, or no viral evidence',
    ],
  },
};
const _NOV_FLAGS = {
  'low-coverage': 'the deciding hit covers < 70% of the contig',
  'nt-only':      'decided by BLASTn alone (no BLASTx hit)',
  'hmm-only':     'no BLAST hit; viral HMM domains only',
};

const _NOV_SHORT_RULE = {
  'known':            '≥95% nt (≥70% cov)',
  'variant':          '≥85% nt · ≥90% aa',
  'novel-species':    '70–90% aa',
  'divergent':        '40–70% aa',
  'highly-divergent': '<40% aa · HMM',
  'non-viral':        'Host / FP',
};

/* Compact novelty strip: 6 scannable filter cards with concise thresholds;
   full methodology and flag definitions sit in a prominent collapsed disclosure
   (always closed by default — opens only on click). */
function _noveltyGuide(counts, eveCounts) {
  const esc = VQ.esc;
  const cards = _NOV_ORDER.map(t => {
    const info = _NOV_INFO[t];
    const nEv  = eveCounts ? (eveCounts[t] || 0) : 0;
    const tip  = counts[t]
      ? `${_NOV_LABEL[t]}: ${info.meaning} (${info.rule.join('; ')}) — click to filter table`
      : 'No contigs in this tier';
    return `
      <button class="vq-novcard vq-novcard--${t}" type="button" data-nov-card="${t}"
              ${counts[t] ? '' : 'disabled'} title="${esc(tip)}">
        <span class="vq-novcard__top">
          <span class="vq-nov vq-nov--${t}">${esc(_NOV_LABEL[t])}</span>
          <span class="vq-novcard__n">${_fmtNum(counts[t] || 0)}</span>
        </span>
        <span class="vq-novcard__meta">
          <span class="vq-novcard__short">${esc(_NOV_SHORT_RULE[t] || '')}</span>
          ${nEv ? `<span class="vq-badge vq-badge--eve vq-novcard__eve" title="${nEv} host-integrated EVE contig${nEv !== 1 ? 's' : ''}">${_fmtNum(nEv)} EVE</span>` : ''}
        </span>
      </button>`;
  }).join('');
  const flags = Object.entries(_NOV_FLAGS)
    .map(([f, d]) => `<span><span class="vq-nov__flag">${esc(f)}</span> ${esc(d)}</span>`).join('');
  const rulesList = _NOV_ORDER.map(t => `
    <div class="vq-novguide__rule-row">
      <span class="vq-nov vq-nov--${t}">${esc(_NOV_LABEL[t])}</span>
      <span>${esc(_NOV_INFO[t].meaning)} — <em>${esc(_NOV_INFO[t].rule.join(' · '))}</em></span>
    </div>`).join('');
  return `
    <div class="vq-novguide" id="vq-novguide-box">
      <div class="vq-novguide__bar">
        <span class="vq-novguide__title">Novelty tiers</span>
        <span class="vq-novguide__sub">click a tier to filter</span>
        <span class="vq-novguide__badge" title="Heuristic estimate — confirm with phylogeny">Estimate</span>
      </div>
      <div class="vq-novguide__grid">${cards}</div>
      <details class="vq-novguide__details" id="vq-novguide">
        <summary class="vq-novguide__summary">
          <svg class="vq-novguide__icon" width="14" height="14" viewBox="0 0 24 24" fill="none"
               stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
            <circle cx="12" cy="12" r="10"/><line x1="12" y1="16" x2="12" y2="12"/><line x1="12" y1="8" x2="12.01" y2="8"/>
          </svg>
          <span class="vq-novguide__sum-title">Criteria &amp; flags</span>
          <span class="vq-novguide__sum-hint">click to view tier thresholds and qualifier flags</span>
          <svg class="vq-novguide__chev" width="13" height="13" viewBox="0 0 24 24" fill="none"
               stroke="currentColor" stroke-width="2.4" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
            <polyline points="6 9 12 15 18 9"/>
          </svg>
        </summary>
        <div class="vq-novguide__foot">
          <div class="vq-novguide__rules">${rulesList}</div>
          <div class="vq-novguide__flags"><strong>Flags</strong>${flags}</div>
          <div class="vq-novguide__note">Heuristic estimate from each contig's top hit (first matching rule wins). Confirm species/genus boundaries with phylogeny and family demarcation criteria.</div>
        </div>
      </details>
    </div>`;
}

/* Novelty of one contig: the heuristic's, or recomputed with the same rule for
   reports written before the field existed. */
function _seqNovelty(s) {
  const h = s.heuristic_output;
  if (h && _NOV_LABEL[h.novelty]) return { tier: h.novelty, flags: h.novelty_flags || [] };
  if (_seqClass(s) === 'non-viral') return { tier: 'non-viral', flags: [] };
  const bn = _bestViralBlastn(s), bx = _bestBlastx(s);
  const nt = bn ? bn.pident : null, ntCov = bn ? (bn.qcovhsp ?? 0) : 0;
  const aa = bx ? bx.pct_identity : null, aaCov = bx ? (bx.query_coverage ?? 0) : 0;
  if (nt != null && nt >= 95 && ntCov >= 70) return { tier: 'known', flags: [] };
  if (nt != null && nt >= 85 && ntCov >= 70) return { tier: 'variant', flags: [] };
  if (aa != null && aa >= 90) return { tier: 'variant', flags: aaCov >= 70 ? [] : ['low-coverage'] };
  if (aa == null && nt == null) return { tier: 'highly-divergent', flags: ['hmm-only'] };
  if (aa == null) {
    const flags = ['nt-only'].concat(ntCov >= 70 ? [] : ['low-coverage']);
    return { tier: nt >= 70 ? 'novel-species' : 'divergent', flags };
  }
  const aaFlags = aaCov >= 70 ? [] : ['low-coverage'];
  if (aa >= 70) return { tier: 'novel-species', flags: aaFlags };
  if (aa >= 40) return { tier: 'divergent', flags: aaFlags };
  return { tier: 'highly-divergent', flags: aaFlags };
}

/* Species of a hit: parsed `species`, else the bracketed organism in the title. */
function _hitSpecies(h) {
  if (h.species) return h.species;
  const m = /\[([^\]]+)\]\s*$/.exec(h.subject_title || '');
  return m ? m[1] : (h.subject_title || 'Unknown');
}

function _mostCommon(values) {
  const c = new Map();
  values.filter(Boolean).forEach(v => c.set(v, (c.get(v) || 0) + 1));
  let best = null, n = 0;
  c.forEach((k, v) => { if (k > n) { best = v; n = k; } });
  return best;
}

const _PROTEIN_ACC = /^[A-Za-z0-9_]+(\.[0-9]+)?$/;
function _proteinUrl(acc) {
  return acc && _PROTEIN_ACC.test(acc)
    ? `https://www.ncbi.nlm.nih.gov/protein/${encodeURIComponent(acc)}` : null;
}

const _NO_BLASTX = 'No BLASTx hit';

/* Species-level summary for the KPI chips: one entry per best-hit species
   (plus one for contigs with no BLASTx hit). */
function _virusRows(viral) {
  const groups = new Map();
  viral.forEach(s => {
    const hit = _bestBlastx(s);
    const key = hit ? _hitSpecies(hit) : _NO_BLASTX;
    if (!groups.has(key)) groups.set(key, { species: key, noHit: !hit, known: 0 });
    const tier = _seqNovelty(s).tier;
    if (tier === 'known' || tier === 'variant') groups.get(key).known++;
  });
  return [...groups.values()];
}

const _NUC_ACC = /^[A-Za-z0-9_]+(\.[0-9]+)?$/;
function _nucleotideUrl(acc) {
  return acc && _NUC_ACC.test(acc)
    ? `https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(acc)}` : null;
}

/* One row per viral contig: best BLASTx (NR first, RefSeq fallback) and best
   BLASTn hit by bit score, novelty tier, orthogonal EVE origin and taxonomy. */
function _contigRows(viral) {
  return viral.map(s => {
    const bx  = _bestBlastx(s);
    const bn  = _bestBlastn(s);
    const nov = _seqNovelty(s);
    const ev  = _eveObj(s);
    const eve = ev ? ev.status : 'exogenous';
    const eveHit = ev?.best_hit || (ev?.hits && ev.hits[0]) || null;
    return {
      seqId:    s.id,                              // multi-sample report: the gid
      contig:   s._orig_id || s.id,
      sample:   s.sample || '',
      species:  bx ? _hitSpecies(bx) : '',
      noHit:    !bx,
      nov:      nov.tier,
      flags:    nov.flags,
      novRank:  _NOV_ORDER.indexOf(nov.tier),
      eve,
      eveRank:  eve === 'EVE' ? 0 : eve === 'EVE-partial' ? 1 : 2,
      eveHost:  ev ? (ev.host_contig || eveHit?.host_contig || eveHit?.sseqid || '') : '',
      eveId:    ev ? (ev.best_identity ?? eveHit?.pident ?? null) : null,
      eveCov:   ev ? (ev.best_coverage ?? ev.hits?.[0]?.qcovhsp ?? ev.merged_query_coverage ?? null) : null,
      family:   s.taxonomy?.family || '',
      genome:   s.taxonomy?.genome || '',
      length:   s.length || 0,
      bxId:     bx ? bx.pct_identity : null,
      bxCov:    bx ? (bx.query_coverage ?? null) : null,
      bxAcc:    bx ? bx.subject_id : '',
      bxTitle:  bx ? bx.subject_title || '' : '',
      bnId:     bn ? bn.pident : null,
      bnCov:    bn ? (bn.qcovhsp ?? null) : null,
      bnAcc:    bn ? (bn.accession || '') : '',
      bnTitle:  bn ? bn.stitle || '' : '',
    };
  });
}

/* Quality of a similarity value, by the same cut-offs as the novelty tiers:
   aa ≥90 species-level · 70–90 novel species · 40–70 divergent · <40 remote;
   nt ≥95 species (ANI) · 85–95 variant · 70–85 distant · <70 remote;
   coverage ≥70 well covered · 40–70 partial · <40 short alignment. */
const _QUALITY = {
  bxId:  [[90, 'hi', '≥90% aa · species level'], [70, 'ok', '70–90% aa · putative novel species'],
          [40, 'mid', '40–70% aa · divergent'], [-1, 'lo', '<40% aa · remote homology']],
  bnId:  [[95, 'hi', '≥95% nt · same species (ANI)'], [85, 'ok', '85–95% nt · variant'],
          [70, 'mid', '70–85% nt · distant'], [-1, 'lo', '<70% nt · remote']],
  cov:   [[70, 'hi', '≥70% of the contig aligned'], [40, 'mid', '40–70% aligned · partial'],
          [-1, 'lo', '<40% aligned · short alignment']],
};

function _qualityCell(v, scale) {
  if (v == null || isNaN(v)) return '<td class="vq-vt-num"><span class="vq-vt-na">—</span></td>';
  const [, q, why] = _QUALITY[scale].find(([t]) => v >= t);
  return `<td class="vq-vt-num"><span class="vq-q vq-q--${q}" title="${VQ.esc(why)}">${v.toFixed(1)}</span></td>`;
}

function _accCell(acc, url, title) {
  const esc = VQ.esc;
  if (!acc) return '<td class="vq-td--mono"><span class="vq-vt-na">—</span></td>';
  const t = title ? ` title="${esc(title)}"` : '';
  return `<td class="vq-td--mono">${url
    ? `<a class="vq-acc-link" href="${esc(url)}" target="_blank" rel="noopener noreferrer"${t}>${esc(acc)}</a>`
    : `<span${t}>${esc(acc)}</span>`}</td>`;
}

function _noveltyPill(r) {
  return `<span class="vq-nov vq-nov--${r.nov}" title="${VQ.esc(_NOV_LONG[r.nov])}">${_NOV_LABEL[r.nov]}</span>` +
    (r.flags.length ? `<span class="vq-vt-flags">${r.flags.map(VQ.esc).join(' · ')}</span>` : '');
}

function _evePill(r) {
  const esc = VQ.esc;
  if (r.eve === 'EVE' || r.eve === 'EVE-partial') {
    const cls = r.eve === 'EVE' ? 'vq-badge--eve' : 'vq-badge--eve-partial';
    const parts = [];
    if (r.eveHost) parts.push(`host: ${r.eveHost}`);
    if (r.eveId != null) parts.push(`${Number(r.eveId).toFixed(1)}% id`);
    if (r.eveCov != null) parts.push(`${Number(r.eveCov).toFixed(1)}% merged cov`);
    const tip = parts.length ? `Host genome match · ${parts.join(' · ')}` : 'Host genome EVE alignment';
    return `<span class="vq-badge ${cls}" title="${esc(tip)}">${esc(r.eve)}</span>`;
  }
  return '<span class="vq-vt-exo">Exogenous</span>';
}

function _filteredContigs(rows, st) {
  let view = rows.filter(r =>
    (st.status === 'all' || r.nov === st.status) &&
    (!st.eve || st.eve === 'all' || r.eve === st.eve) &&
    (!st.q || `${r.contig} ${r.sample} ${r.species} ${r.family} ${r.genome} ${r.bxAcc} ${r.bnAcc} ${r.eve} ${r.eveHost}`
      .toLowerCase().includes(st.q)));
  const key = st.sort;
  return view.sort((a, b) => {
    const x = a[key], y = b[key];
    let d;
    if (typeof x === 'string' || typeof y === 'string') {
      // Empty strings (no hit / no taxonomy) always last.
      if (!x !== !y) return !x ? 1 : -1;
      d = st.dir * String(x).localeCompare(String(y));
    } else {
      if ((x == null) !== (y == null)) return x == null ? 1 : -1;
      d = st.dir * ((x ?? 0) - (y ?? 0));
    }
    return d || (b.bxId ?? -1) - (a.bxId ?? -1) || a.contig.localeCompare(b.contig);
  });
}

function _renderVirusTable(rows, st) {
  const wrap = document.getElementById('stats-viruses-table');
  if (!wrap) return;
  const esc = VQ.esc;

  const hasEve = rows.some(r => r.eve !== 'exogenous');

  const sel = document.getElementById('stats-viruses-novelty');
  if (sel && !sel.dataset.built) {
    const n = t => rows.filter(r => r.nov === t).length;
    sel.innerHTML = `<option value="all">All novelty tiers · ${rows.length}</option>` +
      _NOV_ORDER.filter(t => n(t)).map(t =>
        `<option value="${t}">${_NOV_LABEL[t]} · ${n(t)}</option>`).join('');
    sel.value = st.status || 'all';
    sel.dataset.built = '1';
  }

  const eveSel = document.getElementById('stats-viruses-eve');
  if (eveSel) {
    eveSel.style.display = hasEve ? '' : 'none';
    if (hasEve && !eveSel.dataset.built) {
      const nE = rows.filter(r => r.eve === 'EVE').length;
      const nP = rows.filter(r => r.eve === 'EVE-partial').length;
      const nX = rows.filter(r => r.eve === 'exogenous').length;
      eveSel.innerHTML = `<option value="all">All origins · ${rows.length}</option>` +
        (nX ? `<option value="exogenous">Exogenous · ${nX}</option>` : '') +
        (nE ? `<option value="EVE">EVE · ${nE}</option>` : '') +
        (nP ? `<option value="EVE-partial">EVE-partial · ${nP}</option>` : '');
      eveSel.value = st.eve || 'all';
      eveSel.dataset.built = '1';
    }
  }

  const view = _filteredContigs(rows, st);
  const sub = document.getElementById('stats-viruses-sub');
  if (sub) sub.textContent =
    `${view.length === rows.length ? rows.length : `${view.length} of ${rows.length}`} contigs · click a row to inspect`;

  if (!rows.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px;font-size:12px">No viral sequences.</div>';
    return;
  }

  const th = (k, label, cls = '') => {
    const on = st.sort === k;
    return `<th data-sort="${k}" class="${cls}${on ? ' vq-vt-sorted' : ''}" scope="col">
      ${label}<span class="vq-vt-arrow">${on ? (st.dir > 0 ? '▲' : '▼') : ''}</span></th>`;
  };
  const hasBn = rows.some(r => r.bnId != null);
  const multi = new Set(rows.map(r => r.sample).filter(Boolean)).size > 1;

  wrap.innerHTML = view.length ? `
    <table class="vq-table vq-vt">
      <thead><tr>
        ${th('contig',  'Contig')}
        ${multi ? th('sample', 'Sample') : ''}
        ${th('species', 'Species')}
        ${th('novRank', 'Novelty')}
        ${hasEve ? th('eveRank', 'Origin / EVE') : ''}
        ${th('family',  'Family')}
        ${th('genome',  'Genome')}
        ${th('length',  'Length (bp)', 'vq-vt-num')}
        ${th('bxId',    'BLASTx id %', 'vq-vt-num')}
        ${th('bxCov',   'BLASTx cov %', 'vq-vt-num')}
        ${th('bxAcc',   'BLASTx best hit')}
        ${hasBn ? th('bnId',  'BLASTn id %', 'vq-vt-num') : ''}
        ${hasBn ? th('bnCov', 'BLASTn cov %', 'vq-vt-num') : ''}
        ${hasBn ? th('bnAcc', 'BLASTn best hit') : ''}
      </tr></thead>
      <tbody>
        ${view.map(r => `
          <tr data-seq="${esc(r.seqId)}"${r.eve !== 'exogenous' ? ` class="vq-vt-row--${r.eve === 'EVE' ? 'eve' : 'eve-partial'}"` : ''} title="Open ${esc(r.contig)} in the Sequence Viewer">
            <td class="vq-td--mono vq-vt-contig" title="${esc(r.contig)}">${esc(r.contig)}</td>
            ${multi ? `<td title="${esc(r.sample)}">${esc(r.sample)}</td>` : ''}
            <td class="vq-vt-species" title="${esc(r.species || _NO_BLASTX)}">${r.noHit
              ? `<span class="vq-vt-na">${_NO_BLASTX}</span><span class="vq-vt-note">HMM / BLASTn only</span>`
              : esc(r.species)}</td>
            <td>${_noveltyPill(r)}</td>
            ${hasEve ? `<td>${_evePill(r)}</td>` : ''}
            <td>${r.family ? esc(r.family) : '<span class="vq-vt-na">—</span>'}</td>
            <td>${r.genome ? esc(r.genome) : '<span class="vq-vt-na">—</span>'}</td>
            <td class="vq-vt-num">${r.length.toLocaleString()}</td>
            ${_qualityCell(r.bxId, 'bxId')}
            ${_qualityCell(r.bxCov, 'cov')}
            ${_accCell(r.bxAcc, _proteinUrl(r.bxAcc), r.bxTitle)}
            ${hasBn ? _qualityCell(r.bnId, 'bnId') : ''}
            ${hasBn ? _qualityCell(r.bnCov, 'cov') : ''}
            ${hasBn ? _accCell(r.bnAcc, _nucleotideUrl(r.bnAcc), r.bnTitle) : ''}
          </tr>`).join('')}
      </tbody>
    </table>` : '<div class="vq-empty" style="padding:24px;font-size:12px">No contigs match the filter.</div>';
}

/* CSV of the rows currently shown (filter + sort): plain numbers (no %, no
   thousands separators), RFC 4180 quoting, novelty flags joined with ";". */
function _virusTableCsv(rows, st) {
  const multi  = new Set(rows.map(r => r.sample).filter(Boolean)).size > 1;
  const hasEve = rows.some(r => r.eve !== 'exogenous');
  const cols = [
    ['contig_id',          r => r.contig],
    ...(multi ? [['sample', r => r.sample]] : []),
    ['species',            r => r.species],
    ['novelty',            r => r.nov],
    ['novelty_flags',      r => r.flags.join(';')],
    ...(hasEve ? [
      ['eve_status',          r => r.eve],
      ['eve_host_contig',     r => r.eveHost],
      ['eve_best_identity',   r => r.eveId],
      ['eve_merged_coverage', r => r.eveCov],
    ] : []),
    ['family',             r => r.family],
    ['genome',             r => r.genome],
    ['length_bp',          r => r.length],
    ['blastx_identity',    r => r.bxId],
    ['blastx_coverage',    r => r.bxCov],
    ['blastx_accession',   r => r.bxAcc],
    ['blastx_subject',     r => r.bxTitle],
    ['blastn_identity',    r => r.bnId],
    ['blastn_coverage',    r => r.bnCov],
    ['blastn_accession',   r => r.bnAcc],
    ['blastn_subject',     r => r.bnTitle],
  ];
  const cell = v => {
    if (v == null || (typeof v === 'number' && isNaN(v))) return '';
    const s = String(v);
    return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const lines = [cols.map(([h]) => h).join(',')];
  _filteredContigs(rows, st).forEach(r => lines.push(cols.map(([, f]) => cell(f(r))).join(',')));
  return lines.join('\r\n') + '\r\n';
}

/* Contigs per novelty tier, closest → farthest, with qualifier flags and EVE split. */
function _renderNoveltyProfile(viral) {
  const wrap = document.getElementById('stats-novelty-svg');
  if (!wrap) return;
  VQ.tooltipHide();
  wrap.innerHTML = '';

  const counts    = Object.fromEntries(_NOV_ORDER.map(t => [t, 0]));
  const eveCounts = Object.fromEntries(_NOV_ORDER.map(t => [t, 0]));
  const flags     = {};
  let totalEve    = 0;
  viral.forEach(s => {
    const n = _seqNovelty(s);
    counts[n.tier]++;
    if (_eveStatus(s) !== 'exogenous') { eveCounts[n.tier]++; totalEve++; }
    n.flags.forEach(f => { flags[f] = (flags[f] || 0) + 1; });
  });
  const data = _NOV_ORDER.filter(t => counts[t]).map(t => ({
    t, n: counts[t], eve: eveCounts[t], exo: counts[t] - eveCounts[t],
  }));

  const sub = document.getElementById('stats-novelty-sub');
  const flagText = Object.entries(flags).map(([f, n]) => `${n} ${f}`).join(' · ');
  const eveHint  = totalEve ? 'purple = EVE' : '';
  const parts    = [flagText, eveHint].filter(Boolean);
  if (sub) sub.textContent = parts.length ? parts.join(' · ') : `${viral.length} contigs`;

  if (!data.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px;font-size:12px">No sequences.</div>';
    return;
  }

  const W = Math.max(wrap.clientWidth || 0, 220);
  const PAD_L = 104, PAD_R = 40, ROW_H = 24, BAR_H = 12;
  const H = data.length * ROW_H + 6;
  const drawW = W - PAD_L - PAD_R;
  const xScale = d3.scaleLinear([0, d3.max(data, d => d.n) || 1], [0, drawW]);
  const total = viral.length;

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  data.forEach((d, i) => {
    const y = 4 + i * ROW_H;
    const tip = evt => VQ.tooltipShow(`
      <div class="vq-tooltip__title">${VQ.esc(_NOV_LABEL[d.t])}</div>
      <div style="margin-bottom:4px">${VQ.esc(_NOV_LONG[d.t])}</div>
      <div class="vq-tooltip__row">
        <span class="vq-tooltip__key">Contigs</span><span>${d.n.toLocaleString()}</span>
        <span class="vq-tooltip__key">Share</span><span>${_pct(d.n, total)}</span>
        ${d.eve ? `<span class="vq-tooltip__key">Exogenous</span><span>${d.exo.toLocaleString()}</span>
                   <span class="vq-tooltip__key">EVE / partial</span><span>${d.eve.toLocaleString()}</span>` : ''}
      </div>`, evt);
    svg.append('text')
      .attr('x', PAD_L - 8).attr('y', y + BAR_H / 2 + 4)
      .attr('text-anchor', 'end').attr('font-size', 11).attr('font-weight', 500)
      .attr('fill', 'var(--vq-text-2)').text(_NOV_LABEL[d.t])
      .on('mousemove', tip).on('mouseleave', VQ.tooltipHide);
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y).attr('width', drawW).attr('height', BAR_H)
      .attr('rx', BAR_H / 2).attr('fill', 'var(--vq-bg)');
    const bw = Math.max(xScale(d.n), 4);
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y).attr('width', bw).attr('height', BAR_H)
      .attr('rx', BAR_H / 2).attr('fill', d.exo === 0 && d.eve > 0 ? 'var(--vq-eve)' : _NOV_COLOR[d.t])
      .on('mousemove', tip).on('mouseleave', VQ.tooltipHide);
    if (d.eve > 0 && d.exo > 0) {
      const eveW = Math.min(bw, Math.max(bw * (d.eve / d.n), 4));
      svg.append('rect')
        .attr('x', PAD_L + bw - eveW).attr('y', y).attr('width', eveW).attr('height', BAR_H)
        .attr('rx', BAR_H / 2).attr('fill', 'var(--vq-eve)')
        .on('mousemove', tip).on('mouseleave', VQ.tooltipHide);
      svg.append('line')
        .attr('x1', PAD_L + bw - eveW).attr('x2', PAD_L + bw - eveW)
        .attr('y1', y).attr('y2', y + BAR_H)
        .attr('stroke', 'var(--vq-surface)').attr('stroke-width', 1);
    }
    svg.append('text')
      .attr('x', PAD_L + bw + 6).attr('y', y + BAR_H / 2 + 4)
      .attr('font-size', 11).attr('font-weight', 600)
      .attr('fill', 'var(--vq-text)').attr('font-variant-numeric', 'tabular-nums')
      .text(d.n.toLocaleString());
  });

  wrap.appendChild(svg.node());
}

const _GENOME_COLORS = [
  'var(--vq-accent)', 'var(--vq-primary-light)', 'var(--vq-success)',
  'var(--vq-accent-dark)', 'var(--vq-warning)', 'var(--vq-dom-5)', 'var(--vq-dom-6)',
];

function _renderGenomeTypes(viral) {
  const wrap = document.getElementById('stats-genome-svg');
  if (!wrap) return;
  VQ.tooltipHide();
  wrap.innerHTML = '';

  const counts = new Map();
  viral.forEach(s => {
    const g = s.taxonomy?.genome || 'Unresolved';
    counts.set(g, (counts.get(g) || 0) + 1);
  });
  // Resolved types by size, "Unresolved" always last.
  const data = [...counts.entries()]
    .sort((a, b) => (a[0] === 'Unresolved') - (b[0] === 'Unresolved') || b[1] - a[1])
    .map(([name, value], i) => ({
      name, value,
      color: name === 'Unresolved' ? 'var(--vq-border-dark)' : _GENOME_COLORS[i % _GENOME_COLORS.length],
    }));

  const sub = document.getElementById('stats-genome-sub');
  const resolved = viral.length - (counts.get('Unresolved') || 0);
  if (sub) sub.textContent = `${resolved} / ${viral.length} resolved`;

  if (!data.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px;font-size:12px">No sequences.</div>';
    return;
  }

  const W = Math.max(wrap.clientWidth || 0, 220);
  const PAD_L = 84, PAD_R = 44, ROW_H = 30, BAR_H = 14;
  const H = data.length * ROW_H + 8;
  const drawW = W - PAD_L - PAD_R;
  const xScale = d3.scaleLinear([0, d3.max(data, d => d.value) || 1], [0, drawW]);

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  data.forEach((d, i) => {
    const y = 6 + i * ROW_H;
    svg.append('text')
      .attr('x', PAD_L - 8).attr('y', y + BAR_H / 2 + 4)
      .attr('text-anchor', 'end').attr('font-size', 11.5).attr('font-weight', 500)
      .attr('fill', d.name === 'Unresolved' ? 'var(--vq-text-3)' : 'var(--vq-text-2)')
      .text(d.name);
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y).attr('width', drawW).attr('height', BAR_H)
      .attr('rx', BAR_H / 2).attr('fill', 'var(--vq-bg)');
    const bw = Math.max(xScale(d.value), 4);
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y).attr('width', bw).attr('height', BAR_H)
      .attr('rx', BAR_H / 2).attr('fill', d.color)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(d.name)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${d.value.toLocaleString()}</span>
          <span class="vq-tooltip__key">Share</span><span>${_pct(d.value, viral.length)}</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
    svg.append('text')
      .attr('x', PAD_L + bw + 8).attr('y', y + BAR_H / 2 + 4)
      .attr('font-size', 11.5).attr('font-weight', 600)
      .attr('fill', 'var(--vq-text)').attr('font-variant-numeric', 'tabular-nums')
      .text(d.value.toLocaleString());
  });

  wrap.appendChild(svg.node());
}

function _renderSimilarityScatter(viral, source) {
  const wrap = document.getElementById('stats-scatter-svg');
  if (!wrap) return;
  VQ.tooltipHide();
  wrap.innerHTML = '';
  const esc = VQ.esc;
  const isX = source !== 'blastn';

  const pts = viral.map(s => {
    const h = isX ? _bestBlastx(s) : _bestBlastn(s);
    if (!h) return null;
    const id  = isX ? h.pct_identity : h.pident;
    const cov = isX ? h.query_coverage : h.qcovhsp;
    if (id == null || cov == null) return null;
    return {
      s, id, cov, cls: _seqNovelty(s).tier, eve: _eveStatus(s),
      species: isX ? _hitSpecies(h) : (h.stitle || ''),
    };
  }).filter(Boolean);
  const nEvePts = pts.filter(p => p.eve !== 'exogenous').length;

  const sub = document.getElementById('stats-scatter-sub');
  if (sub) sub.textContent =
    `${pts.length} hits · ${isX ? 'BLASTx' : 'BLASTn'}${nEvePts ? ' · ◆ EVE' : ''} · click to inspect`;

  if (!pts.length) {
    wrap.innerHTML = `<div class="vq-empty" style="padding:24px;font-size:12px">No ${isX ? 'BLASTx' : 'BLASTn'} hits.</div>`;
    return;
  }

  const W = Math.max(wrap.clientWidth || 0, 300);
  const H = _fillHeight(wrap, 260);
  const PAD_L = 40, PAD_R = 12, PAD_T = 26, PAD_B = 34;
  const drawW = W - PAD_L - PAD_R, drawH = H - PAD_T - PAD_B;

  // Axes start at the lowest observed value (rounded down to 5) and end at 100%.
  const floor5 = v => Math.max(0, Math.floor(v / 5) * 5);
  const xLo = Math.min(floor5(d3.min(pts, p => p.id)),  95);
  const yLo = Math.min(floor5(d3.min(pts, p => p.cov)), 95);
  const x = d3.scaleLinear([xLo, 100], [0, drawW]);
  const y = d3.scaleLinear([yLo, 100], [drawH, 0]);

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');
  const g = svg.append('g').attr('transform', `translate(${PAD_L},${PAD_T})`);

  // "Known" region
  const kx = x(Math.max(_KNOWN_ID, xLo)), ky = y(Math.max(_KNOWN_COV, yLo));
  g.append('rect').attr('x', kx).attr('y', 0).attr('width', drawW - kx).attr('height', ky)
    .attr('fill', 'var(--vq-success)').attr('opacity', 0.07);

  // Grid + ticks
  x.ticks(6).forEach(t => {
    g.append('line').attr('x1', x(t)).attr('x2', x(t)).attr('y1', 0).attr('y2', drawH)
      .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,2').attr('stroke-width', 0.7);
    g.append('text').attr('x', x(t)).attr('y', drawH + 13)
      .attr('text-anchor', _tickAnchor(t, xLo, 100)).attr('font-size', 9)
      .attr('fill', 'var(--vq-c-tick)').text(t + '%');
  });
  y.ticks(5).forEach(t => {
    g.append('line').attr('x1', 0).attr('x2', drawW).attr('y1', y(t)).attr('y2', y(t))
      .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,2').attr('stroke-width', 0.7);
    g.append('text').attr('x', -5).attr('y', y(t) + 3)
      .attr('text-anchor', 'end').attr('font-size', 9)
      .attr('fill', 'var(--vq-c-tick)').text(t + '%');
  });
  g.append('line').attr('x1', 0).attr('x2', drawW).attr('y1', drawH).attr('y2', drawH)
    .attr('stroke', 'var(--vq-c-baseline)');
  g.append('line').attr('x1', 0).attr('x2', 0).attr('y1', 0).attr('y2', drawH)
    .attr('stroke', 'var(--vq-c-baseline)');
  svg.append('text').attr('x', PAD_L + drawW / 2).attr('y', H - 3)
    .attr('text-anchor', 'middle').attr('font-size', 9.5).attr('fill', 'var(--vq-c-tick)')
    .text('identity (%)');
  svg.append('text')
    .attr('transform', `translate(10,${PAD_T + drawH / 2}) rotate(-90)`)
    .attr('text-anchor', 'middle').attr('font-size', 9.5).attr('fill', 'var(--vq-c-tick)')
    .text('query coverage (%)');

  // Dynamic marker sizing & overlap handling:
  // Fewer points → larger, easier-to-click markers; dense plots → compact markers.
  // Exact/near-exact overlaps receive a deterministic golden-angle micro-spiral
  // offset so stacked contigs stay individually visible and clickable, and every
  // marker carries a crisp separating stroke.
  const nPts    = pts.length;
  const baseR   = Math.max(2.6, Math.min(6.4, 7.2 - 1.35 * Math.log10(Math.max(nPts, 3))));
  const baseOp  = nPts > 150 ? 0.64 : nPts > 50 ? 0.74 : 0.84;
  const strokeW = nPts > 150 ? 1.15 : 1.5;

  const sorted = pts.slice().sort((a, b) => _NOV_ORDER.indexOf(b.cls) - _NOV_ORDER.indexOf(a.cls));
  const buckets = new Map();
  sorted.forEach(p => {
    const key = `${Math.round(p.id * 2)}:${Math.round(p.cov * 2)}`;
    if (!buckets.has(key)) buckets.set(key, []);
    buckets.get(key).push(p);
  });
  buckets.forEach(group => {
    const k = group.length;
    group.forEach((p, idx) => {
      let dx = 0, dy = 0;
      if (k > 1 && idx > 0) {
        const angle = idx * 2.399963229728653;   // golden angle
        const dist  = Math.min(baseR * 1.15 * Math.sqrt(idx), 11);
        dx = Math.cos(angle) * dist;
        dy = Math.sin(angle) * dist;
      }
      p._px = Math.max(baseR + 1, Math.min(drawW - baseR - 1, x(p.id) + dx));
      p._py = Math.max(baseR + 1, Math.min(drawH - baseR - 1, y(p.cov) + dy));
      p._overlap = k;
    });
  });

  // Points — closest tiers drawn last so they stay visible on top; EVEs drawn as diamonds
  sorted.forEach(p => {
    const px = p._px, py = p._py;
    const isEve = p.eve !== 'exogenous';
    const r = isEve ? baseR + 1.1 : baseR;
    const node = g.append('g').attr('class', 'vq-scatter-pt').style('cursor', 'pointer');
    if (isEve) {
      // Crisp white outer halo + purple EVE border so overlapping diamonds stay separated
      node.append('polygon')
        .attr('points', `${px},${py - (r + 1.1)} ${px + (r + 1.1)},${py} ${px},${py + (r + 1.1)} ${px - (r + 1.1)},${py}`)
        .attr('fill', 'none').attr('stroke', 'var(--vq-surface)').attr('stroke-width', 1.6)
        .attr('pointer-events', 'none');
      node.append('polygon')
        .attr('class', 'vq-scatter-shape')
        .attr('points', `${px},${py - r} ${px + r},${py} ${px},${py + r} ${px - r},${py}`)
        .attr('fill', _NOV_COLOR[p.cls]).attr('fill-opacity', Math.min(0.92, baseOp + 0.08))
        .attr('stroke', p.eve === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-eve-partial)')
        .attr('stroke-width', Math.max(1.4, strokeW + 0.25));
    } else {
      node.append('circle')
        .attr('class', 'vq-scatter-shape')
        .attr('cx', px).attr('cy', py).attr('r', r)
        .attr('fill', _NOV_COLOR[p.cls]).attr('fill-opacity', baseOp)
        .attr('stroke', 'var(--vq-surface)').attr('stroke-width', strokeW);
    }
    node
      .on('mouseenter', function () {
        d3.select(this).raise();
        d3.select(this).select('.vq-scatter-shape')
          .attr('fill-opacity', 1)
          .attr('stroke', isEve ? 'var(--vq-eve)' : 'var(--vq-primary)')
          .attr('stroke-width', 2.2);
      })
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${esc(p.s.id)}</div>
        <div style="margin-bottom:4px;font-style:italic">${esc(p.species)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Identity</span><span>${p.id.toFixed(1)}%</span>
          <span class="vq-tooltip__key">Coverage</span><span>${Number(p.cov).toFixed(1)}%</span>
          <span class="vq-tooltip__key">Family</span><span>${esc(p.s.taxonomy?.family || '—')}</span>
          <span class="vq-tooltip__key">Class</span><span>${_CLASS_LABEL[_seqClass(p.s)]}</span>
          <span class="vq-tooltip__key">Novelty</span><span>${_NOV_LABEL[p.cls]}</span>
          ${nEvePts ? `<span class="vq-tooltip__key">Origin</span><span>${p.eve === 'exogenous' ? 'Exogenous' : esc(p.eve)}</span>` : ''}
          ${p._overlap > 1 ? `<span class="vq-tooltip__key">Cluster</span><span>${p._overlap} overlapping hits (offset)</span>` : ''}
        </div>`, evt))
      .on('mouseleave', function () {
        VQ.tooltipHide();
        d3.select(this).select('.vq-scatter-shape')
          .attr('fill-opacity', isEve ? Math.min(0.92, baseOp + 0.08) : baseOp)
          .attr('stroke', isEve ? (p.eve === 'EVE' ? 'var(--vq-eve)' : 'var(--vq-eve-partial)') : 'var(--vq-surface)')
          .attr('stroke-width', isEve ? Math.max(1.4, strokeW + 0.25) : strokeW);
      })
      .on('click', () => { VQ.tooltipHide(); VQ.jumpToViewer(p.s.id); });
  });

  // Legend
  const counts = Object.fromEntries(_NOV_ORDER.map(t => [t, 0]));
  pts.forEach(p => counts[p.cls]++);
  const lg = svg.append('g').attr('transform', `translate(${PAD_L + 4},10)`);
  let lx = 0;
  _NOV_ORDER.filter(k => counts[k]).forEach(k => {
    const item = lg.append('g').attr('transform', `translate(${lx},0)`);
    item.append('circle').attr('r', 4).attr('cy', 0).attr('fill', _NOV_COLOR[k]);
    const t = item.append('text').attr('x', 8).attr('y', 3.5).attr('font-size', 10)
      .attr('fill', 'var(--vq-text-2)').text(`${_NOV_LABEL[k]} ${counts[k]}`);
    // The SVG is not in the document yet, so text cannot be measured: estimate
    // from the label length (10 px font ≈ 5.6 px per character).
    lx += 8 + t.text().length * 5.6 + 16;
  });
  if (nEvePts) {
    const item = lg.append('g').attr('transform', `translate(${lx},0)`);
    item.append('polygon').attr('points', '0,-4.5 4.5,0 0,4.5 -4.5,0')
      .attr('fill', 'var(--vq-surface)').attr('stroke', 'var(--vq-eve)').attr('stroke-width', 1.6);
    item.append('text').attr('x', 9).attr('y', 3.5).attr('font-size', 10).attr('font-weight', 600)
      .attr('fill', 'var(--vq-eve)').text(`EVE ${nEvePts}`);
  }

  wrap.appendChild(svg.node());
}


// ────────────────────────────────────────────────────────────────────────
//  Chart 1 — Half-donut: family/phylum distribution
// ────────────────────────────────────────────────────────────────────────

const _TAX_DONUT_PALETTE = [
  'var(--vq-tax-flaviviridae)','var(--vq-tax-parvoviridae)',
  'var(--vq-tax-phenuiviridae)','var(--vq-tax-nodaviridae)',
  'var(--vq-tax-rhabdoviridae)','var(--vq-tax-tombusviridae)',
  '#0891b2','#7c3aed','#b45309','#be185d','var(--vq-tax-other)',
];

function _familyColor(family, i) {
  const cssVar = '--vq-tax-' + (family || '').toLowerCase();
  const computed = getComputedStyle(document.documentElement).getPropertyValue(cssVar).trim();
  return computed || _TAX_DONUT_PALETTE[i % _TAX_DONUT_PALETTE.length];
}

function _renderTaxDonut(sequences, rank) {
  const wrap = document.getElementById('stats-tax-svg');
  const lgd  = document.getElementById('stats-tax-legend');
  const sub  = document.getElementById('stats-tax-sub');
  if (!wrap || !lgd) return;
  wrap.innerHTML = '';
  lgd.innerHTML  = '';

  const viral = sequences.filter(s => s.is_viral);
  const counts = {};
  viral.forEach(s => {
    const key = s.taxonomy?.[rank] || 'Unclassified';
    counts[key] = (counts[key] || 0) + 1;
  });

  const entries = Object.entries(counts).sort((a, b) => b[1] - a[1]);
  // Collapse the long tail into "Other" so the donut stays readable.
  const MAX_SLICES = 7;
  let display = entries;
  if (entries.length > MAX_SLICES) {
    const top  = entries.slice(0, MAX_SLICES - 1);
    const rest = entries.slice(MAX_SLICES - 1);
    const otherCount = rest.reduce((a, [, n]) => a + n, 0);
    display = [...top, ['Other (' + rest.length + ')', otherCount]];
  }

  const total = entries.reduce((a, [, n]) => a + n, 0);
  if (sub) sub.textContent = `${total} contig${total !== 1 ? 's' : ''}`;

  if (!total) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:20px">No viral sequences.</div>';
    return;
  }

  // Geometry
  const W   = 220;
  const H   = 130;
  const cx  = W / 2;
  const cy  = H - 14;
  const rOuter = 110;
  const rInner = 68;

  const arc = d3.arc()
    .innerRadius(rInner).outerRadius(rOuter)
    .cornerRadius(4)
    .padAngle(0.015);

  // Half-donut: π/2 from -π/2 to π/2 won't work for half-pie at bottom;
  // we want a top-opening semicircle: start at -π/2 (top), through 0, to π/2.
  // Actually we want the FLAT side at the bottom (semicircle on top).
  // That means start = -π/2, end = π/2 (sweep clockwise across the top).
  const pie = d3.pie()
    .value(d => d[1])
    .sort(null)
    .startAngle(-Math.PI / 2)
    .endAngle(Math.PI / 2);

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('width',  W)
    .attr('height', H)
    .style('overflow', 'visible');

  const g = svg.append('g').attr('transform', `translate(${cx}, ${cy})`);

  const slices = pie(display);
  slices.forEach((s, i) => {
    g.append('path')
      .attr('d', arc(s))
      .attr('fill', _familyColor(s.data[0], i))
      .attr('opacity', 0.92)
      .style('cursor', 'default')
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(s.data[0])}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${s.data[1]}</span>
          <span class="vq-tooltip__key">Share</span>
          <span>${((s.data[1] / total) * 100).toFixed(1)}%</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
  });

  // Center label (big number above the flat side, inside the donut hole)
  const labelG = svg.append('g').attr('transform', `translate(${cx}, ${cy - 20})`);
  labelG.append('text')
    .attr('text-anchor', 'middle')
    .attr('font-size', 22)
    .attr('font-weight', 700)
    .attr('fill', 'var(--vq-primary)')
    .attr('y', 0)
    .text(entries.length);
  labelG.append('text')
    .attr('text-anchor', 'middle')
    .attr('font-size', 10)
    .attr('fill', 'var(--vq-text-3)')
    .attr('y', 14)
    .text(rank === 'family' ? 'families' : 'phyla');

  wrap.appendChild(svg.node());

  // Legend rows
  display.forEach(([name, n], i) => {
    const pct = (n / total) * 100;
    const row = document.createElement('div');
    row.className = 'vq-chart-legend__row';
    row.innerHTML = `
      <span class="vq-chart-legend__dot" style="background:${_familyColor(name, i)}"></span>
      <span style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap"
            title="${VQ.esc(name)}">${VQ.esc(name)}</span>
      <span class="vq-chart-legend__count">${n}</span>
      <span class="vq-chart-legend__pct">${pct.toFixed(0)}%</span>
    `;
    lgd.appendChild(row);
  });
}

// ────────────────────────────────────────────────────────────────────────
//  Top domains per HMM model — vertical bars, one bank at a time
// ────────────────────────────────────────────────────────────────────────

// Same bank colours as the HMM Database Hits card.
const _HMM_DB_COLORS = {
  RVDB:   'var(--vq-accent)',
  Vfam:   'var(--vq-primary-light)',
  EggNOG: 'var(--vq-accent-dark)',
  Pfam:   'var(--vq-success)',
};
const _HMM_DB_ORDER = ['Pfam', 'RVDB', 'Vfam', 'EggNOG'];   // Pfam first: most readable names
const _TOP_DOMAINS_N = 10;

/* HMM banks that have at least one domain, in display order. */
function _domainDatabases(sequences) {
  const present = new Set();
  sequences.forEach(s => (s.orfs || []).forEach(o =>
    (o.domains || []).forEach(d => d.database && present.add(d.database))));
  return [
    ..._HMM_DB_ORDER.filter(db => present.has(db)),
    ...[...present].filter(db => !_HMM_DB_ORDER.includes(db)).sort(),
  ];
}

/* Per model of one bank: sequences carrying it (ranking) and total hits. */
function _domainCounts(sequences, database) {
  const byModel = new Map();
  sequences.forEach(s => {
    (s.orfs || []).forEach(o => (o.domains || []).forEach(d => {
      if (d.database !== database) return;
      let m = byModel.get(d.target);
      if (!m) {
        m = { target: d.target, description: d.description || '', type: d.type || '',
              seqs: new Set(), hits: 0 };
        byModel.set(d.target, m);
      }
      m.seqs.add(s.id);
      m.hits += 1;
    }));
  });
  return [...byModel.values()]
    .map(m => ({ ...m, nSeqs: m.seqs.size }))
    .sort((a, b) => b.nSeqs - a.nSeqs || b.hits - a.hits || a.target.localeCompare(b.target));
}

function _renderTopDomains(sequences, database) {
  const wrap = document.getElementById('stats-domains-svg');
  if (!wrap) return;
  // Bars are replaced on every switch, so their mouseleave never fires —
  // drop any tooltip still showing from the previous bank.
  VQ.tooltipHide();
  wrap.innerHTML = '';

  const all  = _domainCounts(sequences, database);
  const data = all.slice(0, _TOP_DOMAINS_N);
  const sub  = document.getElementById('stats-domains-sub');
  if (sub) sub.textContent =
    `${database} · top ${data.length} / ${all.length} model${all.length === 1 ? '' : 's'}`;

  if (!data.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px 16px;font-size:12px">No domains.</div>';
    return;
  }

  const color = _HMM_DB_COLORS[database] || 'var(--vq-accent)';
  const W     = Math.max(wrap.clientWidth || 0, 220);
  const PAD_L = 28; const PAD_R = 6;
  const PAD_T = 14; const PAD_B = 58;           // room for rotated model names
  const H     = 200;
  const drawW = W - PAD_L - PAD_R;
  const drawH = H - PAD_T - PAD_B;

  const xScale = d3.scaleBand(data.map(d => d.target), [0, drawW]).padding(0.28);
  const yMax   = d3.max(data, d => d.nSeqs) || 1;
  const yScale = d3.scaleLinear([0, yMax], [drawH, 0]).nice();
  const short  = t => (t.length > 13 ? t.slice(0, 12) + '…' : t);

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const g = svg.append('g').attr('transform', `translate(${PAD_L},${PAD_T})`);

  // Y-axis grid + integer tick labels (counts of sequences)
  yScale.ticks(Math.min(4, yMax)).filter(Number.isInteger).forEach(tick => {
    g.append('line')
      .attr('x1', 0).attr('y1', yScale(tick))
      .attr('x2', drawW).attr('y2', yScale(tick))
      .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,2').attr('stroke-width', 0.7);
    g.append('text')
      .attr('x', -5).attr('y', yScale(tick) + 3)
      .attr('text-anchor', 'end').attr('font-size', 9)
      .attr('fill', 'var(--vq-c-tick)').text(tick);
  });

  data.forEach(d => {
    const x  = xScale(d.target);
    const bw = xScale.bandwidth();
    const bh = Math.max(drawH - yScale(d.nSeqs), 1);
    const r  = Math.min(Math.ceil(bw / 2), 5);
    const tip = evt => VQ.tooltipShow(`
      <div class="vq-tooltip__title">${VQ.esc(d.target)}</div>
      ${d.description ? `<div style="margin-bottom:4px">${VQ.esc(d.description)}</div>` : ''}
      <div class="vq-tooltip__row">
        <span class="vq-tooltip__key">Sequences</span><span>${d.nSeqs.toLocaleString()}</span>
        <span class="vq-tooltip__key">Hits</span><span>${d.hits.toLocaleString()}</span>
        ${d.type ? `<span class="vq-tooltip__key">Type</span><span>${VQ.esc(d.type)}</span>` : ''}
        <span class="vq-tooltip__key">Database</span><span>${VQ.esc(database)}</span>
      </div>`, evt);

    g.append('path')
      .attr('d', _barPath(x, yScale(d.nSeqs), bw, bh, r))
      .attr('fill', color).attr('opacity', 0.85)
      .on('mousemove', tip)
      .on('mouseleave', VQ.tooltipHide);

    // Count above the bar
    g.append('text')
      .attr('x', x + bw / 2).attr('y', yScale(d.nSeqs) - 4)
      .attr('text-anchor', 'middle').attr('font-size', 10).attr('font-weight', 600)
      .attr('fill', 'var(--vq-text)').attr('font-variant-numeric', 'tabular-nums')
      .text(d.nSeqs);

    // Model name under the bar, rotated; full name + description on hover
    g.append('text')
      .attr('transform', `translate(${x + bw / 2},${drawH + 8}) rotate(-38)`)
      .attr('text-anchor', 'end').attr('font-size', 9.5)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('fill', 'var(--vq-text-2)')
      .style('cursor', 'default')
      .text(short(d.target))
      .on('mousemove', tip)
      .on('mouseleave', VQ.tooltipHide);
  });

  // Baseline
  g.append('line').attr('x1', 0).attr('y1', drawH).attr('x2', drawW).attr('y2', drawH)
    .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);

  wrap.appendChild(svg.node());
}

// ── Rounded-top bar path (flat bottom to sit on x-axis) ─────────────────
function _barPath(x, y, w, h, r) {
  if (h <= 0 || w <= 0) return '';
  r = Math.min(r, w / 2, h);
  return `M${x},${y+h} L${x},${y+r} Q${x},${y} ${x+r},${y} L${x+w-r},${y} Q${x+w},${y} ${x+w},${y+r} L${x+w},${y+h} Z`;
}

// ────────────────────────────────────────────────────────────────────────
//  Chart 5 — BLASTx identity histogram (green card)
// ────────────────────────────────────────────────────────────────────────

// ── Data-driven x axis for the histograms (starts at the smallest value) ──

const _PCT_BINS = 10;   // BLAST histograms: [min, 100%] split into equal bins

/* x domain from the data; widened when every value is the same, so the
   single bar still has width. */
function _dataDomain(lo, hi, minSpan) {
  return hi - lo >= minSpan ? [lo, hi] : [Math.max(0, hi - minSpan), hi];
}

/* Percent label: integers stay integers, others keep one decimal. */
function _fmtPct(v) {
  const r = Math.round(v * 10) / 10;
  return (Number.isInteger(r) ? String(r) : r.toFixed(1)) + '%';
}

/* Tick values for [lo, hi]: both ends always labelled, plus the round ticks
   between them that are not too close to either end. */
function _edgeTicks(scale, lo, hi, n) {
  const gap  = (hi - lo) * 0.12;
  const mids = scale.ticks(n).filter(t => t > lo + gap && t < hi - gap);
  return [lo, ...mids, hi];
}

/* End labels hug the axis ends so they are never clipped at the card edge. */
function _tickAnchor(t, lo, hi) {
  return t === lo ? 'start' : t === hi ? 'end' : 'middle';
}

/* Equal-width percent bins over [lo, 100]. */
function _pctBins(values, lo) {
  const width = (100 - lo) / _PCT_BINS;
  const thresholds = d3.range(1, _PCT_BINS).map(i => lo + i * width);
  return d3.bin().domain([lo, 100]).thresholds(thresholds)(values);
}

function _renderIdentityHistogram(sequences, mode = 'identity') {
  const wrap = document.getElementById('stats-identity-svg');
  if (!wrap) return;
  wrap.innerHTML = '';

  const isCoverage = mode === 'coverage';
  const values = sequences
    .filter(s => s.is_viral)
    .map(s => {
      const hit = (s.blastx_nr_hits && s.blastx_nr_hits[0]) || (s.blastx_hits && s.blastx_hits[0]);
      if (!hit) return null;
      return isCoverage ? (hit.query_coverage ?? null) : hit.pct_identity;
    })
    .filter(v => v != null);

  if (!values.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px 16px;font-size:12px">No BLASTx data.</div>';
    return;
  }

  const W     = Math.max(wrap.clientWidth || 0, 160);
  const PAD_L = 36; const PAD_R = 6;
  const PAD_T = 6;  const PAD_B = 20;
  const H     = 110;
  const drawW = W - PAD_L - PAD_R;
  const drawH = H - PAD_T - PAD_B;

  // x axis from the lowest observed value up to 100%
  const [lo]   = _dataDomain(d3.min(values), 100, 1);
  const bins   = _pctBins(values, lo);
  const yMax   = d3.max(bins, b => b.length) || 1;
  const xScale = d3.scaleLinear([lo, 100], [0, drawW]);
  const yScale = d3.scaleLinear([0, yMax], [drawH, 0]).nice();

  const metricLabel = isCoverage ? 'coverage' : 'identity';

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const g = svg.append('g').attr('transform', `translate(${PAD_L},${PAD_T})`);

  // Y-axis grid + tick labels
  yScale.ticks(4).forEach(tick => {
    g.append('line')
      .attr('x1', 0).attr('y1', yScale(tick))
      .attr('x2', drawW).attr('y2', yScale(tick))
      .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,2').attr('stroke-width', 0.7);
    g.append('text')
      .attr('x', -5).attr('y', yScale(tick) + 3)
      .attr('text-anchor', 'end').attr('font-size', 9)
      .attr('fill', 'var(--vq-c-tick)').text(tick);
  });

  // Bars — single accent colour, rounded top / flat bottom
  bins.forEach(bin => {
    const x  = xScale(bin.x0);
    const bw = Math.max(xScale(bin.x1) - xScale(bin.x0) - 2, 1);
    const bh = drawH - yScale(bin.length);
    if (bh <= 0) return;
    const r = Math.min(Math.ceil(bw / 2), 5);
    g.append('path')
      .attr('d', _barPath(x, yScale(bin.length), bw, bh, r))
      .attr('fill', 'var(--vq-accent)').attr('opacity', 0.82)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${_fmtPct(bin.x0)} – ${_fmtPct(bin.x1)} ${metricLabel}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${bin.length}</span>
          <span class="vq-tooltip__key">Share</span>
          <span>${(bin.length / values.length * 100).toFixed(1)}%</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
  });

  // Baseline + x ticks (keep x-axis)
  g.append('line').attr('x1', 0).attr('y1', drawH).attr('x2', drawW).attr('y2', drawH)
    .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);
  _edgeTicks(xScale, lo, 100, 3).forEach(tick => {
    const tx = xScale(tick);
    g.append('line').attr('x1', tx).attr('y1', drawH).attr('x2', tx).attr('y2', drawH + 3)
      .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);
    g.append('text').attr('x', tx).attr('y', drawH + 12)
      .attr('text-anchor', _tickAnchor(tick, lo, 100)).attr('font-size', 9).attr('fill', 'var(--vq-c-tick)')
      .text(_fmtPct(tick));
  });

  wrap.appendChild(svg.node());
}


// ────────────────────────────────────────────────────────────────────────
//  Chart 6 — Sequence length histogram, viral only (blue card)
// ────────────────────────────────────────────────────────────────────────

// Length histogram on a log10 axis: contig lengths span orders of magnitude
// (a few hundred bp to >100 kb for large DNA viruses), which a linear axis
// squeezes into one bar. Bins are equal-width in log space.
const _LEN_BINS_PER_DECADE = 8;
const _LEN_MIN_BINS = 8, _LEN_MAX_BINS = 32;

/* 1–2–5 tick values (100, 200, 500, 1k, 2k, …) inside [lo, hi]. */
function _logTicks(lo, hi) {
  const ticks = [];
  for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) {
    [1, 2, 5].forEach(m => {
      const v = m * 10 ** e;
      if (v >= lo && v <= hi) ticks.push(v);
    });
  }
  return ticks;
}

function _renderLengthHistogram(sequences) {
  const wrap = document.getElementById('stats-length-svg');
  if (!wrap) return;
  VQ.tooltipHide();
  wrap.innerHTML = '';

  const lengths = sequences
    .filter(s => s.is_viral && s.length > 0)
    .map(s => s.length);

  if (!lengths.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px 16px;font-size:12px">No sequence data.</div>';
    return;
  }

  function _fmtLen(v) {
    if (v >= 1e6) return (v / 1e6).toFixed(v % 1e6 === 0 ? 0 : 1) + 'M';
    return v >= 1000 ? (v / 1000).toFixed(v % 1000 === 0 ? 0 : 1) + 'k' : String(Math.round(v));
  }

  // x axis from the shortest to the longest sequence (widened when they are
  // all the same length, so the single bar has width).
  let lo = d3.min(lengths), hi = d3.max(lengths);
  if (hi / lo < 1.5) { lo = lo / 1.25; hi = hi * 1.25; }
  const logLo = Math.log10(lo), logHi = Math.log10(hi);
  const nBins = Math.max(_LEN_MIN_BINS,
                Math.min(_LEN_MAX_BINS, Math.ceil((logHi - logLo) * _LEN_BINS_PER_DECADE)));
  const thresholds = d3.range(1, nBins).map(i => 10 ** (logLo + (logHi - logLo) * i / nBins));
  const bins = d3.bin().domain([lo, hi]).thresholds(thresholds)(lengths);

  const sub = document.getElementById('stats-length-sub');
  if (sub) sub.textContent =
    `${lengths.length.toLocaleString()} contigs · median ${_fmtLen(d3.median(lengths))} bp`;

  // Same frame as the BLASTx / BLASTn histograms; height fills the card
  const W     = Math.max(wrap.clientWidth || 0, 200);
  const PAD_L = 36; const PAD_R = 6;
  const PAD_T = 6;  const PAD_B = 28;
  const H     = _fillHeight(wrap, 130);
  const drawW = W - PAD_L - PAD_R;
  const drawH = H - PAD_T - PAD_B;

  const yMax   = d3.max(bins, b => b.length) || 1;
  const xScale = d3.scaleLog([lo, hi], [0, drawW]);
  const yScale = d3.scaleLinear([0, yMax], [drawH, 0]).nice();

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const g = svg.append('g').attr('transform', `translate(${PAD_L},${PAD_T})`);

  // Y-axis grid + tick labels
  yScale.ticks(4).forEach(tick => {
    g.append('line')
      .attr('x1', 0).attr('y1', yScale(tick))
      .attr('x2', drawW).attr('y2', yScale(tick))
      .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,2').attr('stroke-width', 0.7);
    g.append('text')
      .attr('x', -5).attr('y', yScale(tick) + 3)
      .attr('text-anchor', 'end').attr('font-size', 9)
      .attr('fill', 'var(--vq-c-tick)').text(tick);
  });

  // Bars — single accent colour, rounded top / flat bottom
  bins.forEach(bin => {
    const x  = xScale(bin.x0);
    const bw = Math.max(xScale(bin.x1) - xScale(bin.x0) - 2, 1);
    const bh = drawH - yScale(bin.length);
    if (bh <= 0) return;
    const r  = Math.min(Math.ceil(bw / 2), 5);
    g.append('path')
      .attr('d', _barPath(x, yScale(bin.length), bw, bh, r))
      .attr('fill', 'var(--vq-accent)').attr('opacity', 0.82)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${_fmtLen(bin.x0)} – ${_fmtLen(bin.x1)} bp</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${bin.length}</span>
          <span class="vq-tooltip__key">Share</span>
          <span>${(bin.length / lengths.length * 100).toFixed(1)}%</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
  });

  // Baseline + x ticks: both ends, plus 1–2–5 values not too close to them
  g.append('line').attr('x1', 0).attr('y1', drawH).attr('x2', drawW).attr('y2', drawH)
    .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);
  const minGap = 26;                                     // px between labels
  const ticks = [lo];
  _logTicks(lo, hi).forEach(t => {
    if (xScale(t) - xScale(ticks[ticks.length - 1]) >= minGap && xScale(hi) - xScale(t) >= minGap)
      ticks.push(t);
  });
  ticks.push(hi);
  ticks.forEach(tick => {
    const tx = xScale(tick);
    g.append('line').attr('x1', tx).attr('y1', drawH).attr('x2', tx).attr('y2', drawH + 3)
      .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);
    g.append('text').attr('x', tx).attr('y', drawH + 12)
      .attr('text-anchor', _tickAnchor(tick, lo, hi)).attr('font-size', 9)
      .attr('fill', 'var(--vq-c-tick)').text(_fmtLen(tick));
  });

  // X axis label
  svg.append('text')
    .attr('x', PAD_L + drawW / 2).attr('y', H - 2)
    .attr('text-anchor', 'middle').attr('font-size', 9)
    .attr('fill', 'var(--vq-c-tick)').text('length (bp, log scale)');

  wrap.appendChild(svg.node());
}


// ────────────────────────────────────────────────────────────────────────
//  Chart 6b — BLASTn identity / coverage histogram (compact, white)
// ────────────────────────────────────────────────────────────────────────

function _renderBLAstnHistogram(sequences, mode) {
  const wrap = document.getElementById('stats-blastn-svg');
  if (!wrap) return;
  wrap.innerHTML = '';

  const isIdentity = mode !== 'coverage';
  const values = sequences
    .filter(s => s.is_viral && s.blastn_hits && s.blastn_hits.length > 0)
    .map(s => {
      const h = s.blastn_hits[0];
      return isIdentity ? (h.pident ?? null) : (h.qcovhsp ?? null);
    })
    .filter(v => v != null);

  if (!values.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:24px;font-size:12px">No BLASTn data.</div>';
    return;
  }

  const W     = Math.max(wrap.clientWidth || 0, 200);
  const PAD_L = 40; const PAD_R = 10;
  const PAD_T = 8;  const PAD_B = 28;
  const H     = 130;
  const drawW = W - PAD_L - PAD_R;
  const drawH = H - PAD_T - PAD_B;

  // x axis from the lowest observed value up to 100%
  const [lo]   = _dataDomain(d3.min(values), 100, 1);
  const bins   = _pctBins(values, lo);
  const yMax   = d3.max(bins, b => b.length) || 1;
  const xScale = d3.scaleLinear([lo, 100], [0, drawW]);
  const yScale = d3.scaleLinear([0, yMax], [drawH, 0]).nice();

  const barColor = 'var(--vq-primary-light)';
  const metricLabel = isIdentity ? 'identity' : 'coverage';

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const g = svg.append('g').attr('transform', `translate(${PAD_L},${PAD_T})`);

  // Y-axis grid + tick labels
  yScale.ticks(4).forEach(tick => {
    g.append('line')
      .attr('x1', 0).attr('y1', yScale(tick))
      .attr('x2', drawW).attr('y2', yScale(tick))
      .attr('stroke', 'var(--vq-c-grid)').attr('stroke-dasharray', '3,2').attr('stroke-width', 0.8);
    g.append('text')
      .attr('x', -8).attr('y', yScale(tick) + 3.5)
      .attr('text-anchor', 'end').attr('font-size', 9.5)
      .attr('fill', 'var(--vq-c-tick)').text(tick);
  });

  // Bars
  bins.forEach(bin => {
    const x  = xScale(bin.x0);
    const bw = Math.max(xScale(bin.x1) - xScale(bin.x0) - 2, 1);
    const bh = drawH - yScale(bin.length);
    if (bh <= 0) return;
    g.append('path')
      .attr('d', _barPath(x, yScale(bin.length), bw, bh, Math.min(Math.ceil(bw / 2), 5)))
      .attr('fill', barColor).attr('opacity', 0.82)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${_fmtPct(bin.x0)} – ${_fmtPct(bin.x1)} ${metricLabel}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${bin.length}</span>
          <span class="vq-tooltip__key">Share</span>
          <span>${(bin.length / values.length * 100).toFixed(1)}%</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
  });

  // Baseline + x ticks
  g.append('line').attr('x1', 0).attr('y1', drawH).attr('x2', drawW).attr('y2', drawH)
    .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);
  _edgeTicks(xScale, lo, 100, 4).forEach(tick => {
    const tx = xScale(tick);
    g.append('line').attr('x1', tx).attr('y1', drawH).attr('x2', tx).attr('y2', drawH + 4)
      .attr('stroke', 'var(--vq-c-baseline)').attr('stroke-width', 1);
    g.append('text').attr('x', tx).attr('y', drawH + 14)
      .attr('text-anchor', _tickAnchor(tick, lo, 100)).attr('font-size', 9.5).attr('fill', 'var(--vq-c-tick)')
      .text(_fmtPct(tick));
  });

  wrap.appendChild(svg.node());
}


// ────────────────────────────────────────────────────────────────────────
//  Chart 8 — NR classification: Virus vs Phage (bars only)
// ────────────────────────────────────────────────────────────────────────

const _NR_CLASS_COLORS = {
  'Virus': 'var(--vq-accent)',
  'Phage': 'var(--vq-accent-dark)',
};

function _renderNRClassification(sequences) {
  const lgd   = document.getElementById('stats-nrclass-legend');
  const sub   = document.getElementById('stats-nrclass-sub');
  const title = document.getElementById('stats-nrclass-title');
  if (!lgd) return;
  lgd.innerHTML = '';

  const viral  = sequences.filter(s => s.is_viral);
  const nrUsed = viral.some(s => s.blastx_nr_hits && s.blastx_nr_hits.length > 0);
  if (title) title.textContent = nrUsed ? 'NR Classification' : 'BLASTx Classification';

  let virus = 0, phage = 0;
  viral.forEach(s => {
    const hit = (s.blastx_nr_hits && s.blastx_nr_hits[0]) || (s.blastx_hits && s.blastx_hits[0]);
    if (!hit) return;
    if (/phage|bacteriophage/i.test(hit.subject_title)) phage++;
    else virus++;
  });

  const total   = virus + phage;
  const display = [['Virus', virus], ['Phage', phage]].filter(([, n]) => n > 0);

  const card = document.getElementById('stats-nrclass-card');
  if (display.length < 2) {
    if (card) card.style.display = 'none';
    return;
  }
  if (card) card.style.display = '';

  if (sub) sub.textContent = `${total} classified sequence${total !== 1 ? 's' : ''}`;

  const color = name => _NR_CLASS_COLORS[name] || _TAX_DONUT_PALETTE[0];
  display.forEach(([name, n]) => {
    const pct = (n / total * 100).toFixed(1);
    const col = color(name);
    const row = document.createElement('div');
    row.style.cssText = 'display:flex;align-items:center;gap:10px;padding:6px 0;border-bottom:1px dashed var(--vq-border)';
    row.innerHTML = `
      <span style="width:14px;height:14px;border-radius:50%;background:${col};flex-shrink:0"></span>
      <div style="flex:1;min-width:0">
        <div style="font-size:15px;font-weight:600;color:var(--vq-text)">${VQ.esc(name)}</div>
        <div style="height:4px;background:var(--vq-bg);border-radius:2px;margin-top:5px">
          <div style="height:100%;width:${pct}%;background:${col};border-radius:2px;opacity:.85"></div>
        </div>
      </div>
      <div style="text-align:right;flex-shrink:0">
        <div style="font-size:15px;font-weight:700;font-variant-numeric:tabular-nums;color:var(--vq-text)">${n}</div>
        <div style="font-size:12px;color:var(--vq-text-3)">${pct}%</div>
      </div>
    `;
    lgd.appendChild(row);
  });
}


window.vqInitViruses = vqInitViruses;
// Novelty rule + palette + orthogonal EVE helper, shared with the multi-sample Overview.
window.vqNovelty = {
  tier: s => _seqNovelty(s).tier,
  eveStatus: _eveStatus,
  isFullEve: s => _eveStatus(s) === 'EVE',
  order: _NOV_ORDER, label: _NOV_LABEL, long: _NOV_LONG, color: _NOV_COLOR, novel: _NOVEL_TIERS,
  info: _NOV_INFO, flags: _NOV_FLAGS,
};
})();
