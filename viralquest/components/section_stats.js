/* This file's private helpers live in an IIFE so they don't collide across sections. */
// __VQ_WRAPPED__
(function () {
'use strict';

/* ============================================================
   section_stats.js — Run tab: how the pipeline ran
   Workflow card, run KPIs, then grouped cards
   (Detection & scoring · Data & assembly).
   The Virome tab (results) lives in section_viruses.js.
   ============================================================ */

function vqInitStats(report) {
  _initRunTab(report);
}

// Overview helpers shared with the other overview tab (defined in export.js).
const _chip           = VQ.statChip;
const _fmtNum         = VQ.fmtNum;
const _group          = VQ.cardGroup;
const _pct            = VQ.pct;
const _redrawOnResize = VQ.redrawOnResize;

// ════════════════════════════════════════════════════════════════════════
//  RUN — how the pipeline ran: workflow, filtering, databases, scoring, QC
// ════════════════════════════════════════════════════════════════════════

function _initRunTab(report) {
  const el = document.getElementById('section-run');
  if (!el) return;

  const esc     = VQ.esc;
  const meta    = report.meta             || {};
  const sum     = report.summary          || {};
  const blast   = report.blast_stats      || {};
  const hmm     = report.hmm_stats        || {};
  const llm     = report.llm_stats        || {};
  const heur    = report.heuristic_stats  || {};
  const salmon  = report.salmon_stats     || {};
  const seqQual = report.seq_quality_stats || {};
  const eveSt   = report.eve_stats        || {};
  const seqs    = report.sequences        || [];
  const wf      = report.workflow || (report.pipeline_stats || {}).workflow || null;
  const hasWf   = !!(wf && (wf.steps || []).length);

  const totalSeqs      = sum.total_sequences ?? seqs.length;
  const confirmedViral = sum.confirmed_viral ?? seqs.filter(s => s.is_viral).length;
  const totalOrfs      = sum.total_orfs      ?? seqs.reduce((a, s) => a + (s.orfs || []).length, 0);
  const totalClusters  = sum.total_clusters  ?? (report.clusters || []).length;
  const hmmTotal = (hmm.rvdb_hits || 0) + (hmm.vfam_hits || 0)
                 + (hmm.eggnog_hits ?? hmm.eggnong_hits ?? 0) + (hmm.pfam_hits || 0);

  const detection = `
    <div class="vq-chart-card" id="stats-funnel-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Detection Pipeline</div>
          <div class="vq-chart-card__sub">sequences at each filtering step</div>
        </div>
      </div>
      <div class="vq-chart-card__body" style="padding:10px 14px 4px;justify-content:flex-start">
        <div id="stats-funnel-svg" style="width:100%"></div>
      </div>
    </div>
    <div class="vq-chart-card" id="stats-hmm-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">HMM Database Hits</div>
          <div class="vq-chart-card__sub">threshold-passing hits per database</div>
        </div>
        <div class="vq-chart-card__big" id="stats-hmm-total">${_fmtNum(hmmTotal)}</div>
      </div>
      <div class="vq-chart-card__body" style="padding-top:6px;justify-content:flex-start">
        <div id="stats-hmm-svg" style="width:100%"></div>
      </div>
    </div>`;

  const scoring = `
    ${heur.present ? `
    <div class="vq-chart-card" id="stats-heur-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Heuristic Scoring</div>
          <div class="vq-chart-card__sub">rule-based · deterministic</div>
        </div>
        <div class="vq-chart-card__big">${heur.avg_score != null ? Number(heur.avg_score).toFixed(1) : '—'}</div>
      </div>
      <div class="vq-chart-card__body" style="padding-top:8px;justify-content:flex-start;gap:0">
        <div id="stats-heur-gauge" style="width:100%;margin-bottom:10px"></div>
        ${_miniRow('Scored',    _fmtNum(heur.scored))}
        ${_miniRow('Viral',     _fmtNum(heur.viral ?? ((heur.viral_known || 0) + (heur.viral_unknown || 0))), _HEUR_COLORS.known)}
        ${heur.non_viral ? _miniRow('Non-viral', _fmtNum(heur.non_viral), _HEUR_COLORS.nonviral) : ''}
      </div>
    </div>` : ''}
    ${llm.present ? `
    <div class="vq-chart-card" id="stats-llm-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">LLM Scoring</div>
          <div class="vq-chart-card__sub">${esc(llm.model || '—')}${llm.mode ? ' · ' + esc(llm.mode) + '-token mode' : ''}</div>
        </div>
        <div class="vq-chart-card__big">${llm.avg_score != null ? Number(llm.avg_score).toFixed(1) : '—'}</div>
      </div>
      <div class="vq-chart-card__body" style="padding-top:8px;justify-content:flex-start">
        ${_miniRow('Sent to LLM', _fmtNum(llm.scored))}
        ${_miniRow('Viral',       _fmtNum(llm.viral ?? ((llm.viral_known || 0) + (llm.viral_unknown || 0))))}
        ${llm.non_viral   ? _miniRow('Non-viral',         _fmtNum(llm.non_viral))   : ''}
        ${llm.api_error   ? _miniRow('API errors',        _fmtNum(llm.api_error))   : ''}
        ${llm.parse_error ? _miniRow('Invalid responses', _fmtNum(llm.parse_error)) : ''}
      </div>
    </div>` : ''}`;

  const dataQc = `
    ${seqQual.present ? `
    <div class="vq-chart-card" id="stats-seqqual-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Sequence Quality</div>
          <div class="vq-chart-card__sub">structural signals across sequences</div>
        </div>
        <div class="vq-chart-card__big">${_fmtNum(seqQual.seqs_analyzed)}</div>
      </div>
      <div class="vq-chart-card__body" style="padding-top:8px;justify-content:flex-start">
        ${_miniRow('With repeats',        _fmtNum(seqQual.with_repeats))}
        ${_miniRow('With low complexity', _fmtNum(seqQual.with_low_complexity))}
        ${_miniRow('Total repeats',       _fmtNum(seqQual.total_repeats))}
        ${_miniRow(`Repeat score (k${seqQual.kmer_size ?? '?'})`,
                   seqQual.mean_repeat_score != null
                     ? (seqQual.mean_repeat_score * 100).toFixed(1) + '%'
                     + (seqQual.max_repeat_score != null
                         ? ' · max ' + (seqQual.max_repeat_score * 100).toFixed(1) + '%' : '')
                     : '—')}
      </div>
    </div>` : ''}
    ${sum.cap3_used ? `
    <div class="vq-chart-card" id="stats-cap3-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">CAP3 Assembly</div>
          <div class="vq-chart-card__sub">input re-assembled before analysis</div>
        </div>
      </div>
      <div class="vq-chart-card__body" style="padding-top:8px;justify-content:flex-start">
        ${_miniRow('Contigs',  _fmtNum(sum.cap3_contigs))}
        ${_miniRow('Singlets', _fmtNum(sum.cap3_singlets))}
      </div>
    </div>` : ''}
    ${salmon.present ? `
    <div class="vq-chart-card" id="stats-salmon-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Read Mapping · Salmon</div>
          <div class="vq-chart-card__sub">
            ${_fmtNum(salmon.total_reads)} reads
            ${salmon.pathway ? ' · ' + esc(salmon.pathway) + ' pathway' : ''}
          </div>
        </div>
      </div>
      <div class="vq-chart-card__body" style="flex-direction:column;justify-content:flex-start;gap:0">
        <div id="stats-salmon-svg" style="width:100%"></div>
        <div id="stats-salmon-rows" style="width:100%;padding:0 4px 4px"></div>
      </div>
    </div>` : ''}
    ${eveSt.present ? `
    <div class="vq-chart-card" id="stats-eve-card">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Host Genome EVE Scan</div>
          <div class="vq-chart-card__sub">${esc(eveSt.host_genome || 'host genome')}</div>
        </div>
        <div class="vq-chart-card__big" style="color:var(--vq-eve)">${_fmtNum(eveSt.total_flagged)}</div>
      </div>
      <div class="vq-chart-card__body" style="padding-top:8px;justify-content:flex-start">
        ${_miniRow('Sequences screened', _fmtNum(eveSt.queried))}
        ${_miniRow('Full EVE',           _fmtNum(eveSt.eve))}
        ${_miniRow('EVE-partial',        _fmtNum(eveSt.eve_partial))}
        ${_miniRow('Qualifying HSPs',    _fmtNum(eveSt.total_hits))}
      </div>
    </div>` : ''}`;

  el.innerHTML = `
    ${hasWf ? '' : `
    <div class="vq-section-header">
      <div>
        <div class="vq-section-title">Pipeline &amp; QC</div>
        <div class="vq-section-sub">
          ${esc(meta.input_file?.name || 'Sample report')}
          &nbsp;·&nbsp; run ${esc(meta.timestamp ? new Date(meta.timestamp).toLocaleString() : '—')}
          &nbsp;·&nbsp; ViralQuest v${esc(meta.viralquest_version || '?')}
        </div>
      </div>
    </div>`}

    <div class="vq-stats-page">
      ${hasWf ? _workflowCardHtml(wf, meta.viralquest_version) : ''}

      <div class="vq-stats-row vq-stats-row--top">
        ${_chip('Input Sequences', _fmtNum(totalSeqs), 'accent',
                meta.input_file?.name ? esc(meta.input_file.name) : '')}
        ${_chip('ORFs Predicted', _fmtNum(totalOrfs), '', 'across confirmed sequences')}
        ${_chip('Confirmed Viral', _fmtNum(confirmedViral), 'success',
                _pct(confirmedViral, totalSeqs) + ' of input')}
        ${hasWf
          ? _chip('Runtime', _fmtDur(wf.total_seconds), '',
                  `${(wf.steps || []).filter(x => x.status !== 'skipped').length} steps run`)
          : _chip('Clusters', _fmtNum(totalClusters), 'accent', 'species clusters')}
      </div>

      ${_group('Detection & scoring', 'how sequences were filtered, confirmed and scored',
               detection + scoring, 2 + !!heur.present + !!llm.present)}
      ${_group('Data & assembly', 'input processing and read-level quality',
               dataQc, !!seqQual.present + !!sum.cap3_used + !!salmon.present + !!eveSt.present)}
    </div>`;

  if (hasWf) _renderWorkflow(wf);
  const draw = () => {
    _renderFunnel(blast);
    _renderHMMBars(hmm);
    if (heur.present)   _renderHeuristicGauge(heur);
    if (salmon.present) _renderSalmonChart(salmon);
  };
  draw();
  _redrawOnResize(el, () => { draw(); if (hasWf) _renderWorkflow(wf); });
}

// ────────────────────────────────────────────────────────────────────────
//  Mini-row helper (label · value line inside a card)
// ────────────────────────────────────────────────────────────────────────

function _miniRow(label, value, dot) {
  const raw = String(value == null ? '' : value).replace(/<[^>]+>/g, '');
  return `
    <div style="display:flex;justify-content:space-between;align-items:baseline;
                padding:6px 0;border-bottom:1px dashed var(--vq-border);font-size:12px;
                gap:12px;min-width:0">
      <span style="color:var(--vq-text-3);flex-shrink:0">${dot
        ? `<span style="display:inline-block;width:8px;height:8px;border-radius:2px;margin-right:6px;background:${dot}"></span>`
        : ''}${VQ.esc(label)}</span>
      <span style="color:var(--vq-text);font-weight:600;font-variant-numeric:tabular-nums;
                   min-width:0;white-space:nowrap;overflow:hidden;text-overflow:ellipsis"
            title="${VQ.esc(raw)}">${value}</span>
    </div>`;
}

// ────────────────────────────────────────────────────────────────────────
//  Pipeline workflow card — flowchart of every step (run / skipped),
//  success path between completed steps, per-step time and details.
// ────────────────────────────────────────────────────────────────────────

const _WF_SHORT = {
  parse: 'Parse FASTA', orfs: 'ORFs', refseq: 'RefSeq', hmm: 'HMM filter',
  nr: 'Diamond NR', blastn: 'BLASTn', pfam: 'Pfam', synteny: 'Synteny', taxonomy: 'Taxonomy',
  clusters: 'Clusters', salmon: 'Salmon', seq_quality: 'Seq quality',
  coverage: 'Coverage', eves: 'EVE scan', heuristic: 'Heuristic', llm: 'LLM', export: 'Export',
};
const _WF_STATUS = {
  done:    { label: 'Completed', color: 'var(--vq-success)', glyph: '✓' },
  partial: { label: 'Partial',   color: 'var(--vq-warning)', glyph: '!' },
  error:   { label: 'Error',     color: 'var(--vq-danger)',  glyph: '✕' },
  skipped: { label: 'Skipped',   color: 'var(--vq-text-3)',  glyph: ''  },
};

function _fmtDur(sec) {
  if (sec == null || isNaN(sec)) return '—';
  if (sec < 1)    return (sec * 1000).toFixed(0) + ' ms';
  if (sec < 60)   return sec.toFixed(1) + ' s';
  const r = Math.round(sec), m = Math.floor(r / 60), s = r % 60;
  if (r < 3600) return `${m}m ${String(s).padStart(2, '0')}s`;
  return `${Math.floor(m / 60)}h ${String(m % 60).padStart(2, '0')}m`;
}

function _wfOverall(steps) {
  if (steps.some(s => s.status === 'error'))   return 'error';
  if (steps.some(s => s.status === 'partial')) return 'partial';
  return 'done';
}

function _wfPill(status, text) {
  return `<span class="vq-wf-pill vq-wf-pill--${status}">${VQ.esc(text ?? _WF_STATUS[status].label)}</span>`;
}

function _workflowCardHtml(wf, version) {
  const esc     = VQ.esc;
  const steps   = wf.steps || [];
  const ran     = steps.filter(s => s.status !== 'skipped');
  const skipped = steps.length - ran.length;
  const overall = _wfOverall(steps);
  const issues  = steps.filter(s => s.status === 'error' || s.status === 'partial');
  const o       = wf.options || {};

  const opt = (label, value, on = true) =>
    `<span class="vq-wf-opt${on ? '' : ' vq-wf-opt--off'}">
       <span class="vq-wf-opt__k">${esc(label)}</span>${esc(value)}</span>`;
  const reads = (o.reads || []).length
    ? `${o.reads.length} file${o.reads.length > 1 ? 's' : ''}${o.read_type ? ' · ' + o.read_type : ''}`
    : 'off';

  const overallText = overall === 'done' ? 'Completed'
                    : overall === 'partial' ? 'Completed with warnings'
                    : 'Completed with errors';

  return `
    <div class="vq-chart-card vq-wf-card" id="stats-workflow-card" style="min-height:auto">
      <div class="vq-chart-card__head">
        <div>
          <div class="vq-chart-card__title">Pipeline Workflow</div>
          <div class="vq-chart-card__sub">
            started ${esc(wf.started_at ? new Date(wf.started_at).toLocaleString() : '—')}
            &nbsp;·&nbsp; ${ran.length} step${ran.length === 1 ? '' : 's'} run
            ${skipped ? `&nbsp;·&nbsp; ${skipped} skipped` : ''}
            ${version ? `&nbsp;·&nbsp; ViralQuest v${esc(version)}` : ''}
            &nbsp;·&nbsp; click a step for details
          </div>
        </div>
        <div class="vq-wf-head-right">
          ${_wfPill(overall, overallText)}
        </div>
      </div>

      <div class="vq-wf-opts">
        ${o.input ? opt('Input', o.input) : ''}
        ${o.threads != null ? opt('Threads', o.threads) : ''}
        ${opt('CAP3', o.cap3 ? 'on' : 'off', !!o.cap3)}
        ${opt('NR', o.nr_db || 'off', !!o.nr_db)}
        ${opt('BLASTn', o.blastn || 'off', !!o.blastn)}
        ${opt('Reads', reads, !!(o.reads || []).length)}
        ${o.transcriptome ? opt('Transcriptome', o.transcriptome) : ''}
        ${opt('Host genome', o.host_genome || 'off', !!o.host_genome)}
        ${opt('LLM', o.llm || 'off', !!o.llm)}
        ${o.force ? opt('Force', 'on') : ''}
      </div>

      ${issues.length ? `
      <div class="vq-wf-issues">
        ${issues.map(s => `
          <button type="button" class="vq-wf-issue vq-wf-issue--${s.status}" data-wf-key="${esc(s.key)}">
            <strong>${esc(_WF_SHORT[s.key] || s.label)}</strong>
            <span>${esc(s.message || _WF_STATUS[s.status].label)}</span>
          </button>`).join('')}
      </div>` : ''}

      <div class="vq-wf-flow" id="stats-workflow-flow"></div>
      <div class="vq-wf-timebar" id="stats-workflow-timebar"></div>
      <div class="vq-wf-detail" id="stats-workflow-detail"></div>
    </div>`;
}

let _wfActiveKey = null;

function _renderWorkflow(wf) {
  const wrap = document.getElementById('stats-workflow-flow');
  if (!wrap) return;
  const esc   = VQ.esc;
  const steps = wf.steps || [];
  const total = wf.total_seconds || steps.reduce((a, s) => a + (s.seconds || 0), 0);
  if (!steps.length) return;

  // ── Continuous scroll-free multi-row connected stepper ───────────────
  // Split steps into balanced horizontal rows so every row fits without
  // horizontal scrolling and no awkward single-step orphan wraps below.
  const availW    = Math.max(wrap.clientWidth || 0, 320);
  const maxPerRow = Math.max(2, Math.min(steps.length, Math.floor(availW / 118)));
  const numRows   = Math.ceil(steps.length / maxPerRow);
  const perRow    = Math.ceil(steps.length / numRows);

  const rows = [];
  for (let i = 0; i < steps.length; i += perRow) {
    rows.push(steps.slice(i, i + perRow).map((s, j) => ({ s, idx: i + j })));
  }

  const rowsHtml = rows.map((row, ri) => {
    const isLastRow = ri === rows.length - 1;
    const cols = rows[0].length;   // keep uniform column widths across rows
    const cells = row.map(({ s, idx }, ci) => {
      const st     = _WF_STATUS[s.status] || _WF_STATUS.done;
      const isSkip = s.status === 'skipped';
      const isFirstGlobal = idx === 0;
      const isLastGlobal  = idx === steps.length - 1;
      const isRowStart    = ci === 0;
      const isRowEnd      = ci === row.length - 1;
      const pct    = (!isSkip && s.seconds != null && total > 0)
        ? Math.max(0, Math.min(100, (s.seconds / total) * 100))
        : 0;
      const glyph  = isSkip ? '–' : st.glyph;
      const num    = String(idx + 1).padStart(2, '0');
      const name   = _WF_SHORT[s.key] || s.label || s.key;
      const dur    = isSkip ? 'skipped' : _fmtDur(s.seconds);

      const prevStep = idx > 0 ? steps[idx - 1] : null;
      const nextStep = idx < steps.length - 1 ? steps[idx + 1] : null;
      const leftCls  = isFirstGlobal ? 'vq-wf-rail--none'
                     : (isSkip || (prevStep && prevStep.status === 'skipped')) ? 'vq-wf-rail--dashed'
                     : `vq-wf-rail--${s.status}`;
      const rightCls = isLastGlobal ? 'vq-wf-rail--none'
                     : (isSkip || (nextStep && nextStep.status === 'skipped')) ? 'vq-wf-rail--dashed'
                     : `vq-wf-rail--${nextStep ? nextStep.status : s.status}`;

      const cls = [
        'vq-wf-step',
        `vq-wf-step--${esc(s.status)}`,
        isFirstGlobal ? 'vq-wf-step--first' : '',
        isLastGlobal  ? 'vq-wf-step--last'  : '',
        isRowStart && !isFirstGlobal ? 'vq-wf-step--row-in'  : '',
        isRowEnd   && !isLastRow     ? 'vq-wf-step--row-out' : '',
      ].filter(Boolean).join(' ');

      return `
        <button type="button" class="${cls}" data-wf-key="${esc(s.key)}" aria-pressed="false">
          <span class="vq-wf-track" aria-hidden="true">
            <span class="vq-wf-rail vq-wf-rail--l ${leftCls}"></span>
            <span class="vq-wf-node-dot vq-wf-node-dot--${esc(s.status)}">${glyph}</span>
            <span class="vq-wf-rail vq-wf-rail--r ${rightCls}"></span>
            ${!isLastGlobal && !isRowEnd ? `
              <svg class="vq-wf-arrow" width="10" height="10" viewBox="0 0 12 12" fill="none"
                   stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">
                <polyline points="4 2 8 6 4 10"/>
              </svg>` : ''}
            ${isRowEnd && !isLastRow ? `<span class="vq-wf-wrap-arrow" title="Continues on next row">↴</span>` : ''}
          </span>
          <span class="vq-wf-step__card">
            <span class="vq-wf-step__num">${num}</span>
            <span class="vq-wf-step__name" title="${esc(s.label || name)}">${esc(name)}</span>
            <span class="vq-wf-step__dur">${esc(dur)}</span>
            <span class="vq-wf-step__bar" aria-hidden="true">
              <span style="width:${pct.toFixed(1)}%"></span>
            </span>
          </span>
        </button>`;
    }).join('');
    return `<div class="vq-wf-row" style="--wf-cols:${cols}">${cells}</div>`;
  }).join('');

  wrap.innerHTML = `<div class="vq-wf-chain">${rowsHtml}</div>`;

  wrap.querySelectorAll('.vq-wf-step').forEach(btn => {
    const s = steps.find(x => x.key === btn.dataset.wfKey);
    if (!s) return;
    btn.addEventListener('mousemove', evt => VQ.tooltipShow(`
      <div class="vq-tooltip__title">${esc(s.label)}</div>
      <div class="vq-tooltip__row">
        <span class="vq-tooltip__key">Status</span><span>${_WF_STATUS[s.status].label}</span>
        ${s.seconds != null ? `<span class="vq-tooltip__key">Time</span><span>${_fmtDur(s.seconds)} (${_pct(s.seconds, total)})</span>` : ''}
        ${s.message ? `<span class="vq-tooltip__key">Note</span><span>${esc(s.message)}</span>` : ''}
      </div>`, evt));
    btn.addEventListener('mouseleave', VQ.tooltipHide);
    btn.addEventListener('click', () => select(s.key));
  });

  // ── Time breakdown bar ───────────────────────────────────────────────
  const bar = document.getElementById('stats-workflow-timebar');
  const timed = steps.filter(s => s.seconds != null && s.seconds > 0);
  if (bar && timed.length && total > 0) {
    const longest = timed.reduce((a, s) => (s.seconds > a.seconds ? s : a));
    bar.innerHTML = `
      <div class="vq-wf-timebar__track">
        ${timed.map((s, i) => `
          <div class="vq-wf-timebar__seg" data-wf-key="${esc(s.key)}"
               style="flex:${s.seconds} 1 0;opacity:${i % 2 ? 0.55 : 0.9}"></div>`).join('')}
      </div>
      <div class="vq-wf-timebar__legend">
        <span>time share across steps</span>
        <span>longest: <strong>${esc(_WF_SHORT[longest.key] || longest.label)}</strong>
          · ${_fmtDur(longest.seconds)} (${_pct(longest.seconds, total)})</span>
      </div>`;
    bar.querySelectorAll('.vq-wf-timebar__seg').forEach(seg => {
      const s = steps.find(x => x.key === seg.dataset.wfKey);
      seg.addEventListener('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${esc(s.label)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Time</span><span>${_fmtDur(s.seconds)}</span>
          <span class="vq-tooltip__key">of total</span><span>${_pct(s.seconds, total)}</span>
        </div>`, evt));
      seg.addEventListener('mouseleave', VQ.tooltipHide);
      seg.addEventListener('click', () => select(s.key));
    });
  }

  // ── Step details ─────────────────────────────────────────────────────
  const detail = document.getElementById('stats-workflow-detail');
  function select(key) {
    const s = steps.find(x => x.key === key);
    if (!s || !detail) return;
    _wfActiveKey = key;
    wrap.querySelectorAll('.vq-wf-step').forEach(el => {
      const active = el.dataset.wfKey === key;
      el.classList.toggle('is-selected', active);
      el.setAttribute('aria-pressed', active ? 'true' : 'false');
    });
    if (bar) {
      bar.querySelectorAll('.vq-wf-timebar__seg').forEach(seg => {
        seg.classList.toggle('is-selected', seg.dataset.wfKey === key);
      });
    }
    const rowsDet = Object.entries(s.details || {});
    detail.innerHTML = `
      <div class="vq-wf-detail__head">
        <div class="vq-wf-detail__title">${esc(s.label)}</div>
        ${_wfPill(s.status)}
        ${s.seconds != null
          ? `<span class="vq-wf-detail__time">${_fmtDur(s.seconds)} · ${_pct(s.seconds, total)} of total</span>`
          : ''}
      </div>
      ${s.message ? `<div class="vq-wf-detail__msg vq-wf-detail__msg--${s.status}">${esc(s.message)}</div>` : ''}
      ${rowsDet.length ? `
        <div class="vq-wf-detail__grid">
          ${rowsDet.map(([k, v]) => _miniRow(k,
              esc(typeof v === 'number' ? v.toLocaleString() : String(v ?? '—')))).join('')}
        </div>` : ''}`;
  }

  document.querySelectorAll('#stats-workflow-card .vq-wf-issue').forEach(btn =>
    btn.addEventListener('click', () => select(btn.dataset.wfKey)));

  // Preserve current selection across resizes; otherwise open on first issue or slowest step.
  const initial = (_wfActiveKey && steps.find(s => s.key === _wfActiveKey))
               || steps.find(s => s.status === 'error')
               || steps.find(s => s.status === 'partial')
               || (timed.length ? timed.reduce((a, s) => (s.seconds > a.seconds ? s : a)) : steps[0]);
  if (initial) select(initial.key);
}

// ────────────────────────────────────────────────────────────────────────
//  Chart 2 — Horizontal bar: HMM database hits
// ────────────────────────────────────────────────────────────────────────

function _renderHMMBars(hmm) {
  const wrap = document.getElementById('stats-hmm-svg');
  if (!wrap) return;
  wrap.innerHTML = '';

  const eggnog = hmm.eggnog_hits ?? hmm.eggnong_hits ?? 0;
  const data = [
    { name: 'RVDB',   value: hmm.rvdb_hits || 0,   color: 'var(--vq-accent)'        },
    { name: 'Vfam',   value: hmm.vfam_hits || 0,   color: 'var(--vq-primary-light)' },
    { name: 'EggNOG', value: eggnog,               color: 'var(--vq-accent-dark)'   },
    { name: 'Pfam',   value: hmm.pfam_hits || 0,   color: 'var(--vq-success)'       },
  ];

  const W = Math.max(wrap.clientWidth || 0, 220);
  const PAD_L = 64;
  const PAD_R = 36;
  const ROW_H = 38;
  const BAR_H = 16;
  const H = data.length * ROW_H + 16;
  const drawW = W - PAD_L - PAD_R;

  const maxV = d3.max(data, d => d.value) || 1;
  const xScale = d3.scaleLinear([0, maxV], [0, drawW]).nice();

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  data.forEach((d, i) => {
    const y = 8 + i * ROW_H;

    svg.append('text')
      .attr('x', PAD_L - 8).attr('y', y + BAR_H / 2 + 4)
      .attr('text-anchor', 'end')
      .attr('font-size', 12)
      .attr('font-weight', 500)
      .attr('fill', 'var(--vq-text-2)')
      .text(d.name);

    // Track
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y)
      .attr('width', drawW).attr('height', BAR_H)
      .attr('rx', BAR_H / 2)
      .attr('fill', 'var(--vq-bg)');

    // Value bar
    const bw = Math.max(xScale(d.value), 4);
    svg.append('rect')
      .attr('x', PAD_L).attr('y', y)
      .attr('width', bw).attr('height', BAR_H)
      .attr('rx', BAR_H / 2)
      .attr('fill', d.color)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(d.name)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Hits</span><span>${d.value.toLocaleString()}</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);

    // Value text (after the bar)
    svg.append('text')
      .attr('x', PAD_L + bw + 8).attr('y', y + BAR_H / 2 + 4)
      .attr('font-size', 12)
      .attr('font-weight', 600)
      .attr('fill', 'var(--vq-text)')
      .attr('font-variant-numeric', 'tabular-nums')
      .text(d.value.toLocaleString());
  });

  wrap.appendChild(svg.node());
}

// ────────────────────────────────────────────────────────────────────────
//  Chart 3 — Salmon: mapping-rate gauge + reads breakdown
// ────────────────────────────────────────────────────────────────────────

function _renderSalmonChart(salmon) {
  const wrap = document.getElementById('stats-salmon-svg');
  if (!wrap) return;
  wrap.innerHTML = '';

  const W    = Math.max(wrap.clientWidth || 0, 200);
  const H    = 72;
  const rate = Math.max(0, Math.min(100, salmon.mapping_rate ?? 0));

  const rateColor = rate >= 30 ? 'var(--vq-success)'
                  : rate >= 15 ? 'var(--vq-accent)'
                              : 'var(--vq-warning)';

  const PAD_L = 4;
  const PAD_R = 4;
  const BAR_Y = 46;
  const BAR_H = 12;
  const drawW = W - PAD_L - PAD_R;
  const fillW = Math.max(drawW * rate / 100, 4);

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMidYMin meet')
    .style('width', '100%').style('height', 'auto');

  // Large rate % + label
  svg.append('text')
    .attr('x', PAD_L).attr('y', 22)
    .attr('font-size', 26).attr('font-weight', 700)
    .attr('letter-spacing', '-0.02em')
    .attr('fill', 'var(--vq-primary)')
    .text(rate.toFixed(1) + '%');
  svg.append('text')
    .attr('x', PAD_L).attr('y', 33)
    .attr('font-size', 11).attr('fill', 'var(--vq-text-3)')
    .text('mapping rate');

  // Track
  svg.append('rect')
    .attr('x', PAD_L).attr('y', BAR_Y)
    .attr('width', drawW).attr('height', BAR_H)
    .attr('rx', BAR_H / 2)
    .attr('fill', 'var(--vq-bg)');

  // Fill — grows left to right
  svg.append('rect')
    .attr('x', PAD_L).attr('y', BAR_Y)
    .attr('width', fillW).attr('height', BAR_H)
    .attr('rx', BAR_H / 2)
    .attr('fill', rateColor).attr('opacity', 0.9)
    .on('mousemove', evt => VQ.tooltipShow(`
      <div class="vq-tooltip__title">Mapping rate</div>
      <div class="vq-tooltip__row">
        <span class="vq-tooltip__key">Reads aligned</span><span>${rate.toFixed(1)}%</span>
      </div>`, evt))
    .on('mouseleave', VQ.tooltipHide);

  // End labels
  svg.append('text')
    .attr('x', PAD_L).attr('y', H - 3)
    .attr('font-size', 9).attr('fill', 'var(--vq-text-3)').text('0');
  svg.append('text')
    .attr('x', W - PAD_R).attr('y', H - 3)
    .attr('text-anchor', 'end').attr('font-size', 9)
    .attr('fill', 'var(--vq-text-3)').text('100%');

  wrap.appendChild(svg.node());

  // Mini-rows below the gauge
  const rows = document.getElementById('stats-salmon-rows');
  if (rows) {
    const _fmt = n => (n == null || isNaN(n)) ? '—' : Number(n).toLocaleString();
    const mappedReads = salmon.total_reads != null && salmon.mapping_rate != null
      ? Math.round(salmon.total_reads * salmon.mapping_rate / 100)
      : null;
    rows.innerHTML = [
      mappedReads != null
        ? _miniRow('Mapped reads',         _fmt(mappedReads))
        : '',
      salmon.viral_expressed != null
        ? _miniRow('Viral seqs expressed', _fmt(salmon.viral_expressed))
        : '',
      salmon.ref_hk_count
        ? _miniRow('HK ref genes',         _fmt(salmon.ref_hk_count))
        : '',
      salmon.conserved_count
        ? _miniRow('Conserved HK detected',
                   `${_fmt(salmon.conserved_detected)} / ${_fmt(salmon.conserved_count)}`)
        : '',
      salmon.pfam_hk_count
        ? _miniRow('Pfam HK seqs',         _fmt(salmon.pfam_hk_count))
        : '',
    ].join('');
  }
}

// ────────────────────────────────────────────────────────────────────────
//  Chart 4 — Pipeline funnel
// ────────────────────────────────────────────────────────────────────────

function _renderFunnel(blast) {
  const wrap = document.getElementById('stats-funnel-svg');
  if (!wrap) return;
  wrap.innerHTML = '';

  const steps = [
    { label: 'Input sequences',    value: blast.total_input          ?? null, color: 'var(--vq-primary)'       },
    { label: 'RefSeq BLASTx hits', value: blast.refseq_unique_seqs   ?? 0,   color: 'var(--vq-accent)'        },
    { label: 'Viral flagged',      value: blast.total_viral_flagged  ?? null, color: 'var(--vq-primary-light)' },
    { label: 'Confirmed viral',    value: blast.total_confirmed       ?? 0,   color: 'var(--vq-success)'       },
    { label: 'BLASTn annotated',   value: blast.blastn_unique_seqs   ?? null, color: 'var(--vq-accent-dark)'   },
  ].filter(s => s.value !== null);

  if (!steps.length) {
    wrap.innerHTML = '<div class="vq-empty" style="padding:20px;font-size:12px">No pipeline data.</div>';
    return;
  }

  const W     = Math.max(wrap.clientWidth || 0, 260);
  const ROW_H = 27;
  const BAR_H = 10;
  const H     = steps.length * ROW_H + 8;
  const base  = steps[0].value || 1;

  // Column positions: label | number | bar | pct
  const DOT_X   = 8;
  const LBL_X   = 20;
  const NUM_END = Math.round(W * 0.60);
  const BAR_X   = Math.round(W * 0.62);
  const BAR_W   = Math.round(W * 0.25);
  const PCT_X   = BAR_X + BAR_W + 5;

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  steps.forEach((step, i) => {
    const mid    = 4 + i * ROW_H + ROW_H / 2;
    const pctNum = i === 0 ? 100 : (base > 0 ? step.value / base * 100 : 0);
    const pctStr = i === 0 ? '100%' : pctNum.toFixed(1) + '%';
    const fillW  = Math.max(pctNum / 100 * BAR_W, 2);

    // Dot indicator
    svg.append('circle').attr('cx', DOT_X).attr('cy', mid).attr('r', 4)
      .attr('fill', step.color);

    // Connector to next step
    if (i < steps.length - 1)
      svg.append('line')
        .attr('x1', DOT_X).attr('y1', mid + 5)
        .attr('x2', DOT_X).attr('y2', mid + ROW_H - 3)
        .attr('stroke', 'var(--vq-border-dark)')
        .attr('stroke-width', 1.2).attr('stroke-dasharray', '2,2');

    // Step label (left)
    svg.append('text')
      .attr('x', LBL_X).attr('y', mid + 4)
      .attr('font-size', 11).attr('fill', 'var(--vq-text-2)')
      .text(step.label);

    // Count — bold, colour-matched (right-aligned at NUM_END)
    svg.append('text')
      .attr('x', NUM_END).attr('y', mid + 4)
      .attr('text-anchor', 'end')
      .attr('font-size', 12).attr('font-weight', 700)
      .attr('font-family', 'var(--vq-font-mono)')
      .attr('font-variant-numeric', 'tabular-nums')
      .attr('fill', step.color)
      .text(step.value.toLocaleString());

    // Bar track
    svg.append('rect')
      .attr('x', BAR_X).attr('y', mid - BAR_H / 2)
      .attr('width', BAR_W).attr('height', BAR_H)
      .attr('rx', BAR_H / 2)
      .attr('fill', 'var(--vq-bg)');

    // Bar fill — proportional to % of input
    svg.append('rect')
      .attr('x', BAR_X).attr('y', mid - BAR_H / 2)
      .attr('width', fillW).attr('height', BAR_H)
      .attr('rx', BAR_H / 2)
      .attr('fill', step.color).attr('opacity', 0.8)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(step.label)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${step.value.toLocaleString()}</span>
          <span class="vq-tooltip__key">of input</span><span>${pctStr}</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);

    // Pct label after bar
    svg.append('text')
      .attr('x', PCT_X).attr('y', mid + 4)
      .attr('font-size', 10).attr('fill', 'var(--vq-text-3)')
      .attr('font-variant-numeric', 'tabular-nums')
      .text(pctStr);
  });

  wrap.appendChild(svg.node());
}


// ────────────────────────────────────────────────────────────────────────
//  Heuristic score gauge — stacked classification bar + avg score track
// ────────────────────────────────────────────────────────────────────────

/* Classification colours — shared by the stacked bar and the rows under it
   (which double as its legend). */
const _HEUR_COLORS = {
  known:    'var(--vq-success)',
  unknown:  'var(--vq-accent)',
  nonviral: 'var(--vq-warning)',
};

/* Two labelled rows: how the scored sequences were classified (stacked), and
   the average score on a 0–100 track. Each row has its caption above it, so
   neither bar can be read as the other's. */
function _renderHeuristicGauge(heur) {
  const wrap = document.getElementById('stats-heur-gauge');
  if (!wrap) return;
  wrap.innerHTML = '';

  const total   = heur.scored || 1;
  const avg     = heur.avg_score ?? 0;
  const W       = Math.max(wrap.clientWidth || 0, 180);
  const BAR_H   = 10;
  const CAP_H   = 13;                 // caption line above each bar
  const ROW1_Y  = CAP_H;              // classification bar
  const ROW2_Y  = ROW1_Y + BAR_H + 12 + CAP_H;   // average-score track
  const H       = ROW2_Y + BAR_H + 14;

  const scoreColor = avg >= 70 ? 'var(--vq-success)'
                   : avg >= 40 ? 'var(--vq-accent)'
                               : 'var(--vq-warning)';

  const svg = d3.create('svg')
    .attr('viewBox', `0 0 ${W} ${H}`)
    .attr('preserveAspectRatio', 'xMinYMin meet')
    .style('width', '100%').style('height', 'auto');

  const caption = (y, left, right) => {
    svg.append('text').attr('x', 0).attr('y', y - 3)
      .attr('font-size', 9.5).attr('fill', 'var(--vq-text-3)').text(left);
    if (right) svg.append('text').attr('x', W).attr('y', y - 3).attr('text-anchor', 'end')
      .attr('font-size', 9.5).attr('fill', 'var(--vq-text-2)').attr('font-weight', 600).text(right);
  };
  const track = y => svg.append('rect').attr('x', 0).attr('y', y)
    .attr('width', W).attr('height', BAR_H).attr('rx', BAR_H / 2).attr('fill', 'var(--vq-bg)');

  // ── Row 1: classification of the scored sequences (stacked) ──
  const viralN = heur.viral ?? ((heur.viral_known || 0) + (heur.viral_unknown || 0));
  const segments = [
    { label: 'Viral',     n: viralN,               color: _HEUR_COLORS.known    },
    { label: 'Non-viral', n: heur.non_viral || 0,  color: _HEUR_COLORS.nonviral },
  ].filter(x => x.n > 0);
  caption(ROW1_Y, 'classification', `${_fmtNum(heur.scored)} scored`);
  track(ROW1_Y);
  // Clip to a rounded rect so the stacked fill gets rounded caps.
  const clipId = `vq-heur-bar-clip-${Math.random().toString(36).slice(2)}`;
  svg.append('defs').append('clipPath').attr('id', clipId)
    .append('rect').attr('x', 0).attr('y', ROW1_Y)
    .attr('width', W).attr('height', BAR_H).attr('rx', BAR_H / 2);
  const barG = svg.append('g').attr('clip-path', `url(#${clipId})`);
  let cx = 0;
  segments.forEach(seg => {
    const segW = Math.max((seg.n / total) * W, 2);
    barG.append('rect')
      .attr('x', cx).attr('y', ROW1_Y).attr('width', segW).attr('height', BAR_H)
      .attr('fill', seg.color).attr('opacity', 0.9)
      .on('mousemove', evt => VQ.tooltipShow(`
        <div class="vq-tooltip__title">${VQ.esc(seg.label)}</div>
        <div class="vq-tooltip__row">
          <span class="vq-tooltip__key">Sequences</span><span>${seg.n}</span>
          <span class="vq-tooltip__key">Share</span>
          <span>${(seg.n / total * 100).toFixed(1)}%</span>
        </div>`, evt))
      .on('mouseleave', VQ.tooltipHide);
    cx += segW;
  });

  // ── Row 2: average score on a 0–100 track ──
  caption(ROW2_Y, 'average score', avg.toFixed(1));
  track(ROW2_Y);
  svg.append('rect')
    .attr('x', 0).attr('y', ROW2_Y)
    .attr('width', Math.max((avg / 100) * W, 3)).attr('height', BAR_H).attr('rx', BAR_H / 2)
    .attr('fill', scoreColor).attr('opacity', 0.9)
    .on('mousemove', evt => VQ.tooltipShow(`
      <div class="vq-tooltip__title">Average heuristic score</div>
      <div class="vq-tooltip__row">
        <span class="vq-tooltip__key">Score</span><span>${avg.toFixed(1)}</span>
      </div>`, evt))
    .on('mouseleave', VQ.tooltipHide);
  svg.append('text').attr('x', 0).attr('y', ROW2_Y + BAR_H + 11)
    .attr('font-size', 9).attr('fill', 'var(--vq-text-3)').text('0');
  svg.append('text').attr('x', W).attr('y', ROW2_Y + BAR_H + 11).attr('text-anchor', 'end')
    .attr('font-size', 9).attr('fill', 'var(--vq-text-3)').text('100');

  wrap.appendChild(svg.node());
}


window.vqInitStats = vqInitStats;
})();
