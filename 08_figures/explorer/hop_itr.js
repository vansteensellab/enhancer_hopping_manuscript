/* Nanog Locus Explorer - Figure 2C (28 Nov 2026): the score of every integration from the 5' ITR library against the score from the 3' ITR
   library. The two libraries are independent PCR and library reactions on the same tagmented DNA of the same sorted cells, so their agreement
   measures the reproducibility of the library preparation, the mapping and the counting (not of the sort, not of the biology).
   Data: itr_data.js (itr_export.R, from 02_sortseq/07_itr_scores.R of the code release). Drawn by Plots.scatterPanel like the other hop panels.
   Options: the screen; the score (MFI on log axes, or the log2 fold-change over the baseline); integrations mapped from one ITR only (hidden, or
   shown on the axes and never in the statistics); colour by replicate pool, by reads in steps, or by reads on a continuous log or linear scale;
   shapes by replicate pool. Loads after hop_view.js (it adds its settings to HOP.content and HOP.lines). */
(function () {
  'use strict';
  const HOP = window.HOP, P = window.Plots, D = window.ITR_DATA;
  if (!HOP || !HOP.ok || !P || !D || !D.screens || !HOP.content) return;
  const SCR = D.screens, KEYS = Object.keys(SCR);
  const num = (v, d) => (v == null || v === '' || !Number.isFinite(+v)) ? d : +v;
  const POOL_COL = ['#1b9e77', '#d95f02', '#7570b3', '#e7298a'], POOL_SHAPE = ['circle', 'triangle', 'square', 'diamond'];
  const hex = h => { const v = parseInt(String(h).slice(1), 16); return [(v >> 16) & 255, (v >> 8) & 255, v & 255]; };
  const mix = (a, b, t) => { const A = hex(a), B = hex(b), u = Number.isFinite(t) ? Math.max(0, Math.min(1, t)) : 0; return '#' + A.map((x, i) => Math.round(x + (B[i] - x) * u).toString(16).padStart(2, '0')).join(''); };
  const ranks = a => { const idx = a.map((v, i) => [v, i]).sort((p, q) => p[0] - q[0]), r = new Array(a.length); let i = 0;
    while (i < idx.length) { let j = i; while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++; const m = (i + j) / 2 + 1; for (let k = i; k <= j; k++) r[idx[k][1]] = m; i = j + 1; } return r; };
  const spearman = (a, b) => P.pearson(ranks(a), ranks(b));
  const stepsOf = o => { const v = String(o.steps != null ? o.steps : '10, 30').split(/[,;\s]+/).map(Number).filter(Number.isFinite).sort((a, b) => a - b); return v.length ? v : [10, 30]; };
  const clsOf = (v, st) => { if (v < st[0]) return 0; for (let i = 1; i < st.length; i++) if (v <= st[i]) return i; return st.length; };
  const clsLab = (st, k) => k === 0 ? `< ${st[0]}` : k === st.length ? `> ${st[st.length - 1]}` : `${st[k - 1]}–${st[k]}`;
  const fmtRd = v => v >= 100 ? String(Math.round(v / 10) * 10) : String(Math.round(v));

  // What is one "integration"? The released table has one row per integration AND replicate pool (a pool-level call): the same genomic position found
  // in two pools is two rows. unit 'rows' (default) keeps every row; 'posstrand' keeps one row per position and strand, 'positions' one per position
  // (the "unique integrations" of the Results: 1,096 for the -5SE screen, 2,572 for the -45SE screen). Of the rows that share a unit the one
  // mapped from both ITRs wins, then the one with the most reads.
  const UNITS = { rows: 'every pool-level call (one row per integration and replicate pool)', posstrand: 'one per position and strand', positions: 'one per genomic position (the unique integrations of the Results)' };
  function unitRows(S, unit) {
    if (unit !== 'positions' && unit !== 'posstrand') { const a = []; for (let i = 0; i < S.n; i++) a.push(i); return a; }
    const best = new Map(), key = i => S.chr[i] + ':' + S.pos[i] + (unit === 'posstrand' ? S.strand[i] : '');
    const rank = i => (S.mfi5[i] != null && S.mfi3[i] != null ? 1e9 : 0) + (S.reads[i] || 0);
    for (let i = 0; i < S.n; i++) { const k = key(i), j = best.get(k); if (j == null || rank(i) > rank(j)) best.set(k, i); }
    return [...best.values()].sort((a, b) => a - b);
  }
  // the numbers behind n, for the settings box: every row of the released table, where it goes, and the same in unique positions
  function account(S) {
    const has = i => [S.mfi5[i] != null, S.mfi3[i] != null], c = { rows: S.n, none: 0, one: 0, both: 0 };
    for (let i = 0; i < S.n; i++) { const [a, b] = has(i); if (a && b) c.both++; else if (a || b) c.one++; else c.none++; }
    ['positions', 'posstrand'].forEach(u => { const r = unitRows(S, u); c[u] = r.length; c[u + 'Both'] = r.filter(i => S.mfi5[i] != null && S.mfi3[i] != null).length; });
    return c;
  }

  function itr(o, ctx) {
    const st = P.sty(o, ctx, 'circle'), pal = ctx.pal, key = SCR[o.screen] ? o.screen : KEYS[0], S = SCR[key], lg2 = o.score !== 'mfi';
    const A = lg2 ? S.l5 : S.mfi5, B = lg2 ? S.l3 : S.mfi3;
    const okv = v => v != null && Number.isFinite(v) && (lg2 || v > 0);
    const both = [], one = [], unit = UNITS[o.unit] ? o.unit : 'rows';
    unitRows(S, unit).forEach(i => {
      const a = okv(A[i]) ? A[i] : null, b = okv(B[i]) ? B[i] : null;
      if (a != null && b != null) both.push({ i, a, b }); else if (a != null || b != null) one.push({ i, a, b });
    });
    if (both.length < 3) return P.emptyPanel(ctx.width, 80, pal, st.F, 'Fewer than three integrations mapped from both ITRs');
    const xs = both.map(r => r.a), ys = both.map(r => r.b), tr = lg2 ? (v => v) : Math.log10;
    const r = P.pearson(xs.map(tr), ys.map(tr)), rho = spearman(xs, ys);
    let lo = Infinity, hi = -Infinity; xs.concat(ys).forEach(v => { if (v < lo) lo = v; if (v > hi) hi = v; });
    const dom = lg2 ? [lo - 0.08 * (hi - lo), hi + 0.08 * (hi - lo)] : [lo * 0.8, hi * 1.25];
    const edge = lg2 ? dom[0] + 0.02 * (dom[1] - dom[0]) : dom[0] * 1.06;
    const pidx = i => Math.max(0, S.pools.indexOf(S.pool[i]));
    const mode = o.colorBy || 'none', stp = stepsOf(o), rlo = num(o.rampLo, 10), rhi = num(o.rampHi, 1000), cLo = o.colLow || '#c6dbef', cHi = o.colHigh || '#08306b';
    const ramp = v => mode === 'log' ? mix(cLo, cHi, (Math.log10(Math.max(v, 1)) - Math.log10(rlo)) / (Math.log10(rhi) - Math.log10(rlo))) : mix(cLo, cHi, (v - rlo) / (rhi - rlo));
    const poolCol = k => (Array.isArray(o.poolColors) && o.poolColors[k]) || POOL_COL[k % POOL_COL.length], stepCol = k => (Array.isArray(o.stepColors) && o.stepColors[k]) || mix(cLo, cHi, stp.length ? k / stp.length : 0.5);
    const colOf = i => mode === 'pool' ? poolCol(pidx(i))
      : mode === 'steps' ? stepCol(clsOf(S.reads[i], stp))
      : (mode === 'log' || mode === 'linear') ? ramp(S.reads[i]) : (o.pointColor || '#3b6fb6');
    const shapeOf = i => o.shapeByPool ? POOL_SHAPE[pidx(i) % POOL_SHAPE.length] : 'circle';
    const alpha = num(o.pointAlpha, 0.7), pn = i => 'pool ' + S.pool[i];
    const f = v => lg2 ? v.toFixed(2) : String(Math.round(v));
    const tip = (rw, extra) => ({ title: `${S.label} · ${S.chr[rw.i]}:${(+S.pos[rw.i]).toLocaleString('en-US')}`, rows: [
      ["5′ ITR" + (lg2 ? ' (log2 FC)' : ' (MFI)'), rw.a != null ? f(rw.a) : '–'], ["3′ ITR" + (lg2 ? ' (log2 FC)' : ' (MFI)'), rw.b != null ? f(rw.b) : '–'],
      ['reads of the integration', String(S.reads[rw.i])], ['reads 5′ / 3′ ITR', `${S.reads5[rw.i] == null ? '–' : S.reads5[rw.i]} / ${S.reads3[rw.i] == null ? '–' : S.reads3[rw.i]}`], ['replicate pool', String(S.pool[rw.i])]].concat(extra || []) });
    // the points: the ones with more reads are drawn last, so that they are not hidden
    const pts = both.slice().sort((p, q) => S.reads[p.i] - S.reads[q.i]).map(rw => ({ x: rw.a, y: rw.b, color: colOf(rw.i), shape: shapeOf(rw.i), alpha, tip: tip(rw) }));
    if (o.single === 'show') one.forEach(rw => pts.unshift({ x: rw.a != null ? rw.a : edge, y: rw.b != null ? rw.b : edge, color: '#9a9a9a', shape: 'circle', alpha: 0.5,
      tip: tip(rw, [['note', 'mapped from one ITR only: drawn on the axis, not in the statistics']]) }));
    const legend = [];
    if (mode === 'pool') S.pools.forEach((p, k) => legend.push({ label: 'pool ' + p, color: poolCol(k), shape: o.shapeByPool ? POOL_SHAPE[k % POOL_SHAPE.length] : 'circle' }));
    else if (mode === 'steps') for (let k = 0; k <= stp.length; k++) legend.push({ label: clsLab(stp, k), color: stepCol(k), shape: 'circle' });
    else if (mode === 'log' || mode === 'linear') for (let k = 0; k < 5; k++) { const v = mode === 'log' ? rlo * Math.pow(rhi / rlo, k / 4) : rlo + (rhi - rlo) * k / 4; legend.push({ label: fmtRd(v), color: ramp(v), shape: 'circle' }); }
    if (o.shapeByPool && mode !== 'pool') S.pools.forEach((p, k) => legend.push({ label: 'pool ' + p, color: '#555555', shape: POOL_SHAPE[k % POOL_SHAPE.length] }));
    if (o.single === 'show' && one.length) legend.push({ label: 'one ITR only', color: '#9a9a9a', shape: 'circle' });
    const dg = Math.max(0, Math.min(6, Math.round(num(o.statDigits, 3))));                // decimals of r and ρ (29 Nov 2026: three, as asked; was two)
    const helper = o.zeroLines && lg2 ? [[[dom[0], 0], [dom[1], 0]], [[0, dom[0]], [0, dom[1]]]].map(p => ({ pts: p, color: pal.axis, width: 0.6, dash: '3 3' })) : [];   // helper lines at x = 0 and y = 0
    const spec = {
      xlab: lg2 ? 'log2(FC), 5′ ITR' : 'Score from the 5′ ITR (MFI)', ylab: lg2 ? 'log2(FC), 3′ ITR' : 'Score from the 3′ ITR (MFI)', xlog: !lg2, ylog: !lg2, xDomain: dom, yDomain: dom, identity: true, curves: helper,
      pts, legend, legendTitle: o.legendTitle != null ? (String(o.legendTitle).trim() === '' ? undefined : o.legendTitle) : (mode === 'steps' || mode === 'log' || mode === 'linear') ? 'Reads' : mode === 'pool' ? 'Replicate pool' : undefined,
      stats: [`r = ${r.toFixed(dg)}${lg2 ? '' : ' (log)'}`, o.rho !== false ? `ρ = ${rho.toFixed(dg)}` : null, `n = ${both.length}${unit === 'rows' ? '' : unit === 'positions' ? ' positions' : ' sites'}`].filter(Boolean),
    };
    const svg = HOP.withAspect(Object.assign({ aspect: 1, xTicks: 4, yTicks: 4 }, o, { sameAxes: true, legendPt: o.legendPt != null && o.legendPt !== '' ? o.legendPt : 1.2 }), oo => P.scatterPanel(oo, ctx, spec));   // legend keys a little bigger than the points (29 Nov 2026)
    svg.__hop = { n: both.length, nOneItr: one.length, r, rho, unit };
    return svg;
  }

  function itrContent(p, s, set, W) {
    const o = p.opts, t = (label, k, def, hint) => W.field(label, W.chk(o[k] != null ? o[k] : def, v => set(k, v === def ? null : v)), true, hint), mode = o.colorBy || 'none';
    s.append(...[
      W.field('Screen', W.sel(KEYS.map(k => [k, SCR[k].label]), SCR[o.screen] ? o.screen : KEYS[0], v => set('screen', v === KEYS[0] ? null : v))),
      W.field('Score', W.sel([['log2', 'log2 fold-change over the baseline of the pool'], ['mfi', 'MFI of the integration, log axes']], o.score === 'mfi' ? 'mfi' : 'log2', v => set('score', v === 'log2' ? null : v)), true,
        'The score of the integration as read from each ITR library (the weighted mean of the sorted gates). The released score is the mean of the two.'),
      W.field('What counts as one integration', W.sel(Object.keys(UNITS).map(k => [k, UNITS[k]]), UNITS[o.unit] ? o.unit : 'rows', v => set('unit', v === 'rows' ? null : v)), false,
        'The released table has one row per integration and replicate pool, so a position found in two pools is two rows. “One per position” collapses the pools (the row mapped from both ITRs, then the one with most reads, is kept): that is the 1,096 / 2,572 unique integrations of the Results.'),
      (() => { const c = account(SCR[SCR[o.screen] ? o.screen : KEYS[0]]), nf = v => v.toLocaleString('en-US');
        return W.el('p', 'hint', `Accounting, ${SCR[SCR[o.screen] ? o.screen : KEYS[0]].label}: ${nf(c.rows)} rows (integration × pool) = ${nf(c.both)} mapped from both ITRs (in the plot and the statistics) + ${nf(c.one)} from one ITR only + ${nf(c.none)} without an ITR score (several integrations share one position inside the reporter tag). ` +
          `The same ${nf(c.rows)} rows are ${nf(c.posstrand)} positions with strand and ${nf(c.positions)} distinct positions; ${nf(c.posstrandBoth)} and ${nf(c.positionsBoth)} of them have both ITRs in at least one pool.`); })(),
      W.field('Integrations mapped from one ITR only', W.sel([['hide', 'hide'], ['show', 'show on the axes']], o.single || 'hide', v => set('single', v === 'hide' ? null : v)), true,
        'Shown on the axis of the ITR that did not map them. They are never part of the correlations or of n.'),
      t('ρ (Spearman) in the statistics', 'rho', true),
      W.field('Decimals of r and ρ', W.num(num(o.statDigits, 3), v => set('statDigits', v === 3 ? null : v), { min: 0, max: 6, step: 1 }), true),
      o.score === 'mfi' ? null : t('Helper lines at x = 0 and y = 0', 'zeroLines', false, 'Thin dashed lines through zero on both axes (log2 fold-change only)'),
      W.field('Legend key size (× point size)', W.num(num(o.legendPt, 1.2), v => set('legendPt', v === 1.2 ? null : v), { min: 0.2, max: 4, step: 0.1 }), true, 'The symbols in the legend; the other legend settings are under Legend'),
      W.field('Colour by', W.sel([['none', 'one colour'], ['pool', 'replicate hopping pool'], ['steps', 'reads of the integration, in steps'], ['log', 'reads, continuous (log scale)'], ['linear', 'reads, continuous (linear scale)']], mode, v => set('colorBy', v === 'none' ? null : v)), true,
        'Reads of the integration: the number of unique Tn5 ends over both ITRs and all sorted bins (the read_total of the released scores).'),
      mode === 'none' ? W.field('Point colour', W.inp('color', o.pointColor || '#3b6fb6', v => set('pointColor', v)), true) : null,
      mode === 'steps' ? W.field('Step limits (reads)', W.txt(o.steps != null ? o.steps : '10, 30', v => set('steps', v === '10, 30' ? null : v)), true, 'Class limits, comma separated: 10, 30 gives < 10, 10–30 and > 30 reads') : null,
      (mode === 'log' || mode === 'linear') ? W.field('Scale from … to … reads', (() => { const r = W.el('div', 'row'); r.append(W.num(num(o.rampLo, 10), v => set('rampLo', v), { min: 0, step: 'any' }), W.num(num(o.rampHi, 1000), v => set('rampHi', v), { min: 1, step: 'any' })); return r; })(), true) : null,
      (mode === 'steps' || mode === 'log' || mode === 'linear') ? W.field('Colours (few reads, many reads)', (() => { const r = W.el('div', 'row'); r.append(W.inp('color', o.colLow || '#c6dbef', v => set('colLow', v)), W.inp('color', o.colHigh || '#08306b', v => set('colHigh', v))); return r; })(), true) : null,
      mode === 'pool' ? W.field('Colour of each pool', (() => { const r = W.el('div', 'row'), pools = SCR[SCR[o.screen] ? o.screen : KEYS[0]].pools;
        pools.forEach((p, k) => { const lb = W.el('label'); lb.append(W.inp('color', (Array.isArray(o.poolColors) && o.poolColors[k]) || POOL_COL[k % POOL_COL.length], v => { const a = POOL_COL.slice(0, pools.length).map((c, q) => (Array.isArray(o.poolColors) && o.poolColors[q]) || c); a[k] = v; set('poolColors', a); }), document.createTextNode(' pool ' + p)); r.appendChild(lb); });
        return r; })(), false, 'The order of the entries in the legend is under Legend → Entries') : null,
      mode === 'steps' ? W.field('Colour of each step', (() => { const r = W.el('div', 'row'), stp = stepsOf(o);
        for (let k = 0; k <= stp.length; k++) { const lb = W.el('label'); lb.append(W.inp('color', (Array.isArray(o.stepColors) && o.stepColors[k]) || mix(o.colLow || '#c6dbef', o.colHigh || '#08306b', stp.length ? k / stp.length : 0.5), v => { const a = []; for (let q = 0; q <= stp.length; q++) a.push((Array.isArray(o.stepColors) && o.stepColors[q]) || mix(o.colLow || '#c6dbef', o.colHigh || '#08306b', stp.length ? q / stp.length : 0.5)); a[k] = v; set('stepColors', a); }), document.createTextNode(' ' + clsLab(stp, k))); r.appendChild(lb); }
        const rs = W.el('button', 'btn small', 'back to the ramp'); rs.type = 'button'; rs.addEventListener('click', () => set('stepColors', null)); r.appendChild(rs); return r; })(), false) : null,
      W.field('Legend title', W.txt(o.legendTitle != null ? o.legendTitle : '', v => set('legendTitle', v === '' ? null : v), { placeholder: mode === 'pool' ? 'Replicate pool' : (mode === 'none' ? 'none' : 'Reads') }), false, 'Type a space to show no title'),
      t('Shapes by replicate pool', 'shapeByPool', false, 'Circle, triangle, square for pool 1, 2, 3'),
      W.field('Point opacity', W.num(num(o.pointAlpha, 0.7), v => set('pointAlpha', v), { min: 0.05, max: 1, step: 0.05 }), true),
      W.field('Aspect (height / width)', W.num(num(o.aspect, 1), v => set('aspect', v), { min: 0.3, max: 3, step: 0.05 }), true)].filter(Boolean));
  }

  const c0 = HOP.content, l0 = HOP.lines;
  HOP.content = function (p, s, set, W) { if (p.type === 'hopitr') return itrContent(p, s, set, W); return c0.apply(this, arguments); };
  HOP.lines = function (p, s, set, W) {
    if (p.type !== 'hopitr') return l0.apply(this, arguments);
    const t = (label, k, def) => W.field(label, W.chk(p.opts[k] != null ? p.opts[k] : def, v => set(k, v === def ? null : v)), true);
    s.append(t('y = x line', 'identity', true), t('Grid lines', 'grid', false));
  };
  if (Array.isArray(HOP.TYPES) && !HOP.TYPES.includes('hopitr')) HOP.TYPES.push('hopitr');
  HOP.itr = itr; HOP.itrData = D;
})();
