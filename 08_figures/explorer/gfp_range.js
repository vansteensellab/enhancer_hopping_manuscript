/* Nanog Locus Explorer - "dynamic range" of the GFP reporter (panel type 'gfprange', 12 Nov 2026): how far the minCMV-GFP reporter moves from its
   baseline to its maximum, in the RNA-seq and in the sort-seq, and how the floor subtracted from the sort-seq fluorescence changes that span.

   One column per readout: the RNA-seq (GFP mRNA) and the GFP sort-seq at each floor in o.floors (default 365 a.u. measured, 567 a.u. fitted; 569 a.u., the earlier fit, on request).
   In each column two clouds on one log2 axis, 0 = the median of the baseline group:
     baseline  RNA-seq: the Δ-5SE clones (GFP TPM over their median);  sort-seq: the integrations outside the Nanog locus (genome-wide, the histogram set 'O')
     maximum   RNA-seq: the near-WT clones (−5SE at its own place; TPM over the Δ-5SE median, or o.rnaMax 'deseq': their DESeq2 log2FC);
               sort-seq: the integrations in o.nearStart..o.nearEnd (default: the −5SE launch pad ± 2 kb, next to the reporter)
   Each cloud: a violin (Gaussian kernel, Silverman bandwidth) with its points spread inside it (a sina plot) and a median bar. An arrow from the baseline
   median to the maximum median gives the span (Δ log2 and ×fold, 95% bootstrap interval in the tooltip). Dashed line: the maximum of the RNA-seq,
   across all columns. Thin lines join each integration from one floor to the next (o.links).
   The sort-seq values at floor af: log2((MFI − af) / (M − af)), M the median MFI outside the locus. MFI of an integration of the locus: 365 + B 2^y from the
   stored ratio y (B = M − 365); of an outside integration: 2^x of the histogram data (exact). An integration at or below af has no value (counted, shown at the floor). */
(function () {
  'use strict';
  const P = window.Plots;
  if (!P) return;
  const { S, T } = P;
  const AF0 = 365;
  const num = (v, d) => (v == null || v === '' || !Number.isFinite(+v) ? d : +v);
  const arr = x => (Array.isArray(x) ? x : x == null ? [] : [x]);
  const med = a => { const s = a.filter(Number.isFinite).slice().sort((p, q) => p - q), n = s.length; return n ? (n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2) : NaN; };
  const fmtBp = v => Math.round(v).toLocaleString('en-US');
  function rng(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  // 28 Nov 2026: the default floors are the measured 365 and the paper's 567 a.u.; 569 (the earlier fit) stays available, in its old colour
  const DEF_COL = { rna: '#d95f02', 365: '#8c8c8c', 567: '#00BE67', 569: '#00BE67' }, MORE = ['#0072b2', '#cc79a7', '#e69f00', '#56b4e9'];
  const floorsOf = o => { const f = arr(o.floors).map(Number).filter(v => v > 0 && v < 5000); return f.length ? f : [AF0, 567]; };
  const floorNote = af => (af === AF0 ? ' (measured)' : af === 567 ? ' (fitted)' : af === 569 ? ' (fitted before 28 Nov 2026)' : '');
  const nearOf = o => { const lp = (window.HOP && window.HOP.D && window.HOP.D.meta.lp) || [122702800, 122704154];
    return [num(o.nearStart, lp[0] - 2000), num(o.nearEnd, lp[1] + 2000)]; };

  // ---- the data
  function gather(o, ctx) {
    const HP = window.HOP;
    if (!HP || !HP.ok || !HP.D || !HP.D.hist) return { ok: false, why: 'The hopping data (hop_data*.js) are not loaded' };
    const run = fn => (HP.withVer ? HP.withVer({ ssVersion: o.ssVersion }, fn) : fn());
    return run(() => {
      const k = HP.gfpKey ? HP.gfpKey(o) : 'HP2396_GFP', hk = HP.gfpHistKey ? HP.gfpHistKey(o) : 'HP2396_GFP', h = HP.D.hist[hk];
      if (!h || !HP.ROWS[k]) return { ok: false, why: 'No GFP sort-seq data' };
      // 28 Nov 2026: M is the scoring baseline of the pool and the integrations outside the TAD are their scores (hop_gfp567.js), as the code release computes
      // Supplementary Figure S1D; o.afBase 'histogram' = as before: M the GFP histogram's median and the outside integrations its bootstrap means
      const G5 = window.HOP_GFP567, sc = o.afBase !== 'histogram' && !!(G5 && G5.range && G5.base && G5.base.new) && (!HP.ver || HP.ver.cur === 'new');
      const M = sc ? G5.base.new : Math.pow(2, h.baseline), B = M - AF0;
      const xs = arr(h.x), cats = arr(h.cat);
      const outM = [];
      if (sc) arr(G5.range.outside).forEach((m, i) => { if (Number.isFinite(m)) outM.push({ id: 'o' + i, mfi: m }); });
      else xs.forEach((x, i) => { if (cats[i] === 'O' && Number.isFinite(x)) outM.push({ id: 'o' + i, mfi: Math.pow(2, x) }); });
      const [n0, n1] = nearOf(o);
      const nearM = HP.ROWS[k].filter(r => r.x >= n0 && r.x <= n1 && Number.isFinite(r.y)).map(r => ({ id: r.pool + ':' + r.x + r.strand, x: r.x, strand: r.strand, pool: r.pool, mfi: AF0 + B * Math.pow(2, r.y) }));
      // RNA-seq: GFP TPM per clone (mean of its libraries), the Δ-5SE clones and the near-WT clones that carry the reporter
      const cx = ctx && typeof ctx.tpmData === 'function' ? ctx : (window.NLE && window.NLE.makeCtx ? window.NLE.makeCtx(o) : null);
      if (!cx) return { ok: false, why: 'The RNA-seq data are not loaded' };
      const recs = new Map(((cx.D || (window.NLE && window.NLE.D) || {}).clones || []).map(c => [c.clone, c]));
      const tp = ((cx.tpmData('GFP') || {}).rows || []).filter(r => r.type === 'Total' && r.v > 0);
      const del = tp.filter(r => r.grp === 'Δ-5SE'), wt = tp.filter(r => r.grp === 'WT' && recs.get(r.clone) && recs.get(r.clone).has_gfp && !arr(o.excludeClones).includes(r.clone));
      const base = med(del.map(r => r.v));
      if (!(base > 0) || !wt.length) return { ok: false, why: 'No GFP TPM of the Δ-5SE and near-WT clones' };
      let rnaMax = wt.map(r => ({ id: r.clone, v: Math.log2(r.v / base), tpm: r.v }));
      if (o.rnaMax === 'deseq' && typeof cx.cloneEffects === 'function') {
        const eff = new Map(cx.cloneEffects('GFP', wt.map(r => recs.get(r.clone)), { shrunk: false }).map(e => [e.clone, e]));
        rnaMax = rnaMax.map(r => { const e = eff.get(r.id); return Object.assign({}, r, { v: e && Number.isFinite(e.lfc) ? e.lfc : NaN, se: e ? e.se : NaN }); }).filter(r => Number.isFinite(r.v));
      }
      const cols = [{ key: 'rna', kind: 'rna', label: o.rnaTitle || 'RNA-seq', sub: o.rnaSub || 'GFP mRNA', color: (o.colors || {}).rna || DEF_COL.rna,
        base: del.map(r => ({ id: r.clone, v: Math.log2(r.v / base), tpm: r.v })), max: rnaMax, baseName: 'Δ-5SE', maxName: 'near-WT', below: 0 }];
      floorsOf(o).forEach((af, i) => {
        const f = m => (m > af && M > af ? Math.log2((m - af) / (M - af)) : NaN);
        const bs = outM.map(r => ({ id: r.id, v: f(r.mfi), mfi: r.mfi })), mx = nearM.map(r => Object.assign({}, r, { v: f(r.mfi) }));
        cols.push({ key: 'f' + af, kind: 'ss', af, label: o.ssTitle || 'Sort-seq', sub: 'floor ' + af + ' a.u.' + floorNote(af),
          color: (o.colors || {})[String(af)] || DEF_COL[af] || MORE[i % MORE.length], base: bs.filter(r => Number.isFinite(r.v)), max: mx.filter(r => Number.isFinite(r.v)),
          baseName: 'outside locus', maxName: 'near reporter', below: bs.filter(r => !Number.isFinite(r.v)).length + mx.filter(r => !Number.isFinite(r.v)).length });
      });
      // the span of each column, with a 95% bootstrap interval (groups resampled, seeded)
      const R = rng(20261112), boot = (a, b) => { const out = []; for (let t = 0; t < 1000; t++) {
        const ra = a.map(() => a[Math.floor(R() * a.length)]), rb = b.map(() => b[Math.floor(R() * b.length)]); out.push(med(rb) - med(ra)); }
        out.sort((p, q) => p - q); return [out[24], out[974]]; };
      cols.forEach(c => { c.mBase = med(c.base.map(r => r.v)); c.mMax = med(c.max.map(r => r.v)); c.span = c.mMax - c.mBase;
        c.ci = c.base.length > 1 && c.max.length > 1 ? boot(c.base.map(r => r.v), c.max.map(r => r.v)) : [NaN, NaN]; });
      return { ok: true, cols, M, near: [n0, n1], key: k, delTpm: base };
    });
  }

  // a Gaussian kernel density on a grid, Silverman's bandwidth (at least bwMin)
  function kde(vals, lo, hi, nG, bwMin) {
    const n = vals.length, m = vals.reduce((a, b) => a + b, 0) / n, sd = Math.sqrt(vals.reduce((a, b) => a + (b - m) * (b - m), 0) / Math.max(1, n - 1));
    const s = vals.slice().sort((a, b) => a - b), iqr = s[Math.floor(n * 0.75)] - s[Math.floor(n * 0.25)];
    const bw = Math.max(bwMin, 0.9 * Math.min(sd, iqr / 1.34 || sd) * Math.pow(n, -0.2) || bwMin);
    const g = [], d = [];
    for (let i = 0; i < nG; i++) { const y = lo + (hi - lo) * i / (nG - 1); let t = 0; for (const v of vals) { const z = (y - v) / bw; t += Math.exp(-0.5 * z * z); } g.push(y); d.push(t); }
    const mx = Math.max(...d) || 1;
    return { g, d: d.map(v => v / mx), bw, at: y => { let t = 0; for (const v of vals) { const z = (y - v) / bw; t += Math.exp(-0.5 * z * z); } return t / (mx || 1); } };
  }

  function panel(o, ctx) {
    const W = ctx.width, st = P.sty(o, ctx, 'circle'), pal = ctx.pal, f = st.F;
    const G = gather(o, ctx);
    if (!G.ok) return P.emptyPanel(W, 80, pal, ctx.font, G.why);
    const cols = G.cols, n = cols.length, H = num(o.height, 260);
    const fcAxis = o.fcAxis !== false, top = P.topOf ? P.topOf(o, st) : st.letter * 1.4;
    const headH = st.lab * 2.5, ml = f * 3.4, mr = fcAxis ? f * 3.0 : f * 0.6, yt = top + headH, yb = yt + H - headH - top - f * 0.4;
    const s = P.svgRoot(W, H, pal);
    P.panelLabel(s, o.label, st, pal);
    // the y range: every maximum and the bulk of every baseline (2nd-98th percentile), unless typed
    const all = cols.flatMap(c => c.max.map(r => r.v).concat(c.base.map(r => r.v)));
    const q = (a, p) => { const s2 = a.slice().sort((x, y) => x - y); return s2[Math.max(0, Math.min(s2.length - 1, Math.round((s2.length - 1) * p)))]; };
    const lows = cols.map(c => q(c.base.map(r => r.v), 0.01)), highs = cols.map(c => Math.max(...c.max.map(r => r.v), c.mMax));
    let d0 = num(o.yMin, Math.min(-1, ...lows) - 0.3), d1 = num(o.yMax, Math.max(...highs, ...all.slice(0, 0)) + 0.5);
    if (!(d1 > d0)) d1 = d0 + 1;
    const y = P.lin(d0, d1, yb, yt);
    const plotW = W - ml - mr, cw = plotW / n;
    const clipId = 'gfpr' + Math.random().toString(36).slice(2, 8);
    S('rect', { x: ml, y: yt, width: plotW, height: yb - yt }, S('clipPath', { id: clipId }, S('defs', null, s)));
    const g = S('g', { 'clip-path': `url(#${clipId})` }, s);
    // grid, the baseline at 0 and the RNA-seq maximum across all columns
    const tk = P.axisY(s, y, ml, pal, st, { n: 5 });
    if (o.grid !== false) tk.forEach(v => { if (v >= d0 && v <= d1) S('line', { x1: ml, x2: W - mr, y1: y(v), y2: y(v), stroke: pal.grid || '#e8e8e8', 'stroke-width': 0.6 }, g); });
    S('line', { x1: ml, x2: W - mr, y1: y(0), y2: y(0), stroke: '#9a9a9a', 'stroke-width': 0.7 }, g);
    const rnaC = cols[0];
    if (o.target !== false && Number.isFinite(rnaC.mMax)) {
      S('line', { x1: ml, x2: W - mr, y1: y(rnaC.mMax), y2: y(rnaC.mMax), stroke: rnaC.color, 'stroke-width': 0.9, 'stroke-dasharray': '4 3', 'stroke-opacity': 0.9 }, g);
      T(s, ml + (W - ml - mr) / n, y(rnaC.mMax) + st.annot * 1.15, o.targetLabel != null ? o.targetLabel : 'RNA-seq maximum', { 'text-anchor': 'middle', 'font-size': st.annot, fill: rnaC.color });   // over the first column boundary, clear of the clouds
    }
    // fold-change axis on the right (powers of two)
    if (fcAxis) {
      S('line', { x1: W - mr, x2: W - mr, y1: yb, y2: yt, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      for (let e = Math.ceil(d0); e <= Math.floor(d1); e++) {
        S('line', { x1: W - mr, x2: W - mr + st.tickLen, y1: y(e), y2: y(e), stroke: pal.axis, 'stroke-width': st.axisW }, s);
        const fv = Math.pow(2, e); T(s, W - mr + st.tickLen + 2, y(e) + st.tick * 0.35, '×' + (fv >= 1 ? String(fv) : '1/' + Math.round(1 / fv)), { 'font-size': st.tick, fill: pal.ink2 });
      }
    }
    P.yTitle(s, f * 0.75, (yt + yb) / 2, o.ylab != null ? o.ylab : 'log2 fold-change over baseline', st, pal);
    // per column: header, violins, sina points, median bars, the span arrow
    const vW = cw * num(o.violinWidth, 0.32), R = rng(7);
    const pos = [];                                                  // x of every point, per column: for the links between floors
    // o.arrowGap: the arrow's distance from the violin's centre (× column, default 0.37); o.titlePos 'violin' centres the column titles on the violins (13 Nov 2026)
    // Where the violin sits (13 Nov 2026): by default the violin and its arrow with the arrow's label are centred as a pair in the column (one offset for
    // all columns); o.pairPlace 'original' keeps the violin at 0.37 of the column, as first drawn.
    const fold = c => '×' + (Math.pow(2, c.span) >= 10 ? Math.round(Math.pow(2, c.span)) : (+Math.pow(2, c.span).toPrecision(2)));
    const gapA = cw * num(o.arrowGap, 0.37), fam = s.getAttribute('font-family');
    const arrowsOn = o.arrows !== false && cols.some(c => Number.isFinite(c.span));
    const labW = arrowsOn ? Math.max(...cols.filter(c => Number.isFinite(c.span)).map(c => Math.max(P.textW(fold(c), st.lab, fam) * 1.08, P.textW(c.span.toFixed(1) + ' log2', st.annot * 0.9, fam)))) : 0;
    // o.pairPlace 'arrow': centre the violin and the arrow only (to the arrowhead's edge), the ×fold label hangs out to the right
    const halfL = vW / 2, extR = !arrowsOn ? vW / 2 : o.pairPlace === 'arrow' ? Math.max(vW / 2, gapA + f * 0.45 * 0.55) : Math.max(vW / 2, gapA + f * 0.35 + labW);
    const cxOff = o.pairPlace === 'original' ? cw * 0.37 : cw / 2 + (halfL - extR) / 2;
    cols.forEach((c, ci) => {
      const x0 = ml + ci * cw, cx = x0 + cxOff, ax = cx + gapA, tx = o.titlePos === 'violin' ? cx : x0 + cw / 2;
      T(s, tx, top + st.lab, c.label, { 'text-anchor': 'middle', 'font-size': st.lab, 'font-weight': 600, fill: pal.ink });
      T(s, tx, top + st.lab * 2.15, c.sub, { 'text-anchor': 'middle', 'font-size': st.lab * 0.9, fill: c.kind === 'rna' ? pal.ink2 : c.color });
      if (ci > 0) S('line', { x1: x0, x2: x0, y1: yt, y2: yb, stroke: pal.grid || '#e8e8e8', 'stroke-width': 0.6 }, s);
      const px = new Map();
      [['base', c.base, 0.38], ['max', c.max, 0.85]].forEach(([which, rows, al]) => {
        const vals = rows.map(r => r.v); if (!vals.length) return;
        const lo = Math.min(...vals), hi = Math.max(...vals), K = vals.length >= Math.max(2, num(o.violinMinN, 5)) ? kde(vals, lo - 0.6, hi + 0.6, 90, 0.08) : null;
        if (K && o.violin !== false) {
          const right = K.g.map((v, i) => `${(cx + K.d[i] * vW / 2).toFixed(2)},${y(v).toFixed(2)}`), left = K.g.slice().reverse().map((v, i) => `${(cx - K.d[K.d.length - 1 - i] * vW / 2).toFixed(2)},${y(v).toFixed(2)}`);
          S('path', { d: 'M' + right.join('L') + 'L' + left.join('L') + 'Z', fill: c.color, 'fill-opacity': which === 'max' ? 0.16 : 0.1, stroke: c.color, 'stroke-opacity': 0.55, 'stroke-width': 0.6 }, g);
        }
        const r0 = f * 0.14 * num(st.ptSize, 1) * (rows.length > 100 ? 0.75 : rows.length > 20 ? 1 : 1.5);
        rows.forEach(r => {
          const u = R() * 2 - 1, w = K ? K.at(r.v) * vW / 2 * 0.92 : vW * 0.18;
          const xx = cx + u * w; px.set(r.id, xx);
          const tipRows = c.kind === 'rna' ? [['group', which === 'base' ? c.baseName : c.maxName], ['GFP TPM', r.tpm != null ? (+r.tpm).toFixed(1) : '—'], ['log2 over Δ-5SE median', r.v.toFixed(2)]].concat(r.se != null && Number.isFinite(r.se) ? [['DESeq2 SE', r.se.toFixed(2)]] : [])
            : [['group', which === 'base' ? c.baseName : c.maxName], ['MFI', Math.round(r.mfi).toLocaleString('en-US') + ' a.u.'], ['floor', c.af + ' a.u.'], ['log2 over outside median', r.v.toFixed(2)]].concat(r.x ? [['site', 'chr6:' + fmtBp(r.x) + ' (' + r.strand + ')']] : []);
          P.tip(P.mark(g, 'circle', xx, y(r.v), r0, c.color, Object.assign({}, st, { ptAlpha: al, ptStroke: rows.length <= 20, ptStrokeCol: '#ffffff', ptStrokeW: 0.4 })),(c.kind === 'rna' ? 'RNA-seq · ' + r.id : c.label + ', ' + c.sub), tipRows);
        });
        const m = which === 'base' ? c.mBase : c.mMax;
        if (Number.isFinite(m)) S('line', { x1: cx - vW * 0.42, x2: cx + vW * 0.42, y1: y(m), y2: y(m), stroke: pal.ink, 'stroke-width': 1.6 * st.lineW, 'stroke-linecap': 'round' }, g);
        // the group's name and size: above the maximum cloud, under the baseline cloud
        if (o.groupNames !== false) {
          // under the baseline cloud: below its 3rd percentile (a long lower tail would push it off the plot), with a white halo where dots run behind it
          const nb = which === 'base' && c.below && o.belowNote !== false, room = nb ? st.annot * 1.1 : 0;
          // above the maximum cloud: over its highest point, and over the top of its violin where that is still wide (a small group's violin is broad, 13 Nov 2026)
          const vTop = K && o.violin !== false ? K.g.reduce((a, v, i) => (K.d[i] > 0.15 ? Math.max(a, v) : a), -Infinity) : -Infinity;
          const yy = which === 'max' ? Math.max(yt + st.annot, Math.min(y(hi) - f * 0.5, Number.isFinite(vTop) ? y(vTop) - f * 0.3 : Infinity)) :Math.min(yb - f * 0.25 - room, y(q(vals, 0.03)) + st.annot * 1.3);
          const halo = { stroke: pal.bg || '#ffffff', 'stroke-width': 2.4, 'paint-order': 'stroke', 'stroke-linejoin': 'round' };
          T(s, cx, yy, (which === 'base' ? c.baseName : c.maxName) + ' (' + rows.length + ')', Object.assign({ 'text-anchor': 'middle', 'font-size': st.annot * 0.95, fill: pal.ink2 }, halo));
          if (nb) T(s, cx, yy + st.annot * 1.05, c.below + ' at or below the floor', Object.assign({ 'text-anchor': 'middle', 'font-size': st.annot * 0.85, fill: pal.muted || '#777', 'font-style': 'italic' }, halo));
        }
      });
      pos.push(px);
      // the span arrow
      if (Number.isFinite(c.span) && o.arrows !== false) {
        const yb0 = y(c.mBase), yt0 = y(c.mMax), hd = f * 0.45;
        S('line', { x1: ax, x2: ax, y1: yb0, y2: yt0 + hd * 0.8, stroke: c.color, 'stroke-width': 2.2 * st.lineW }, s);
        S('path', { d: `M${ax},${yt0}L${ax - hd * 0.55},${yt0 + hd}L${ax + hd * 0.55},${yt0 + hd}Z`, fill: c.color }, s);
        S('line', { x1: ax - hd * 0.5, x2: ax + hd * 0.5, y1: yb0, y2: yb0, stroke: c.color, 'stroke-width': 1.4 * st.lineW }, s);
        const lab = S('g', null, s), ym = (yb0 + yt0) / 2;
        T(lab, ax + f * 0.35, ym - st.annot * 0.15, fold(c), { 'font-size': st.lab, 'font-weight': 700, fill: c.color });
        T(lab, ax + f * 0.35, ym + st.annot * 1.05, c.span.toFixed(1) + ' log2', { 'font-size': st.annot * 0.9, fill: c.color });
        P.tip(lab, c.label + ', ' + c.sub + ': span', [['baseline median', c.mBase.toFixed(2)], ['maximum median', c.mMax.toFixed(2)], ['span (log2)', c.span.toFixed(2)],
          ['fold-change', '×' + Math.pow(2, c.span).toFixed(1)], ['95% bootstrap interval', Number.isFinite(c.ci[0]) ? c.ci[0].toFixed(2) + ' – ' + c.ci[1].toFixed(2) + ' log2' : '—']]);
      }
    });
    // links: each integration from one floor to the next
    if (o.links !== false) {
      const lg = S('g', { 'clip-path': `url(#${clipId})` }, s); s.insertBefore(lg, g);
      for (let ci = 1; ci < cols.length - 1; ci++) {
        const a = cols[ci], b = cols[ci + 1], pa = pos[ci], pb = pos[ci + 1];
        if (a.kind !== 'ss' || b.kind !== 'ss') continue;
        const vb = new Map(b.base.concat(b.max).map(r => [r.id, r.v]));
        a.base.concat(a.max).forEach(r => { const v2 = vb.get(r.id); if (!Number.isFinite(v2) || !pa.has(r.id) || !pb.has(r.id)) return;
          const isMax = a.max.includes(r);
          S('line', { x1: pa.get(r.id), y1: y(r.v), x2: pb.get(r.id), y2: y(v2), stroke: isMax ? b.color : '#9a9a9a', 'stroke-width': 0.45, 'stroke-opacity': isMax ? num(o.linkAlpha, 0.35) : num(o.linkAlpha, 0.35) * 0.25 }, lg); });
      }
    }
    return s;
  }

  // ---- settings (inspector)
  function content(p, s, set, W) {
    const o = p.opts, HP = window.HOP, nr = nearOf(o);
    const chk = (label, k, def, hint) => W.field(label, W.chk(o[k] != null ? !!o[k] : def, v => set(k, v === def ? null : v)), true, hint);
    s.append(...(HP && HP.ssField ? HP.ssField(W, o, set) : []),
      W.el('p', 'hint', 'How far the minCMV-GFP reporter moves from its baseline to its maximum: in the RNA-seq (Δ-5SE → near-WT clones) and in the sort-seq at each floor (integrations outside the locus → integrations next to the reporter). 0 is the median of each baseline.'),
      W.field('Integrations “near the reporter”: from (bp)', W.num(o.nearStart, v => set('nearStart', v > 0 ? Math.round(v) : null), { placeholder: String(nr[0]), step: 100 }), true),
      W.field('to (bp)', W.num(o.nearEnd, v => set('nearEnd', v > 0 ? Math.round(v) : null), { placeholder: String(nr[1]), step: 100 }), true, 'Default: the −5SE launch pad ± 2 kb (chr6, mm10)'),
      W.field('Floors (a.u.), one column each', W.txt(floorsOf(o).join(', '), v => { const a = String(v).split(/[,;\s]+/).map(Number).filter(x => x > 0); set('floors', a.length && a.join(',') !== '365,567' ? a : null); }), false, '365 = measured in cells without GFP; 569 = fitted against the RNA-seq'),
      W.field('Baseline (median outside the TAD)', W.sel([['scoring', 'scores and the scoring baseline of the pool (the paper)'], ['histogram', 'the GFP histogram: bootstrap means, its median (legacy, before 28 Nov 2026)']], o.afBase === 'histogram' ? 'histogram' : 'scoring', v => set('afBase', v === 'histogram' ? 'histogram' : null)), false, 'How the sort-seq columns are put on a log2 scale: each integration as its score, against the median score of the well-measured integrations outside the TAD (645.7 a.u.), as the code release computes Supplementary Figure S1D; or, as before 28 Nov 2026, the bootstrap means of the GFP histogram against its median (648.2 a.u.).'),
      W.field('RNA-seq maximum', W.sel([['tpm', 'GFP TPM over the Δ-5SE median'], ['deseq', 'DESeq2 log2FC against the Δ-5SE clones']], o.rnaMax === 'deseq' ? 'deseq' : 'tpm', v => set('rnaMax', v === 'tpm' ? null : v)), false,
        'The Δ-5SE clones are always shown as TPM over their own median (DESeq2 gives them no value of their own)'),
      W.field('Brightest GFP integration (chr6:122,704,818)', W.sel([['in', 'included'], ['excluded', 'excluded']], o.gfpOutlier === 'excluded' ? 'excluded' : 'in', v => set('gfpOutlier', v === 'excluded' ? 'excluded' : null)), true),
      W.field('Height (px)', W.num(num(o.height, 260), v => set('height', v), { min: 120, max: 900, step: 10 }), true),
      W.field('y from', W.num(o.yMin, v => set('yMin', v), { placeholder: 'auto', step: 0.5 }), true), W.field('y to', W.num(o.yMax, v => set('yMax', v), { placeholder: 'auto', step: 0.5 }), true),
      chk('Violins', 'violin', true), chk('Span arrows (×fold)', 'arrows', true),
      W.field('Violin from a group of (points)', W.num(num(o.violinMinN, 5), v => set('violinMinN', v === 5 || !(v >= 2) ? null : Math.round(v)), { min: 2, max: 20, step: 1 }), true,
        'Smaller groups are drawn as dots only. Below about 5 points the shape mostly shows the smoothing, not the data (the near-WT group has 3 clones)'),
      W.field('Arrow distance from the violin (× column)', W.num(num(o.arrowGap, 0.37), v => set('arrowGap', v === 0.37 || !(v >= 0) ? null : v), { min: 0, max: 0.6, step: 0.01 }), true,
        'From the centre of the violin to the arrow, as a share of the column width; 0.37 is the original place, about 0.2 puts it just beside the violin'),
      W.field('Violin and arrow', W.sel([['', 'centred with the arrow label'], ['arrow', 'centred without the arrow label'], ['original', 'violin at 0.37 of the column (original)']],
        ['original', 'arrow'].includes(o.pairPlace) ? o.pairPlace : '', v => set('pairPlace', v || null)), true,
        'Centred with the label: the violin, the arrow and its ×fold label sit in the middle of each column. Without the label: only the violin and the arrow are centred; the label sticks out to the right'),
      W.field('Column titles',W.sel([['', 'centred on the column'], ['violin', 'centred above the violins']], o.titlePos === 'violin' ? 'violin' : '', v => set('titlePos', v || null)), true,
        'RNA-seq / GFP mRNA and the sort-seq floors'),
      chk('Lines joining each integration across floors', 'links', true),
      W.field('Their opacity', W.num(num(o.linkAlpha, 0.35), v => set('linkAlpha', v), { min: 0, max: 1, step: 0.05 }), true),
      chk('RNA-seq maximum as a dashed line', 'target', true), chk('Group names and sizes', 'groupNames', true), chk('Fold-change axis on the right', 'fcAxis', true),
      chk('Count of integrations at or below the floor', 'belowNote', true), chk('Grid', 'grid', true),
      W.field('Width of the violins (× column)', W.num(num(o.violinWidth, 0.32), v => set('violinWidth', v), { min: 0.05, max: 0.8, step: 0.01 }), true),
      W.field('y-axis title', W.txt(o.ylab != null ? o.ylab : 'log2 fold-change over baseline', v => set('ylab', v)), false));
    const c = o.colors || {}, putC = (k, v) => { const nn = Object.assign({}, o.colors || {}); if (v == null) delete nn[k]; else nn[k] = v; set('colors', Object.keys(nn).length ? nn : null); };
    s.append(W.field('RNA-seq colour', W.colour(c.rna || DEF_COL.rna, v => putC('rna', v)), true));
    floorsOf(o).forEach((af, i) => s.append(W.field('Colour, floor ' + af + ' a.u.', W.colour(c[String(af)] || DEF_COL[af] || MORE[i % MORE.length], v => putC(String(af), v)), true)));
  }

  // ---- legend sentence
  const LG = window.LegendText = window.LegendText || { describe: {} };
  LG.describe.gfprange = o => {
    const G = gather(o, window.NLE && window.NLE.makeCtx ? window.NLE.makeCtx(o) : null); if (!G.ok) return '';
    const [a, b] = G.near, fl = floorsOf(o), c = G.cols;
    const sp = col => `${col.span.toFixed(1)} log2 (×${Math.pow(2, col.span).toFixed(1)}; 95% bootstrap interval ${col.ci[0].toFixed(1)}–${col.ci[1].toFixed(1)})`;
    return `Dynamic range of the minCMV-GFP reporter. RNA-seq: GFP TPM of the near-WT clones (n = ${c[0].max.length}${o.rnaMax === 'deseq' ? '; DESeq2 log2 fold-change' : ''}) and of the Δ-5SE clones (n = ${c[0].base.length}), log2 over the median of the Δ-5SE clones. ` +
      `Sort-seq: log2 fold-change of the mean MFI of each integration over the median of the integrations outside the Nanog locus, after subtracting ${fl.map(v => v + ' a.u.').join(' or ')}; ` +
      `baseline, the ${c[1] ? c[1].base.length + c[1].below : ''} integrations outside the locus; maximum, the integrations at chr6:${fmtBp(a)}–${fmtBp(b)} next to the reporter (n = ${c[1] ? c[1].max.length : 0}). ` +
      (o.violin !== false ? 'Violins, kernel density; dots, single clones or integrations; ' : 'Dots, single clones or integrations; ') + 'bars, medians. ' +
      (o.arrows !== false ? `Arrows, the span from the baseline median to the maximum median: RNA-seq ${sp(c[0])}; ` + c.slice(1).map(col => `sort-seq at ${col.af} a.u. ${sp(col)}`).join('; ') + ' (groups resampled 1,000 times). ' : '') +
      (o.target !== false ? 'Dashed line, the RNA-seq maximum. ' : '') + (o.links !== false && c.length > 2 ? 'Thin lines join each integration across the floors. ' : '') +
      (c.slice(1).some(col => col.below) ? c.slice(1).filter(col => col.below).map(col => `${col.below} integrations read at or below ${col.af} a.u. and have no value`).join('; ') + '.' : '');
  };

  window.GFPR = { ok: true, gather, panel, content };
})();
