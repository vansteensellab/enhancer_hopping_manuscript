/* Nanog Locus Explorer - Supplementary Figure S8: the gating of the FACS sorts (facs_data.js, written by facs_export.R).
   Every plot is redrawn from the sorter's FCS events, on the sorter's own display scales, with the gates read off its printouts
   (s8_digitize.R checks them against the sorter's counts). Percentages are the sorter's: % of the parent gate.
   One panel type, two modes:
     tree  - the gating steps of one sample side by side (o.sample, o.steps, o.compare, o.layout 'row' | 'block')
     grid  - one step for several samples, as small multiples (o.step, o.samples, o.cols)
   Dots are painted on a canvas and embedded as an image; their diameter is the panel's point size (style.ptSize, px). */
(function () {
  'use strict';
  const P = window.Plots, FD = window.FACS_DATA;
  const FACS = window.FACS = { ok: false };
  if (!P || !FD || !FD.samples) return;
  const { S, T } = P;
  FACS.ok = true; FACS.D = FD;
  const smp = id => FD.samples[id] || FD.samples.hp3;

  // ---------------- steps
  const STEP_NAME = { scatter: 'Cells (FSC-A against SSC-A)', singlets1: 'Singlets (FSC-W against FSC-H)', singlets2: 'Singlets (SSC-W against SSC-H)',
    reporter: 'mCherry gate, or the GFP gate of the selection', pgates: 'Gates P1–P8 on mTurq2 against FSC-A', phist: 'mTurq2 histogram, coloured by gate',
    ghist: 'GFP histogram with the gates P1–P6', gscat: 'GFP against mTurq2, coloured by GFP gate' };
  const PARENT = { scatter: 'All events', singlets1: 'Cells', singlets2: 'Singlets (FSC)', reporter: 'Singlets (SSC)', pgates: 'mCherry+ cells', phist: 'mCherry+ cells',
    ghist: 'mCherry+ cells', gscat: 'mCherry+ cells, by GFP gate' };
  function stepsOf(id) {
    const g = smp(id).group;
    return g === 'sel' ? ['scatter', 'singlets1', 'singlets2', 'reporter'] : g === 'gfp' ? ['scatter', 'singlets1', 'singlets2', 'reporter', 'ghist', 'gscat']
      : ['scatter', 'singlets1', 'singlets2', 'reporter', 'pgates', 'phist'];
  }
  const has = (id, step) => stepsOf(id).includes(step);
  const WEIGHT = { pgates: 1.9, phist: 1.25, ghist: 2.6, gscat: 1.15 };

  // ---------------- colours (the draft of Supplementary Figure S8)
  const ramp = (c0, c1, t) => P.blend(c0, c1, Math.max(0, Math.min(1, t)));
  function palette(o) {
    const pP = ['#c6e9f7', '#88d0f0', '#4fb4e3', '#2b8cc4', '#226ead', '#1a5294', '#123d7d', '#0b2e66'];
    const pG = ['#cdefc9', '#93d98f', '#5fbf68', '#2ca25f', '#1b8546', '#0e6b33'];
    const c = o.colors || {};
    return { inLo: '#a6a6a6', inHi: '#111111', outLo: '#e3e3e3', outHi: '#ababab', mch: c.mch || '#c0504d', gfp: c.gfp || '#2ca25f',
      P: pP.map((v, i) => (c.P || [])[i] || v), G: pG.map((v, i) => (c.G || [])[i] || v), gate: c.gate || '#222222' };
  }
  function shadeOf(pal, cat, a, density) {
    if (!density) a = 0.75;
    if (cat === 'in') return ramp(pal.inLo, pal.inHi, a);
    if (cat === 'out') return ramp(pal.outLo, pal.outHi, a);
    const base = cat === 'mch' ? pal.mch : cat === 'gfp' ? pal.gfp : cat[0] === 'P' ? pal.P[+cat.slice(1) - 1] : pal.G[+cat.slice(1) - 1];
    return ramp('#ffffff', base, 0.45 + 0.55 * a);
  }

  // ---------------- events: decoded once per sample
  const DEC = new Map();
  function b64(str) { const bin = atob(str), u = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i); return u; }
  function events(id) {
    if (DEC.has(id)) return DEC.get(id);
    const s = smp(id), e = s.ev, n = s.n_shown, out = { n, code: b64(e.code) };
    ['scatter', 'singlets1', 'singlets2', 'reporter', 'gscat'].forEach(k => { if (e[k]) out[k] = b64(e[k]); });
    if (e.pgates) out.pgates = new Uint16Array(b64(e.pgates).buffer);
    if (e.ghist) out.ghist = new Uint16Array(b64(e.ghist).buffer);
    let r = 20261104 >>> 0;                                   // fixed jitter inside each 8-bit position (1/256 of the axis)
    const jit = new Float32Array(2 * n); for (let i = 0; i < 2 * n; i++) { r = (Math.imul(r, 1664525) + 1013904223) >>> 0; jit[i] = r / 4294967296; }
    out.jit = jit; DEC.set(id, out); return out;
  }
  const level = c => c & 15, gateOf = c => c >> 4;
  // the events a step shows, their 0-1 positions and their colour class
  function points(id, step) {
    const s = smp(id), E = events(id), n = E.n, xs = [], ys = [], cat = [];
    const sel = s.group === 'sel';
    for (let i = 0; i < n; i++) {
      const c = E.code[i], lv = level(c), g = gateOf(c);
      let k = null;
      if (step === 'scatter') k = lv >= 1 ? 'in' : 'out';
      else if (step === 'singlets1') { if (lv >= 1) k = lv >= 2 ? 'in' : 'out'; }
      else if (step === 'singlets2') { if (lv >= 2) k = lv >= 3 ? 'in' : 'out'; }
      else if (step === 'reporter') { if (lv >= 3) k = sel ? (g === 1 ? 'gfp' : 'out') : (lv >= 4 ? 'mch' : 'out'); }
      else if (step === 'pgates') { if (lv >= 4) k = g ? 'P' + g : 'out'; }
      else if (step === 'gscat') { if (lv >= 4) k = g ? 'G' + g : 'out'; }
      if (k == null) continue;
      if (step === 'pgates') { xs.push(E.pgates[2 * i] / 65535); ys.push(E.pgates[2 * i + 1] / 65535); }
      else { const a = E[step]; xs.push((a[2 * i] + E.jit[2 * i]) / 256); ys.push((a[2 * i + 1] + E.jit[2 * i + 1]) / 256); }
      cat.push(k);
    }
    return { xs, ys, cat };
  }

  // ---------------- the dots, as an image (cached by what they show)
  const IMG = new Map(), IMG_MAX = 80;
  function dotsImage(g, x0, y0, w, h, id, step, o, st, pal) {
    const sc = Math.max(1, Math.min(8, +o.resolution || 4)), d = Math.max(0.05, +st.ptSize || 1), shape = st.ptShape === 'square' ? 'square' : 'circle';
    const alpha = st.ptAlpha != null ? +st.ptAlpha : 0.9, dens = o.density !== false;
    const key = [id, step, w.toFixed(1), h.toFixed(1), sc, d, shape, alpha, dens, JSON.stringify(o.colors || {})].join('|');
    let url = IMG.get(key);
    if (!url) {
      const pts = points(id, step), n = pts.xs.length;
      const c = document.createElement('canvas'); c.width = Math.max(1, Math.round(w * sc)); c.height = Math.max(1, Math.round(h * sc));
      const cx = c.getContext('2d');
      // density: events per cell of a 96 x 96 grid, on a log scale up to its 99.5th percentile
      const NB = 96, cnt = new Uint32Array(NB * NB), bin = new Int32Array(n);
      for (let i = 0; i < n; i++) { const bx = Math.min(NB - 1, Math.max(0, Math.floor(pts.xs[i] * NB))), by = Math.min(NB - 1, Math.max(0, Math.floor(pts.ys[i] * NB))); bin[i] = by * NB + bx; cnt[bin[i]]++; }
      const nz = Array.from(cnt).filter(v => v > 0).sort((a, b) => a - b), top = nz.length ? nz[Math.min(nz.length - 1, Math.floor(0.995 * (nz.length - 1)))] : 1;
      const LV = 12, buckets = new Map();
      for (let i = 0; i < n; i++) {
        const a = Math.min(1, Math.log1p(cnt[bin[i]]) / Math.log1p(top)), lv = Math.round(a * (LV - 1)), k = lv + '|' + pts.cat[i];
        let b = buckets.get(k); if (!b) { b = { lv, cat: pts.cat[i], i: [] }; buckets.set(k, b); } b.i.push(i);
      }
      const order = [...buckets.values()].sort((a, b) => a.lv - b.lv || (a.cat === 'out' ? -1 : b.cat === 'out' ? 1 : 0));
      const r = d * sc / 2;
      cx.globalAlpha = alpha;
      order.forEach(b => {
        cx.fillStyle = shadeOf(pal, b.cat, b.lv / (LV - 1), dens);
        cx.beginPath();
        b.i.forEach(i => { const px = pts.xs[i] * c.width, py = (1 - pts.ys[i]) * c.height;
          if (shape === 'square' || r < 0.9) cx.rect(px - r, py - r, 2 * r, 2 * r); else { cx.moveTo(px + r, py); cx.arc(px, py, r, 0, 2 * Math.PI); } });
        cx.fill();
      });
      url = c.toDataURL('image/png');
      IMG.set(key, url); if (IMG.size > IMG_MAX) IMG.delete(IMG.keys().next().value);
    }
    S('image', { x: x0, y: y0, width: w, height: h, href: url, preserveAspectRatio: 'none' }, g);
  }

  // ---------------- axes
  const SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹';
  const tickLab = (ax, v) => ax.type === 'lin' ? String(Math.round(v / 1000)) : v === 0 ? '0' : '10' + String(Math.round(Math.log10(v))).replace(/\d/g, k => SUP[k]);
  function axisLines(g, ax, dir, x0, y0, w, h, st, pal, o) {
    const len = st.tickLen, sw = st.axisW, at = p => dir === 'x' ? x0 + p * w : y0 + (1 - p) * h;
    if (dir === 'x') S('line', { x1: x0, x2: x0 + w, y1: y0 + h, y2: y0 + h, stroke: pal.axis, 'stroke-width': sw }, g);
    else S('line', { x1: x0, x2: x0, y1: y0, y2: y0 + h, stroke: pal.axis, 'stroke-width': sw }, g);
    (ax.minor || []).forEach(p => { const q = at(p);
      if (dir === 'x') S('line', { x1: q, x2: q, y1: y0 + h, y2: y0 + h + len * 0.55, stroke: pal.axis, 'stroke-width': sw }, g);
      else S('line', { x1: x0 - len * 0.55, x2: x0, y1: q, y2: q, stroke: pal.axis, 'stroke-width': sw }, g); });
    const M = ax.major || [], i100 = M.findIndex(m => m[1] === 100), i0 = M.findIndex(m => m[1] === 0);
    // the 0 label collides with 10^2 where the linear part of the biexponential axis is narrow: keep the tick, drop the label
    const drop0 = i0 >= 0 && i100 >= 0 && Math.abs(M[i100][0] - M[i0][0]) * (dir === 'x' ? w : h) < st.tick * (dir === 'x' ? 1.9 : 1.15);
    M.forEach(([p, v]) => { const q = at(p);
      if (dir === 'x') S('line', { x1: q, x2: q, y1: y0 + h, y2: y0 + h + len, stroke: pal.axis, 'stroke-width': sw }, g);
      else S('line', { x1: x0 - len, x2: x0, y1: q, y2: q, stroke: pal.axis, 'stroke-width': sw }, g);
      if (v === 0 && drop0) return;
      if (dir === 'x') T(g, q, y0 + h + len + st.tick * 0.95, tickLab(ax, v), { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink2 });
      else T(g, x0 - len - 1.5, q + st.tick * 0.35, tickLab(ax, v), { 'text-anchor': 'end', 'font-size': st.tick, fill: pal.ink2 });
    });
  }
  const tickW = (ax, st) => Math.max(0, ...(ax.major || []).map(m => P.textW(tickLab(ax, m[1]), st.tick))) + st.tickLen + 2;

  // ---------------- percentages: the sorter's counts, % of the parent gate
  function pct(n, N) { if (!(N > 0)) return ''; const p = 100 * n / N; return (p > 0 && p < 0.1 ? p.toFixed(2) : p.toFixed(1)) + '%'; }
  function gateText(id, step, k) {
    const c = smp(id).counts, u = c.up;
    if (step === 'scatter') return pct(u[1], u[0]);
    if (step === 'singlets1') return pct(u[2], u[1]);
    if (step === 'singlets2') return pct(u[3], u[2]);
    if (step === 'reporter') return smp(id).group === 'sel' ? pct(c.S[1], u[3]) : pct(u[4], u[3]);
    if (step === 'pgates' || step === 'phist') return pct(c.P[k], u[4]);
    if (step === 'ghist' || step === 'gscat') return pct(c.G[k], u[4]);
    return '';
  }
  const gateCount = (id, step, k) => { const c = smp(id).counts; return step === 'reporter' ? (smp(id).group === 'sel' ? c.S[1] : c.up[4]) : step === 'pgates' ? c.P[k] : step === 'ghist' ? c.G[k] : c.up[{ scatter: 1, singlets1: 2, singlets2: 3 }[step]]; };
  const tipRows = (id, step, k, name) => [['sample', smp(id).name + ' · ' + smp(id).date], ['gate', name], ['of the parent gate', gateText(id, step, k)], ['events (sorter)', String(gateCount(id, step, k))]];

  // ---------------- one plot in a cell of the panel
  // cell: {x, y, w, h}; opts: {title, xTitle, yTitle, labels}
  function plotCell(s, cell, id, step, o, st, pal, opt) {
    const sm = smp(id), PL = (sm.plots || {})[step === 'phist' ? 'pgates' : step], colors = palette(o);
    const titleH = opt.title ? st.lab * 1.45 : st.F * 0.3;
    if (!PL) { T(s, cell.x + cell.w / 2, cell.y + cell.h / 2, 'not recorded for this sample', { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.ink2 }); return; }
    const isHist = step === 'phist' || step === 'ghist';
    const ax = step === 'phist' ? PL.y : PL.x, ay = isHist ? null : PL.y;
    // the histogram's y-axis: cells per bin of the events shown
    let hist = null;
    if (isHist) hist = histData(id, step, o);
    const yAx = isHist ? { type: 'count', major: P.ticks(0, hist.yMax, 3).map(v => [v / hist.yTop, v]), minor: [] } : ay;
    const yTickW = isHist ? Math.max(0, ...yAx.major.map(m => P.textW(m[1].toLocaleString('en-US'), st.tick))) + st.tickLen + 2 : tickW(yAx, st);
    const left = yTickW + (opt.yTitle ? st.lab * 1.25 : 0) + 1, bottom = st.tickLen + st.tick * 1.2 + (opt.xTitle ? st.lab * 1.25 : 0);
    // labels right of the P-gates need room beyond the plot
    let right = st.F * 0.4;
    const pLab = step === 'pgates' ? (o.pLabels || (opt.big ? 'both' : 'pct')) : null;
    const labTxt = k => pLab === 'both' ? 'P' + (k + 1) + '  ' + gateText(id, step, k) : pLab === 'pct' ? gateText(id, step, k).replace('%', '') : '';
    let pw = cell.w - left - right, ph = cell.h - titleH - bottom;
    if (step === 'pgates' && pLab !== 'none') {
      const ends = PL.gates.map(gt => Math.max(...gt.x)), wMax = Math.max(...PL.gates.map((gt, k) => P.textW(labTxt(k), st.annot)));
      const need = x => Math.max(...ends.map(e => e * x + 2 + wMax)) - x;
      for (let it = 0; it < 3; it++) { right = Math.max(st.F * 0.4, need(pw)); pw = cell.w - left - right; }
    }
    if (!(pw > 12 && ph > 12)) return;
    const x0 = cell.x + left, y0 = cell.y + titleH, X = p => x0 + p * pw, Y = p => y0 + (1 - p) * ph;
    if (opt.title) T(s, x0 + pw / 2, cell.y + st.lab * 1.05, opt.title, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    const id2 = 'fc' + Math.random().toString(36).slice(2, 9);
    S('rect', { x: x0, y: y0, width: pw, height: ph }, S('clipPath', { id: id2 }, S('defs', null, s)));
    const g = S('g', { 'clip-path': `url(#${id2})` }, s);
    if (isHist) drawHist(g, hist, x0, y0, pw, ph, colors, id, step);
    else dotsImage(g, x0, y0, pw, ph, id, step, o, st, colors);
    // gates
    const gw = Math.max(0.2, o.gateW != null ? +o.gateW : 0.8);
    if (step !== 'phist' && step !== 'gscat') (PL.gates || []).forEach((gt, k) => {
      if (gt.hidden && !o.allGates) return;
      if (step === 'ghist') {
        const yt = y0 + ph * 0.25;
        P.tip(S('rect', { x: X(gt.lo), y: yt, width: Math.max(0.3, X(gt.hi) - X(gt.lo)), height: y0 + ph - yt, fill: 'none', stroke: colors.gate, 'stroke-width': gw }, g), gt.name, tipRows(id, step, k, gt.name));
        return;
      }
      const d = gt.x.map((v, i) => (i ? 'L' : 'M') + X(v).toFixed(2) + ',' + Y(gt.y[i]).toFixed(2)).join('') + 'Z';
      P.tip(S('path', { d, fill: 'none', stroke: colors.gate, 'stroke-width': gw, 'stroke-linejoin': 'round' }, g), gt.name, tipRows(id, step, k, gt.name));
    });
    // frame, axes and titles
    if (o.box) S('rect', { x: x0, y: y0, width: pw, height: ph, fill: 'none', stroke: pal.axis, 'stroke-width': st.axisW }, s);
    axisLines(s, ax, 'x', x0, y0, pw, ph, st, pal, o);
    if (isHist) { S('line', { x1: x0, x2: x0, y1: y0, y2: y0 + ph, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      yAx.major.forEach(([p, v]) => { if (p > 1.0001) return; const q = Y(p); S('line', { x1: x0 - st.tickLen, x2: x0, y1: q, y2: q, stroke: pal.axis, 'stroke-width': st.axisW }, s);
        T(s, x0 - st.tickLen - 1.5, q + st.tick * 0.35, v.toLocaleString('en-US'), { 'text-anchor': 'end', 'font-size': st.tick, fill: pal.ink2 }); });
    } else axisLines(s, ay, 'y', x0, y0, pw, ph, st, pal, o);
    if (opt.xTitle) T(s, x0 + pw / 2, y0 + ph + st.tickLen + st.tick * 1.2 + st.lab * 0.95, (o.xlabs || {})[step] || ax.title, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    if (opt.yTitle) P.yTitle(s, cell.x + st.lab * 0.8, y0 + ph / 2, (o.ylabs || {})[step] || (isHist ? 'Cells' : ay.title), st, pal);
    // gate names and the sorter's percentages
    if (o.gateLabels === false) return;
    const A = { 'font-size': st.annot, fill: pal.ink };
    const two = (name, txt) => { T(s, x0 + pw - 1, y0 + st.annot * 1.0, name, Object.assign({ 'text-anchor': 'end' }, A)); T(s, x0 + pw - 1, y0 + st.annot * 2.05, txt, Object.assign({ 'text-anchor': 'end' }, A)); };
    if (step === 'scatter') two('Cells', gateText(id, step));
    else if (step === 'singlets1' || step === 'singlets2') two('Singlets', gateText(id, step));
    else if (step === 'reporter') {
      if (sm.group === 'sel') two('GFP+', gateText(id, step));
      else { const gt = PL.gates[0]; T(s, X(Math.min(1, Math.max(...gt.x))), Y(Math.min(...gt.y)) + st.annot * 1.0, 'mCherry+ ' + gateText(id, step), Object.assign({ 'text-anchor': 'end' }, A)); }
    } else if (step === 'pgates' && pLab !== 'none') PL.gates.forEach((gt, k) => {
      const xe = Math.max(...gt.x), ys = gt.x.map((v, i) => v >= xe - 0.03 ? gt.y[i] : null).filter(v => v != null), ym = ys.reduce((a, b) => a + b, 0) / ys.length;
      T(s, X(xe) + 2, Y(ym) + st.annot * 0.35, labTxt(k), A);
    });
    else if (step === 'ghist') PL.gates.forEach((gt, k) => {
      const lo = Math.max(0, gt.lo), hi = Math.min(1, gt.hi), mid = k === PL.gates.length - 1 ? lo + Math.min(0.06, (hi - lo) / 2) : (lo + hi) / 2;
      const up = k % 2 === 1, yy = y0 + ph * 0.25 - 1.5 - (up ? st.annot * 1.15 : 0);
      if (up) S('line', { x1: X(mid), x2: X(mid), y1: yy + 1, y2: y0 + ph * 0.25, stroke: pal.ink, 'stroke-width': 0.4 }, s);
      T(s, X(mid), yy, gt.name + ' ' + gateText(id, step, k), Object.assign({ 'text-anchor': 'middle' }, A));
    });
  }

  // ---------------- histograms (mTurq2 by P1-P8; GFP with P1-P6), of the events shown
  function histData(id, step, o) {
    const E = events(id), NB = Math.max(20, Math.min(400, +o.bins || (step === 'phist' ? 150 : 130)));
    const cats = step === 'phist' ? 8 : 6, cnt = Array.from({ length: cats + 1 }, () => new Float64Array(NB));
    for (let i = 0; i < E.n; i++) {
      const c = E.code[i]; if (level(c) < 4) continue;
      const v = step === 'phist' ? E.pgates[2 * i + 1] / 65535 : E.ghist[i] / 65535;
      const b = Math.min(NB - 1, Math.max(0, Math.floor(v * NB))); cnt[gateOf(c)][b]++;
    }
    let yMax = 1; for (let b = 0; b < NB; b++) { let t = 0; for (let k = 0; k <= cats; k++) t += cnt[k][b]; yMax = Math.max(yMax, t); }
    return { NB, cnt, yMax, yTop: yMax * (step === 'ghist' ? 1.45 : 1.05), step };
  }
  function drawHist(g, H, x0, y0, w, h, colors, id, step) {
    const bw = w / H.NB, cats = H.cnt.length - 1, base = new Float64Array(H.NB);
    for (let k = 0; k <= cats; k++) {
      const col = k === 0 ? '#d0d0d0' : (step === 'phist' ? colors.P : colors.G)[k - 1];
      let dpath = '';
      for (let b = 0; b < H.NB; b++) { const v = H.cnt[k][b]; if (!v) continue;
        const ya = y0 + h * (1 - (base[b] + v) / H.yTop), yb = y0 + h * (1 - base[b] / H.yTop);
        dpath += `M${(x0 + b * bw).toFixed(2)},${yb.toFixed(2)}H${(x0 + (b + 1) * bw).toFixed(2)}V${ya.toFixed(2)}H${(x0 + b * bw).toFixed(2)}Z`; base[b] += v; }
      if (dpath) S('path', { d: dpath, fill: col, stroke: 'none' }, g);
    }
  }

  // ---------------- the panel
  function panel(o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx), W = ctx.width, f = st.F;
    const mode = o.mode === 'grid' ? 'grid' : 'tree';
    const top0 = P.topOf(o, st);
    if (mode === 'grid') {
      const step = o.step || 'pgates';
      let ids = (Array.isArray(o.samples) && o.samples.length ? o.samples : FD.order.filter(k => has(k, step))).filter(k => FD.samples[k]);
      const cols = Math.max(1, Math.min(8, Math.round(+o.cols || 5))), rows = Math.max(1, Math.ceil(ids.length / cols));
      // collected axis titles (default): one x-title under the grid and one y-title left of it, so every plot has the same size
      const collect = o.collectAxes !== false, padL = collect ? st.lab * 1.35 : 0, padB = collect ? st.lab * 1.35 : 0;
      const ch = Math.max(60, +o.cellHeight || 125), cw = (W - padL) / cols, Ht = top0 + rows * ch + padB;
      const s = P.svgRoot(W, Ht, pal); P.panelLabel(s, o.label, st, pal);
      ids.forEach((id, i) => {
        const r = Math.floor(i / cols), c = i % cols;
        plotCell(s, { x: padL + c * cw, y: top0 + r * ch, w: cw, h: ch }, id, step, o, st, pal,
          { title: o.titles === false ? null : ((o.names || {})[id] || smp(id).short), xTitle: !collect, yTitle: !collect, big: false });
      });
      if (collect && ids.length) {
        const PL = smp(ids[0]).plots[step === 'phist' ? 'pgates' : step];
        if (PL) {
          const xt = (o.xlabs || {})[step] || (step === 'phist' ? PL.y.title : PL.x.title), yt = (o.ylabs || {})[step] || (step === 'phist' || step === 'ghist' ? 'Cells' : PL.y.title);
          T(s, padL + (W - padL) / 2, Ht - st.lab * 0.3, xt, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
          P.yTitle(s, st.lab * 0.85, top0 + rows * ch / 2, yt, st, pal);
        }
      }
      s.__facs = { mode, step, samples: ids };
      return s;
    }
    const id = FD.samples[o.sample] ? o.sample : 'hp3';
    const all = stepsOf(id), steps = (Array.isArray(o.steps) && o.steps.length ? o.steps : all).filter(k => all.includes(k));
    const compare = (Array.isArray(o.compare) ? o.compare : []).filter(k => FD.samples[k] && k !== id && has(k, 'reporter'));
    // the cells: each step, with the compared samples' reporter plots before this sample's own
    const cells = [];
    steps.forEach(k => {
      if (k === 'reporter' && compare.length) compare.forEach(c => cells.push({ id: c, step: 'reporter', title: (o.names || {})[c] || smp(c).short }));
      cells.push({ id, step: k, title: k === 'reporter' && compare.length ? ((o.names || {})[id] || smp(id).short) : PARENT[k] });
    });
    const block = o.layout === 'block' && cells.length > 4;
    const Ht = Math.max(80, +o.height || (block ? 260 : 150)), s = P.svgRoot(W, Ht, pal);
    P.panelLabel(s, o.label, st, pal);
    const wt = c => +((o.widths || {})[c.step]) || WEIGHT[c.step] || 1;
    const big = c => c.step === 'pgates';
    if (block) {   // the first four plots as a 2 x 2 block, the others at full height beside it
      const head = cells.slice(0, 4), rest = cells.slice(4);
      const bw = +o.blockShare || 2, tot = bw + rest.reduce((a, c) => a + wt(c), 0), hh = (Ht - top0) / 2;
      head.forEach((c, i) => plotCell(s, { x: (i % 2) * W * bw / tot / 2, y: top0 + Math.floor(i / 2) * hh, w: W * bw / tot / 2, h: hh }, c.id, c.step, o, st, pal,
        { title: o.titles === false ? null : c.title, xTitle: true, yTitle: true }));
      let x = W * bw / tot;
      rest.forEach(c => { const w = W * wt(c) / tot;
        plotCell(s, { x, y: top0, w, h: Ht - top0 }, c.id, c.step, o, st, pal, { title: o.titles === false ? null : c.title, xTitle: true, yTitle: true, big: big(c) }); x += w; });
    } else {
      const tot = cells.reduce((a, c) => a + wt(c), 0); let x = 0;
      cells.forEach(c => { const w = W * wt(c) / tot;
        plotCell(s, { x, y: top0, w, h: Ht - top0 }, c.id, c.step, o, st, pal, { title: o.titles === false ? null : c.title, xTitle: true, yTitle: true, big: big(c) }); x += w; });
    }
    s.__facs = { mode, sample: id, steps: cells.map(c => c.id + ':' + c.step) };
    return s;
  }

  Object.assign(FACS, { panel, stepsOf, has, STEP_NAME, PARENT, smp, events, points, gateText, pct });
})();
