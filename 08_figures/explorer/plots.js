/* Nanog Locus Explorer - SVG plotting primitives and panel renderers.
   Every renderer takes (opts, ctx) and returns an <svg> whose viewBox is in
   figure pixels (96 dpi). ctx = { width, pal, font, data helpers from app.js }.
   opts.style holds the per-panel look (fonts, frame, points, lines); sty()
   resolves it against the figure defaults. */
(function () {
  'use strict';
  const NS = 'http://www.w3.org/2000/svg';
  const PT = 96 / 72;

  function S(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    if (attrs) for (const k in attrs) if (attrs[k] != null) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function T(parent, x, y, s, a) {
    const e = S('text', Object.assign({ x, y }, a || {}), parent);
    e.textContent = s;
    return e;
  }
  function lin(d0, d1, r0, r1) {
    const k = (r1 - r0) / ((d1 - d0) || 1);
    const f = v => r0 + (v - d0) * k;
    f.domain = [d0, d1]; f.range = [r0, r1];
    f.inv = p => d0 + (p - r0) / k;
    return f;
  }
  function ticks(a, b, n) {
    if (!Number.isFinite(a) || !Number.isFinite(b)) return [];
    if (a === b) { a -= 1; b += 1; }
    const step0 = (b - a) / Math.max(1, n);
    const mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const e = step0 / mag;
    const step = e >= 7.5 ? 10 * mag : e >= 3.5 ? 5 * mag : e >= 1.5 ? 2 * mag : mag;
    const out = [];
    for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + step * 1e-9; v += step) out.push(+v.toFixed(12));
    out.step = step;
    return out;
  }
  function tickFmt(step) {
    const d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    return v => (Math.abs(v) < 1e-12 ? 0 : v).toLocaleString('en-US', { minimumFractionDigits: d, maximumFractionDigits: d });
  }
  function fmtP(q) {
    if (q == null || !Number.isFinite(q)) return 'NA';
    if (q < 1e-300) return '< 1e-300';
    if (q >= 0.001) return (+q.toPrecision(2)).toString();
    return q.toExponential(1);
  }
  function stars(q, alpha) {
    if (q == null || !Number.isFinite(q)) return '';
    return q < 0.001 ? '***' : q < 0.01 ? '**' : q < alpha ? '*' : '';
  }
  function hash01(s) { let h = 2166136261; for (let i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619); } return ((h >>> 0) % 10007) / 10007; }
  function quantile(sorted, p) {                  // R type 7
    const n = sorted.length; if (!n) return NaN;
    const h = (n - 1) * p, lo = Math.floor(h), hi = Math.ceil(h);
    return sorted[lo] + (h - lo) * (sorted[hi] - sorted[lo]);
  }
  function mean(a) { const v = a.filter(x => x != null && Number.isFinite(x)); return v.length ? v.reduce((s, x) => s + x, 0) / v.length : NaN; }
  function median(a) { const v = a.filter(x => x != null && Number.isFinite(x)).sort((p, q) => p - q); return quantile(v, 0.5); }
  function sd(a) { const v = a.filter(x => x != null && Number.isFinite(x)); if (v.length < 2) return NaN; const m = mean(v); return Math.sqrt(v.reduce((s, x) => s + (x - m) * (x - m), 0) / (v.length - 1)); }
  function extent(a) { let lo = Infinity, hi = -Infinity; for (const x of a) if (x != null && Number.isFinite(x)) { if (x < lo) lo = x; if (x > hi) hi = x; } return [lo, hi]; }
  function tip(el, title, rows, onClick) { el.__tip = { title, rows }; if (onClick) { el.__click = onClick; el.style.cursor = 'pointer'; } return el; }
  function diverging(v, lim, pal) {               // gray midpoint, blue below, red above
    const t = Math.max(-1, Math.min(1, v / lim));
    return t < 0 ? blend(pal.divMid, pal.divNeg, -t) : blend(pal.divMid, pal.divPos, t);
  }
  function blend(c0, c1, t) {
    const p = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
    const a = p(c0), b = p(c1);
    return '#' + a.map((c, i) => Math.round(c + (b[i] - c) * t).toString(16).padStart(2, '0')).join('');
  }

  // ---------- style ----------
  // Defaults reproduce the original look; every field can be set per panel (opts.style).
  const STYLE_DEFAULTS = {
    fontScale: 1, tickPt: null, labelPt: null, titlePt: null, annotPt: null, letterPt: null,
    frameW: 0.6, axisW: 0.6, tickLen: 3,
    ptShape: null, ptSize: 1, ptStroke: true, ptStrokeCol: '#111111', ptStrokeW: 0.25, ptAlpha: 0.9,
    ptColorMode: 'auto', ptColor: '#333333', lineW: 1,
  };
  function sty(o, ctx, defShape) {
    const s = Object.assign({}, STYLE_DEFAULTS, o.style || {});
    const F = ctx.font * (+s.fontScale || 1);
    return Object.assign(s, {
      F, __ctx: ctx, __o: o,
      tick: s.tickPt ? s.tickPt * PT : F,
      lab: s.labelPt ? s.labelPt * PT : F,
      title: s.titlePt ? s.titlePt * PT : F * 1.15,
      annot: s.annotPt ? s.annotPt * PT : F * 0.78,
      letter: s.letterPt ? s.letterPt * PT : ctx.font * 1.55,
      shape: s.ptShape || defShape || 'circle',
      col: (auto) => s.ptColorMode === 'single' ? s.ptColor : auto,
    });
  }
  // a data point in any of five shapes; r is the radius-equivalent size in px
  function mark(p, shape, cx, cy, r, fill, st, extra) {
    let e;
    if (shape === 'square') e = S('rect', { x: cx - r * 0.89, y: cy - r * 0.89, width: r * 1.78, height: r * 1.78 }, p);
    else if (shape === 'triangle' || shape === 'triangle-down') {
      const h = r * 1.3, sg = shape === 'triangle' ? 1 : -1;
      e = S('path', { d: `M${cx},${cy - sg * h}L${cx + h * 0.95},${cy + sg * h * 0.62}L${cx - h * 0.95},${cy + sg * h * 0.62}Z` }, p);
    } else if (shape === 'diamond') { const h = r * 1.25; e = S('path', { d: `M${cx},${cy - h}L${cx + h},${cy}L${cx},${cy + h}L${cx - h},${cy}Z` }, p); }
    else if (shape === 'cross' || shape === 'plus') {               // line marks: drawn with a stroke in the point colour, no fill
      const h = r * (shape === 'cross' ? 1.0 : 1.2);
      e = S('path', { d: shape === 'cross' ? `M${cx - h},${cy - h}L${cx + h},${cy + h}M${cx - h},${cy + h}L${cx + h},${cy - h}` : `M${cx - h},${cy}L${cx + h},${cy}M${cx},${cy - h}L${cx},${cy + h}`,
        fill: 'none', stroke: fill === 'none' ? (st.ptStrokeCol || '#111111') : fill, 'stroke-width': Math.max(0.8, r * 0.42), 'stroke-linecap': 'round' }, p);
      if (st.ptAlpha != null && st.ptAlpha < 1) e.setAttribute('stroke-opacity', Math.min(1, st.ptAlpha * 1.25));
      if (extra) for (const k in extra) if (extra[k] != null && k !== 'stroke' && k !== 'stroke-width') e.setAttribute(k, extra[k]);
      return e;
    }
    else e = S('circle', { cx, cy, r }, p);
    e.setAttribute('fill', fill);
    if (st.ptAlpha != null && st.ptAlpha < 1) e.setAttribute('fill-opacity', st.ptAlpha);
    if (st.ptStroke) { e.setAttribute('stroke', st.ptStrokeCol || '#111111'); e.setAttribute('stroke-width', st.ptStrokeW); }
    if (extra) for (const k in extra) if (extra[k] != null) e.setAttribute(k, extra[k]);
    return e;
  }

  // ---------- axes ----------
  // Panel style settings for the numbers on an axis (13 Nov 2026; "Axes and text"): st.xStep / st.yStep = the spacing of the major ticks in axis units, at multiples of it
  // (0, 2, 4 for 2); st.negTicks = 'label' leaves the numbers of negative ticks out (the tick marks stay), 'tick' leaves the marks out too. Axes that pass o.noStep (log, category) keep their own ticks.
  function stepTicks(domain, step) {
    const sp = +step; if (!(sp > 0)) return null;
    const lo = Math.min(...domain), hi = Math.max(...domain); if (!Number.isFinite(lo) || !Number.isFinite(hi) || (hi - lo) / sp > 80) return null;
    const out = []; for (let k = Math.ceil(lo / sp - 1e-9); k * sp <= hi + sp * 1e-9; k++) out.push(+(k * sp).toFixed(12));
    out.step = sp; return out;
  }
  function axisY(g, y, x0, pal, st, o) {
    o = o || {};
    const tk = (!o.noStep && stepTicks(y.domain, st.yStep)) || o.ticks || ticks(y.domain[0], y.domain[1], o.n || 4);
    const fm = o.fmt || tickFmt(tk.step || 1);
    if (o.line !== false) S('line', { x1: x0, x2: x0, y1: y.range[0], y2: y.range[1], stroke: pal.axis, 'stroke-width': st.axisW }, g);
    for (const v of tk) {
      if (v < Math.min(...y.domain) - 1e-9 || v > Math.max(...y.domain) + 1e-9) continue;
      const neg = v < -1e-9; if (neg && st.negTicks === 'tick') continue;
      S('line', { x1: x0 - st.tickLen, x2: x0, y1: y(v), y2: y(v), stroke: pal.axis, 'stroke-width': st.axisW }, g);
      if (neg && st.negTicks === 'label') continue;
      T(g, x0 - st.tickLen - 2, y(v) + st.tick * 0.35, fm(v), { 'text-anchor': 'end', 'font-size': st.tick, fill: pal.ink2 });
    }
    return tk;
  }
  function axisX(g, x, y0, pal, st, o) {
    o = o || {};
    const tk = (!o.noStep && stepTicks(x.domain, st.xStep)) || o.ticks || ticks(x.domain[0], x.domain[1], o.n || 5);
    const fm = o.fmt || tickFmt(tk.step || 1);
    if (o.line !== false) S('line', { x1: x.range[0], x2: x.range[1], y1: y0, y2: y0, stroke: pal.axis, 'stroke-width': st.axisW }, g);
    for (const v of tk) {
      if (v < Math.min(...x.domain) - 1e-9 || v > Math.max(...x.domain) + 1e-9) continue;
      const neg = v < -1e-9; if (neg && st.negTicks === 'tick') continue;
      S('line', { x1: x(v), x2: x(v), y1: y0, y2: y0 + st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, g);
      if (neg && st.negTicks === 'label') continue;
      T(g, x(v), y0 + st.tickLen + 1 + st.tick, fm(v), { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink2 });
    }
    return tk;
  }
  function logTicks(lo, hi) {                     // lo/hi in log10 units; returns major ticks at powers of ten
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) return Object.assign([], { step: 1 });   // e.g. a limit of 0 on a log axis
    if (hi < lo) { const t = lo; lo = hi; hi = t; }
    if (hi - lo > 40) lo = hi - 40;                // at most 40 decades
    const out = []; for (let k = Math.ceil(lo - 1e-9); k <= Math.floor(hi + 1e-9); k++) out.push(k);
    if (out.length < 2) { const m = []; for (let k = Math.floor(lo); k <= Math.ceil(hi); k++) [1, 2, 5].forEach(f => { const v = k + Math.log10(f); if (v >= lo - 1e-9 && v <= hi + 1e-9) m.push(v); }); m.step = 1; return m; }
    out.step = 1; return out;
  }
  function fmtPow(v, unit) {                      // v in log10 units
    const x = Math.pow(10, v);
    if (unit === 'bp') return x >= 1e6 ? (+(x / 1e6).toPrecision(2)) + ' Mb' : x >= 1e3 ? (+(x / 1e3).toPrecision(2)) + ' kb' : (+x.toPrecision(2)) + ' bp';
    // unit 'sci': every tick as a power of ten (10⁻³, 10⁻², 10⁻¹, 10⁰), for probabilities
    return unit === 'sci' || x >= 1000 || x < 0.01 ? '10' + String(Math.round(v)).replace('-', '⁻').replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]) : (+x.toPrecision(2)).toString();
  }
  function grid(g, y, x0, x1, tk, pal) {
    for (const v of tk) if (v >= Math.min(...y.domain) && v <= Math.max(...y.domain))
      S('line', { x1: x0, x2: x1, y1: y(v), y2: y(v), stroke: pal.grid, 'stroke-width': 0.6 }, g);
  }
  function svgRoot(w, h, pal) {
    return S('svg', { xmlns: NS, viewBox: `0 0 ${w} ${h}`, width: w, height: h, 'font-family': pal.font });
  }
  function panelLabel(s, lab, st, pal) {
    if (!lab) return null;
    const e = T(s, 2, st.letter * 0.94, lab, { 'font-size': st.letter, 'font-weight': 700, fill: pal.ink });
    e.__label = true;                       // the letter keeps its place when the panel's contents are inset (composer.js)
    return e;
  }
  function yTitle(s, x, y, text, st, pal) {
    T(s, x, y, text, { 'font-size': st.lab, fill: pal.ink, 'text-anchor': 'middle', transform: `rotate(-90 ${x} ${y})` });
  }
  // ---------- statistics text ----------
  // One vocabulary for every panel that prints a test result (B, C, the pA-DamID RNA-seq bars):
  //   sigMode   'padj' | 'stars' | 'both' | 'none'   how significance is written
  //   nsText    write "ns" for non-significant results in the star modes
  //   lfcMode   'sig' | 'always' | 'never'          when the log2FC is printed
  //   lfcShort  "+0.21" instead of "log2FC +0.21"
  //   statLayout 'stack' (log2FC above the p-value) | 'line' (one line)
  //   starColor, starAlpha, starSize, starHalo       look of the asterisks, wherever they are drawn
  const fmtLfc = (v, short) => (short ? '' : 'log2FC ') + (v >= 0 ? '+' : '−') + Math.abs(v).toFixed(2);
  function statLines(q, lfc, o, alpha, def) {
    const d = Object.assign({ sigMode: 'padj', lfcMode: 'sig', statLayout: 'stack', nsText: true }, def || {});
    ['sigMode', 'lfcMode', 'statLayout', 'nsText', 'lfcShort'].forEach(k => { if (o[k] != null) d[k] = o[k]; });
    const tested = q != null && Number.isFinite(q), sig = tested && q < alpha, str = tested ? stars(q, alpha) : '';
    let sp = [];
    if (d.sigMode === 'stars') sp = str ? [{ t: str, star: true }] : (d.nsText !== false && tested ? [{ t: 'ns', star: true }] : []);
    else if (d.sigMode === 'both') sp = (str ? [{ t: str + ' ', star: true }] : []).concat([{ t: 'padj = ' + fmtP(q) }]);
    else if (d.sigMode === 'padj') sp = [{ t: 'padj = ' + fmtP(q) }];
    const showL = Number.isFinite(lfc) && (d.lfcMode === 'always' || (d.lfcMode === 'sig' && sig));
    const lp = showL ? [{ t: fmtLfc(lfc, d.lfcShort) }] : [];
    let lines;
    if (d.statLayout === 'line') {
      const join = sp.length && lp.length ? [{ t: sp[0].star ? ' ' : ', ' }] : [];
      lines = lp.length || sp.length ? [lp.concat(join, sp)] : [];
    } else lines = [lp, sp].filter(l => l.length);
    return { lines, sig, tested };
  }
  function starAttrs(o, pal) {
    const a = {};
    if (o.starColor) a.fill = o.starColor;
    if (o.starAlpha != null && o.starAlpha < 1) a['fill-opacity'] = o.starAlpha;
    if (o.starHalo) Object.assign(a, { stroke: pal.bg || '#ffffff', 'stroke-width': 2, 'paint-order': 'stroke', 'stroke-linejoin': 'round' });
    return a;
  }
  // one line of text made of parts; star parts get the star look (and the star size, relative to the line)
  function statText(parent, x, y, parts, attrs, o, pal) {
    const e = T(parent, x, y, '', attrs);
    const fs = +attrs['font-size'] || 10;
    parts.forEach(p => {
      const ts = S('tspan', p.star ? Object.assign({ 'font-size': fs * (o.starSize || 1) }, starAttrs(o, pal)) : null, e);
      ts.textContent = p.t;
    });
    return e;
  }
  // lines drawn upwards from yBottom (dir -1) or downwards from yTop (dir 1); returns the y past the last line
  function statBlock(parent, x, y, lines, attrs, o, pal, lh, dir) {
    const ls = dir < 0 ? lines.slice().reverse() : lines;
    ls.forEach((l, i) => statText(parent, x, y + dir * i * lh, l, attrs, o, pal));
    return y + dir * ls.length * lh;
  }

  // ---------- left margin ----------
  // By default every panel reserves the same left margin for a given font size: room for a y-title plus
  // about three characters of tick label. That keeps the y-axes of stacked panels at the same x, whatever
  // their tick labels are, but short labels ("0", "1") leave a gap between the title and the axis.
  // In 'fit' mode (ctx.compactY) a panel is drawn twice: the first pass records the left margin it asked
  // for and which tick labels and y-titles ended up there; the second pass uses just the room they need.
  let MC = null;
  function textW(str, px, family) {
    MC = MC || document.createElement('canvas').getContext('2d');
    MC.font = `${px}px ${family || 'Arial, Helvetica, sans-serif'}`;
    return MC.measureText(String(str)).width;
  }
  function ml(st, fixed) {
    const c = st && st.__ctx; if (!c || !c.compactY) return fixed;
    if (c.__need != null) return c.__need;
    if (c.__fixedMl == null) c.__fixedMl = fixed;
    return fixed;
  }
  function compact(render, o, ctx) {
    if (!ctx || !ctx.compactY) return render(o, ctx);
    const c1 = Object.assign({}, ctx, { __measure: true, __need: null, __fixedMl: null, __skipped: false });
    const s1 = render(o, c1), again = () => c1.__skipped ? render(o, Object.assign({}, ctx, { compactY: false })) : s1;
    const fixed = c1.__fixedMl;
    if (!fixed || !s1 || !s1.querySelectorAll) return again();
    const fam = s1.getAttribute('font-family');
    let titleR = 0, tickR = 0, nTick = 0;
    s1.querySelectorAll('text').forEach(t => {
      const x = +t.getAttribute('x'), fs = +t.getAttribute('font-size') || ctx.font, tr = t.getAttribute('transform') || '';
      if (!Number.isFinite(x)) return;
      if (/^rotate\(-90/.test(tr)) { if (x < fixed * 0.75) titleR = Math.max(titleR, x + fs * 0.28); return; }
      if (t.getAttribute('text-anchor') !== 'end' || x > fixed + 0.5 || x < fixed - 16) return;
      tickR = Math.max(tickR, textW(t.textContent, fs, fam) + (fixed - x)); nTick++;
    });
    if (!nTick && !titleR) return again();
    const need = Math.ceil((titleR ? titleR + ctx.font * 0.35 : 1) + tickR + 1);
    if (need >= fixed - 0.5) return again();
    return render(o, Object.assign({}, ctx, { __need: need }));
  }
  const topOf = (o, st) => o.label ? st.letter * 1.42 : st.F * 0.4;

  // ======================================================================
  // Panel B left: Nanog TPM bars
  // ======================================================================
  function tpmBars(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx, 'triangle'), f = st.F, W = ctx.width;
    const H = o.height || 240;
    const s = svgRoot(W, H, pal);
    const d = ctx.tpmData(o.gene || 'Nanog');             // [{type, grp, clone, v}], stats {type:{q,lfc}}
    const types = (o.types || ['Total', '129/Sv', 'CAST/EiJ']).filter(t => d.rows.some(r => r.type === t));
    const top = topOf(o, st) + (o.title ? st.title * 1.4 : 0);
    const m = { l: ml(st, st.tick * 3.2 + st.lab * 1.6), r: f * 0.5, t: top + f * 1.8, b: st.tick * 1.2 + f };
    panelLabel(s, o.label, st, pal);
    const GL = g => ctx.groupLabel ? ctx.groupLabel(g) : g;      // the figure's name for a group ("near-WT"), measured like any label
    const lg = o.legend !== false ? legendBlock(s, ['WT', 'Δ-5SE'].map(gname => ({ label: GL(gname), color: ctx.groupColor(gname), rect: true,
      alpha: o.barAlpha != null ? o.barAlpha : 0.25, stroke: pal.ink })), st, pal, { x0: m.l, x1: W - m.r, y: top + f * 0.2 }, { dir: 'h', align: 'end', fs: st.tick, kw: f, kh: f }) : null;
    m.t = top + Math.max(f * 1.8, (lg ? lg.h : 0) + f * 0.6);
    if (o.title) T(s, m.l, topOf(o, st) + st.title * 0.95, o.title, { 'font-size': st.title, fill: pal.ink });
    const vals = d.rows.filter(r => types.includes(r.type)).map(r => r.v);
    const ymax = Math.max(...vals) * 1.18;
    const y = lin(0, o.ymax || ymax, H - m.b, m.t);
    const bandW = (W - m.l - m.r) / Math.max(1, types.length);
    s.__plot = { top: m.t, bottom: H - m.b };                // where the bars' axis runs, for a box drawn beside them (panel type B)
    axisY(s, y, m.l, pal, st, { n: 4 });
    if (o.xAxisLine) S('line', { x1: m.l - (o.xAxisOverhang ? 0 : st.axisW / 2), x2: W - m.r, y1: y(0), y2: y(0), stroke: o.xAxisColor || pal.axis, 'stroke-width': +o.xAxisW > 0 ? +o.xAxisW : st.axisW, 'data-el': 'lines' }, s);   // x-axis line along the bars' baseline (13 Nov 2026)
    yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || 'mRNA expression (TPM)', st, pal);
    const grps = ['WT', 'Δ-5SE'];
    const bw = Math.min(bandW * 0.36 * (o.barWidth || 1), 60);
    types.forEach((t, i) => {
      const cx = m.l + bandW * (i + 0.5);
      T(s, cx, H - m.b + st.tick * 1.3, t, { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink });
      grps.forEach((gname, j) => {
        const v = d.rows.filter(r => r.type === t && r.grp === gname).map(r => r.v).filter(Number.isFinite);
        if (!v.length) return;
        const mu = mean(v), e = o.err === 'sem' ? sd(v) / Math.sqrt(v.length) : sd(v);
        const bx = cx + (j - 1) * bw;
        const col = ctx.groupColor(gname);
        tip(S('rect', { x: bx, y: y(mu), width: bw, height: y(0) - y(mu), fill: col, 'fill-opacity': o.barAlpha != null ? o.barAlpha : 0.25,
                        stroke: pal.ink, 'stroke-width': st.frameW }, s),
            `${t} · ${GL(gname)}`, [['mean TPM', mu.toFixed(1)], [(o.err === 'sem' ? 'SEM' : 'SD'), Number.isFinite(e) ? e.toFixed(1) : 'NA'], ['clones', v.length]]);
        if (o.err !== 'none' && Number.isFinite(e)) {
          const ex = bx + bw / 2;
          S('path', { d: `M${ex},${y(mu - e)}V${y(mu + e)}M${ex - bw * 0.18},${y(mu - e)}h${bw * 0.36}M${ex - bw * 0.18},${y(mu + e)}h${bw * 0.36}`,
                      stroke: pal.ink, 'stroke-width': st.axisW, fill: 'none' }, s);
        }
        if (o.points !== false) d.rows.filter(r => r.type === t && r.grp === gname && Number.isFinite(r.v)).forEach(r => {
          const px = bx + bw * (0.3 + 0.4 * hash01(r.clone)), py = y(r.v);
          tip(mark(s, st.shape, px, py, f * 0.26 * st.ptSize, st.col(col), st), r.clone, [['TPM', r.v.toFixed(1)], ['group', gname]]);
        });
      });
      const sti = d.stats[t];
      const sl = sti && o.showP !== false ? statLines(sti.padj, sti.lfc, o, ctx.alpha, { lfcMode: 'never', statLayout: 'line' }) : null;
      if (sl && sl.lines.length) {
        const vmax = Math.max(...d.rows.filter(r => r.type === t).map(r => r.v).filter(Number.isFinite));
        const by = y(vmax) - f * 0.9;
        S('path', { d: `M${cx - bw * 0.5},${by + 3}V${by}H${cx + bw * 0.5}V${by + 3}`, stroke: pal.ink, 'stroke-width': st.axisW, fill: 'none' }, s);
        statBlock(s, cx, by - f * 0.35, sl.lines, { 'text-anchor': 'middle', 'font-size': st.annot * 1.15, fill: pal.ink }, o, pal, st.annot * 1.3, -1);
      }
    });
    return s;
  }

  // Pack gene models into as few rows as possible, labels above the bodies.
  // items: [{a, b, w, c, pri}] = body extent, label width and preferred label centre, in px; higher pri is placed first.
  // A label may slide to either end of its gene (still touching it) before the gene moves to another row.
  // Uses the fewest rows (up to maxRows) that lose no more labels than maxRows rows would. bounds: [lo, hi] px.
  function packRows(items, maxRows, pad, bounds) {
    const order = items.map((_, i) => i).sort((i, j) => ((items[j].pri || 0) - (items[i].pri || 0)) || items[i].a - items[j].a);
    const lo = bounds ? bounds[0] : -Infinity, hi = bounds ? bounds[1] : Infinity;
    const cands = it => [it.c, it.b + it.w / 2 - 2, it.a - it.w / 2 + 2].map(c => Math.max(lo + it.w / 2, Math.min(hi - it.w / 2, c)));
    const run = k => {
      const used = Array.from({ length: k }, () => []), place = [];
      const free = (r, a, b) => used[r].every(([u, v]) => b + pad < u || a - pad > v);
      let dropped = 0;
      order.forEach(i => {
        const it = items[i];
        for (const c of cands(it)) for (let r = 0; r < k; r++) {     // a centred label in any row beats a shifted one
          const fa = Math.min(it.a, c - it.w / 2), fb = Math.max(it.b, c + it.w / 2);
          if (free(r, fa, fb)) { used[r].push([fa, fb]); place[i] = { row: r, label: true, lc: c }; return; }
        }
        dropped++;
        let r = used.findIndex((_, q) => free(q, it.a, it.b)); if (r < 0) r = 0;
        used[r].push([it.a, it.b]); place[i] = { row: r, label: false, lc: it.c };
      });
      return { rows: k, place, dropped };
    };
    const all = []; for (let k = 1; k <= Math.max(1, maxRows); k++) all.push(run(k));
    const best = Math.min(...all.map(r => r.dropped));
    return all.find(r => r.dropped === best);
  }

  // ======================================================================
  // Panels B right / C: allele-specific log2FC boxplots, WT vs Δ-5SE
  // ======================================================================
  // Panel C as rows, one per gene (o.view 'rows'): the allele-specific log2FC of each clone (129/CAST relative to the WT-group mean) for the WT
  // group and the Δ-5SE controls, the DESeq2 estimate of the deletion's effect with its 95% interval on the Δ-5SE line, and the significance at
  // the right. One shared x-axis with set limits (o.xmin, o.xmax; default ±1.5): a value beyond them is drawn at the edge as a triangle pointing
  // out (the value is in its tooltip, and an estimate beyond them is written next to it), so one gene with a wide spread (Mfap5) does not squeeze
  // the others. A gene with too few allelic reads to be tested (ctx.aseLow: Aicda) gets a row that says so.
  function aseRows(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width, fam = pal.font;
    const GL = g => ctx.groupLabel ? ctx.groupLabel(g) : g, low = g => ctx.aseLow ? ctx.aseLow(g) : null;
    const genes = (o.genes || []).filter(g => ctx.aseIndex(g) != null || low(g));
    if (!genes.length) return emptyPanel(W, 80, pal, f, 'No allele-specific data for the chosen genes');
    const data = new Map(genes.filter(g => ctx.aseIndex(g) != null).map(g => [g, ctx.aseBoxData(g)]));
    const lumOf = c => { const h = String(c || '#999999').replace('#', ''); return (0.299 * parseInt(h.slice(0, 2), 16) + 0.587 * parseInt(h.slice(2, 4), 16) + 0.114 * parseInt(h.slice(4, 6), 16)) / 255; };
    const gcol = g => { const c = ctx.groupColor(g) || '#999999'; return lumOf(c) > 0.82 ? blend(c, '#000000', 0.45) : c; };   // a near-white group colour is darkened for points
    const est = o.estimate !== false, boxCol = o.boxLineColor || '#9a9a9a';
    // significance text per gene, one line
    const stats = new Map(genes.map(g => {
      if (!data.has(g)) return [g, { text: [{ t: o.ntText != null ? o.ntText : 'n.t.' }], sig: false }];
      const sd0 = data.get(g).stat, sl = o.showStats !== false && sd0 ? statLines(sd0.q, sd0.lfc, o, ctx.alpha, { lfcMode: o.alwaysLfc ? 'always' : 'sig', statLayout: 'line' }) : null;
      return [g, { text: sl ? [].concat(...sl.lines.map((l, k) => k ? [{ t: ', ' }].concat(l) : l)) : [], sig: !!(sl && sl.sig) }];
    }));
    const statW = Math.max(0, ...genes.map(g => textW(stats.get(g).text.map(p => p.t).join(''), st.annot, fam)));
    const gw = Math.max(...genes.map(g => textW(g, st.tick, fam)));
    const m = { l: gw + f * 0.7, r: statW + f * 0.7 };
    const top = topOf(o, st), rh = Math.max(f * 1.4, +o.rowHeight || f * 2.4);
    const s = svgRoot(W, 100, pal);
    panelLabel(s, o.label, st, pal);
    const items = [{ label: GL('WT'), color: gcol('WT') }, { label: GL('Δ-5SE'), color: gcol('Δ-5SE') }]
      .concat(est ? [{ label: o.estLabel || 'DESeq2 log2FC ± 95% CI', color: pal.ink, shape: 'diamond' }] : []);
    const lg = o.legend !== false ? legendBlock(s, items, st, pal, { x0: o.legendFull ? f * 0.3 : m.l, x1: W - f * 0.3, y: top + f * 0.2 }, { dir: 'h', align: 'start', fs: st.tick * 0.9 }) : null;
    const yT = top + (lg && lg.g ? lg.h + f * 0.7 : f * 0.3), yB = yT + genes.length * rh;
    const lo = Number.isFinite(+o.xmin) && o.xmin !== null && o.xmin !== '' ? +o.xmin : -1.5, hi = Number.isFinite(+o.xmax) && o.xmax !== null && o.xmax !== '' ? +o.xmax : 1.5;
    const x = lin(lo, hi, m.l + f * 0.3, W - m.r - f * 0.3), xL = x(lo), xR = x(hi);
    const H = yB + st.tickLen + st.tick * 1.2 + st.lab * 1.45 + f * 0.2;
    s.setAttribute('height', H); s.setAttribute('viewBox', `0 0 ${W} ${H}`);
    const tri = (px, py, dir, col) => S('path', { d: `M${px},${py}l${-dir * f * 0.42},${-f * 0.26}v${f * 0.52}Z`, fill: col }, s);   // pointing out of the axis
    genes.forEach((g, i) => {
      const y0 = yT + i * rh, ym = y0 + rh / 2;
      if (o.rowShade !== false && i % 2 === 0) S('rect', { x: xL, y: y0, width: xR - xL, height: rh, fill: o.rowShadeColor || '#f3f3f3' }, s);
      T(s, m.l - f * 0.35, ym + st.tick * 0.35, g, { 'text-anchor': 'end', 'font-size': st.tick, fill: data.has(g) ? pal.ink : pal.ink2, 'font-style': o.italicGenes ? 'italic' : null });
      const stt = stats.get(g);
      if (stt.text.length) { const te = T(s, W - m.r + f * 0.35, ym + st.annot * 0.35, '', { 'font-size': st.annot, fill: data.has(g) ? pal.ink : pal.ink2, 'font-weight': stt.sig && o.sigBold !== false ? 700 : 400 });
        stt.text.forEach(p => { const ts = S('tspan', Object.assign({ 'font-size': st.annot * (p.star ? (o.starSize || 1) : 1) }, p.star ? starAttrs(o, pal) : {}), te); ts.textContent = p.t; }); }
      if (!data.has(g)) {                                         // not tested: too few allelic reads
        const L0 = low(g), msg = o.ntNote != null ? o.ntNote : `too few allelic reads (${L0.median_reads} per clone)`;
        const fsz = Math.min(st.annot * 0.95, st.annot * 0.95 * (xR - xL - f * 0.4) / Math.max(1, textW(msg, st.annot * 0.95, fam)));   // shrunk to fit the row
        tip(T(s, xL + f * 0.2, ym + fsz * 0.35, msg, { 'font-size': fsz, 'font-style': 'italic', fill: pal.ink2 }), g + ': not tested',
          [['median allelic reads per clone', String(L0.median_reads)], ['clones with ≥ 10 allelic reads', L0.clones_with_10 + ' of ' + L0.n_clones], ['why', L0.reason]]);
        return;
      }
      const d = data.get(g);
      [['WT', y0 + rh * 0.3], ['Δ-5SE', y0 + rh * 0.7]].forEach(([gp, yy]) => {
        const col = gcol(gp), v = d.pts.filter(p => p.grp === gp && Number.isFinite(p.y));
        const sv = v.map(p => p.y).sort((a, b) => a - b);
        if (sv.length && o.boxes !== false) {
          const q1 = quantile(sv, .25), q2 = quantile(sv, .5), q3 = quantile(sv, .75), cl = u => Math.max(lo, Math.min(hi, u)), bh = rh * 0.26;
          S('rect', { x: x(cl(q1)), y: yy - bh / 2, width: Math.max(0.5, x(cl(q3)) - x(cl(q1))), height: bh, fill: ctx.groupColor(gp), 'fill-opacity': o.boxAlpha != null ? o.boxAlpha : 0.3, stroke: boxCol, 'stroke-width': 0.4 * st.lineW }, s);
          if (q2 >= lo && q2 <= hi) S('line', { x1: x(q2), x2: x(q2), y1: yy - bh / 2, y2: yy + bh / 2, stroke: boxCol, 'stroke-width': 0.7 * st.lineW }, s);
        }
        if (o.points !== false) v.forEach(p => {
          const py = yy + rh * 0.2 * (o.jitter != null ? o.jitter : 1) * (hash01(p.clone + g) - 0.5);
          const rows = [['gene', g], ['log2(129/CAST) vs ' + GL('WT'), p.y.toFixed(2)], ['129 / CAST reads', p.reads], ['group', GL(gp)]].concat(p.cn ? [['chr copy-number shift removed', p.cn]] : []);
          const el = p.y < lo ? tri(xL, py, -1, st.col(col)) : p.y > hi ? tri(xR, py, 1, st.col(col)) : mark(s, st.shape, x(p.y), py, f * 0.22 * st.ptSize, st.col(col), st);
          tip(el, p.clone, rows.concat(p.y < lo || p.y > hi ? [['note', 'beyond the axis: drawn at its edge']] : []), ctx.onClone && (() => ctx.onClone(p.clone)));
        });
      });
      const sd0 = d.stat;
      if (est && sd0 && Number.isFinite(sd0.lfc)) {                // the deletion's effect: DESeq2 log2FC (Δ-5SE vs WT) ± 1.96 SE
        const yy = y0 + rh * 0.7, a = sd0.lfc - 1.96 * (sd0.se || 0), b = sd0.lfc + 1.96 * (sd0.se || 0), cl = u => Math.max(lo, Math.min(hi, u));
        if (Number.isFinite(sd0.se) && b > lo && a < hi) S('line', { x1: x(cl(a)), x2: x(cl(b)), y1: yy, y2: yy, stroke: pal.ink, 'stroke-width': 1.1 * st.lineW }, s);
        let e;
        if (sd0.lfc < lo || sd0.lfc > hi) {
          const left = sd0.lfc < lo, val = Math.abs(sd0.lfc).toFixed(2); e = tri(left ? xL : xR, yy, left ? -1 : 1, pal.ink);
          if (!stats.get(g).text.some(p => p.t.includes(val)))       // the value, unless the significance column already gives it
            T(s, (left ? xL + f * 0.55 : xR - f * 0.55), yy - f * 0.45, (sd0.lfc < 0 ? '−' : '+') + val, { 'text-anchor': left ? 'start' : 'end', 'font-size': st.annot * 0.9, fill: pal.ink });
        } else e = mark(s, 'diamond', x(sd0.lfc), yy, f * 0.3, pal.ink, Object.assign({}, st, { ptAlpha: 1, ptStroke: false }));
        tip(e, g + ': effect of the deletion', [['log2FC, ' + GL('Δ-5SE') + ' vs ' + GL('WT'), sd0.lfc.toFixed(2)]].concat(Number.isFinite(sd0.se) ? [['95% CI', a.toFixed(2) + ' to ' + b.toFixed(2)]] : [], [['padj', fmtP(sd0.q)]]));
      }
    });
    if (lo < 0 && hi > 0) S('line', { x1: x(0), x2: x(0), y1: yT, y2: yB, stroke: pal.axis, 'stroke-width': 0.5, 'stroke-dasharray': '2 2' }, s);
    if (o.frame) S('rect', { x: xL, y: yT, width: xR - xL, height: yB - yT, fill: 'none', stroke: pal.ink, 'stroke-width': st.frameW }, s);
    axisX(s, x, yB, pal, st, { n: o.xTicks || Math.max(2, Math.min(6, Math.floor((xR - xL) / (st.tick * 3.2)))) });
    T(s, (xL + xR) / 2, yB + st.tickLen + st.tick * 1.2 + st.lab * 1.05, o.xlab || 'Allele-specific log2(FC)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    return s;
  }

  // 13 Nov 2026: the y scale (o.yMode 'row' per row of facets [the default], 'all' one for every gene, 'gene' its own axis for each; limits o.yMin/o.yMax, per gene o.geneY, o.ySym),
  // the facets' spacing (facetGapX/Y; with an axis on every facet a gutter keeps its numbers out of the facet before), the header (stripStyle box/fill/underline/plain),
  // the lines (facetFrame auto/box/lb/none, zeroDash, hgrid) and the boxes (boxStyle box/range/median, medianColor/Width, whiskerCap); o.look 'clean' presets a quieter style.
  const BOX_LOOKS = { classic: {}, clean: { stripStyle: 'fill', facetFrame: 'lb', zeroDash: true, italicGenes: true, boxStyle: 'range', pointLayout: 'swarm', boxAlpha: 0.22, boxWidth: 0.8, medianDark: true, medianWidth: 1.7 } };
  const TCRIT = [0, 12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045];
  const tcrit = df => df < 1 ? NaN : df <= 29 ? TCRIT[df] : df < 60 ? 2.0 : 1.96;
  // beeswarm: points keep their y, and move sideways the least that keeps them (diameter d, in px) apart; |dx| at most `lim`
  function swarmX(ys, d, lim) {
    const order = ys.map((y, i) => [y, i]).sort((a, b) => a[0] - b[0]), placed = [], out = new Array(ys.length).fill(0);
    order.forEach(([y, i]) => {
      let best = 0;
      for (let k = 0; k < 40; k++) {
        const cand = k === 0 ? [0] : [k * d * 0.5, -k * d * 0.5];
        const ok = cand.find(dx => placed.every(q => (q.dx - dx) ** 2 + (q.y - y) ** 2 >= d * d * 0.98));
        if (ok !== undefined) { best = ok; break; }
      }
      best = Math.max(-lim, Math.min(lim, best)); out[i] = best; placed.push({ dx: best, y });
    });
    return out;
  }
  function kde(v, lo, hi, n) {
    const m = v.reduce((a, b) => a + b, 0) / v.length, sd = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / Math.max(1, v.length - 1));
    const iq = quantile(v, .75) - quantile(v, .25), sg = Math.min(sd, iq / 1.34) || sd || 1, h = 0.9 * sg * Math.pow(v.length, -0.2) || 0.1;
    const out = []; for (let k = 0; k <= n; k++) { const x = lo + (hi - lo) * k / n; out.push([x, v.reduce((a, b) => a + Math.exp(-0.5 * ((x - b) / h) ** 2), 0) / (v.length * h * 2.5066)]); }
    return out;
  }
  const dashArr = (kind, w) => kind === 'dashed' ? '3 2' : kind === 'dotted' ? `${Math.max(0.4, w * 0.6).toFixed(2)} 2` : kind === 'dashdot' ? '4 2 0.8 2' : null;
  function shade(hex, k) {                // a darker shade of a #rgb / #rrggbb colour (k < 1 darkens)
    let h = String(hex || '').trim(); if (/^#[0-9a-f]{3}$/i.test(h)) h = '#' + h.slice(1).split('').map(c => c + c).join('');
    if (!/^#[0-9a-f]{6}$/i.test(h)) return hex;
    const c = [1, 3, 5].map(i => Math.max(0, Math.min(255, Math.round(parseInt(h.slice(i, i + 2), 16) * k))));
    return '#' + c.map(v => v.toString(16).padStart(2, '0')).join('');
  }
  // rectangle with rounded corners: rt = top corners, rb = bottom corners
  const rrPath = (x, y, w, h, rt, rb) => { rt = Math.min(rt, w / 2, h / 2); rb = Math.min(rb, w / 2, h / 2);
    return `M${x + rt},${y}H${x + w - rt}${rt ? `A${rt},${rt} 0 0 1 ${x + w},${y + rt}` : ''}V${y + h - rb}${rb ? `A${rb},${rb} 0 0 1 ${x + w - rb},${y + h}` : ''}H${x + rb}${rb ? `A${rb},${rb} 0 0 1 ${x},${y + h - rb}` : ''}V${y + rt}${rt ? `A${rt},${rt} 0 0 1 ${x + rt},${y}` : ''}Z`; };
  function aseBoxes(o, ctx) {
    if (o.view === 'rows') return aseRows(o, ctx);
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width;
    const Op = (k, d) => (o[k] !== undefined && o[k] !== null && o[k] !== '' ? o[k] : (BOX_LOOKS[o.look] && BOX_LOOKS[o.look][k] !== undefined ? BOX_LOOKS[o.look][k] : d));
    const fin = v => v != null && v !== '' && Number.isFinite(+v);
    const genes = (o.genes || []).filter(g => ctx.aseIndex(g) != null);
    if (!genes.length) return emptyPanel(W, 80, pal, f, 'No allele-specific data for the chosen genes');
    const ncol = Math.max(1, Math.min(o.ncol || 5, genes.length));
    const nrow = Math.ceil(genes.length / ncol);
    const ymode = o.yMode === 'all' || o.yMode === 'gene' || o.yMode === 'row' ? o.yMode : (o.sharedY === false ? 'gene' : 'row');
    const axisEvery = Op('axisAll', ymode === 'gene'), labelsAll = Op('labelsAll', ymode === 'gene');
    const top = topOf(o, st);
    const m = { l: ml(st, st.tick * 3.2 + st.lab * 1.6), r: f * 0.4, t: top, b: st.tick * 1.4 + f * 0.8 };
    const stripH = o.strips === false ? 0 : st.tick * 1.7 * (+Op('stripScale', 1) || 1), alignOn = fin(o.alignTop) && fin(o.alignBottom) && nrow === 1;
    const cellH = alignOn ? Math.max(20, o.alignBottom - o.alignTop) : (o.cellHeight || 150);
    if (alignOn) { m.t = Math.max(0, o.alignTop - stripH); if (fin(o.totalHeight)) m.b = Math.max(m.b, o.totalHeight - o.alignBottom); }       // the plot area sits exactly beside another panel's
    const gapX = fin(o.facetGapX) ? +o.facetGapX : (axisEvery && ncol > 1 ? st.tick * 3.2 + st.tickLen + 2 : (o.look === 'clean' ? f * 0.8 : 0));
    const cw = (W - m.l - m.r - gapX * (ncol - 1)) / ncol;
    // group names under the boxes: turned 45° when they do not fit side by side (e.g. "near-WT"), or as set
    const GL = g => ctx.groupLabel ? ctx.groupLabel(g) : g, fam = pal.font;
    const lws = ['WT', 'Δ-5SE'].map(g => textW(GL(g), st.tick, fam)), lw = Math.max(...lws);
    // automatic only with a renamed group: the default "WT  Δ-5SE" keeps the look of the saved figures
    const rot = o.xLabelRot === '45' || (o.xLabelRot !== '0' && GL('WT') !== 'WT' && (lws[0] + lws[1]) / 2 + f * 0.3 > cw * 0.4);
    if (rot) m.b = st.tick * 0.9 + lw * 0.72 + st.tick * 0.6;
    const gapY = fin(o.facetGapY) ? +o.facetGapY : (labelsAll && nrow > 1 ? (rot ? m.b : st.tick * 1.9) + f * 0.4 : f * 0.8);
    const H = m.t + nrow * (stripH + cellH) + (nrow - 1) * gapY + m.b;
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const data = genes.map(g => ctx.aseBoxData(g));          // {pts:[{clone,grp,y}], stat:{lfc,q}}
    const all = data.flatMap(d => d.pts.map(p => p.y));
    const rangeOf = arr => { let [lo, hi] = extent(arr); const pad = (hi - lo) * 0.12 || 0.5; return [lo - pad, hi + pad * 2.2]; };
    const shared = rangeOf(all);
    const rowDom = []; for (let r = 0; r < nrow; r++) rowDom[r] = rangeOf(genes.flatMap((g, i) => (Math.floor(i / ncol) === r ? data[i].pts.map(p => p.y) : [])));
    const limit = (d, gname) => { let [a0, b0] = d; const gy = (o.geneY || {})[gname] || {};
      if (Op('ySym', false)) { const mx = Math.max(Math.abs(a0), Math.abs(b0)); a0 = -mx; b0 = mx; }
      if (fin(o.yMin)) a0 = +o.yMin; if (fin(o.yMax)) b0 = +o.yMax;
      if (fin(gy.min)) a0 = +gy.min; if (fin(gy.max)) b0 = +gy.max;
      return b0 > a0 ? [a0, b0] : [a0, a0 + 1]; };
    const boxCol = o.boxLineColor || '#9a9a9a';
    const ss = Op('stripStyle', 'box'), fr = Op('facetFrame', 'auto'), frameBox = fr === 'box' || (fr === 'auto' && st.frameW > 0), frW = st.frameW > 0 ? st.frameW : 0.6;
    const bstyle = Op('boxStyle', 'box'), zeroDash = Op('zeroDash', false), medianCol = Op('medianColor', Op('medianDark', false) ? pal.ink : boxCol);
    genes.forEach((gname, i) => {
      const r = Math.floor(i / ncol), c = i % ncol;
      const x0 = m.l + c * (cw + gapX), y0 = m.t + r * (stripH + cellH + gapY);
      const dom = limit(ymode === 'gene' ? rangeOf(data[i].pts.map(p => p.y)) : ymode === 'row' ? rowDom[r] : shared, gname);
      const y = lin(dom[0], dom[1], y0 + stripH + cellH, y0 + stripH);
      const sd0 = data[i].stat;
      const sl = o.showStats !== false && sd0 ? statLines(sd0.q, sd0.lfc, o, ctx.alpha, { lfcMode: o.alwaysLfc ? 'always' : 'sig' }) : null;
      const pos = o.statPos === 'strip' && !stripH ? 'top' : (o.statPos || 'top');
      const bold = sl && sl.sig && o.sigBold !== false ? 700 : 400;
      if (stripH) {
        const sx = Op('stripAlign', 'middle') === 'start' ? x0 + f * 0.4 : x0 + cw / 2;
        if (ss === 'box' || ss === 'fill') {
          const fillCol = Op('stripFillColor', ss === 'box' ? (o.stripFill || '#ffffff') : '#eceff3'), outl = Op('stripOutline', ss === 'box' ? 'ink' : 'none');
          const oc = outl === 'ink' ? pal.ink : outl === 'darker' ? shade(fillCol, 0.68) : outl === 'custom' ? Op('stripOutlineColor', '#555555') : 'none';
          const ow = fin(o.stripOutlineW) ? +o.stripOutlineW : (ss === 'box' ? st.frameW * 1.15 : 0.7), rad = Math.max(0, +Op('stripRadius', 0) || 0), all = Op('stripCorners', 'top') === 'all';
          if (rad > 0) S('path', { d: rrPath(x0, y0, cw, stripH, rad, all ? rad : 0), fill: fillCol, stroke: oc, 'stroke-width': oc === 'none' ? null : ow, 'data-el': 'box:strip' }, s);
          else S('rect', { x: x0, y: y0, width: cw, height: stripH, fill: fillCol, stroke: oc, 'stroke-width': oc === 'none' ? null : ow, 'data-el': 'box:strip' }, s);
        }
        else if (ss === 'underline') S('line', { x1: x0, x2: x0 + cw, y1: y0 + stripH, y2: y0 + stripH, stroke: pal.ink, 'stroke-width': frW, 'data-el': 'box:strip' }, s);
        const gt = T(s, sx, y0 + stripH * 0.7, gname, { 'text-anchor': Op('stripAlign', 'middle') === 'start' ? 'start' : 'middle', 'font-size': st.tick, fill: pal.ink, 'font-style': Op('italicGenes', false) ? 'italic' : null, 'data-el': 'box:strip' });
        if (pos === 'strip' && sl && sl.lines.length) {             // the statistics join the gene name, on one line
          let ls = sl.lines;
          if (textW(gname + '  ' + ls.map(l => l.map(p => p.t).join('')).join(', '), st.tick, fam) > cw * 0.96) ls = [ls[ls.length - 1].slice(-1)];   // too narrow for the numbers: keep the significance mark
          const flat = [{ t: '  ' }].concat(...ls.map((l, k) => k ? [{ t: ', ' }].concat(l) : l));
          flat.forEach(p => { const ts = S('tspan', Object.assign({ 'font-size': st.annot * (p.star ? (o.starSize || 1) : 1), 'font-style': 'normal', 'font-weight': bold },
            p.star ? starAttrs(o, pal) : {}), gt); ts.textContent = p.t; });
        }
      }
      {
        const fc = Op('frameColor', pal.ink), fw = fin(o.frameW) ? +o.frameW : (st.frameW > 0 ? st.frameW : frW), fd = dashArr(Op('frameDash', 'solid'), fw), frad = Math.max(0, +Op('frameRadius', 0) || 0);
        const fa = { 'data-el': 'box:frame', fill: 'none', stroke: fc, 'stroke-width': fw, 'stroke-dasharray': fd, 'stroke-linecap': Op('frameDash', 'solid') === 'dotted' ? 'round' : null };
        if (frameBox || fr === 'box') {
          if (frad > 0) S('path', { d: rrPath(x0, y0 + stripH, cw, cellH, stripH ? 0 : frad, frad), ...fa }, s);
          else S('rect', Object.assign({ x: x0, y: y0 + stripH, width: cw, height: cellH }, fa), s);
        } else if (fr === 'lb') S('path', Object.assign({ d: `M${x0},${y0 + stripH}V${y0 + stripH + cellH}H${x0 + cw}` }, fa), s);
      }
      if (Op('hgrid', false)) ticks(dom[0], dom[1], Op('yTicks', 4)).forEach(v => { if (v > dom[0] && v < dom[1]) S('line', { x1: x0, x2: x0 + cw, y1: y(v), y2: y(v), stroke: pal.grid, 'stroke-width': 0.4 }, s); });
      if (o.zero !== false && y.domain[0] < 0 && y.domain[1] > 0) {
        const zs = Op('zeroStyle', zeroDash ? 'dashed' : 'solid'), zw = fin(o.zeroW) ? +o.zeroW : (zs !== 'solid' ? 0.7 : 0.6);
        S('line', { x1: x0, x2: x0 + cw, y1: y(0), y2: y(0), stroke: Op('zeroColor', zs !== 'solid' ? pal.axis : pal.grid), 'stroke-width': zw, 'stroke-dasharray': dashArr(zs, zw),
          'stroke-linecap': zs === 'dotted' ? 'round' : null, 'stroke-opacity': fin(o.zeroAlpha) && +o.zeroAlpha < 1 ? +o.zeroAlpha : null, 'data-el': 'box:zero' }, s);
      }
      if (c === 0 || axisEvery) axisY(s, y, x0, pal, st, { n: Op('yTicks', 4), line: false });
      ['WT', 'Δ-5SE'].forEach((gp, j) => {
        const cx = x0 + cw * (0.3 + 0.4 * j);
        const v = data[i].pts.filter(p => p.grp === gp).map(p => p.y).filter(Number.isFinite).sort((a, b) => a - b);
        const col = ctx.groupColor(gp);
        if (v.length && o.boxes !== false) {
          const q1 = quantile(v, .25), q2 = quantile(v, .5), q3 = quantile(v, .75), iqr = q3 - q1;
          const lo = v.find(x => x >= q1 - 1.5 * iqr), hi = [...v].reverse().find(x => x <= q3 + 1.5 * iqr);
          const bw = cw * 0.26 * (o.boxWidth != null && o.boxWidth !== '' ? o.boxWidth : Op('boxWidth', 1)), mw = (+Op('medianWidth', 1) || 1) * 0.6 * st.lineW;
          if (bstyle === 'meanci' || bstyle === 'violin') {
            const mean = v.reduce((a, b) => a + b, 0) / v.length, sx = Math.sqrt(v.reduce((a, b) => a + (b - mean) ** 2, 0) / Math.max(1, v.length - 1));
            if (bstyle === 'violin' && v.length >= 5) {
              const dens = kde(v, v[0], v[v.length - 1], 40), mx = Math.max(...dens.map(d => d[1])) || 1, wv = cw * 0.17;
              S('path', { 'data-el': 'box:spread', d: 'M' + cx.toFixed(2) + ',' + y(dens[0][0]).toFixed(2) + dens.map(d => 'L' + (cx + wv * d[1] / mx).toFixed(2) + ',' + y(d[0]).toFixed(2)).join('') + 'L' + cx.toFixed(2) + ',' + y(dens[dens.length - 1][0]).toFixed(2) + 'Z',
                fill: col, 'fill-opacity': Op('boxAlpha', 0.3) + 0.1, stroke: col, 'stroke-width': 0.5 }, s);
              S('line', { 'data-el': 'box:spread', x1: cx - bw * 0.3, x2: cx + bw * 0.3, y1: y(q2), y2: y(q2), stroke: medianCol, 'stroke-width': mw * 1.6 }, s);
            } else if (bstyle === 'meanci' && v.length >= 2) {
              const hw = tcrit(v.length - 1) * sx / Math.sqrt(v.length), bx = cx + cw * 0.12;
              S('line', { 'data-el': 'box:spread', x1: bx, x2: bx, y1: y(mean - hw), y2: y(mean + hw), stroke: medianCol, 'stroke-width': mw * 1.3 }, s);
              S('line', { 'data-el': 'box:spread', x1: bx - bw * 0.12, x2: bx + bw * 0.12, y1: y(mean - hw), y2: y(mean - hw), stroke: medianCol, 'stroke-width': mw * 1.3 }, s);
              S('line', { 'data-el': 'box:spread', x1: bx - bw * 0.12, x2: bx + bw * 0.12, y1: y(mean + hw), y2: y(mean + hw), stroke: medianCol, 'stroke-width': mw * 1.3 }, s);
              S('circle', { 'data-el': 'box:spread', cx: bx, cy: y(mean), r: Math.max(2.2, f * 0.3), fill: col, stroke: medianCol, 'stroke-width': 1 }, s);
            } else S('line', { 'data-el': 'box:spread', x1: cx - bw / 2, x2: cx + bw / 2, y1: y(q2), y2: y(q2), stroke: medianCol, 'stroke-width': mw * 1.6 }, s);
          } else if (bstyle === 'median') S('line', { 'data-el': 'box:spread', x1: cx - bw / 2, x2: cx + bw / 2, y1: y(q2), y2: y(q2), stroke: medianCol, 'stroke-width': mw * 2 }, s);
          else if (bstyle === 'range') {
            S('line', { 'data-el': 'box:spread', x1: cx, x2: cx, y1: y(q1), y2: y(q3), stroke: col, 'stroke-width': Math.max(2, bw * 0.45), 'stroke-opacity': 0.5, 'stroke-linecap': 'round' }, s);
            S('line', { 'data-el': 'box:spread', x1: cx - bw / 2, x2: cx + bw / 2, y1: y(q2), y2: y(q2), stroke: medianCol, 'stroke-width': mw * 1.6 }, s);
          } else {
            S('path', { 'data-el': 'box:spread', d: `M${cx},${y(lo)}V${y(q1)}M${cx},${y(q3)}V${y(hi)}`, stroke: boxCol, 'stroke-width': 0.4 * st.lineW }, s);
            if (Op('whiskerCap', false)) S('path', { 'data-el': 'box:spread', d: `M${cx - bw * 0.25},${y(lo)}H${cx + bw * 0.25}M${cx - bw * 0.25},${y(hi)}H${cx + bw * 0.25}`, stroke: boxCol, 'stroke-width': 0.4 * st.lineW }, s);
            S('rect', { 'data-el': 'box:spread', x: cx - bw / 2, y: y(q3), width: bw, height: Math.max(0.5, y(q1) - y(q3)), fill: col, 'fill-opacity': Op('boxAlpha', 0.3),
                        stroke: boxCol, 'stroke-width': 0.4 * st.lineW }, s);
            S('line', { 'data-el': 'box:spread', x1: cx - bw / 2, x2: cx + bw / 2, y1: y(q2), y2: y(q2), stroke: medianCol, 'stroke-width': mw }, s);
          }
        }
        if (o.points !== false) {
          const gp0 = data[i].pts.filter(q => q.grp === gp && Number.isFinite(q.y)), shift = bstyle === 'meanci' ? -cw * 0.05 : bstyle === 'violin' && v.length >= 5 ? -cw * 0.07 : 0, rad = f * 0.24 * st.ptSize;
          const sw = Op('pointLayout', 'jitter') === 'swarm' ? swarmX(gp0.map(q => y(q.y)), rad * 2.15, cw * 0.2 * (o.jitter != null ? o.jitter : 1)) : null;
          gp0.forEach((p, pi) => {
          const px = cx + shift + (sw ? sw[pi] : cw * 0.2 * (o.jitter != null ? o.jitter : 1) * (hash01(p.clone + gname) - 0.5));
          tip(mark(s, st.shape, px, y(p.y), rad, st.col(col), st, Object.assign({ 'data-el': 'box:spread' }, Op('pointHalo', false) ? { stroke: '#ffffff', 'stroke-width': 0.8 } : null)),
            p.clone, [['gene', gname], ['log2(129/CAST) vs ' + GL('WT'), p.y.toFixed(2)], ['129 / CAST reads', p.reads], ['group', GL(gp)]].concat(p.cn ? [['chr copy-number shift removed', p.cn]] : []),
            ctx.onClone && (() => ctx.onClone(p.clone)));
          });
        }
        if (r === nrow - 1 || labelsAll) {
          if (rot) { const ly = y0 + stripH + cellH + st.tick * 0.9;
            T(s, cx + st.tick * 0.25, ly, GL(gp), { 'text-anchor': 'end', 'font-size': st.tick, fill: pal.ink, transform: `rotate(-45 ${(cx + st.tick * 0.25).toFixed(2)} ${ly.toFixed(2)})` }); }
          else T(s, cx, y0 + stripH + cellH + st.tick * 1.25, GL(gp), { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink });
        }
      });
      if (sl && sl.lines.length && pos !== 'strip') {
        const at = { 'text-anchor': 'middle', 'font-size': st.annot * 0.95, fill: pal.ink, 'font-weight': bold }, lh = st.annot * 1.15;
        const floorY = y0 + stripH + st.annot * 1.15 + (sl.lines.length - 1) * lh + 4;      // the block never reaches into the header
        if (pos === 'corner') statBlock(s, x0 + f * 0.35, y0 + stripH + st.annot * 1.3 + (sl.lines.length - 1) * lh, sl.lines, Object.assign(at, { 'text-anchor': 'start' }), o, pal, lh, -1);
        else {
          const yTop = Math.max(...data[i].pts.map(p => p.y).filter(Number.isFinite));
          statBlock(s, x0 + cw / 2, Math.max(floorY, y(Math.min(yTop, dom[1])) - f * 0.7), sl.lines, at, o, pal, lh, -1);
        }
      }
    });
    yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || 'Allele-specific log2(FC)', st, pal);
    return s;
  }

  // Empty space kept for a panel that is still to come. The dashed outline and note show while editing;
  // the export leaves the space blank unless exportOutline is set.
  function blankPanel(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx), W = ctx.width, H = Math.max(8, (+o.heightMM || 40) * 96 / 25.4);
    const s = svgRoot(W, H, pal);
    if (ctx.interactive || o.exportOutline) {
      S('rect', { x: 0.5, y: 0.5, width: W - 1, height: H - 1, fill: 'none', stroke: o.outlineColor || '#9aa6b2', 'stroke-width': 0.8, 'stroke-dasharray': '4 3' }, s);
      const t = o.text != null ? o.text : 'Space for a panel';
      if (t) T(s, W / 2, H / 2 + st.F * 0.35, t, { 'text-anchor': 'middle', 'font-size': st.F, fill: '#8a96a3' });
    }
    panelLabel(s, o.label, st, pal);
    return s;
  }
  function emptyPanel(W, H, pal, f, msg) {
    const s = svgRoot(W, H, pal);
    T(s, W / 2, H / 2, msg, { 'text-anchor': 'middle', 'font-size': f, fill: pal.muted });
    return s;
  }

  // ======================================================================
  // Panel D: effect of each re-integration along the locus
  // ======================================================================
  // Figure 6D. o.columns (lists of genes, two or more): the tracks in columns side by side, each with its own gene models, CBS, ChIP and
  // x-axis; tracks in the same row share one y-range (o.sharedY, default), so the y-axis, the CBS label and the ChIP scale are drawn once, on
  // the left. o.modelsMatch: the gene-model track shows only the genes of the tracks below it. o.trackStyle 'lollipop': each clone as a stem
  // from 0 with a dot, coloured when significantly up (o.lolliSig 'any': significant either way), grey otherwise; no connecting line.
  function locusTracks(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width;
    const L = ctx.D.locus;
    const x0 = (o.start != null ? o.start : ctx.D.meta.window[0]), x1 = (o.end != null ? o.end : ctx.D.meta.window[1]);
    const EXPR = ctx.D.expr_tracks || {};                   // genes shown in TPM (silent in every control)
    const okGene = g => g === 'GFP' || ctx.aseIndex(g) != null || EXPR[g];
    const colsIn = Array.isArray(o.columns) ? o.columns.map(c => (Array.isArray(c) ? c : []).filter(okGene)).filter(c => c.length) : [];
    const multi = colsIn.length > 1;
    const COLS = multi ? colsIn : [(o.genes || []).filter(okGene)];
    const genes = COLS[0];
    if (!genes.length) return emptyPanel(W, 80, pal, f, 'Choose at least one gene with allele-specific data');
    const gOpt = g => (o.geneOpts && o.geneOpts[g]) || {};
    const m = { l: ml(st, st.tick * 3.4 + st.lab * 1.6), r: f * 0.6 };
    const top0 = topOf(o, st);
    const shared = multi && o.sharedY !== false;
    const gapC = multi ? (o.colGap != null ? +o.colGap : shared ? f * 1.2 : st.tick * 3.4) : 0;
    const colW = (W - m.l - m.r - gapC * (COLS.length - 1)) / COLS.length;
    const colL = k => m.l + k * (colW + gapC), colR = k => multi ? colL(k) + colW : W - m.r;
    const XS = COLS.map((_, k) => lin(x0, x1, colL(k), colR(k)));
    let K = 0, x = XS[0], XL = colL(0), XR = colR(0), clip = null;
    const lolli = o.trackStyle === 'lollipop', lolliGrey = o.lolliGrey || '#b3b3b3';
    // which clones are coloured: lollipops always (o.lolliSig); joined points when o.pointSig is 'up' (significantly up) or 'any' (significantly up or down), the rest grey.
    // o.sigShade: the colour then follows the level of significance, full for *** (q < 0.001), 70% for ** (< 0.01), 45% for * (< alpha), mixed with the grey.
    const sigSel = lolli ? (o.lolliSig === 'any' ? 'any' : 'up') : (o.pointSig === 'up' || o.pointSig === 'any' ? o.pointSig : 'off'), colorSig = sigSel !== 'off';
    const hexRgb = h => { h = String(h || '').trim(); if (/^#[0-9a-f]{3}$/i.test(h)) h = '#' + h.slice(1).split('').map(c => c + c).join(''); return /^#[0-9a-f]{6}$/i.test(h) ? [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16)) : null; };
    const mixTo = (c, t) => { const a = hexRgb(c), b = hexRgb(lolliGrey); if (!a || !b) return c; return '#' + a.map((v, i) => Math.round(v * t + b[i] * (1 - t)).toString(16).padStart(2, '0')).join(''); };
    const lolliCol = (col, q, v) => {
      if (!(Number.isFinite(q) && q < ctx.alpha && (sigSel === 'any' || v > 0))) return lolliGrey;
      return o.sigShade ? mixTo(col, q < 0.001 ? 1 : q < 0.01 ? 0.62 : 0.36) : col;
    };
    // gene models: one row when the labels fit, more only when needed (the same height in every column)
    const models = COLS.map((cg, k) => o.geneTrack ? L.genes.filter(gn => gn.type === 'protein_coding' && gn.end > x0 && gn.start < x1 && (!o.modelsMatch || cg.includes(gn.gene))).sort((a, b) => a.start - b.start) : []);
    const mLab = gn => gn.strand === '+' ? gn.gene + ' →' : '← ' + gn.gene, mFs = st.annot * 1.05, mW = gn => mLab(gn).length * mFs * 0.6;
    const packs = COLS.map((cg, k) => o.geneTrack ? packRows(models[k].map(gn => ({ a: XS[k](Math.max(gn.start, x0)), b: XS[k](Math.min(gn.end, x1)), w: mW(gn),
      c: (XS[k](Math.max(gn.start, x0)) + XS[k](Math.min(gn.end, x1))) / 2, pri: cg.includes(gn.gene) ? 1 : 0 })), o.geneRows || 3, f * 0.4, [colL(k), colR(k)]) : null);
    const gtH = o.geneTrack ? (o.geneTrackHeight || Math.max(...packs.map(p => p.rows)) * f * 2.1 + f * 0.2) : 0;
    const trackH = o.trackHeight || 74, nRows = Math.max(...COLS.map(c => c.length));
    const cbsH = o.cbs ? f * 1.25 * (o.cbsSize || 1) + 2 : 0;
    const chips = (o.chip || []).filter(k => L.chip && L.chip[k]);
    const axH = st.tick * 1.6 + st.lab * 1.5;
    // the elements, top to bottom: o.trackOrder sets the order; the switches (geneTrack, cbs, chip, xAxis) which ones are shown
    const els = LOCUS_ELEMENTS(o, L).filter(k => k === 'tracks' || (k === 'models' && o.geneTrack) || (k === 'cbs' && o.cbs && L.motifs) ||
      (k === 'axis' && o.xAxis !== false) || (k.startsWith('chip:') && chips.includes(k.slice(5))));
    const elH = k => k === 'models' ? gtH : k === 'tracks' ? nRows * trackH : k === 'cbs' ? cbsH : k === 'axis' ? axH : (o.chipHeight || 34);
    const H = top0 + els.reduce((a, k) => a + elH(k), 0) + (o.xAxis === false || els[els.length - 1] !== 'axis' ? f * 0.4 : 0);
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const clipBase = 'c' + Math.random().toString(36).slice(2, 8);
    const CLIPS = COLS.map((_, k) => { const id = k ? clipBase + 'k' + k : clipBase;
      const cp = S('clipPath', { id }, k ? s.querySelector('defs') : S('defs', null, s));
      S('rect', { x: colL(k), y: 0, width: colR(k) - colL(k), height: H }, cp); return id; });
    const useCol = k => { K = k; x = XS[k]; XL = colL(k); XR = colR(k); clip = CLIPS[k]; };
    useCol(0);
    const allClones = ctx.D.clones.filter(c => c.pos != null && c.chr === 'chr6' && c.pos >= x0 && c.pos <= x1 && !(o.exclude || []).includes(c.clone));
    // y-range of a log2FC track (as given per gene, or from its points), and one range per row when the columns share it
    const lfcCache = new Map();
    function lfcRange(gname) {
      if (lfcCache.has(gname)) return lfcCache.get(gname);
      const go = gOpt(gname), pts = ctx.cloneEffects(gname, allClones, { shrunk: !!o.shrunk });    // [{clone,x,lfc,se,q}]; o.shrunk: apeglm log2FC (not GFP)
      const [lo, hi] = extent(pts.map(p => p.lfc));
      const mr = o.minRange || [-1, 2];
      let d0 = Math.min(mr[0], lo), d1 = Math.max(mr[1], hi);
      if (!Number.isFinite(d0)) d0 = mr[0]; if (!Number.isFinite(d1)) d1 = mr[1];
      const pad = (d1 - d0) * 0.12;
      d0 -= pad; d1 += pad * 1.6;
      if (Number.isFinite(go.min)) d0 = go.min;                // per-gene y-range, used as given
      if (Number.isFinite(go.max)) d1 = go.max;
      if (!(d1 > d0)) d1 = d0 + 1;
      const r = { pts, d0, d1 }; lfcCache.set(gname, r); return r;
    }
    const isLfc = g => !(EXPR[g] && ctx.aseIndex(g) == null);
    const rowRange = [];
    if (shared) for (let i = 0; i < nRows; i++) {
      const rs = COLS.map(c => c[i]).filter(g => g && isLfc(g)).map(lfcRange);
      if (rs.length) rowRange[i] = [Math.min(...rs.map(r => r.d0)), Math.max(...rs.map(r => r.d1))];
    }
    // the column whose track carries a row's y-axis: the leftmost log2FC track of the row
    const axisCol = i => { for (let k = 0; k < COLS.length; k++) if (COLS[k][i] && isLfc(COLS[k][i])) return k; return 0; };
    let yCur = top0, tracksTop = top0;
    els.forEach(el => {
      const y00 = yCur;
      COLS.forEach((cg, k) => { useCol(k); yCur = y00; drawEl(el, cg); });
      yCur = y00 + elH(el);
    });
    function drawEl(el, cg) { switch (el) {
    case 'models': {
      const g = S('g', { 'clip-path': `url(#${clip})` }, s);
      const gcol = o.modelColor || pal.gene, pack = packs[K], rh = (gtH - f * 0.2) / pack.rows;
      models[K].forEach((gn, i) => {
        const pl = pack.place[i], yy = yCur + rh * (pl.row + 0.75);
        S('line', { x1: x(Math.max(gn.start, x0)), x2: x(Math.min(gn.end, x1)), y1: yy, y2: yy, stroke: gcol, 'stroke-width': 0.6 }, g);
        (gn.exons || []).forEach(e => S('rect', { x: x(e[0]), y: yy - f * 0.35, width: Math.max(0.8, x(e[1]) - x(e[0])), height: f * 0.7, fill: gcol }, g));
        if (pl.label) T(g, pl.lc, yy - f * 0.6, mLab(gn), { 'text-anchor': 'middle', 'font-size': mFs, fill: pal.ink, 'font-style': o.italicGenes ? 'italic' : null });
        else tip(S('rect', { x: x(Math.max(gn.start, x0)), y: yy - f * 0.4, width: Math.max(2, x(Math.min(gn.end, x1)) - x(Math.max(gn.start, x0))), height: f * 0.8, fill: 'transparent' }, g), gn.gene, []);
      });
      yCur += gtH; break;
    }
    case 'tracks': {
    tracksTop = yCur;
    const shadeGrey = o.boxColor === 'grey';
    cg.forEach((gname, gi) => {
      const go = gOpt(gname), col = ctx.geneColor(gname);
      const box = gname === 'GFP' ? L.gfp : L.genes.find(q => q.gene === gname);
      const yt = yCur, yb = yCur + trackH;
      const tc = clip + '_' + gi;                                // each track clips its own points
      S('rect', { x: XL, y: yt, width: XR - XL, height: trackH }, S('clipPath', { id: tc }, s.querySelector('defs')));
      const ownRange = Number.isFinite(go.min) || Number.isFinite(go.max);       // a hand-set range clips to the track; otherwise stars may overhang
      const g = S('g', { 'clip-path': `url(#${ownRange ? tc : clip})` }, s);
      if (box && o.boxes !== false)                          // gene body shading, in the gene's colour unless set to grey
        S('rect', { x: x(box.start), y: yt, width: Math.max(1, x(box.end) - x(box.start)), height: trackH,
                    fill: shadeGrey ? (o.boxFill || pal.box) : col, 'fill-opacity': o.boxAlpha != null ? o.boxAlpha : (shadeGrey ? 0.55 : 0.18) }, g);
      if (!isLfc(gname)) { exprTrack(gname, go, col, box, g, yt, yb); yCur = yb; return; }
      const R = lfcRange(gname), pts = R.pts;
      const d0 = shared && rowRange[gi] ? rowRange[gi][0] : R.d0, d1 = shared && rowRange[gi] ? rowRange[gi][1] : R.d1;
      const y = lin(d0, d1, yb, yt);
      if (box && o.tssLine !== false) S('line', { x1: x(box.tss), x2: x(box.tss), y1: yt, y2: yb, stroke: pal.ink, 'stroke-width': 0.5 }, g);
      if (o.zeroLine !== false && d0 < 0 && d1 > 0) S('line', { x1: XL, x2: XR, y1: y(0), y2: y(0), stroke: pal.axis, 'stroke-width': 0.5 }, g);
      if (box && o.tssMark !== false) S('rect', { x: x(box.tss) - f * 0.28, y: y(0) - f * 0.28, width: f * 0.56, height: f * 0.56, fill: pal.ink }, g);
      const ps = pts.filter(p => Number.isFinite(p.lfc)).sort((a, b) => a.x - b.x);
      const lc = o.lineColor || col;
      if (ps.length > 1 && !lolli) {
        const dPath = 'M' + ps.map(p => `${x(p.x).toFixed(2)},${y(p.lfc).toFixed(2)}`).join('L');
        if (o.lineGlow !== false && o.lines !== false) S('path', { d: dPath, fill: 'none', stroke: lc, 'stroke-width': f * 0.55 * st.lineW, 'stroke-opacity': 0.13, 'stroke-linejoin': 'round' }, g);
        if (o.lines !== false) S('path', { d: dPath, fill: 'none', stroke: lc, 'stroke-width': 0.7 * st.lineW, 'stroke-opacity': o.lineAlpha != null ? o.lineAlpha : 0.45, 'stroke-linejoin': 'round' }, g);
      }
      if (o.errorBars) ps.forEach(p => { if (Number.isFinite(p.se)) S('line', { x1: x(p.x), x2: x(p.x), y1: y(p.lfc - p.se), y2: y(p.lfc + p.se), stroke: lc, 'stroke-width': 0.7 * st.lineW }, g); });
      const y0v = Math.max(d0, Math.min(d1, 0));
      // lollipops: grey ones first, so the coloured ones lie on top
      const order = colorSig ? ps.slice().sort((a, b) => (lolliCol(col, a.q, a.lfc) === lolliGrey ? 0 : 1) - (lolliCol(col, b.q, b.lfc) === lolliGrey ? 0 : 1)) : ps;
      order.forEach(p => {
        const hl = ctx.highlight && ctx.highlight === p.clone, pc = colorSig ? lolliCol(col, p.q, p.lfc) : col;
        if (lolli) S('line', { x1: x(p.x), x2: x(p.x), y1: y(y0v), y2: y(p.lfc), stroke: pc, 'stroke-width': (o.stemW || 1) * st.lineW }, g);
        const el = mark(g, st.shape, x(p.x), y(p.lfc), f * (hl ? 0.5 : 0.36) * st.ptSize, colorSig ? pc : st.col(col), st, hl ? { stroke: pal.ink, 'stroke-width': 1.2 } : null);
        tip(el, p.clone, [['gene', gname], [Number.isFinite(p.mle) ? 'log2FC vs Δ-5SE, shrunken' : 'log2FC vs Δ-5SE', p.lfc.toFixed(2) + (Number.isFinite(p.se) ? ' ± ' + p.se.toFixed(2) : '')]]
                    .concat(Number.isFinite(p.mle) ? [['log2FC, not shrunken', p.mle.toFixed(2) + (Number.isFinite(p.mleSe) ? ' ± ' + p.mleSe.toFixed(2) : '')]] : [],
                            o.shrunk && gname === 'GFP' ? [['note', 'GFP: total counts, no shrunken estimate']] : [])
                    .concat([['padj', fmtP(p.q)], ['site', 'chr6:' + p.x.toLocaleString('en-US')]], p.cn ? [['chr6 copy-number shift removed', p.cn]] : []),
          ctx.onClone && (() => ctx.onClone(p.clone)));
        const sr = o.stars !== false ? stars(p.q, ctx.alpha) : '';
        if (sr) T(g, x(p.x), y(p.lfc) - f * 0.55 * st.ptSize, sr, Object.assign({ 'text-anchor': 'middle', 'font-size': st.annot * 1.1 * (o.starSize || 1), fill: pal.ink }, starAttrs(o, pal)));
        if (o.cloneLabels) T(g, x(p.x) + f * 0.5, y(p.lfc) + f * 0.3, p.clone, { 'font-size': st.annot * 0.9, fill: pal.ink2 });
      });
      if (o.trackLabels !== false) trackName(g, box, gname, col, yb);
      if (st.frameW > 0) S('rect', { x: XL, y: yt, width: XR - XL, height: trackH, fill: 'none', stroke: pal.ink, 'stroke-width': st.frameW * 0.83 }, s);
      if (go.axis !== false && (!shared || axisCol(gi) === K)) {                 // per gene: the axis numbers can be switched off; shared: once per row
        const tk = ticks(d0, d1, 3).filter(v => v >= d0 && v <= d1);
        axisY(s, y, XL, pal, st, { ticks: Object.assign(tk, { step: ticks(d0, d1, 3).step }), line: false });
      }
      yCur = yb;
    });
    break;
    }
    case 'cbs': drawCbs(); break;
    case 'axis': drawAxisX(); break;
    default: drawChip(el.slice(5));
    } }
    // gene name at the bottom of its track, next to the TSS on the downstream side; flipped to the other side when it would leave the panel
    function trackName(g, box, name, col, yb) {
      const la = { 'font-size': (o.trackLabelPt ? o.trackLabelPt * PT : f * 1.05), 'font-weight': 700, fill: col, 'font-style': o.italicGenes ? 'italic' : null };
      if (box && x(box.tss) > XL && x(box.tss) < XR) {
        const w = name.length * la['font-size'] * 0.62, t = x(box.tss);
        let right = box.strand !== '+';
        if (right && t + f * 0.4 + w > XR) right = false; else if (!right && t - f * 0.4 - w < XL) right = true;
        T(g, t + (right ? f * 0.4 : -f * 0.4), yb - f * 0.35, name,
          Object.assign(la, { 'text-anchor': right ? 'start' : 'end', stroke: pal.bg, 'stroke-width': 2.2, 'paint-order': 'stroke' }));
      } else T(g, XL + f * 0.4, yb - f * 0.35, name, la);
    }
    // A gene silent in every Δ-5SE control has no finite fold-change: its track shows expression (TPM) per clone,
    // as in fig3_plots.R::plot_expression_track - lollipops where detected, ticks and "n.d." where not.
    function exprTrack(gname, go, col, box, g, yt, yb) {
      const E = EXPR[gname], inWin = new Map(allClones.map(c => [c.clone, c]));
      const rows = E.clone.map((cl, i) => ({ clone: cl, x: inWin.has(cl) ? inWin.get(cl).pos : null, reads: E.reads[i], tpm: E.tpm[i], p: E.p ? E.p[i] : null }))
        .filter(r => r.x != null);
      const det = rows.filter(r => r.reads > 0), nd = rows.filter(r => !(r.reads > 0)).sort((a, b) => a.x - b.x);
      const d0 = Number.isFinite(go.min) ? go.min : 0;
      let d1 = Number.isFinite(go.max) ? go.max : (det.length ? Math.max(...det.map(r => r.tpm)) * 1.5 : 1);
      if (!(d1 > d0)) d1 = d0 + 1;
      const y = lin(d0, d1, yb, yt), tickH = (yb - yt) * 0.07;
      if (box && o.tssLine !== false) S('line', { x1: x(box.tss), x2: x(box.tss), y1: yt, y2: yb, stroke: pal.ink, 'stroke-width': 0.5 }, g);
      if (o.zeroLine !== false) S('line', { x1: XL, x2: XR, y1: y(0), y2: y(0), stroke: pal.axis, 'stroke-width': 0.5 }, g);
      if (box && o.tssMark !== false) S('rect', { x: x(box.tss) - f * 0.28, y: y(0) - f * 0.28, width: f * 0.56, height: f * 0.56, fill: pal.ink }, g);
      nd.forEach(r => tip(S('line', { x1: x(r.x), x2: x(r.x), y1: y(0), y2: y(0) - tickH, stroke: '#737373', 'stroke-width': 0.6 }, g), r.clone, [['gene', gname], ['reads', 0], ['', 'not detected']]));
      const gap = 0.05 * (x1 - x0), groups = [];                    // one "n.d." per cluster of undetected clones
      nd.forEach(r => { const last = groups[groups.length - 1]; if (last && r.x - last[last.length - 1].x <= gap) last.push(r); else groups.push([r]); });
      groups.forEach(gr => T(g, x((gr[0].x + gr[gr.length - 1].x) / 2), y(0) - tickH * 1.35 - 1, 'n.d.',
        { 'text-anchor': 'middle', 'font-size': st.annot * 0.9, 'font-style': 'italic', fill: pal.ink2 }));
      det.forEach(r => {
        const dc = colorSig ? lolliCol(col, r.p, 1) : col;              // lollipop style: coloured only when significant (p of the LRT against Δ-5SE)
        S('line', { x1: x(r.x), x2: x(r.x), y1: y(0), y2: y(r.tpm), stroke: dc, 'stroke-width': 1.3 * st.lineW }, g);
        tip(mark(g, st.shape, x(r.x), y(r.tpm), f * 0.36 * st.ptSize, colorSig ? dc : st.col(col), st), r.clone,
          [['gene', gname], ['TPM', r.tpm], ['reads', r.reads]].concat(r.p != null ? [['p (LRT vs Δ-5SE)', fmtP(r.p)]] : []), ctx.onClone && (() => ctx.onClone(r.clone)));
        if (o.exprLabels !== false) {
          const right = r.x > (x0 + x1) / 2, sr = o.stars !== false && r.p != null ? stars(r.p, ctx.alpha) : '';
          T(g, x(r.x) + (right ? -f * 0.6 : f * 0.6), y(r.tpm) + st.annot * 0.35, `${r.clone}: ${r.reads} reads (${(+r.tpm).toPrecision(2)} TPM)${sr ? ' ' + sr : ''}`,
            { 'text-anchor': right ? 'end' : 'start', 'font-size': st.annot * 0.9, fill: pal.ink });
        }
      });
      if (o.exprNote !== false && E.ctrl_n) T(g, XL + f * 0.4, yt + st.annot * 1.1, `Δ-5SE controls: ${E.ctrl_detected} of ${E.ctrl_n} with reads`,
        { 'font-size': st.annot * 0.85, fill: pal.ink2 });
      if (o.trackLabels !== false) trackName(g, box, gname + (o.exprUnit !== false ? ' (TPM)' : ''), col, yb);
      if (st.frameW > 0) S('rect', { x: XL, y: yt, width: XR - XL, height: trackH, fill: 'none', stroke: pal.ink, 'stroke-width': st.frameW * 0.83 }, s);
      if (go.axis !== false) {
        const tk = ticks(d0, d1, 3).filter(v => v >= d0 && v <= d1);
        axisY(s, y, XL, pal, st, { ticks: Object.assign(tk, { step: ticks(d0, d1, 3).step }), line: false });
      }
    }
    const midY = tracksTop + nRows * trackH / 2;
    yTitle(s, st.lab * 0.9, midY, o.ylab || (o.shrunk ? 'log2(fold-change), shrunken' : 'log2(fold-change)'), st, pal);
    return s;

    function drawCbs() {
      // CTCF motif orientation: one isosceles triangle per motif, pointing in the motif direction.
      // Size is set in px (not genome units), so the shape does not stretch with the window.
      const g = S('g', { 'clip-path': `url(#${clip})` }, s);
      const cy = yCur + cbsH / 2, len = f * 0.62 * (o.cbsSize || 1), half = len * 0.52;
      if (!shared || K === 0) T(s, XL - f * 0.5, cy + st.tick * 0.35, o.cbsLabel != null ? o.cbsLabel : 'CBS', { 'text-anchor': 'end', 'font-size': st.tick * 0.9, fill: pal.ink });
      const mp = L.motifs;
      for (let i = 0; i < mp.pos.length; i++) {
        if (mp.pos[i] < x0 || mp.pos[i] > x1) continue;
        const dir = mp.strand[i] === '+' ? 1 : -1, px = x(mp.pos[i]);
        const colr = dir > 0 ? (o.cbsColorFw || pal.ink2) : (o.cbsColorRv || pal.ink2);
        tip(S('path', { d: `M${px - dir * len / 2},${cy - half}L${px - dir * len / 2},${cy + half}L${px + dir * len / 2},${cy}Z`, fill: colr }, g),
          'CTCF motif', [['position', 'chr6:' + mp.pos[i].toLocaleString('en-US')], ['strand', mp.strand[i]], ['score', mp.score[i]]]);
      }
      yCur += cbsH;
    }
    function drawChip(k) {
      const hh = o.chipHeight || 34, yt = yCur + 2, yb = yCur + hh;
      const c = L.chip[k];
      let vmax = 0;
      for (let j = 0; j < c.bin.length; j++) if (c.bin[j] >= x0 && c.bin[j] <= x1 && c.v[j] > vmax) vmax = c.v[j];
      const y = lin(0, vmax || 1, yb, yt + f * 0.2);
      const col = (o.chipColors && o.chipColors[k]) || (ctx.chipColor ? ctx.chipColor(k) : '#444444');
      let dd = '';
      for (let j = 0; j < c.bin.length; j++) if (c.bin[j] >= x0 && c.bin[j] <= x1 && c.v[j] > 0)
        dd += `M${x(c.bin[j]).toFixed(2)},${yb}V${y(c.v[j]).toFixed(2)}`;
      S('path', { d: dd, stroke: col, 'stroke-width': Math.max(0.5, (x(x0 + 500) - x(x0)) * 1.0), fill: 'none' }, s);
      S('line', { x1: XL, x2: XL, y1: yt, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      S('line', { x1: XL, x2: XR, y1: yb, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (!shared || K === 0) {                                      // the same window and scale in every column: its numbers once
        T(s, XL - 3, yt + st.tick * 0.7, Math.round(vmax).toString(), { 'text-anchor': 'end', 'font-size': st.tick * 0.75, fill: pal.ink2 });
        T(s, XL - 3, yb, '0', { 'text-anchor': 'end', 'font-size': st.tick * 0.75, fill: pal.ink2 });
      }
      S('rect', { x: XL + f * 0.4, y: yt + f * 0.1, width: f * 0.6, height: f * 0.6, fill: col }, s);
      T(s, XL + f * 1.2, yt + f * 0.68, (ctx.chipLabel ? ctx.chipLabel(k) : k), { 'font-size': st.tick * 0.8, fill: pal.ink });
      yCur = yb;
    }
    function drawAxisX() {
      axisX(s, x, yCur, pal, st, { n: o.xTicks || (multi ? 3 : 4), fmt: v => (v / 1e6).toFixed(ticks(x0 / 1e6, x1 / 1e6, 4).step < 0.1 ? 2 : 1) });
      T(s, (XL + XR) / 2, yCur + st.tick * 1.6 + st.lab * 1.15, o.xlab || 'Genome coordinates (Mb)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
      yCur += axH;
    }
  }
  // Figure 6D elements in their order: o.trackOrder first (known keys only), then any available element it leaves out, in the default order
  function LOCUS_ELEMENTS(o, L) {
    const all = ['models', 'tracks', 'cbs'].concat(Object.keys((L && L.chip) || {}).map(k => 'chip:' + k), ['axis']);
    const want = (o.trackOrder || []).filter(k => all.includes(k));
    return want.concat(all.filter(k => !want.includes(k)));
  }

  // ======================================================================
  // Two readouts per clone - along the locus and as a scatter
  // ======================================================================
  function pairAlong(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width, H = o.height || 150;
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const x0 = o.start != null ? o.start : ctx.D.meta.window[0], x1 = o.end != null ? o.end : ctx.D.meta.window[1];
    const rows = ctx.pairData(o.xgene || 'Nanog', o.ygene || 'GFP', o.exclude, !!o.shrunk).filter(r => r.x >= x0 && r.x <= x1);
    const top = topOf(o, st);
    const m = { l: ml(st, st.tick * 3.2 + st.lab * 1.6), r: f * 0.6, t: top + f * 1.8, b: st.tick * 1.6 + st.lab * 1.5 };
    const [lo, hi] = extent(rows.flatMap(r => [r.a, r.b]));
    const y = lin(Math.min(lo, 0) - 0.3, hi + 0.4, H - m.b, m.t), x = lin(x0, x1, m.l, W - m.r);
    axisY(s, y, m.l, pal, st, { n: 4 });
    if (o.zeroLine !== false) S('line', { x1: m.l, x2: W - m.r, y1: y(0), y2: y(0), stroke: pal.ink, 'stroke-width': 0.5 }, s);
    axisX(s, x, H - m.b, pal, st, { n: 4, fmt: v => (v / 1e6).toFixed(1) });
    T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, o.xlab || 'Genome coordinates (Mb)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || (o.shrunk ? 'log2(FC), shrunken' : 'log2(FC)'), st, pal);
    const ca = o.colorA || '#111111', cb = o.colorB || ctx.geneColor(o.ygene || 'GFP');
    if (o.links !== false) rows.forEach(r => S('line', { x1: x(r.x), x2: x(r.x), y1: y(r.a), y2: y(r.b), stroke: r.b > r.a ? cb : ca, 'stroke-width': 0.8 * st.lineW }, s));
    rows.forEach(r => {
      const tp = [[o.xgene || 'Nanog', r.a.toFixed(2)], [o.ygene || 'GFP', r.b.toFixed(2)]];
      tip(mark(s, st.shape, x(r.x), y(r.a), f * 0.34 * st.ptSize, ca, st), r.clone, tp, ctx.onClone && (() => ctx.onClone(r.clone)));
      tip(mark(s, st.shape, x(r.x), y(r.b), f * 0.34 * st.ptSize, cb, st), r.clone, tp, ctx.onClone && (() => ctx.onClone(r.clone)));
    });
    if (o.legend !== false) legendBlock(s, [{ label: (o.xgene || 'Nanog') + ' mRNA', color: ca, shape: st.shape, alpha: st.ptAlpha }, { label: (o.ygene || 'GFP') + ' mRNA', color: cb, shape: st.shape, alpha: st.ptAlpha }],
      st, pal, { x0: m.l, x1: W - m.r, y: top }, { dir: 'v', align: 'end', fs: st.tick * 0.85 });
    return s;
  }
  function pearson(a, b) {
    const n = a.length, ma = mean(a), mb = mean(b);
    let sab = 0, saa = 0, sbb = 0;
    for (let i = 0; i < n; i++) { sab += (a[i] - ma) * (b[i] - mb); saa += (a[i] - ma) ** 2; sbb += (b[i] - mb) ** 2; }
    return sab / Math.sqrt(saa * sbb);
  }
  function ranks(a) {
    const idx = a.map((v, i) => [v, i]).sort((p, q) => p[0] - q[0]);
    const r = new Array(a.length);
    for (let i = 0; i < idx.length;) { let j = i; while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++; const av = (i + j) / 2 + 1; for (let k = i; k <= j; k++) r[idx[k][1]] = av; i = j + 1; }
    return r;
  }
  function spearman(a, b) { return pearson(ranks(a), ranks(b)); }
  // ---------- t distribution (regularized incomplete beta, Numerical Recipes 6.4) ----------
  function lgamma(z) { const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let x = z, y = z, t = x + 5.5; t -= (x + 0.5) * Math.log(t); let ser = 1.000000000190015; for (let j = 0; j < 6; j++) ser += c[j] / ++y; return -t + Math.log(2.5066282746310005 * ser / x); }
  function betacf(a, b, x) {
    let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap; if (Math.abs(d) < 1e-30) d = 1e-30; d = 1 / d; let h = d;
    for (let m = 1; m <= 200; m++) { const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-30) d = 1e-30; c = 1 + aa / c; if (Math.abs(c) < 1e-30) c = 1e-30; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2)); d = 1 + aa * d; if (Math.abs(d) < 1e-30) d = 1e-30; c = 1 + aa / c; if (Math.abs(c) < 1e-30) c = 1e-30; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-12) break; }
    return h;
  }
  function ibeta(x, a, b) {
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  const tTwoSided = (t, df) => ibeta(df / (df + t * t), df / 2, 0.5);            // P(|T| > |t|)
  function tQuantile(p, df) {                                                     // upper quantile: P(T > q) = 1 - p
    let lo = 0, hi = 1000; const tail = 2 * (1 - p);
    for (let i = 0; i < 100; i++) { const mid = (lo + hi) / 2; if (tTwoSided(mid, df) > tail) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  // correlation with its two-sided p-value (t test on r; for Spearman the usual large-sample approximation)
  function corTest(a, b, kind) {
    const ok = a.map((v, i) => Number.isFinite(v) && Number.isFinite(b[i])), xa = a.filter((_, i) => ok[i]), xb = b.filter((_, i) => ok[i]), n = xa.length;
    const r = kind === 'spearman' ? spearman(xa, xb) : pearson(xa, xb);
    const df = n - 2, t = r * Math.sqrt(df / Math.max(1e-300, 1 - r * r));
    return { r, n, p: n > 2 && Number.isFinite(t) ? tTwoSided(t, df) : NaN };
  }
  // least-squares line with a 95% confidence band for the mean: [{x, y, lo, hi}] over [x0, x1]
  function lsFit(xs, ys, nOut) {
    const n = xs.length; if (n < 3) return null;
    const mx = mean(xs), my = mean(ys); let sxx = 0, sxy = 0;
    for (let i = 0; i < n; i++) { sxx += (xs[i] - mx) ** 2; sxy += (xs[i] - mx) * (ys[i] - my); }
    if (!(sxx > 0)) return null;
    const k = sxy / sxx, b0 = my - k * mx; let sse = 0;
    for (let i = 0; i < n; i++) sse += (ys[i] - b0 - k * xs[i]) ** 2;
    const s2 = sse / (n - 2), tq = tQuantile(0.975, n - 2), seK = Math.sqrt(s2 / sxx);
    const [x0, x1] = extent(xs), N = nOut || 60, line = [];
    for (let i = 0; i <= N; i++) { const xv = x0 + (x1 - x0) * i / N, yv = b0 + k * xv, se = Math.sqrt(s2 * (1 / n + (xv - mx) ** 2 / sxx));
      line.push({ x: xv, y: yv, lo: yv - tq * se, hi: yv + tq * se }); }
    const ct = corTest(xs, ys, 'pearson');
    return { slope: k, intercept: b0, seSlope: seK, n, r: ct.r, p: tTwoSided(k / seK, n - 2), line };
  }
  function ols(a, b) {
    const ma = mean(a), mb = mean(b); let sab = 0, saa = 0;
    for (let i = 0; i < a.length; i++) { sab += (a[i] - ma) * (b[i] - mb); saa += (a[i] - ma) ** 2; }
    const k = sab / saa; return { slope: k, intercept: mb - k * ma };
  }
  // ---- line types and interval types of the trend lines (scatterPanel: o.trendMethod, o.trendBand, o.trendLevel, o.trendBoot; 13 Nov 2026) ----------------
  // Lines: ols = least squares of y on x (the default); olsx = least squares of x on y, drawn in the same plane; rma = the RMS line, slope sign(r) SD(y)/SD(x) through the
  // point of means (reduced major axis; treats x and y alike); tls = orthogonal (total) least squares; ts = Theil-Sen, the median of all pairwise slopes (robust to a clone far out).
  // Bands: param = the classic t band for the mean of y (least squares only); wh = Working-Hotelling, the same but valid for the whole line at once (least squares only);
  // pred = prediction interval, where one more clone would fall (least squares only); boot = percentile band of lines fitted to clones resampled with replacement (any line);
  // bootse = the same, with each resampled clone also moved by its own measurement error (the SEs of its error bars) when the points carry them.
  const TREND_METHODS = [['ols', 'Least squares, y on x'], ['olsx', 'Least squares, x on y'], ['rma', 'RMS line (reduced major axis)'], ['tls', 'Orthogonal (total least squares)'], ['ts', 'Theil–Sen (robust)']];
  const TREND_SHORT = { ols: 'LS', olsx: 'LS (x on y)', rma: 'RMA', tls: 'TLS', ts: 'Theil–Sen' };
  const TREND_BANDS = [['param', 'Confidence band, t (classic; least squares)'], ['wh', 'Confidence band, Working–Hotelling (whole line at once; least squares)'], ['boot', 'Bootstrap over clones (percentile; any line)'],
    ['bootse', 'Bootstrap over clones + measurement error (SEs of the error bars)'], ['pred', 'Prediction interval (where one more clone falls; least squares)']];
  const trendCustom = o => (o.trendMethod && o.trendMethod !== 'ols') || (o.trendBand && o.trendBand !== 'param') || (o.trendLevel && +o.trendLevel !== 95);
  function rngT(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  function fitLineXY(xs, ys, method) {
    const n = xs.length, mx = mean(xs), my = mean(ys); let sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < n; i++) { const dx = xs[i] - mx, dy = ys[i] - my; sxx += dx * dx; syy += dy * dy; sxy += dx * dy; }
    if (!(sxx > 0)) return null;
    let k;
    if (method === 'olsx') { if (!(sxy !== 0)) return null; k = syy / sxy; }
    else if (method === 'rma') { if (!(syy > 0)) return null; k = (sxy < 0 ? -1 : 1) * Math.sqrt(syy / sxx); }
    else if (method === 'tls') { if (!(sxy !== 0)) return null; k = ((syy - sxx) + Math.sqrt((syy - sxx) * (syy - sxx) + 4 * sxy * sxy)) / (2 * sxy); }
    else if (method === 'ts') {
      const sl = []; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (xs[j] !== xs[i]) sl.push((ys[j] - ys[i]) / (xs[j] - xs[i]));
      if (!sl.length) return null; sl.sort((a, b) => a - b); k = quantile(sl, 0.5);
      const ic = xs.map((x, i) => ys[i] - k * x).sort((a, b) => a - b); return { k, b: quantile(ic, 0.5) };
    } else k = sxy / sxx;
    if (!Number.isFinite(k)) return null;
    return { k, b: my - k * mx };
  }
  // noise: {sx, sy} per-point SDs for the bootse band (0 where a point has no error bar)
  function trendFit(xs, ys, o, nOut, noise) {
    const n = xs.length; if (n < 3) return null;
    const method = TREND_METHODS.some(m => m[0] === o.trendMethod) ? o.trendMethod : 'ols', level = Math.min(99.9, Math.max(50, +o.trendLevel || 95)), al = 1 - level / 100;
    let band = TREND_BANDS.some(m => m[0] === o.trendBand) ? o.trendBand : 'param';
    if (method !== 'ols' && (band === 'param' || band === 'wh' || band === 'pred')) band = 'boot';
    const mx = mean(xs), my = mean(ys); let sxx = 0;
    for (let i = 0; i < n; i++) sxx += (xs[i] - mx) ** 2;
    const f0 = fitLineXY(xs, ys, method); if (!f0 || !(sxx > 0)) return null;
    const [x0, x1] = extent(xs), N = nOut || 60, grid = []; for (let i = 0; i <= N; i++) grid.push(x0 + (x1 - x0) * i / N);
    const ct = corTest(xs, ys, 'pearson');
    const out = { slope: f0.k, intercept: f0.b, n, r: ct.r, p: ct.p, method, band, level, seSlope: NaN, slopeCI: [NaN, NaN], line: [] };
    if (band === 'boot' || band === 'bootse') {
      let B = Math.min(10000, Math.max(100, Math.round(+o.trendBoot || 1000))); if (method === 'ts') B = Math.max(100, Math.min(B, Math.floor(2e7 / Math.max(1, n * n / 2))));
      const R = rngT(20261113), cols = grid.map(() => []), slopes = [], gauss = () => Math.sqrt(-2 * Math.log(1 - R())) * Math.cos(2 * Math.PI * R());
      for (let t = 0; t < B; t++) {
        const bx = new Array(n), by = new Array(n);
        for (let i = 0; i < n; i++) { const j = Math.floor(R() * n); bx[i] = xs[j]; by[i] = ys[j];
          if (band === 'bootse' && noise) { if (noise.sx && noise.sx[j] > 0) bx[i] += gauss() * noise.sx[j]; if (noise.sy && noise.sy[j] > 0) by[i] += gauss() * noise.sy[j]; } }
        const f = fitLineXY(bx, by, method); if (!f) continue;
        slopes.push(f.k); grid.forEach((g, i) => cols[i].push(f.b + f.k * g));
      }
      if (slopes.length < 20) return null;
      slopes.sort((a, b) => a - b); const msl = mean(slopes);
      out.slopeCI = [quantile(slopes, al / 2), quantile(slopes, 1 - al / 2)]; out.seSlope = Math.sqrt(slopes.reduce((q, v) => q + (v - msl) ** 2, 0) / (slopes.length - 1)); out.B = slopes.length;
      grid.forEach((g, i) => { const c = cols[i].sort((a, b) => a - b); out.line.push({ x: g, y: f0.b + f0.k * g, lo: quantile(c, al / 2), hi: quantile(c, 1 - al / 2) }); });
      return out;
    }
    let sse = 0; for (let i = 0; i < n; i++) sse += (ys[i] - f0.b - f0.k * xs[i]) ** 2;
    const s2 = sse / (n - 2), tq = tQuantile(1 - al / 2, n - 2), seK = Math.sqrt(s2 / sxx);
    const wh = band === 'wh' ? Math.sqrt(2 * ((n - 2) / 2) * (Math.pow(al, -2 / (n - 2)) - 1)) : tq;      // F(2, n-2) upper quantile in closed form
    grid.forEach(g => { const y = f0.b + f0.k * g, se = Math.sqrt(s2 * ((band === 'pred' ? 1 : 0) + 1 / n + (g - mx) ** 2 / sxx)); out.line.push({ x: g, y, lo: y - wh * se, hi: y + wh * se }); });
    out.seSlope = seK; out.slopeCI = [f0.k - tq * seK, f0.k + tq * seK];
    return out;
  }
  function pairScatter(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width, H = o.height || 260;
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const rows = ctx.pairData(o.xgene || 'Nanog', o.ygene || 'GFP', o.exclude, !!o.shrunk);
    if (rows.length < 3) return emptyPanel(W, H, pal, f, 'Fewer than three clones with both values');
    const top = topOf(o, st);
    const m = { l: ml(st, st.tick * 3.2 + st.lab * 1.6), r: f * 1.2, t: top + f * 0.4, b: st.tick * 1.6 + st.lab * 1.6 };
    const [xl, xh] = extent(rows.map(r => r.a)), [yl, yh] = extent(rows.map(r => r.b));
    const px = (xh - xl) * 0.06, py = (yh - yl) * 0.06;
    const x = lin(xl - px, xh + px, m.l, W - m.r), y = lin(yl - py, yh + py, H - m.b, m.t);
    axisY(s, y, m.l, pal, st, { n: 4 }); axisX(s, x, H - m.b, pal, st, { n: 5 });
    const a = rows.map(r => r.a), b = rows.map(r => r.b);
    const rp = pearson(a, b), rs = spearman(a, b);
    if (o.fit !== false) {
      const L = ols(a, b);
      S('line', { x1: x(xl), x2: x(xh), y1: y(L.slope * xl + L.intercept), y2: y(L.slope * xh + L.intercept), stroke: o.fitColor || '#3366dd', 'stroke-width': 1.1 * st.lineW }, s);
    }
    rows.forEach(r => {
      tip(mark(s, st.shape, x(r.a), y(r.b), f * 0.3 * st.ptSize, st.col(pal.ink), st), r.clone,
        [[o.xgene || 'Nanog', r.a.toFixed(2)], [o.ygene || 'GFP', r.b.toFixed(2)]], ctx.onClone && (() => ctx.onClone(r.clone)));
      if (o.cloneLabels) T(s, x(r.a) + f * 0.45, y(r.b) - f * 0.3, r.clone, { 'font-size': st.annot * 0.9, fill: pal.ink2 });
    });
    if (o.stats !== false) statsBlock(s, [`Pearson r = ${rp.toFixed(3)}`, `Spearman ρ = ${rs.toFixed(3)}`, { text: `n = ${rows.length} clones`, color: pal.ink2 }], st, pal,
      { x0: m.l + f * 0.6, x1: W - m.r - f * 0.4, y: m.t + st.annot * 0.4 }, { fs: st.annot * 1.1, lh: 1.27 });
    T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, o.xlab || `Log2(FC) ${o.xgene || 'Nanog'}${o.xgene === 'GFP' ? '' : ' (allele-specific' + (o.shrunk ? ', shrunken)' : ')')}`, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || `Log2(FC) ${o.ygene || 'GFP'}${o.shrunk && (o.ygene || 'GFP') !== 'GFP' ? ', shrunken' : ''}`, st, pal);
    return s;
  }

  // ======================================================================
  // Heatmap: locus genes x clones
  // ======================================================================
  function heatmap(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx), f = st.F, W = ctx.width;
    const hm = ctx.heatData(o);                        // {genes:[...], clones:[{clone,x}], v(gi,ci)->{lfc,q}}
    if (!hm.genes.length || !hm.clones.length) return emptyPanel(W, 80, pal, f, 'Nothing to show in this window');
    const top = topOf(o, st);
    const m = { l: f * 5.4, r: f * 0.5, t: top, b: f * 3.6 };
    const cw = (W - m.l - m.r) / hm.clones.length, ch = Math.max(f * 1.25, Math.min(f * 1.7, o.cellHeight || f * 1.5));
    const H = m.t + hm.genes.length * ch + m.b;
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const lim = o.limit || 3;
    hm.genes.forEach((gname, gi) => {
      T(s, m.l - 4, m.t + gi * ch + ch * 0.68, gname, { 'text-anchor': 'end', 'font-size': st.tick * 0.85, fill: pal.ink, 'font-style': 'italic' });
      hm.clones.forEach((c, ci) => {
        const v = hm.v(gi, ci);
        const fill = v && Number.isFinite(v.lfc) ? diverging(v.lfc, lim, pal) : pal.na;
        tip(S('rect', { x: m.l + ci * cw + 0.5, y: m.t + gi * ch + 0.5, width: Math.max(0.5, cw - 1), height: ch - 1, fill }, s),
          `${gname} · ${c.clone}`, v ? [[o.shrunk ? 'log2FC vs Δ-5SE, shrunken' : 'log2FC vs Δ-5SE', Number.isFinite(v.lfc) ? v.lfc.toFixed(2) : 'NA'], ['padj', fmtP(v.q)], ['site', 'chr6:' + c.x.toLocaleString('en-US')]] : [['no data', '']],
          ctx.onGene && (() => ctx.onGene(gname)));
        if (v && o.stars !== false) { const sr = stars(v.q, ctx.alpha); if (sr && cw > f * 0.9) T(s, m.l + ci * cw + cw / 2, m.t + gi * ch + ch * 0.72, sr, { 'text-anchor': 'middle', 'font-size': f * 0.6, fill: Math.abs(v.lfc) > lim * 0.6 ? '#ffffff' : pal.ink }); }
      });
    });
    hm.clones.forEach((c, ci) => {
      const tx = m.l + ci * cw + cw / 2, ty = m.t + hm.genes.length * ch + 4;
      T(s, tx, ty, c.clone, { 'text-anchor': 'end', 'font-size': st.tick * 0.7, fill: pal.ink2, transform: `rotate(-60 ${tx} ${ty})` });
    });
    return s;
  }

  // ======================================================================
  // Effect vs distance from the TSS (locus genes)
  // ======================================================================
  function distance(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width, H = o.height || 280;
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const rows = ctx.distData(o);                       // [{gene, clone, d, lfc, q}]
    if (!rows.length) return emptyPanel(W, H, pal, f, 'No clones in this window');
    const top = topOf(o, st);
    const m = { l: ml(st, st.tick * 3.2 + st.lab * 1.6), r: f * 0.8, t: top, b: st.tick * 1.6 + st.lab * 1.6 };
    const abs = o.mode !== 'signed';
    const xv = r => abs ? Math.log10(Math.max(100, Math.abs(r.d))) : r.d / 1e3;
    const [xl, xh] = extent(rows.map(xv)), [yl, yh] = extent(rows.map(r => r.lfc));
    const x = lin(xl - 0.05 * (xh - xl), xh + 0.05 * (xh - xl), m.l, W - m.r), y = lin(Math.min(yl, -1) - 0.2, Math.max(yh, 1) + 0.3, H - m.b, m.t);
    const tk = axisY(s, y, m.l, pal, st, { n: 5 });
    if (o.grid !== false) grid(s, y, m.l, W - m.r, tk, pal);
    axisX(s, x, H - m.b, pal, st, abs ? { ticks: Object.assign([2, 3, 4, 5, 6].filter(v => v >= x.domain[0] && v <= x.domain[1]), { step: 1 }), fmt: v => fmtPow(v, 'bp') } : { n: 6 });
    T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, o.xlab || (abs ? 'Distance between re-integration site and TSS' : 'Re-integration site − TSS (kb)'), { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || (o.shrunk ? 'log2FC vs Δ-5SE, shrunken' : 'log2FC vs Δ-5SE'), st, pal);
    S('line', { x1: m.l, x2: W - m.r, y1: y(0), y2: y(0), stroke: pal.axis, 'stroke-width': 0.6 }, s);
    rows.forEach(r => {
      const sig = r.q != null && r.q < ctx.alpha;
      tip(mark(s, st.shape, x(xv(r)), y(r.lfc), f * (sig ? 0.42 : 0.3) * st.ptSize, st.col(ctx.geneColor(r.gene)), Object.assign({}, st, { ptAlpha: sig ? 0.95 : 0.55 })),
        `${r.gene} · ${r.clone}`, [[o.shrunk ? 'log2FC, shrunken' : 'log2FC', r.lfc.toFixed(2)], ['padj', fmtP(r.q)], ['site − TSS', (r.d / 1e3).toFixed(1) + ' kb']],
        ctx.onGene && (() => ctx.onGene(r.gene)));
    });
    return s;
  }

  // ======================================================================
  // Generic scatter for the E-P analyses (spec built by ep.js)
  //   spec: { xlab, ylab, xlog, ylog, xunit, pts:[{x,y,xlo,xhi,ylo,yhi,color,shape,r,alpha,label,tip,id,click}],
  //           curves:[{pts:[[x,y]..], color, width, dash, alpha}], hlines:[v], vlines:[v], identity, stats:[text], legend:[{label,color,shape,line}],
  //           legendTitle, capX (half-width of the error-bar caps, in x units; 0 = no caps), padR (at least this right margin, px) }
  // ======================================================================
  const arr0 = v => Array.isArray(v) ? v : [];
  function scatterPanel(o, ctx, spec) {
    const { pal } = ctx, st = sty(o, ctx, 'circle'), f = st.F, W = ctx.width, H = o.height || 260;
    const s = svgRoot(W, H, pal);
    panelLabel(s, o.label, st, pal);
    const ttl = o.title || spec.title, inl = !!spec.titleInline;     // inline: bold, on the panel letter's line
    if (ttl && inl) T(s, o.label ? st.letter * 0.95 + f * 0.5 : 2, o.label ? st.letter * 0.94 : st.title, ttl, { 'font-size': st.title, fill: pal.ink, 'font-weight': 600 });
    else if (ttl) T(s, (o.label ? st.letter * 1.4 : 0) + 2, topOf(o, st) - (o.label ? st.letter * 0.4 : -st.title * 0.6), ttl, { 'font-size': st.title, fill: pal.ink });
    const X = v => spec.xlog ? (v > 0 ? Math.log10(v) : NaN) : v, Y = v => spec.ylog ? (v > 0 ? Math.log10(v) : NaN) : v;
    const pts = spec.pts.filter(p => Number.isFinite(X(p.x)) && Number.isFinite(Y(p.y)));
    if (!pts.length) return emptyPanel(W, H, pal, f, spec.empty || 'No data for these settings');
    // least-squares trend lines, fitted on the plotted scale (log10 on a log axis): all points and/or one per legend category
    const legItems = spec.legend || [];
    const byShape = it => it.shape && legItems.filter(j => j.color === it.color).length > 1;
    const inCat = (p, it) => it.match ? it.match(p) : byShape(it) ? (p.shape || 'circle') === it.shape : p.color === it.color;
    const trends = [];
    if (o.trend) trends.push({ label: 'all', color: o.trendColor || pal.ink, pts });
    arr0(o.trendCats).forEach((lab, i) => { const it = legItems.find(l => l.label === lab || (l.key != null && l.key === lab)); if (!it) return;        // a legend entry may carry a stable key (the autofluorescence panel)
      trends.push({ label: it.label, color: it.lineColor || (byShape(it) ? (o.trendColor || pal.ink) : it.color), dash: it.lineDash !== undefined ? it.lineDash : byShape(it) ? ['4 2', '1.5 2', '6 2 1.5 2'][i % 3] : null, pts: pts.filter(p => inCat(p, it)) }); });
    // statistics text without a drawn line: fit all points for the text only
    if (o.trendStats && !trends.length) trends.push({ label: 'all', pts, noLine: true });
    const semi = (lo, hi, F) => (Number.isFinite(F(lo)) && Number.isFinite(F(hi)) ? Math.abs(F(hi) - F(lo)) / 2 : 0);
    trends.forEach(tr => {
      const tx = tr.pts.map(p => X(p.x)), ty = tr.pts.map(p => Y(p.y));
      if (trendCustom(o)) tr.fit = trendFit(tx, ty, o, 60, { sx: tr.pts.map(p => (spec.xSE ? semi(p.xlo, p.xhi, X) : 0)), sy: tr.pts.map(p => (spec.ySE ? semi(p.ylo, p.yhi, Y) : 0)) });
      else { tr.fit = lsFit(tx, ty); if (tr.fit) { const tq = tQuantile(0.975, tr.fit.n - 2); Object.assign(tr.fit, { method: 'ols', band: 'param', level: 95, slopeCI: [tr.fit.slope - tq * tr.fit.seSlope, tr.fit.slope + tq * tr.fit.seSlope] }); } }
    });
    if (o.trendStats && trends.some(t => t.fit)) spec = Object.assign({}, spec, { stats: (spec.stats || []).concat(trends.filter(t => t.fit).map(t =>
      `${TREND_SHORT[t.fit.method] || 'LS'} ${t.label === 'all' ? 'all' : t.label}: slope ${Math.abs(t.fit.slope) >= 0.1 || t.fit.slope === 0 ? t.fit.slope.toFixed(2) : t.fit.slope.toPrecision(2)}` +
      (o.trendSlopeCI && Number.isFinite(t.fit.slopeCI[0]) ? ` [${t.fit.slopeCI[0].toFixed(2)}, ${t.fit.slopeCI[1].toFixed(2)}]` : '') + `, r = ${t.fit.r.toFixed(2)}, p = ${fmtP(t.fit.p)} (n = ${t.fit.n})`)) });
    const legW = (o.legend !== false && !o.legendFloat && spec.legend && spec.legend.length && o.legendPos === 'right') ? Math.max(...spec.legend.map(l => l.label.length)) * st.tick * 0.55 + f * 2.2 : 0;
    const top = inl ? (o.label ? topOf(o, st) : (ttl ? st.title * 1.45 : topOf(o, st))) : topOf(o, st) + (ttl ? st.title * 1.2 : 0);
    const m = { l: ml(st, st.tick * 3.4 + st.lab * 1.6), r: Math.max(f * 0.9, spec.padR || 0) + legW, t: top + f * 0.4, b: st.tick * 1.6 + st.lab * 1.6 };
    // 'top' mode: statistics lines, then a wrapped one-row legend, both above the plot area
    const topStats = o.statsPos === 'top' && o.stats !== false && spec.stats && spec.stats.length ? spec.stats : null;
    const topLeg = o.legendPos === 'top' && o.legend !== false && spec.legend && spec.legend.length;
    const botLeg = o.legendPos === 'bottom' && o.legend !== false && spec.legend && spec.legend.length;     // below the plot: the plot area gives up the room, the panel keeps its height
    const blockY = m.t;
    if (topStats) { const sb = statsBlock(s, topStats, st, pal, { x0: m.l, x1: W - m.r, y: m.t }, { fs: st.annot, lh: 1.2, wrap: true }); if (sb.h) m.t += sb.h + f * 0.1; }
    if (topLeg) { const lg = legendBlock(s, spec.legend, st, pal, { x0: m.l, x1: W - m.r, y: m.t }, { dir: 'h', title: spec.legendTitle }); if (lg.h) m.t += lg.h + f * 0.2; }
    if (botLeg) { const lg = legendBlock(s, spec.legend, st, pal, { x0: m.l, x1: W - m.r, y: H - f * 0.2, bottom: true }, { dir: 'h', title: spec.legendTitle }); if (lg.h) m.b += lg.h + f * 0.4; }
    const xs = pts.flatMap(p => [X(p.x), X(p.xlo), X(p.xhi)]), ys = pts.flatMap(p => [Y(p.y), Y(p.ylo), Y(p.yhi)]);
    (spec.curves || []).forEach(c => c.pts.forEach(q => { ys.push(Y(q[1])); }));
    let [xl, xh] = spec.xDomain ? spec.xDomain.map(X) : extent(xs), [yl, yh] = spec.yDomain ? spec.yDomain.map(Y) : extent(ys);
    // o.sameAxes (both axes linear, or both log): one range for x and y, the lowest to the highest value of either, so x = y is the diagonal
    const same = !!o.sameAxes && !!spec.xlog === !!spec.ylog;
    if (same) { const lo = Math.min(xl, yl), hi = Math.max(xh, yh); xl = yl = lo; xh = yh = hi; }
    if (o.xmin != null && o.xmin !== '') xl = X(+o.xmin); if (o.xmax != null && o.xmax !== '') xh = X(+o.xmax);
    if (o.ymin != null && o.ymin !== '') yl = Y(+o.ymin); if (o.ymax != null && o.ymax !== '') yh = Y(+o.ymax);
    if (spec.yZero) { yl = Math.min(yl, 0); yh = Math.max(yh, 0); }
    const px = (xh - xl) * 0.05 || 0.5, py = same ? px : (yh - yl) * 0.07 || 0.5;
    // o.xReverse: high values on the left (the domain runs right to left; ticks, points and lines all follow x())
    const x = lin(xl - (o.xmin != null && o.xmin !== '' ? 0 : px), xh + (o.xmax != null && o.xmax !== '' ? 0 : px), o.xReverse ? W - m.r : m.l, o.xReverse ? m.l : W - m.r);
    const y = lin(yl - (o.ymin != null && o.ymin !== '' ? 0 : py), yh + (o.ymax != null && o.ymax !== '' ? 0 : py), H - m.b, m.t);
    const clip = 'c' + Math.random().toString(36).slice(2, 8);
    S('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.b - m.t }, S('clipPath', { id: clip }, S('defs', null, s)));
    const g = S('g', { 'clip-path': `url(#${clip})` }, s);
    const yt = spec.ylog ? logTicks(y.domain[0], y.domain[1]) : (!spec.yticks && stepTicks(y.domain, st.yStep)) || ticks(y.domain[0], y.domain[1], o.yTicks || 5);
    const xt = spec.xlog ? logTicks(x.domain[0], x.domain[1]) : (!spec.xticks && stepTicks(x.domain, st.xStep)) || ticks(x.domain[0], x.domain[1], o.xTicks || 5);
    if (o.grid) { grid(g, y, m.l, W - m.r, yt, pal); }
    axisY(s, y, m.l, pal, st, { ticks: spec.yticks || yt, noStep: !!(spec.ylog || spec.yticks), fmt: spec.yfmt || (spec.ylog ? (v => fmtPow(v, spec.yunit)) : null) });
    axisX(s, x, H - m.b, pal, st, { ticks: spec.xticks || xt, noStep: !!(spec.xlog || spec.xticks), fmt: spec.xfmt || (spec.xlog ? (v => fmtPow(v, spec.xunit)) : null) });
    if (st.frameW > 0 && o.frame) S('rect', { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.b - m.t, fill: 'none', stroke: pal.ink, 'stroke-width': st.frameW }, s);
    T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, o.xlab || spec.xlab, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || spec.ylab, st, pal);
    // the zero / reference lines (o.refLines) and the y = x line (o.identity) are separate: identity true draws the diagonal without the reference lines (13 Nov 2026);
    // undefined follows refLines as before. o.zeroX: a vertical line at x = 0 of its own
    if (o.refLines !== false) {
      (spec.hlines || []).forEach(v => { if (Number.isFinite(Y(v))) S('line', { x1: m.l, x2: W - m.r, y1: y(Y(v)), y2: y(Y(v)), stroke: pal.axis, 'stroke-width': 0.6 }, g); });
      (spec.vlines || []).forEach(v => { if (Number.isFinite(X(v))) S('line', { x1: x(X(v)), x2: x(X(v)), y1: m.t, y2: H - m.b, stroke: pal.axis, 'stroke-width': 0.6, 'stroke-dasharray': '3 3' }, g); });
    }
    if (o.zeroX && Number.isFinite(X(0))) S('line', { x1: x(X(0)), x2: x(X(0)), y1: m.t, y2: H - m.b, stroke: pal.axis, 'stroke-width': 0.6 }, g);
    if (spec.identity && (o.identity === true || (o.identity !== false && o.refLines !== false))) { const lo = Math.max(x.domain[0], y.domain[0]), hi = Math.min(x.domain[1], y.domain[1]);
      if (hi > lo) S('line', { x1: x(lo), x2: x(hi), y1: y(lo), y2: y(hi), stroke: pal.muted, 'stroke-width': 0.7, 'stroke-dasharray': '2 3' }, g); }
    // bands, curves and least-squares trends: under the points (default) or, with o.curvesOnTop, over them
    const drawFits = () => {
    if (o.fit !== false && o.bands !== false) (spec.bands || []).forEach(b => {        // confidence bands: [[x, lo, hi], ...]
      const q = b.pts.filter(v => Number.isFinite(X(v[0])) && Number.isFinite(Y(v[1])) && Number.isFinite(Y(v[2])));
      if (q.length < 2) return;
      const up = q.map(v => x(X(v[0])).toFixed(2) + ',' + y(Y(v[2])).toFixed(2)), dn = q.slice().reverse().map(v => x(X(v[0])).toFixed(2) + ',' + y(Y(v[1])).toFixed(2));
      S('path', { d: 'M' + up.join('L') + 'L' + dn.join('L') + 'Z', fill: b.color || '#999999', 'fill-opacity': b.alpha != null ? b.alpha : 0.15, stroke: 'none' }, g);
    });
    if (o.fit !== false) (spec.curves || []).forEach(c => {
      const d = c.pts.filter(q => Number.isFinite(X(q[0])) && Number.isFinite(Y(q[1]))).map((q, i) => (i ? 'L' : 'M') + x(X(q[0])).toFixed(2) + ',' + y(Y(q[1])).toFixed(2)).join('');
      if (d) S('path', { d, fill: 'none', stroke: c.color || '#3366dd', 'stroke-width': (c.width || 1.1) * st.lineW, 'stroke-dasharray': c.dash || null, 'stroke-opacity': c.alpha != null ? c.alpha : 1 }, g);
    });
    trends.forEach(tr => {
      const F = tr.fit; if (!F || tr.noLine) return;
      const q = F.line.filter(v => v.x >= x.domain[0] - 1e-9 && v.x <= x.domain[1] + 1e-9);
      if (q.length < 2) return;
      if (o.trendCI !== false) {
        const up = q.map(v => x(v.x).toFixed(2) + ',' + y(v.hi).toFixed(2)), dn = q.slice().reverse().map(v => x(v.x).toFixed(2) + ',' + y(v.lo).toFixed(2));
        S('path', { d: 'M' + up.join('L') + 'L' + dn.join('L') + 'Z', fill: tr.color, 'fill-opacity': o.trendAlpha != null ? o.trendAlpha : 0.14, stroke: 'none' }, g);
      }
      const e = S('path', { d: q.map((v, i) => (i ? 'L' : 'M') + x(v.x).toFixed(2) + ',' + y(v.y).toFixed(2)).join(''), fill: 'none', stroke: tr.color,
        'stroke-width': (o.trendWidth || 1.2) * st.lineW, 'stroke-dasharray': tr.dash }, g);
      const mName = (TREND_METHODS.find(m => m[0] === F.method) || TREND_METHODS[0])[1], bName = (TREND_BANDS.find(m => m[0] === F.band) || TREND_BANDS[0])[1];
      tip(e, mName + ' · ' + tr.label, [['slope', F.slope.toFixed(3) + ' ± ' + F.seSlope.toFixed(3)], ['slope, ' + (F.level || 95) + '% interval', Number.isFinite(F.slopeCI && F.slopeCI[0]) ? F.slopeCI[0].toFixed(3) + ' to ' + F.slopeCI[1].toFixed(3) : '—'], ['intercept', F.intercept.toFixed(3)],
        ['Pearson r', F.r.toFixed(3)], ['p (correlation)', fmtP(F.p)], ['n', String(F.n)], ['band', (F.level || 95) + '%, ' + bName + (F.B ? ' (' + F.B + ' resamples)' : '')], ['fitted on', (spec.xlog ? 'log10 x' : 'x') + ', ' + (spec.ylog ? 'log10 y' : 'y')]]);
    });
    };
    if (!o.curvesOnTop) drawFits();
    if (o.errorBars !== false) pts.forEach(p => {
      if (p.noErr) return;
      const c = p.color || pal.ink, w = 0.6 * st.lineW;
      if (Number.isFinite(X(p.xlo)) && Number.isFinite(X(p.xhi))) S('line', { x1: x(X(p.xlo)), x2: x(X(p.xhi)), y1: y(Y(p.y)), y2: y(Y(p.y)), stroke: c, 'stroke-width': w, 'stroke-opacity': 0.55 }, g);
      if (Number.isFinite(Y(p.ylo)) && Number.isFinite(Y(p.yhi))) {
        S('line', { x1: x(X(p.x)), x2: x(X(p.x)), y1: y(Y(p.ylo)), y2: y(Y(p.yhi)), stroke: c, 'stroke-width': w, 'stroke-opacity': 0.55 }, g);
        if (spec.capX > 0) [p.ylo, p.yhi].forEach(v => S('line', { x1: x(X(p.x - spec.capX)), x2: x(X(p.x + spec.capX)), y1: y(Y(v)), y2: y(Y(v)), stroke: c, 'stroke-width': w, 'stroke-opacity': 0.55 }, g));
      }
    });
    // draw faint points first so emphasised ones sit on top
    const order = [...pts].sort((a, b) => (a.z || 0) - (b.z || 0));
    const boxes = [];                                                // occupied areas: points first, then labels
    order.forEach(p => {
      const hl = ctx.highlight && p.id && ctx.highlight === p.id;
      const hollow = !!p.hollow;                                     // hollow: outline in the point colour, no fill
      const rr = f * 0.3 * (p.r || 1) * st.ptSize * (hl ? 1.35 : 1), cx = x(X(p.x)), cy = y(Y(p.y));
      const e = mark(g, p.shape || st.shape, cx, cy, rr, hollow ? 'none' : st.col(p.color || pal.ink),
        Object.assign({}, st, { ptAlpha: p.alpha != null ? p.alpha * (st.ptAlpha / 0.9) : st.ptAlpha, ptStroke: hollow ? true : (p.stroke === false ? false : (p.strokeCol ? true : st.ptStroke)),
          ptStrokeCol: hollow ? st.col(p.color || pal.ink) : (p.strokeCol || st.ptStrokeCol), ptStrokeW: hollow ? (p.strokeW != null ? p.strokeW : 0.9) * st.lineW : (p.strokeW != null ? p.strokeW : st.ptStrokeW) }), hl ? { stroke: pal.ink, 'stroke-width': 1.2 } : null);
      if (hollow && p.alpha != null) e.setAttribute('stroke-opacity', p.alpha);
      tip(e, p.tip ? p.tip.title : (p.id || ''), p.tip ? p.tip.rows : [], p.click || (ctx.onClone && p.id ? (() => ctx.onClone(p.id)) : null));
      boxes.push([cx - rr, cy - rr, cx + rr, cy + rr]);
    });
    if (o.curvesOnTop) drawFits();
    // labels: greedy placement in the first of eight slots around the point that overlaps no point or label
    if (o.labels !== false) {
      const ls = pts.filter(p => p.label && (p.labelAlways || o.labels === 'all' || p.labelSig)).sort((a, b) => (b.z || 0) - (a.z || 0)).slice(0, o.maxLabels || 40);
      const fs = st.annot * (o.labelScale || 1), g2 = f * 0.42;
      ls.forEach(p => {
        const px0 = x(X(p.x)), py0 = y(Y(p.y)), w = p.label.length * fs * 0.55, h = fs * 0.9;
        const cands = [[px0 + g2, py0 + h * 0.35, 'start'], [px0 - g2, py0 + h * 0.35, 'end'], [px0 - w / 2, py0 - g2 - h * 0.1, 'start'], [px0 - w / 2, py0 + g2 + h, 'start'],
          [px0 + g2 * 0.7, py0 - g2 * 0.7, 'start'], [px0 - g2 * 0.7, py0 - g2 * 0.7, 'end'], [px0 + g2 * 0.7, py0 + g2 * 0.7 + h, 'start'], [px0 - g2 * 0.7, py0 + g2 * 0.7 + h, 'end']];
        for (const [lx, ly, an] of cands) {
          const bx0 = an === 'end' ? lx - w : lx, bb = [bx0, ly - h, bx0 + w, ly + h * 0.15];
          if (bb[0] < m.l || bb[2] > W - m.r || bb[1] < m.t || bb[3] > H - m.b) continue;
          if (boxes.some(q => !(bb[2] < q[0] || bb[0] > q[2] || bb[3] < q[1] || bb[1] > q[3]))) continue;
          boxes.push(bb);
          T(s, lx, ly, p.label, { 'text-anchor': an, 'font-size': fs, fill: p.labelColor || pal.ink, 'font-style': p.italic ? 'italic' : null });
          break;
        }
      });
    }
    if (!topStats && o.stats !== false && spec.stats && spec.stats.length)
      statsBlock(s, spec.stats, st, pal, { x0: m.l + f * 0.5, x1: W - m.r - f * 0.4, y: o.statsPos === 'bottom' ? H - m.b - f * 0.3 : m.t + st.annot * 0.3, bottom: o.statsPos === 'bottom' },
        { fs: st.annot * 1.05, lh: 1.25, align: o.statsPos === 'right' ? 'end' : 'start' });
    if (!topLeg && !botLeg && o.legend !== false && spec.legend && spec.legend.length) {
      const right = o.legendPos === 'right' && !o.legendFloat;
      const leftSide = o.legendPos === 'topleft' || o.legendPos === 'bottomleft', bottom = o.legendPos === 'bottomright' || o.legendPos === 'bottomleft';
      let ly = right ? m.t + f * 0.2 : (bottom ? H - m.b - f * 0.3 : m.t + f * 0.2);
      if (o.legendPos === 'topleft' && o.stats !== false && spec.stats && !topStats) ly += spec.stats.length * st.annot * 1.3 + f * 0.3;
      legendBlock(s, spec.legend.map(l => Object.assign({ shape: st.shape, alpha: st.ptAlpha }, l)), st, pal,
        right ? { x0: W - legW + f * 0.3, x1: W - f * 0.2, y: ly } : { x0: m.l + f * 0.4, x1: W - m.r - f * 0.4, y: ly, bottom },
        { dir: 'v', align: right || leftSide ? 'start' : 'end', title: spec.legendTitle });
    }
    s.__cats = legItems.map(l => l.label);                            // for the per-category trend switches in the settings
    s.__regions = [{ key: 'axes', x0: 0, x1: m.l, y0: 0, y1: H }, { key: 'axes', y0: H - m.b, y1: H }, { key: 'plot', x0: m.l, x1: W - m.r, y0: m.t, y1: H - m.b }];   // right-click
    return s;
  }
  // ---------- statistics text blocks ----------
  // The lines of statistics a panel prints (correlations, fits, counts) as one <g data-stats> that can be dragged like a legend.
  // lines: strings or {text, color}; area {x0, x1, y, bottom}; def {fs, lh (× fs), wrap (to the area width), align}
  // Panel options: statsLines (how many lines: the text is re-flowed into that many, breaking at "·", ";" and ","),
  //   statsAlign 'start'|'end', statsFloat (no room kept), statsScale, statsBg, statsFrame, statsDx / statsDy
  function statsBlock(s, lines, st, pal, area, def, oIn) {
    const o = oIn || st.__o || {}; def = def || {};
    const L0 = (lines || []).filter(Boolean).map(l => typeof l === 'string' ? { text: l } : l).filter(l => l.text);
    if (!L0.length) return { h: 0, g: null };
    const sc = +o.statsScale || 1, fs = (def.fs || st.annot) * sc, lh = fs * (def.lh || 1.25);
    const fam = (s.ownerSVGElement || s).getAttribute('font-family'), tw = t => textW(t, fs, fam);
    const align = o.statsAlign || def.align || 'start', maxW = Math.max(40, (area.x1 - area.x0) || 1e4);
    // pieces: split at " · ", "; " and ", " (the separator stays with the piece before it); a new source line starts with " · "
    const piecesOf = (l, li) => { const parts = l.text.split(/(?<=\s·\s|;\s|,\s)/); return parts.map((t, i) => ({ t: (i === 0 && li > 0 ? ' · ' : '') + t, color: l.color, first: i === 0 })); };
    const clean = line => { if (line.length) { line[0].t = line[0].t.replace(/^\s·\s/, ''); const z = line[line.length - 1]; z.t = z.t.replace(/(\s·\s|;\s|,\s)$/, ''); } return line; };
    const lw = line => line.reduce((a, q) => a + tw(q.t), 0);
    let out;
    const N = +o.statsLines || 0;
    if (N > 0) {                                               // re-flow everything into N balanced lines
      const all = L0.flatMap(piecesOf), tot = all.reduce((a, q) => a + tw(q.t), 0), target = tot / N;
      out = []; let cur = [], w = 0;
      all.forEach((q, i) => { const qw = tw(q.t);
        if (cur.length && out.length < N - 1 && w + qw / 2 > target) { out.push(cur); cur = []; w = 0; }
        cur.push(Object.assign({}, q)); w += qw; });
      if (cur.length) out.push(cur);
      out = out.map(clean);
    } else if (def.wrap) {                                     // keep the lines, wrap a line only where it is wider than the room
      out = [];
      L0.forEach(l => { let cur = [], w = 0;
        piecesOf(l, 0).forEach(q => { const qw = tw(q.t); if (cur.length && w + qw > maxW) { out.push(clean(cur)); cur = []; w = 0; } cur.push(Object.assign({}, q)); w += qw; });
        if (cur.length) out.push(clean(cur)); });
    } else out = L0.map(l => [{ t: l.text, color: l.color }]);
    const W0 = Math.max(...out.map(lw)), H0 = out.length * lh;
    const bx = align === 'end' ? area.x1 - W0 : area.x0, by = area.bottom ? area.y - H0 : area.y;
    const g = S('g', { 'data-stats': '1', transform: `translate(${(bx + (+o.statsDx || 0)).toFixed(2)},${(by + (+o.statsDy || 0)).toFixed(2)})` }, s);
    const pad = st.F * 0.25;
    S('rect', { class: 'lg-bg', x: -pad, y: -pad, width: W0 + 2 * pad, height: H0 + 2 * pad, fill: o.statsBg ? '#ffffff' : 'none', 'fill-opacity': o.statsBg ? 0.9 : null,
                stroke: o.statsFrame ? (pal.axis || '#999999') : 'none', 'stroke-width': 0.6, rx: 1 }, g);
    out.forEach((line, i) => {
      const e = T(g, align === 'end' ? W0 : 0, fs * 0.95 + i * lh, '', { 'font-size': fs, fill: pal.ink, 'text-anchor': align === 'end' ? 'end' : null });
      if (line.length === 1 && !line[0].color) e.textContent = line[0].t;
      else line.forEach(q => { const ts = S('tspan', q.color ? { fill: q.color } : null, e); ts.textContent = q.t; });
    });
    return { h: o.statsFloat ? 0 : H0, w: W0, g };
  }
  // ---------- legends ----------
  // Every legend is drawn by legendBlock, as one <g data-legend> the figure composer can lift out of its panel and drag.
  // items: [{label, color, shape, hollow, line, dash, rect, alpha, stroke}]
  // area:  {x0, x1, y, bottom}: the room it gets by default (y = top edge, or the bottom edge when bottom is set)
  // def:   the panel's defaults {dir 'h'|'v', align, fs (text px), kw/kh (key size), title}
  // Panel options (o, taken from st.__o unless given): legendDir, legendAlign 'start'|'middle'|'end', legendKey 'left'|'right'|'above'|'below',
  //   legendFloat (drawn over the plot, no room kept), legendScale, legendBg, legendFrame, legendDx / legendDy (dragged offset)
  // Returns {h: the height to keep free (0 when floating), w, g}.
  // 13 Nov 2026, more control over the layout and the entries (all optional; unset gives the layout as before):
  //   legendCols N         a grid of N columns with aligned columns (direction 'h': filled row by row; 'v': column by column)
  //   legendMaxW px        the width at which a horizontal legend wraps, instead of the room the panel gives it
  //   legendGapX / legendGapY px   space between the columns / between the rows (as before when unset)
  //   legendItems {key: {hide, detach}}   per entry (key = the entry's key or label): hide it, or detach it: it is drawn as a group of its own (key and text) that is dragged on its own
  //   legendOrder [keys], legendReverse    the order of the entries
  // The legend's <g> carries data-lgitems (the keys and labels of all entries, also the hidden ones) so the settings can list them.
  const lgHash = k => { let h = 5381; for (let i = 0; i < k.length; i++) h = ((h << 5) + h + k.charCodeAt(i)) | 0; return 'lgi_' + (h >>> 0).toString(36); };
  function legendBlock(s, items0, st, pal, area, def, oIn) {
    const o = oIn || st.__o || {}; def = def || {};
    if (!items0 || !items0.length) return { h: 0, w: 0, g: null };
    const f = st.F, sc = +o.legendScale || 1;
    const dir = o.legendDir || def.dir || 'h', align = o.legendAlign || def.align || 'start', key = o.legendKey || 'left';
    const fs = (def.fs || st.tick * 0.9) * sc, kw = (def.kw || f * 0.95) * sc, kh = (def.kh || kw) * (def.kh ? sc : 1);
    // o.legendPt (13 Nov 2026): the key symbols' own size, so legends of panels with different point sizes can match; unset, they follow the points
    const keyPt = o.legendPt != null && o.legendPt !== '' && +o.legendPt > 0 ? +o.legendPt : st.ptSize;
    const px = v => (v != null && v !== '' && Number.isFinite(+v) && +v >= 0 ? +v : null);
    const gap = f * 0.35 * sc, hgap = (px(o.legendGapX) != null ? px(o.legendGapX) : f * 0.9) * sc, fam = (s.ownerSVGElement || s).getAttribute('font-family');
    const side = key === 'left' || key === 'right', rgap = (side ? 0 : fs * 0.2) + (px(o.legendGapY) || 0);
    const ikey = it => (it.key != null ? String(it.key) : String(it.label));
    const LI = o.legendItems || {}, flag = (it, k) => !!(LI[ikey(it)] || {})[k];
    let items = items0.slice();
    if (Array.isArray(o.legendOrder) && o.legendOrder.length) { const ix = it => { const i = o.legendOrder.indexOf(ikey(it)); return i < 0 ? 1e6 : i; };
      items = items.map((it, i) => ({ it, i })).sort((p, q) => (ix(p.it) - ix(q.it)) || (p.i - q.i)).map(x => x.it); }
    if (o.legendReverse) items.reverse();
    const shown = items.filter(it => !flag(it, 'hide')), main = shown.filter(it => !flag(it, 'detach')), apart = shown.filter(it => flag(it, 'detach'));
    const title = def.title ? def.title + (dir === 'h' && !(+o.legendCols > 0) ? ':' : '') : null, ttw = title ? textW(title, fs * 0.98, fam) : 0;
    const maxW = Math.max(40, px(o.legendMaxW) || ((area.x1 - area.x0) || 1e4));
    // the layout of a list of entries: where every one sits (x0, row top, row height) and the size of the whole
    const layout = list => {
      const cells = list.map(it => { const tw = textW(it.label, fs, fam);
        return { it, tw, w: side ? kw + gap + tw : Math.max(kw, tw), h: side ? Math.max(fs * 1.3, kh + 2) : kh + gap * 0.6 + fs * 1.15 }; });
      const nC = Math.max(0, Math.round(+o.legendCols || 0)), grid = nC > 0 && cells.length > 0;
      const rows = [];
      if (grid) {
        const n = cells.length, nc = Math.min(nC, n);
        if (dir === 'v') { const R = Math.ceil(n / nc); for (let r = 0; r < R; r++) { const row = []; for (let j = 0; j < nc; j++) { const c = cells[j * R + r]; if (c) { c.col = j; row.push(c); } } if (row.length) rows.push(row); } }
        else for (let i = 0; i < n; i += nc) rows.push(cells.slice(i, i + nc).map((c, j) => { c.col = j; return c; }));
      } else if (dir === 'v') cells.forEach(c => rows.push([c]));
      else { let cur = [], w = title ? ttw + hgap * 0.6 : 0;
        cells.forEach(c => { if (cur.length && w + c.w > maxW) { rows.push(cur); cur = []; w = 0; } cur.push(c); w += c.w + hgap; });
        if (cur.length) rows.push(cur); }
      const colW = cells.length ? Math.max(...cells.map(c => c.w)) : 0;
      const colWs = [], colX = []; if (grid) { rows.forEach(r => r.forEach(c => { colWs[c.col] = Math.max(colWs[c.col] || 0, c.w); })); let x = 0; colWs.forEach((w, j) => { colX[j] = x; x += (w || 0) + hgap; }); }
      const rowW = r => grid ? (colX[colWs.length - 1] + colWs[colWs.length - 1]) : dir === 'v' ? colW : r.reduce((a, c) => a + c.w, 0) + hgap * (r.length - 1);
      const titleOwnLine = !!title && (dir === 'v' || grid), inlineT = title && !titleOwnLine ? ttw + hgap * 0.6 : 0;
      const W0 = rows.length ? Math.max(titleOwnLine ? ttw : 0, ...rows.map((r, i) => rowW(r) + (i === 0 ? inlineT : 0))) : (titleOwnLine ? ttw : 0);
      const tH = titleOwnLine ? fs * 1.3 : 0;
      const H0 = tH + rows.reduce((a, r) => a + Math.max(...r.map(c => c.h)), 0) + Math.max(0, rows.length - 1) * rgap;
      const pl = []; let yy = tH;
      rows.forEach((r, ri) => {
        const rh = Math.max(...r.map(c => c.h)), rw = rowW(r) + (ri === 0 ? inlineT : 0);
        let xx = dir === 'v' || grid ? 0 : (align === 'end' ? W0 - rw : align === 'middle' ? (W0 - rw) / 2 : 0);
        if (ri === 0 && inlineT) xx += inlineT;
        r.forEach(c => {
          const cw = dir === 'v' ? colW : c.w;
          const x0 = grid ? colX[c.col] + (align === 'end' ? colWs[c.col] - c.w : align === 'middle' ? (colWs[c.col] - c.w) / 2 : 0)
            : dir === 'v' ? (align === 'end' ? colW - c.w : align === 'middle' ? (colW - c.w) / 2 : 0) : xx;
          pl.push({ c, x0, yy, rh });
          if (dir !== 'v' && !grid) xx += cw + hgap;
        });
        yy += rh + rgap;
      });
      return { pl, W0, H0, rows, titleOwnLine, tH };
    };
    const origin = L => ({ bx: align === 'end' ? area.x1 - L.W0 : align === 'middle' ? (area.x0 + area.x1 - L.W0) / 2 : area.x0, by: area.bottom ? area.y - L.H0 : area.y });
    const LM = layout(main), { bx, by } = origin(LM);
    const g = S('g', { 'data-legend': '1', 'data-lgitems': JSON.stringify(items0.map(it => [ikey(it), it.label])), transform: `translate(${(bx + (+o.legendDx || 0)).toFixed(2)},${(by + (+o.legendDy || 0)).toFixed(2)})` }, s);
    const pad = f * 0.3, tAttr = { 'font-size': fs, fill: pal.ink };
    if (main.length || title) S('rect', { class: 'lg-bg', x: -pad, y: -pad, width: LM.W0 + 2 * pad, height: LM.H0 + 2 * pad, fill: o.legendBg ? (o.legendBgColor || '#ffffff') : 'none',
                'fill-opacity': o.legendBg ? 0.9 : null, stroke: o.legendFrame ? (pal.axis || '#999999') : 'none', 'stroke-width': 0.6, rx: 1 }, g);
    if (title && main.length) T(g, 0, fs * 0.95, title, { 'font-size': fs * 0.98, fill: pal.ink2 || pal.ink });
    const drawKey = (tg, it, cx, cy) => {
      if (it.line) S('line', { x1: cx - kw / 2, x2: cx + kw / 2, y1: cy, y2: cy, stroke: it.color, 'stroke-width': 1.4 * sc, 'stroke-dasharray': it.dash || null }, tg);
      else if (it.rect) S('rect', { x: cx - kw / 2, y: cy - kh / 2, width: kw, height: kh, fill: it.color, 'fill-opacity': it.alpha != null ? it.alpha : null,
                                     stroke: it.stroke || 'none', 'stroke-width': it.stroke ? st.frameW : null }, tg);
      else mark(tg, it.shape || 'circle', cx, cy, f * 0.3 * keyPt * sc, it.hollow ? 'none' : it.color, Object.assign({}, st, { ptAlpha: it.alpha != null ? it.alpha : 0.95,
        ptStroke: it.hollow ? true : st.ptStroke, ptStrokeCol: it.hollow ? it.color : st.ptStrokeCol, ptStrokeW: it.hollow ? 0.9 : st.ptStrokeW }));
    };
    // one entry into group tg; (ox, oy) is the origin of tg in the layout
    const drawItem = (tg, q, ox, oy) => {
      const c = q.c, x0 = q.x0 - ox, yy = q.yy - oy, rh = q.rh, cy = yy + rh / 2;
      if (key === 'left') { drawKey(tg, c.it, x0 + kw / 2, cy); T(tg, x0 + kw + gap, cy + fs * 0.35, c.it.label, tAttr); }
      else if (key === 'right') { T(tg, x0 + c.tw, cy + fs * 0.35, c.it.label, Object.assign({ 'text-anchor': 'end' }, tAttr)); drawKey(tg, c.it, x0 + c.tw + gap + kw / 2, cy); }
      else {
        const mx = x0 + c.w / 2, top = yy + (rh - c.h) / 2;
        if (key === 'above') { drawKey(tg, c.it, mx, top + kh / 2); T(tg, mx, top + kh + gap * 0.6 + fs * 0.9, c.it.label, Object.assign({ 'text-anchor': 'middle' }, tAttr)); }
        else { T(tg, mx, top + fs * 0.9, c.it.label, Object.assign({ 'text-anchor': 'middle' }, tAttr)); drawKey(tg, c.it, mx, top + fs * 1.15 + gap * 0.6 + kh / 2); }
      }
    };
    LM.pl.forEach(q => drawItem(g, q, 0, 0));
    if (title && !LM.titleOwnLine && LM.rows.length) { const tt = g.querySelector('text'); tt.setAttribute('y', (Math.max(...LM.rows[0].map(c => c.h)) / 2 + fs * 0.35).toFixed(2)); }
    // detached entries: each where it would have stood in the whole legend, plus its own offset (dragged)
    if (apart.length) {
      const LA = layout(shown), oa = origin(LA);
      apart.forEach(it => { const q = LA.pl.find(z => z.c.it === it); if (!q) return; const dk = lgHash(ikey(it));
        const ge = S('g', { 'data-legend': '1', 'data-drag': dk, 'data-lgdetached': ikey(it),
          transform: `translate(${(oa.bx + q.x0 + (+o.legendDx || 0) + (+o[dk + 'Dx'] || 0)).toFixed(2)},${(oa.by + q.yy + (+o.legendDy || 0) + (+o[dk + 'Dy'] || 0)).toFixed(2)})` }, s);
        S('rect', { class: 'lg-bg', x: -pad, y: -pad, width: q.c.w + 2 * pad, height: q.c.h + 2 * pad, fill: o.legendBg ? (o.legendBgColor || '#ffffff') : 'none', 'fill-opacity': o.legendBg ? 0.9 : null,
          stroke: o.legendFrame ? (pal.axis || '#999999') : 'none', 'stroke-width': 0.6, rx: 1 }, ge);
        drawItem(ge, q, q.x0, q.yy); });
    }
    return { h: o.legendFloat ? 0 : LM.H0, w: LM.W0, g };
  }
  // a legend laid out in rows between x0 and x1 (wraps); items {label, color, shape, hollow, line, dash}
  function legendLayout(items, x0, x1, st, title) {
    const f = st.F, rows = [[]]; let x = x0;
    const wOf = it => f * 1.25 + it.label.length * st.tick * 0.9 * 0.52 + f * 0.9;
    items.forEach(it => { const w = wOf(it); if (x + w > x1 && rows[rows.length - 1].length) { rows.push([]); x = x0; } rows[rows.length - 1].push({ x, it }); x += w; });
    return { rows, height: rows.length * st.tick * 1.25, title };
  }
  function drawLegendLayout(s, L, y0, st, pal) {
    const f = st.F;
    L.rows.forEach((row, ri) => row.forEach(({ x, it }) => {
      const yy = y0 + st.tick * (0.95 + ri * 1.25), cy = yy - st.tick * 0.32;
      if (it.line) S('line', { x1: x, x2: x + f * 0.95, y1: cy, y2: cy, stroke: it.color, 'stroke-width': 1.5, 'stroke-dasharray': it.dash || null }, s);
      else mark(s, it.shape || 'circle', x + f * 0.45, cy, f * 0.3 * st.ptSize, it.hollow ? 'none' : it.color, Object.assign({}, st, { ptAlpha: it.alpha != null ? it.alpha : 0.95,
        ptStroke: it.hollow ? true : st.ptStroke, ptStrokeCol: it.hollow ? it.color : st.ptStrokeCol, ptStrokeW: it.hollow ? 0.9 : st.ptStrokeW }));
      T(s, x + f * 1.25, yy, it.label, { 'font-size': st.tick * 0.9, fill: pal.ink });
    }));
  }

  // ======================================================================
  // Generic charts for the exploration views (theme palette)
  // ======================================================================
  function strip(o, ctx) {                   // categories on x, values on y
    const { pal } = ctx, st = sty(o, ctx), f = st.F, W = ctx.width, H = o.height || 240;
    const s = svgRoot(W, H, pal);
    const cats = o.cats, m = { l: f * 4.6, r: f * 0.6, t: f * 1, b: f * 3 };
    const vals = o.rows.map(r => r.y).filter(Number.isFinite);
    if (!vals.length) return emptyPanel(W, H, pal, f, o.empty || 'No data');
    let [lo, hi] = extent(vals); if (o.zero) { lo = Math.min(0, lo); hi = Math.max(0, hi); }
    const pad = (hi - lo) * 0.08 || 0.5;
    const yy = lin(lo - pad, hi + pad, H - m.b, m.t);
    const tk = axisY(s, yy, m.l, pal, st, { n: 5 });
    grid(s, yy, m.l, W - m.r, tk, pal);
    if (o.refLine != null) S('line', { x1: m.l, x2: W - m.r, y1: yy(o.refLine), y2: yy(o.refLine), stroke: pal.axis, 'stroke-width': 0.8 }, s);
    const bw = (W - m.l - m.r) / cats.length;
    cats.forEach((c, i) => {
      const cx = m.l + bw * (i + 0.5);
      T(s, cx, H - m.b + f * 1.4, c.label, { 'text-anchor': 'middle', 'font-size': f, fill: pal.ink2 });
      const rs = o.rows.filter(r => r.cat === c.key && Number.isFinite(r.y));
      if (rs.length > 1) { const mu = mean(rs.map(r => r.y)); S('line', { x1: cx - bw * 0.3, x2: cx + bw * 0.3, y1: yy(mu), y2: yy(mu), stroke: pal.ink, 'stroke-width': 1.2 }, s); }
      rs.forEach(r => {
        const px = cx + bw * 0.5 * (hash01(r.id) - 0.5);
        const shape = c.shape === 'square' ? S('rect', { x: px - f * 0.36, y: yy(r.y) - f * 0.36, width: f * 0.72, height: f * 0.72 }, s) : S('circle', { cx: px, cy: yy(r.y), r: f * 0.4 }, s);
        shape.setAttribute('fill', c.color); shape.setAttribute('stroke', pal.bg); shape.setAttribute('stroke-width', 1.2);
        if (ctx.highlight === r.id) { shape.setAttribute('stroke', pal.ink); shape.setAttribute('stroke-width', 1.6); }
        tip(shape, r.id, r.tip || [[o.ylab || 'value', r.y.toFixed(2)]], r.click);
      });
    });
    T(s, f * 1.1, (m.t + H - m.b) / 2, o.ylab || '', { 'font-size': f, fill: pal.ink2, 'text-anchor': 'middle', transform: `rotate(-90 ${f * 1.1} ${(m.t + H - m.b) / 2})` });
    return s;
  }

  function scatterSvg(o, ctx) {              // small scatter with shapes (PCA)
    const { pal } = ctx, st = sty(o, ctx), f = st.F, W = ctx.width, H = o.height || 320;
    const s = svgRoot(W, H, pal);
    const m = { l: f * 4.4, r: f * 1, t: f, b: f * 3.2 };
    const [xl, xh] = extent(o.pts.map(p => p.x)), [yl, yh] = extent(o.pts.map(p => p.y));
    const px = (xh - xl) * 0.08, py = (yh - yl) * 0.08;
    const x = lin(xl - px, xh + px, m.l, W - m.r), y = lin(yl - py, yh + py, H - m.b, m.t);
    const tk = axisY(s, y, m.l, pal, st, { n: 5 }); grid(s, y, m.l, W - m.r, tk, pal);
    axisX(s, x, H - m.b, pal, st, { n: 6 });
    T(s, (m.l + W - m.r) / 2, H - f * 0.5, o.xlab, { 'text-anchor': 'middle', 'font-size': f, fill: pal.ink2 });
    T(s, f * 1.1, (m.t + H - m.b) / 2, o.ylab, { 'font-size': f, fill: pal.ink2, 'text-anchor': 'middle', transform: `rotate(-90 ${f * 1.1} ${(m.t + H - m.b) / 2})` });
    o.pts.forEach(p => {
      const r = f * 0.46, cx = x(p.x), cy = y(p.y);
      const e = p.shape === 'tri' ? S('path', { d: `M${cx},${cy - r * 1.2}L${cx + r * 1.1},${cy + r * 0.8}L${cx - r * 1.1},${cy + r * 0.8}Z` }, s)
              : p.shape === 'square' ? S('rect', { x: cx - r * 0.9, y: cy - r * 0.9, width: r * 1.8, height: r * 1.8 }, s)
              : S('circle', { cx, cy, r }, s);
      e.setAttribute('fill', p.color); e.setAttribute('stroke', pal.bg); e.setAttribute('stroke-width', 1.2);
      tip(e, p.id, p.tip, p.click);
      if (p.label) T(s, cx + r + 2, cy + f * 0.35, p.label, { 'font-size': f * 0.8, fill: pal.ink2 });
    });
    return s;
  }

  function bars(o, ctx) {                    // vertical columns, one per item
    const { pal } = ctx, st = sty(o, ctx), f = st.F, W = ctx.width, H = o.height || 240;
    const s = svgRoot(W, H, pal);
    const m = { l: f * 4, r: f * 0.5, t: f, b: f * 4.4 };
    const vmax = Math.max(...o.items.map(i => i.v).filter(Number.isFinite)) * 1.08;
    const y = lin(0, vmax, H - m.b, m.t);
    const tk = axisY(s, y, m.l, pal, st, { n: 4 }); grid(s, y, m.l, W - m.r, tk, pal);
    const bw = (W - m.l - m.r) / o.items.length;
    o.items.forEach((it, i) => {
      const bx = m.l + i * bw + 1, w = Math.max(1, Math.min(24, bw - 2)), cx = m.l + i * bw + bw / 2;
      if (Number.isFinite(it.v) && it.v > 0) {
        const r = Math.min(3, w / 2, y(0) - y(it.v));
        S('path', { d: `M${cx - w / 2},${y(0)}V${y(it.v) + r}Q${cx - w / 2},${y(it.v)} ${cx - w / 2 + r},${y(it.v)}H${cx + w / 2 - r}Q${cx + w / 2},${y(it.v)} ${cx + w / 2},${y(it.v) + r}V${y(0)}Z`, fill: it.color }, s);
      }
      tip(S('rect', { x: bx - 1, y: m.t, width: bw, height: H - m.b - m.t, fill: 'transparent' }, s), it.label, it.tip || [[o.ylab, it.v]]);
      T(s, cx, H - m.b + 4, it.label, { 'text-anchor': 'end', 'font-size': f * 0.72, fill: pal.ink2, transform: `rotate(-60 ${cx} ${H - m.b + 4})` });
    });
    T(s, f * 1.1, (m.t + H - m.b) / 2, o.ylab || '', { 'font-size': f, fill: pal.ink2, 'text-anchor': 'middle', transform: `rotate(-90 ${f * 1.1} ${(m.t + H - m.b) / 2})` });
    return s;
  }

  function cnHeat(o, ctx) {
    const { pal } = ctx, f = ctx.font, W = ctx.width;
    const rows = o.rows, cols = o.cols;
    const m = { l: f * 4.4, r: f * 0.5, t: f * 0.5, b: f * 2.4 };
    const cw = (W - m.l - m.r) / cols.length, ch = f * 1.35;
    const H = m.t + rows.length * ch + m.b;
    const s = svgRoot(W, H, pal);
    rows.forEach((r, ri) => {
      T(s, m.l - 4, m.t + ri * ch + ch * 0.7, r, { 'text-anchor': 'end', 'font-size': f * 0.8, fill: pal.ink2 });
      cols.forEach((c, ci) => {
        const v = o.v(ri, ci);
        const flagged = Math.abs(v) > o.threshold;
        tip(S('rect', { x: m.l + ci * cw + 0.5, y: m.t + ri * ch + 0.5, width: cw - 1, height: ch - 1, fill: Number.isFinite(v) ? diverging(v, 1.2, pal) : pal.na }, s),
          `${r} · ${c}`, [['shift log2(129/CAST)', Number.isFinite(v) ? v.toFixed(2) : 'NA'], ['flag', flagged ? 'beyond ±' + o.threshold : 'no']]);
        if (flagged) T(s, m.l + ci * cw + cw / 2, m.t + ri * ch + ch * 0.7, v.toFixed(1), { 'text-anchor': 'middle', 'font-size': f * 0.7, fill: Math.abs(v) > 0.8 ? '#ffffff' : pal.ink });
      });
    });
    cols.forEach((c, ci) => T(s, m.l + ci * cw + cw / 2, H - m.b + f * 1.3, c.replace('chr', ''), { 'text-anchor': 'middle', 'font-size': f * 0.8, fill: pal.ink2 }));
    return s;
  }

  function lines(o, ctx) {
    const { pal } = ctx, st = sty(o, ctx), f = st.F, W = ctx.width, H = o.height || 240;
    const s = svgRoot(W, H, pal);
    const m = { l: f * 4.4, r: f * 0.8, t: f, b: f * 3 };
    const xs = o.x, all = o.series.flatMap(sr => sr.y).filter(Number.isFinite);
    const [lo, hi] = extent(all);
    const x = lin(Math.min(...xs), Math.max(...xs), m.l, W - m.r), y = lin(Math.min(lo, -0.5), Math.max(hi, 0.5), H - m.b, m.t);
    const tk = axisY(s, y, m.l, pal, st, { n: 5 }); grid(s, y, m.l, W - m.r, tk, pal);
    axisX(s, x, H - m.b, pal, st, { n: 8 });
    T(s, (m.l + W - m.r) / 2, H - f * 0.5, o.xlab, { 'text-anchor': 'middle', 'font-size': f, fill: pal.ink2 });
    T(s, f * 1.1, (m.t + H - m.b) / 2, o.ylab, { 'font-size': f, fill: pal.ink2, 'text-anchor': 'middle', transform: `rotate(-90 ${f * 1.1} ${(m.t + H - m.b) / 2})` });
    if (o.vline != null) S('line', { x1: x(o.vline), x2: x(o.vline), y1: m.t, y2: H - m.b, stroke: pal.ink2, 'stroke-width': 0.8, 'stroke-dasharray': '3 3' }, s);
    const ordered = [...o.series].sort((a, b) => (a.emph ? 1 : 0) - (b.emph ? 1 : 0));
    ordered.forEach(sr => {
      let d = '', pen = false;
      sr.y.forEach((v, i) => { if (Number.isFinite(v)) { d += (pen ? 'L' : 'M') + x(xs[i]).toFixed(1) + ',' + y(v).toFixed(1); pen = true; } else pen = false; });
      S('path', { d, fill: 'none', stroke: sr.color, 'stroke-width': sr.emph ? 2 : 1, 'stroke-opacity': sr.emph ? 1 : 0.55, 'stroke-linejoin': 'round', 'stroke-linecap': 'round' }, s);
      const hit = S('path', { d, fill: 'none', stroke: 'transparent', 'stroke-width': 10 }, s);
      tip(hit, sr.name, [['flag', sr.emph ? (o.emphLabel || 'flagged') : '—']]);
    });
    return s;
  }

  window.Plots = { S, T, lin, ticks, fmtP, stars, mean, median, sd, extent, quantile, tip, diverging, blend, mark, sty, STYLE_DEFAULTS,
                   tpmBars, aseBoxes, locusTracks, pairAlong, pairScatter, heatmap, distance, scatterPanel,
                   strip, scatterSvg, bars, cnHeat, lines, emptyPanel, pearson, spearman, ranks, ols, hash01, packRows,
                   axisX, axisY, logTicks, ml, compact, textW, statLines, statText, statBlock, LOCUS_ELEMENTS, legendBlock, statsBlock, corTest, stepTicks, lsFit, trendFit, fitLineXY, TREND_METHODS, TREND_BANDS, TREND_SHORT, tTwoSided, starAttrs, fmtLfc, blankPanel, fmtPow, svgRoot, panelLabel, yTitle, topOf, grid, tickFmt, legendLayout, drawLegendLayout };
})();
