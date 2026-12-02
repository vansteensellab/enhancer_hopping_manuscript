/* Nanog Locus Explorer - Figure 1 rework (11 Nov 2026): the Nanog TAD as a contact map with gene and ChIP-seq tracks (panel type 'locusmap',
   Figure 1A), and where the integrations of a hopping pool landed against a virtual 4C (panel type 'intmap', Figure 1E).
   Data: FIG1_DATA (fig1_data.js, tools/fig1_export.py): the Micro-C map of Jusuf et al. 2026 (GSE286495) and the RCMC map of Goel et al. 2023
   (WT, all-capture), as an upper band of the ICE-balanced matrix, and virtual 4C rows from the -5SE and the Nanog promoter; FIG1_CHIP
   (fig1_chip.js, fig1_chip_export.R): bigWig means in 200-bp bins. Gene models: the explorer's (ctx.D.locus.genes, mm10). Integrations: the
   sort-seq integrations of the hopping screens (HOP.ROWS, in the sort-seq version the panel asks for).
   Both panels share the gene track (genesTrack) and the ChIP tracks (chipTrack), so 1A and 1E draw the locus the same way.
   svg.__gmap = { x(bp) -> px, bottom } lets a connector start at a genomic range (composer.js connectorPoint). */
(function () {
  'use strict';
  const P = window.Plots, FD = window.FIG1_DATA, FC = window.FIG1_CHIP;
  if (!P) return;
  const { S, T } = P;
  const fin = Number.isFinite, num = (v, d) => (v == null || v === '' || !fin(+v) ? d : +v);
  const fmtBp = v => Math.round(v).toLocaleString('en-US');
  const SE5 = [122702800, 122704154];                                  // the -5SE (the launch pad replaces it in the hopping line)

  // ------------------------------------------------------------------ ChIP-seq
  const CHIP_COLORS = { H3K4me3: '#c0392b', H3K27ac: '#e07b00', H3K36me3: '#2e8b57', H3K27me3: '#5b4ba8', H3K9me2: '#7b8794', CTCF: '#1f4e9c',
                        RAD21: '#b8336a', ATAC: '#138d90', H2BK20ac: '#d35400', p300: '#8e44ad' };
  const CHIP_KEYS = FC ? Object.keys(FC.tracks) : [];
  const DEFAULT_CHIP = ['H3K4me3', 'H3K27ac', 'H3K36me3', 'H3K27me3', 'CTCF'].filter(k => CHIP_KEYS.includes(k));
  // mean (or max) of the 200-bp bins under each pixel column
  function chipColumns(key, x0, x1, nPx, how) {
    const t = FC && FC.tracks[key]; if (!t) return null;
    const st = FC.meta.start, bin = FC.meta.bin, v = t.v, out = new Float64Array(nPx);
    for (let p = 0; p < nPx; p++) {
      const a = x0 + (x1 - x0) * p / nPx, b = x0 + (x1 - x0) * (p + 1) / nPx;
      let i0 = Math.max(0, Math.floor((a - st) / bin)), i1 = Math.min(v.length - 1, Math.floor((b - 1 - st) / bin)), s = 0, n = 0, m = 0;
      for (let i = i0; i <= i1; i++) { const q = v[i]; if (fin(q)) { s += q; n++; if (q > m) m = q; } }
      out[p] = how === 'max' ? m : n ? s / n : 0;
    }
    return out;
  }
  // one ChIP track: filled area between yt and yb; returns nothing. tr = { key, color, max, label }
  // o.chipStyle 'classic': as the ChIP tracks of the other figures (hop.js drawChip): the area in the board's colour for the mark, a y axis on the left with ticks at 0 and 80% of the
  // window maximum, the colour key and name inside the track, the frame lines left, right and below; the top of the scale is the window maximum (or the fixed top of the track)
  // the colour of a mark: the board's (Figure settings → Colours) when it has one, else (fig1 = true) the colour this figure gives the mark, else grey
  const chipColorOf = (ctx, k, fig1) => { const c = ctx && ctx.chipColor ? ctx.chipColor(k) : (({ CTCF: '#00008b', RAD21: '#ff0000' })[k] || '#555555'); return fig1 && c === '#555555' && CHIP_COLORS[k] ? CHIP_COLORS[k] : c; };
  function chipClassic(s, x, x0, x1, yt, yb, tr, st, pal, o, ctx) {
    const f = st.F, t = FC && FC.tracks[tr.key], W = x.range[1] - x.range[0], nPx = Math.max(20, Math.round(W * 1.5)), col = chipColumns(tr.key, x0, x1, nPx, 'max');
    if (!col) { T(s, x.range[0] + 2, (yt + yb) / 2, tr.key + ': no data', { 'font-size': st.annot, fill: pal.muted || '#777' }); return; }
    let vmax = tr.max > 0 ? tr.max : 0; if (!(vmax > 0)) col.forEach(q => { if (q > vmax) vmax = q; }); vmax = vmax || 1;
    const top = yt + 2, y = P.lin(0, vmax, yb, top), color = tr.color || chipColorOf(ctx, tr.key, true), X = p => x.range[0] + W * (p + 0.5) / nPx, ax = { stroke: pal.axis, 'stroke-width': st.axisW };
    let d = `M${x.range[0].toFixed(2)},${yb.toFixed(2)}`;
    for (let p = 0; p < nPx; p++) d += `L${X(p).toFixed(2)},${y(Math.min(vmax, Math.max(0, col[p]))).toFixed(2)}`;
    d += `L${x.range[1].toFixed(2)},${yb.toFixed(2)}Z`;
    const g = S('g', null, s);
    P.tip(S('path', { d, fill: color, stroke: 'none' }, g), (t && t.label ? t.label : tr.key) + ' ChIP-seq', [['marks', (t && t.what) || ''], ['data', (t && t.src) || ''], ['window maximum', String(+vmax.toPrecision(3))]]);
    S('line', Object.assign({ x1: x.range[0], x2: x.range[0], y1: yt, y2: yb }, ax), s);
    if (o.rightLine !== false) S('line', Object.assign({ x1: x.range[1], x2: x.range[1], y1: yt, y2: yb }, ax), s);
    S('line', Object.assign({ x1: x.range[0], x2: x.range[1], y1: yb, y2: yb }, ax), s);
    const v8 = vmax * 0.8, lab = v8 >= 10 ? String(Math.round(v8)) : String(+v8.toPrecision(2));
    [[0, true], [v8, true], [vmax * 0.4, false]].forEach(([q, major]) => {
      S('line', { x1: x.range[0] - st.tickLen * (major ? 1 : 0.6), x2: x.range[0], y1: y(q), y2: y(q), stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (major) T(s, x.range[0] - st.tickLen - 2, y(q) + st.tick * 0.3, q ? lab : '0', { 'text-anchor': 'end', 'font-size': st.tick * 0.85, fill: pal.ink2 });
    });
    if (o.chipKeys !== false) {
      S('rect', { x: x.range[0] + f * 0.5, y: yt + f * 0.15, width: f * 0.65, height: f * 0.65, fill: color }, s);
      T(s, x.range[0] + f * 1.35, yt + f * 0.72, ctx && ctx.chipLabel ? ctx.chipLabel(tr.key) : (tr.label || (t && t.label) || tr.key), { 'font-size': st.tick * 0.85, fill: pal.ink });
    }
  }
  function chipTrack(s, x, x0, x1, yt, yb, tr, st, pal, o, ctx) {
    if (o.chipStyle === 'classic') return chipClassic(s, x, x0, x1, yt, yb, tr, st, pal, o, ctx);
    const W = x.range[1] - x.range[0], nPx = Math.max(20, Math.round(W * 1.5)), col = chipColumns(tr.key, x0, x1, nPx, o.chipAgg);
    const t = FC && FC.tracks[tr.key];
    if (!col) { T(s, x.range[0] + 2, (yt + yb) / 2, tr.key + ': no data', { 'font-size': st.annot, fill: pal.muted || '#777' }); return; }
    const vmax = tr.max > 0 ? tr.max : (o.chipScale === 'max' ? Math.max(...col) : (() => { const a = Array.from(col).sort((p, q) => p - q); return a[Math.floor(a.length * 0.995)] || a[a.length - 1]; })()) || 1;
    const h = yb - yt, X = p => x.range[0] + W * (p + 0.5) / nPx;
    let d = `M${x.range[0].toFixed(2)},${yb.toFixed(2)}`;
    for (let p = 0; p < nPx; p++) d += `L${X(p).toFixed(2)},${(yb - Math.min(1, col[p] / vmax) * h).toFixed(2)}`;
    d += `L${x.range[1].toFixed(2)},${yb.toFixed(2)}Z`;
    const color = tr.color || CHIP_COLORS[tr.key] || '#555555';
    P.tip(S('path', { d, fill: color, 'fill-opacity': num(o.chipAlpha, 0.9), stroke: 'none' }, s), tr.label || (t && t.label) || tr.key,
      [['marks', (t && t.what) || ''], ['data', (t && t.src) || ''], ['scale', '0–' + (+vmax.toPrecision(3))]]);
    if (o.chipBase !== false) S('line', { x1: x.range[0], x2: x.range[1], y1: yb, y2: yb, stroke: color, 'stroke-width': 0.4, 'stroke-opacity': 0.6 }, s);
    // label left of the track, its range small under it
    const lab = tr.label || (t && t.label) || tr.key;
    if (o.chipLabels !== false) T(s, x.range[0] - st.F * 0.4, yt + h * 0.5 + st.annot * 0.35, lab, { 'text-anchor': 'end', 'font-size': st.annot * 1.08, fill: o.chipLabelColor === 'ink' ? pal.ink : color, 'font-weight': 600 });
    if (o.chipRange !== false) T(s, x.range[1] + st.F * 0.25, yt + st.annot * 0.8, '[0–' + (+vmax.toPrecision(2)) + ']', { 'font-size': st.annot * 0.8, fill: pal.muted || '#777' });
  }

  // the title across the ChIP-seq tracks, left of their labels: o.chipTitle (on by default in 1A, off in 1E), o.chipTitleText ('ChIP-seq'), o.chipTitleSize (× font)
  const chipTitleOn = (o, def) => (o.chipTitle != null ? !!o.chipTitle : def) && o.chipTitleText !== '';
  function chipTitleRoom(chips, st, o, def) {
    if (!chips.length || !chipTitleOn(o, def)) return 0;
    const f = st.F, sz = num(o.chipTitleSize, 1), TT = (window.FIG1_CHIP && window.FIG1_CHIP.tracks) || {};
    const labW = o.chipStyle === 'classic' ? P.textW('000', st.tick * 0.85) + st.tickLen + 2 : (o.chipLabels === false ? 0 : Math.max(...chips.map(k => P.textW((TT[k] && TT[k].label) || k, st.annot * 1.08) * 1.08)) + f * 0.4);
    return st.lab * 0.9 * sz + st.lab * sz * 0.4 + f * 0.35 + labW;
  }
  function chipTitleDraw(s, st, pal, o, y0, y1, def) {
    if (!chipTitleOn(o, def)) return;
    const sz = num(o.chipTitleSize, 1), tx = st.lab * 0.9 * sz, ym = (y0 + y1) / 2;
    T(s, tx, ym, o.chipTitleText != null ? o.chipTitleText : 'ChIP-seq', { 'font-size': st.lab * sz, fill: pal.ink, 'text-anchor': 'middle', transform: `rotate(-90 ${tx.toFixed(2)} ${ym.toFixed(2)})` });
  }
  // a one-line note inside a plot, in one of its corners: an optional key (a short line in the plot's colour) and the text. opt: { pos 'tl'|'tr'|'bl'|'br', size (× annotation), color, key, keyColor }
  function cornerNote(s, st, pal, text, opt, xr, yt, yb, defPos) {
    if (!text) return;
    const f = st.F, pos = ['tl', 'tr', 'bl', 'br'].includes(opt.pos) ? opt.pos : defPos, right = pos[1] === 'r', bottom = pos[0] === 'b', fs = st.annot * num(opt.size, 1);
    const tw = P.textW(text, fs) * 1.02, kw = opt.key ? f * 1.5 : 0, gap = opt.key ? f * 0.4 : 0, tot = kw + gap + tw;
    const xs = right ? xr[1] - f * 0.4 - tot : xr[0] + f * 0.5, by = bottom ? yb - f * 0.5 : yt + f * 0.4 + fs * 0.85;
    if (opt.key) S('line', { x1: xs, x2: xs + kw, y1: by - fs * 0.32, y2: by - fs * 0.32, stroke: opt.keyColor || pal.ink, 'stroke-width': 1.4 * st.lineW }, s);
    T(s, xs + kw + gap, by, text, { 'font-size': fs, fill: opt.color || pal.ink });
  }
  // the legend of the integrations plot when two pools are shown: squares in the pool colours, in a corner
  function poolLegend(s, st, pal, o, which, cols, xr, yt, yb) {
    const pos = ['tl', 'tr', 'bl', 'br'].includes(o.poolLegPos) ? o.poolLegPos : 'tl', right = pos[1] === 'r', bottom = pos[0] === 'b', f = st.F;
    const oo = Object.assign({}, o, { legendScale: num(o.poolLegSize, 1), legendDir: o.poolLegDir || 'v', legendAlign: right ? 'end' : 'start' }), pl = o.poolLegColor ? Object.assign({}, pal, { ink: o.poolLegColor }) : pal;
    P.legendBlock(s, which.map(k => ({ label: (o.legendNames && o.legendNames[k]) || SETS[k].label, color: cols[k], shape: 'square' })), st, pl,
      { x0: xr[0] + f * 0.5, x1: xr[1] - f * 0.3, y: bottom ? yb - f * 0.4 : yt + f * 0.5, bottom }, { dir: oo.legendDir, align: oo.legendAlign }, oo);
  }
  const C4NAMES = { jusuf: 'Micro-C (Jusuf et al. 2026)', rcmc: 'RCMC (Goel et al. 2023)', rcmc_dmso: 'RCMC, DMSO (Goel et al. 2023)', rcmc_iaa: 'RCMC, RAD21 depleted (IAA; Goel et al. 2023)' };
  // ------------------------------------------------------------------ genes and enhancer marks
  // The enhancers marked on the gene track: the -5SE (the launch pad replaces it in the hopping line), the -45SE and the +60SE (mm10). Marks: o.mark5SE / mark45SE / mark60SE,
  // colours o.se5Color / se45Color / se60Color, labels o.se5Label / se45Label / se60Label. fl = what the panel shows by default: { enh: the -45SE and +60SE, label5: the -5SE label, pos: 'above' | 'below' }.
  const ENH = [
    { key: '5SE', name: '−5SE', pos: SE5, color: '#3aa935', on: 'mark5SE', col: 'se5Color', lab: 'se5Label' },
    { key: '45SE', name: '−45SE', pos: [122661575, 122664439], color: '#d1495b', on: 'mark45SE', col: 'se45Color', lab: 'se45Label' },
    { key: '60SE', name: '+60SE', pos: [122762359, 122771027], color: '#3b6fb6', on: 'mark60SE', col: 'se60Color', lab: 'se60Label' } ];
  function enhList(o, fl, x0, x1) {
    return ENH.filter(e => (e.key === '5SE' ? o.mark5SE !== false : (o[e.on] != null ? !!o[e.on] : !!fl.enh)) && e.pos[1] > x0 && e.pos[0] < x1)
      .map(e => ({ key: e.key, name: e.name, a: e.pos[0], b: e.pos[1], color: o[e.col] || e.color, label: e.key === '5SE' ? (o.se5Label != null ? !!o.se5Label : !!fl.label5) : (o[e.lab] != null ? !!o[e.lab] : true) }));
  }
  const hlOf = (o, refseq) => new Set(Array.isArray(o.geneHighlight) ? o.geneHighlight : (refseq ? [] : ['Nanog']));
  const exonsOf = gn => (Array.isArray(gn.exons) ? (typeof gn.exons[0] === 'number' ? [gn.exons] : gn.exons) : []);
  // The gene models of the RefSeq look: the models (and the enhancer marks, unless o.enhOwnRow) go in o.geneRows rows; every name sits above its gene, centred or slid along it. A name that has no room there
  // goes under the gene, or one tier higher / lower with a thin line to its gene (o.geneOverflow 'hide' leaves such names out, as the other figures do), so no name is lost in a crowded stretch.
  // Tiers: 0 = just above the model, -1 = just below it, then 1, -2, 2, -3, 3 (a line to the gene crosses the tiers between).
  const TIER_ORDER = [0, -1, 1, -2, 2, -3, 3];
  function refseqPlace(items, R, tierList, pad, lo, hi) {
    // several orders of placing are tried (left to right, right to left, narrow genes first, short names first), the best kept: the most names, then the closest to their genes
    const idx = items.map((_, i) => i), pr = i => items[i].pri || 0, by = fn => idx.slice().sort((i, j) => (pr(j) - pr(i)) || fn(i, j));
    const orders = [by((i, j) => items[i].a - items[j].a), by((i, j) => items[j].a - items[i].a), by((i, j) => (items[i].b - items[i].a) - (items[j].b - items[j].a) || items[i].a - items[j].a), by((i, j) => items[i].w - items[j].w || items[i].a - items[j].a)];
    let best = null;
    for (const relax of [false, true]) for (const ord of orders) {
      const r = refseqPlace1(items, R, tierList, pad, lo, hi, ord, relax), miss = r.filter((q, i) => items[i].w > 0 && !q.label).length, far = r.reduce((a, q, i) => a + (q.label ? Math.abs(q.tier) + 2 * Math.abs(q.lc - (items[i].a + items[i].b) / 2) / items[i].w : 0), 0);
      if (!best || miss < best.miss || (miss === best.miss && relax === best.relax && far < best.far)) best = { r, miss, far, relax };
      if (best.miss === 0 && !best.relax && relax) break;
    }
    return best.r;
  }
  function refseqPlace1(items, R, tierList, pad, lo, hi, order, relax) {
    const body = Array.from({ length: R }, () => []), tiers = Array.from({ length: R }, () => ({}));
    const free = (list, a, b, p) => (list || []).every(([u, v]) => b + p < u || a - p > v), place = [];
    const between = k => (k >= 1 ? Array.from({ length: k }, (_, q) => q) : k <= -2 ? Array.from({ length: -k - 1 }, (_, q) => -1 - q) : []);   // the tiers a line to tier k crosses
    order.forEach(i => {
      const it = items[i], c0 = (it.a + it.b) / 2, gw = it.b - it.a, w = it.w, rowsOK = [];
      for (let r = 0; r < R; r++) if (free(body[r], it.a, it.b, pad * 0.6)) rowsOK.push(r);
      const rows = rowsOK.length ? rowsOK : [0]; let got = null;
      if (w > 0) outer: for (const k of tierList) for (const r of rows) {
        const near = (k === 0 || k === -1) && !relax, lim = near ? Math.max(0, w / 2 - 6) + Math.max(0, (gw - w) / 2) : (w + gw) / 2 - 3, step = Math.max(3, w * 0.18), shifts = [0];
        for (let q = 1; q * step < lim; q++) shifts.push(q * step, -q * step);
        if (lim > 0.5) shifts.push(lim, -lim);
        for (const sh of shifts) {
          const c = Math.max(lo + w / 2, Math.min(hi - w / 2, c0 + sh)); if (Math.abs(c - c0) > lim + 0.01) continue;
          const sa = c - w / 2, sb = c + w / 2; if (!free(tiers[r][k], sa, sb, pad)) continue;
          let lx = null; const cross = between(k);
          if (cross.length) {
            const ia = Math.max(it.a, sa + 1.5), ib = Math.min(it.b, sb - 1.5);
            const xs = ia <= ib ? [(ia + ib) / 2, ia, ib, ia + (ib - ia) * 0.25, ia + (ib - ia) * 0.75] : [Math.max(sa + 1.5, Math.min(sb - 1.5, c0))];
            lx = xs.find(xv => cross.every(tt => free(tiers[r][tt], xv - 1.2, xv + 1.2, 0.8)));
            if (lx == null) continue;
          }
          (tiers[r][k] = tiers[r][k] || []).push([sa, sb]); cross.forEach(tt => (tiers[r][tt] = tiers[r][tt] || []).push([lx - 1.2, lx + 1.2]));
          body[r].push([it.a, it.b]); got = { row: r, tier: k, lc: c, lx, label: true }; break outer;
        }
      }
      if (!got) { const r = rows[0]; body[r].push([it.a, it.b]); got = { row: r, tier: 0, lc: c0, lx: null, label: false }; }
      place[i] = got;
    });
    return place;
  }
  function refseqLayout(real, enh, x, st, o, a0, a1, fs, mLab, hl, ownRow) {
    const f = st.F, R = Math.max(1, Math.min(6, Math.round(num(o.geneRows, 2)))), tierList = o.geneOverflow === 'hide' ? [0] : TIER_ORDER, items = [];
    real.forEach((g, i) => items.push({ kind: 'g', i, a: x(Math.max(g.start, a0)), b: x(Math.min(g.end, a1)), w: o.geneLabels === 'none' ? 0 : P.textW(mLab(g), fs) + 2, pri: hl.has(g.gene) ? 2 : 0 }));
    if (!ownRow) enh.forEach((q, i) => { const a = x(Math.max(q.a, a0)), b = x(Math.min(q.b, a1)), w = Math.max(2.2, b - a), cx = (a + b) / 2; items.push({ kind: 'e', i, a: cx - w / 2, b: cx + w / 2, w: q.label ? P.textW(q.name, fs) * 1.08 + 2 : 0, pri: 1 }); });
    const place = refseqPlace(items, R, tierList, f * 0.4, x.range[0], x.range[1]);
    items.forEach((it, k) => { it.pl = place[k]; });
    const used = [...new Set(items.map(it => it.pl.row))].sort((p, q) => p - q), lineH = fs * 1.25;
    const rows = used.map(r => {
      const its = items.filter(it => it.pl.row === r && it.pl.label), up = its.filter(it => it.pl.tier >= 0), dn = its.filter(it => it.pl.tier < 0);
      return { r, up: up.length ? 1 + Math.max(...up.map(it => it.pl.tier)) : 0, dn: dn.length ? Math.max(...dn.map(it => -it.pl.tier)) : 0 };
    });
    let yy = 0; rows.forEach(rw => {
      const band = rw.up ? (rw.up - 1) * lineH + fs * 0.9 : 0, below = rw.dn ? fs * 0.35 + rw.dn * lineH : 0;
      rw.ym = yy + band + f * 0.6; rw.h = band + f * 0.6 + f * 0.45 + below + f * 0.25; yy += rw.h;
    });
    items.forEach(it => { it.pl.row = used.indexOf(it.pl.row); });
    return { items, rows, lineH, gtH: Math.max(yy, f * 0.6) };
  }
  // gene track styles: 'arrow' (the whole gene as an arrow), 'models' (exons and introns), 'refseq' (as the gene models of the other figures: names above, one or more rows, a direction arrow in each name).
  // 'arrow' and 'models' get a small arrow above each gene bar (o.geneArrows) and the names below (angled or level); the enhancer labels follow the gene names (below) or sit above the bar.
  function genesLayout(genes, x, st, o, x0, x1, fl) {
    fl = fl || {};
    const f = st.F, refseq = o.geneStyle === 'refseq', real = genes.filter(g => g.start != null), a0 = x0 == null ? -Infinity : x0, a1 = x1 == null ? Infinity : x1;
    const enh = enhList(o, fl, a0, a1), arrows = !refseq && o.geneArrows !== false, labPos = refseq ? 'below' : (o.enhLabelPos === 'above' || o.enhLabelPos === 'below' ? o.enhLabelPos : (fl.pos || 'below'));
    const fs = refseq ? st.annot * 1.05 * num(o.geneFont, 1.12) / 1.12 : st.annot * num(o.geneFont, 1.12), bh = f * num(o.geneBar, 0.75), labs = enh.filter(q => q.label);
    const lay = { refseq, arrows, enh, labPos, fs, bh, f, fsE: fs, real };
    if (refseq) {
      const hl = hlOf(o, true), mLab = g => (o.geneNameArrows === false ? g.gene : (g.strand === '+' ? g.gene + ' →' : '← ' + g.gene)), ownRow = (o.enhOwnRow === true || o.enhOwnRow === 'true') && enh.length > 0;
      const rl = isFinite(a0) ? refseqLayout(real, enh, x, st, o, a0, a1, fs, mLab, hl, ownRow) : { items: [], rows: [], lineH: fs * 1.25, gtH: f * 0.6 };
      const lane = ownRow ? f * 0.95 + (labs.length ? fs * 1.3 : 0) : 0, gap = num(o.geneGap, fl.gap != null ? fl.gap : 0.5);
      return Object.assign(lay, { mLab, items: rl.items, rows: rl.rows, lineH: rl.lineH, gtH: rl.gtH, lane, ownRow, H: Math.max(f * 0.6, rl.gtH - f * 0.25) + lane + f * gap });
    }
    const none = o.geneLabels === 'none', ang = !none && (o.geneLabels || 'angled') === 'angled';
    const enhFlat = none && labPos === 'below' && labs.length > 0;
    const names = genes.map(g => g.gene).concat(labPos === 'below' ? labs.map(q => q.name) : []);
    const angle = Math.max(15, Math.min(90, num(o.geneAngle, 45))), gap = num(o.geneGap, fl.gap != null ? fl.gap : 0.5);
    const ext = none ? (enhFlat ? f * 0.35 + fs * 1.2 : 0) : ang ? f * 0.35 + fs * 0.8 + Math.max(...names.map(n => P.textW(n, fs)), 10) * Math.sin(angle * Math.PI / 180) : f * 0.35 + fs * 1.2;
    lay.angle = angle; lay.arrowRoom = arrows ? f * 0.8 : 0;
    lay.aboveRoom = labPos === 'above' && labs.length ? st.annot * 0.95 * 1.35 : 0;
    lay.up = lay.arrowRoom + lay.aboveRoom;
    return Object.assign(lay, { ang, none, enhFlat, H: f * 0.15 + lay.up + bh + ext + f * gap });
  }
  // a small arrow above a gene bar: along the gene (o.geneArrowLen 'gene', the default) or a short one in its middle ('short')
  function dirArrow(g, a, b, y, strand, col, f, o) {
    const mid = (a + b) / 2, len = Math.max(f * 1.1, o.geneArrowLen === 'short' ? Math.min(b - a, f * 2.4) : (b - a)), hl = Math.min(f * 0.36, len * 0.7), hw = f * 0.16, dir = strand === '-' ? -1 : 1;
    const tail = mid - dir * len / 2, tip = mid + dir * len / 2;
    S('line', { x1: tail, x2: tip - dir * hl * 0.9, y1: y, y2: y, stroke: col, 'stroke-width': Math.max(0.5, f * 0.09) }, g);
    S('polygon', { points: `${tip.toFixed(2)},${y.toFixed(2)} ${(tip - dir * hl).toFixed(2)},${(y - hw).toFixed(2)} ${(tip - dir * hl).toFixed(2)},${(y + hw).toFixed(2)}`, fill: col }, g);
  }
  function genesTrack(s, x, x0, x1, yt, genes, st, pal, o, lay) {
    if (lay.refseq) return genesRefseq(s, x, x0, x1, yt, genes, st, pal, o, lay);
    const hl = hlOf(o, false), base = o.geneColor || '#5f6b77', hcol = o.geneHighlightColor || '#111111', f = st.F;
    const yb = yt + lay.up + lay.bh / 2, axisCol = o.geneLineColor || '#9aa4ae', tyTop = yb - lay.bh / 2;
    if (o.geneLine !== false) S('line', { x1: x.range[0], x2: x.range[1], y1: yb, y2: yb, stroke: axisCol, 'stroke-width': 0.6 }, s);
    const g = S('g', null, s);
    genes.forEach(gn => {
      const a = x(Math.max(gn.start, x0)), b = x(Math.min(gn.end, x1)), col = hl.has(gn.gene) ? hcol : base, h = lay.bh, ty = yb - h / 2;
      let el;
      if (o.geneStyle === 'models' && Array.isArray(gn.exons)) {
        el = S('g', null, g);
        S('line', { x1: a, x2: b, y1: yb, y2: yb, stroke: col, 'stroke-width': num(o.intronW, 1.4) }, el);
        gn.exons.forEach(e => { const ea = x(Math.max(e[0], x0)), eb = x(Math.min(e[1], x1)); if (eb > ea - 0.1) S('rect', { x: ea, y: ty, width: Math.max(0.8, eb - ea), height: h, fill: col }, el); });
      } else {
        const tip = Math.min(h * 0.6, Math.max(0, (b - a) * 0.45)), w = Math.max(1, b - a);
        const pts = gn.strand === '-' ? [[a + tip, ty], [a + w, ty], [a + w, ty + h], [a + tip, ty + h], [a, yb]] : [[a, ty], [a + w - tip, ty], [a + w, yb], [a + w - tip, ty + h], [a, ty + h]];
        el = S('polygon', { points: pts.map(p => p[0].toFixed(2) + ',' + p[1].toFixed(2)).join(' '), fill: col }, g);
      }
      P.tip(el, gn.gene, [['strand', gn.strand], ['gene body', fmtBp(gn.start) + '–' + fmtBp(gn.end)]]);
      if (lay.arrows) dirArrow(g, a, b, tyTop - f * 0.4, gn.strand, col, f, o);
      if (o.geneLabels === 'none') return;
      const cx = (a + b) / 2, ly = yt + lay.up + lay.bh + st.F * 0.35;
      const ital = o.italicGenes !== false ? 'italic' : null, fw = hl.has(gn.gene) ? 700 : null;
      if (lay.ang) T(s, cx + lay.fs * 0.3, ly + lay.fs * 0.55, gn.gene, { 'text-anchor': 'end', 'font-size': lay.fs, fill: pal.ink, 'font-style': ital, 'font-weight': fw, transform: `rotate(${-lay.angle} ${(cx + lay.fs * 0.3).toFixed(2)} ${(ly + lay.fs * 0.55).toFixed(2)})` });
      else T(s, cx, ly + lay.fs, gn.gene, { 'text-anchor': 'middle', 'font-size': lay.fs, fill: pal.ink, 'font-style': ital, 'font-weight': fw });
    });
    lay.enh.forEach(q => {
      const a = x(Math.max(q.a, x0)), b = x(Math.min(q.b, x1)), w = Math.max(2.2, b - a), cx = (a + b) / 2;
      P.tip(S('rect', { x: cx - w / 2, y: yb - lay.bh * 0.7, width: w, height: lay.bh * 1.4, fill: q.color, stroke: '#ffffff', 'stroke-width': 0.4 }, s), q.name, [['position', fmtBp(q.a) + '–' + fmtBp(q.b)]]);
      if (!q.label) return;
      const lc = o.enhLabelColor === 'ink' ? pal.ink : q.color;
      if (lay.labPos === 'above') T(s, cx, yt + st.annot * 0.95 * 1.05, q.name, { 'text-anchor': 'middle', 'font-size': st.annot * 0.95, fill: lc, 'font-weight': 700 });
      else {
        const ly = yt + lay.up + lay.bh + st.F * 0.35, flat = lay.enhFlat || !lay.ang;
        if (flat) T(s, cx, ly + lay.fs, q.name, { 'text-anchor': 'middle', 'font-size': lay.fs, fill: lc, 'font-weight': 700 });
        else T(s, cx + lay.fs * 0.3, ly + lay.fs * 0.55, q.name, { 'text-anchor': 'end', 'font-size': lay.fs, fill: lc, 'font-weight': 700, transform: `rotate(${-lay.angle} ${(cx + lay.fs * 0.3).toFixed(2)} ${(ly + lay.fs * 0.55).toFixed(2)})` });
      }
    });
  }
  // the gene models of the other figures (hop.js drawModels): a thin line over the gene, exons as boxes, the name above with an arrow for the direction; the enhancer marks share the rows (or have a row below)
  function genesRefseq(s, x, x0, x1, yt, genes, st, pal, o, lay) {
    const f = st.F, hl = hlOf(o, true), base = o.geneColor || pal.gene || '#0b1f7a', hcol = o.geneHighlightColor || '#111111', g = S('g', null, s), ital = o.italicGenes !== false ? 'italic' : null;
    lay.items.forEach(it => {
      const pl = it.pl; if (!pl) return;
      const ym = yt + lay.rows[pl.row].ym, bold = it.kind === 'e' || hl.has(lay.real[it.i].gene);
      if (it.kind === 'g') {
        const gn = lay.real[it.i], col = hl.has(gn.gene) ? hcol : base, a = x(Math.max(gn.start, x0)), b = x(Math.min(gn.end, x1)), el = S('g', null, g);
        S('line', { x1: a, x2: b, y1: ym, y2: ym, stroke: col, 'stroke-width': 0.6 }, el);
        exonsOf(gn).forEach(e => { const ea = x(Math.max(e[0], x0)), eb = x(Math.min(e[1], x1)); if (eb > ea - 0.1) S('rect', { x: ea, y: ym - f * 0.35, width: Math.max(0.8, eb - ea), height: f * 0.7, fill: col }, el); });
        P.tip(el, gn.gene, [['strand', gn.strand], ['gene body', fmtBp(gn.start) + '–' + fmtBp(gn.end)]]);
      } else {
        const q = lay.enh[it.i], w = it.b - it.a;
        P.tip(S('rect', { x: it.a, y: ym - f * 0.4, width: w, height: f * 0.8, fill: q.color, stroke: '#ffffff', 'stroke-width': 0.4 }, g), q.name, [['position', fmtBp(q.a) + '–' + fmtBp(q.b)]]);
      }
      if (!pl.label) return;
      const k = pl.tier, by = k >= 0 ? ym - f * 0.6 - k * lay.lineH : ym + f * 0.45 + lay.fs * 0.85 + (-k - 1) * lay.lineH, txt = it.kind === 'g' ? lay.mLab(lay.real[it.i]) : lay.enh[it.i].name;
      if (k >= 1) S('line', { x1: pl.lx, x2: pl.lx, y1: by + lay.fs * 0.2, y2: ym - f * 0.45, stroke: pal.muted || '#888888', 'stroke-width': 0.4 }, g);
      else if (k <= -2) S('line', { x1: pl.lx, x2: pl.lx, y1: ym + f * 0.42, y2: by - lay.fs * 0.85 - 1, stroke: pal.muted || '#888888', 'stroke-width': 0.4 }, g);
      if (it.kind === 'g') T(s, pl.lc, by, txt, { 'text-anchor': 'middle', 'font-size': lay.fs, fill: pal.ink, 'font-style': ital, 'font-weight': bold ? 700 : null });
      else T(s, pl.lc, by, txt, { 'text-anchor': 'middle', 'font-size': lay.fs, fill: o.enhLabelColor === 'ink' ? pal.ink : lay.enh[it.i].color, 'font-weight': 700 });
    });
    if (lay.ownRow) {
      const cy = yt + lay.gtH + f * 0.5;
      lay.enh.forEach(q => {
        const a = x(Math.max(q.a, x0)), b = x(Math.min(q.b, x1)), w = Math.max(2.2, b - a), cx = (a + b) / 2;
        P.tip(S('rect', { x: cx - w / 2, y: cy - f * 0.35, width: w, height: f * 0.7, fill: q.color, stroke: '#ffffff', 'stroke-width': 0.4 }, s), q.name, [['position', fmtBp(q.a) + '–' + fmtBp(q.b)]]);
        if (q.label) T(s, cx, cy + f * 0.35 + lay.fs * 1.0, q.name, { 'text-anchor': 'middle', 'font-size': lay.fs, fill: o.enhLabelColor === 'ink' ? pal.ink : q.color, 'font-weight': 700 });
      });
    }
  }
  const genesIn = (ctx, x0, x1, o) => ((ctx.D && ctx.D.locus && ctx.D.locus.genes) || []).filter(g => (o.geneTypes === 'all' || g.type === 'protein_coding') && g.end > x0 && g.start < x1).sort((a, b) => a.start - b.start);

  // ------------------------------------------------------------------ contact map
  const CMAPS = {
    fall: ['#ffffff', '#fff4c9', '#ffd98a', '#ffad4f', '#f8742d', '#de3a1f', '#a60f14', '#5c0408', '#120000'],
    reds: ['#ffffff', '#fee0d2', '#fcbba1', '#fc9272', '#fb6a4a', '#ef3b2c', '#cb181d', '#99000d', '#4d0006'],
    greys: ['#ffffff', '#e0e0e0', '#bdbdbd', '#969696', '#737373', '#525252', '#252525', '#000000'],
    blues: ['#ffffff', '#deebf7', '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b'],
  };
  const hex = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
  function cmapRGB(name) {
    const st = (CMAPS[name] || CMAPS.fall).map(hex), out = new Uint8ClampedArray(256 * 3);
    for (let i = 0; i < 256; i++) { const t = i / 255 * (st.length - 1), k = Math.min(st.length - 2, Math.floor(t)), f = t - k;
      for (let c = 0; c < 3; c++) out[i * 3 + c] = st[k][c] + (st[k + 1][c] - st[k][c]) * f; }
    return out;
  }
  const MAPCACHE = new Map();
  function mapOf(src, res) {
    const m = FD && FD.maps[src] && FD.maps[src][String(res)]; if (!m) return null;
    if (!m.__q) { const b = atob(m.b64), q = new Uint8Array(b.length); for (let i = 0; i < b.length; i++) q[i] = b.charCodeAt(i); m.__q = q; }
    return m;
  }
  const resOptions = src => (FD && FD.maps[src] ? Object.keys(FD.maps[src]).map(Number).sort((a, b) => a - b) : []);
  // the code of the cell holding the genomic pair (a, b), a <= b; -1 outside the data, 0 no contact / masked
  function cell(m, a, b) {
    const i = Math.floor((a - m.start) / m.res), j = Math.floor((b - m.start) / m.res), d = j - i;
    if (i < 0 || j >= m.n || d < 0 || d >= m.nd) return -1;
    return m.__q[i * m.nd + d];
  }
  // auto colour limits (log10): quantiles of the cells of the view at 2+ bins from the diagonal
  function autoLimits(m, x0, x1, maxD) {
    const vals = [], step = Math.max(1, Math.round(((x1 - x0) / m.res) * (maxD / m.res) / 40000));
    for (let a = x0; a < x1; a += m.res * step) for (let d = 2 * m.res; d <= maxD; d += m.res * step) { const c = cell(m, a, a + d); if (c > 0) vals.push(c); }
    vals.sort((p, q) => p - q);
    const v = q => (vals.length ? m.lo + (vals[Math.floor(q * (vals.length - 1))] - 1) / 254 * (m.hi - m.lo) : m.lo);
    return [v(0.05), v(0.995)];
  }
  // draws the rotated band (shape 'band': all contacts up to maxD; 'triangle': only pairs inside the view) into an <image>
  // fill: a masked bin (a few isolated bins the file's balancing left out) takes the row / column of its nearest unmasked neighbour within 3 bins;
  // longer masked stretches stay grey
  function nearOf(m) {
    if (!m.__near) { isMasked(m, 0); m.__near = new Int32Array(m.n);
      for (let i = 0; i < m.n; i++) { let r = i; if (m.__mask[i]) { r = -1; for (let k = 1; k <= 3 && r < 0; k++) { if (i - k >= 0 && !m.__mask[i - k]) r = i - k; else if (i + k < m.n && !m.__mask[i + k]) r = i + k; } if (r < 0) r = i; } m.__near[i] = r; } }
    return m.__near;
  }
  function cellFilled(m, a, b) {
    const nr = nearOf(m); let i = Math.floor((a - m.start) / m.res), j = Math.floor((b - m.start) / m.res);
    if (i < 0 || j >= m.n || j < i) return -1;
    i = nr[i]; j = nr[j]; if (j < i) { const t = i; i = j; j = t; }
    const d = j - i; return d >= m.nd ? -1 : m.__q[i * m.nd + d];
  }
  function mapImage(m, x0, x1, maxD, wPx, hPx, lim, cmap, shape, maskCol, fill) {
    const key = [m.res, m.start, x0, x1, maxD, wPx, hPx, lim[0].toFixed(3), lim[1].toFixed(3), cmap, shape, maskCol, fill ? 1 : 0].join('|');
    if (MAPCACHE.has(key)) return MAPCACHE.get(key);
    const cw = Math.max(10, Math.min(2400, Math.round(wPx * 2))), ch = Math.max(4, Math.min(1400, Math.round(hPx * 2)));
    const cv = document.createElement('canvas'); cv.width = cw; cv.height = ch;
    const c2 = cv.getContext('2d'), img = c2.createImageData(cw, ch), D = img.data, rgb = cmapRGB(cmap), mk = hex(maskCol || '#e9e9e9');
    const lut = new Int16Array(256); for (let q = 1; q < 256; q++) { const lv = m.lo + (q - 1) / 254 * (m.hi - m.lo); lut[q] = Math.max(0, Math.min(255, Math.round((lv - lim[0]) / (lim[1] - lim[0]) * 255))); }
    for (let py = 0; py < ch; py++) {
      const d = (ch - py - 0.5) / ch * maxD;
      for (let px = 0; px < cw; px++) {
        const g = x0 + (x1 - x0) * (px + 0.5) / cw, a = g - d / 2, b = g + d / 2, o = (py * cw + px) * 4;
        if (shape === 'triangle' && (a < x0 || b > x1)) { D[o + 3] = 0; continue; }
        const c = fill ? cellFilled(m, a, b) : cell(m, a, b);
        if (c < 0) { D[o + 3] = 0; continue; }
        if (c === 0) {                                                  // no contact: the bottom of the scale, masked bins (a NaN weight) grey
          const i = Math.floor((a - m.start) / m.res), j = Math.floor((b - m.start) / m.res), rowEmpty = isMasked(m, i), colEmpty = isMasked(m, j);
          if (rowEmpty || colEmpty) { D[o] = mk[0]; D[o + 1] = mk[1]; D[o + 2] = mk[2]; D[o + 3] = 255; continue; }
          D[o] = rgb[0]; D[o + 1] = rgb[1]; D[o + 2] = rgb[2]; D[o + 3] = 255; continue;
        }
        const k = lut[c] * 3; D[o] = rgb[k]; D[o + 1] = rgb[k + 1]; D[o + 2] = rgb[k + 2]; D[o + 3] = 255;
      }
    }
    c2.putImageData(img, 0, 0);
    const url = cv.toDataURL('image/png');
    if (MAPCACHE.size > 24) MAPCACHE.delete(MAPCACHE.keys().next().value);
    MAPCACHE.set(key, url);
    return url;
  }
  function isMasked(m, i) {                                             // a bin whose whole first diagonals are empty: masked in the file
    if (!m.__mask) { m.__mask = new Uint8Array(m.n); for (let r = 0; r < m.n; r++) { let any = false; for (let d = 0; d < Math.min(3, m.nd); d++) if (m.__q[r * m.nd + d]) { any = true; break; } m.__mask[r] = any ? 0 : 1; } }
    return i >= 0 && i < m.n && m.__mask[i] === 1;
  }
  function colorbar(s, xL, yT, w, h, lim, cmap, st, pal, title) {
    const id = 'cb' + Math.random().toString(36).slice(2, 8), defs = S('defs', null, s), lg = S('linearGradient', { id, x1: 0, x2: 1, y1: 0, y2: 0 }, defs);
    (CMAPS[cmap] || CMAPS.fall).forEach((c, i, a) => S('stop', { offset: (i / (a.length - 1)).toFixed(3), 'stop-color': c }, lg));
    S('rect', { x: xL, y: yT, width: w, height: h, fill: `url(#${id})`, stroke: '#9a9a9a', 'stroke-width': 0.4 }, s);
    const sup = v => '10' + String(v).replace('-', '⁻').replace(/\d/g, dd => '⁰¹²³⁴⁵⁶⁷⁸⁹'[dd]);
    const lo = Math.ceil(lim[0]), hi = Math.floor(lim[1]);
    T(s, xL, yT + h + st.annot * 1.05, sup(lo), { 'font-size': st.annot * 0.85, fill: pal.ink });
    T(s, xL + w, yT + h + st.annot * 1.05, sup(hi), { 'text-anchor': 'end', 'font-size': st.annot * 0.85, fill: pal.ink });
    if (title) title.split('\n').forEach((ln, i, a) => T(s, xL + w / 2, yT - st.annot * 0.45 - (a.length - 1 - i) * st.annot * 1.1, ln, { 'text-anchor': 'middle', 'font-size': st.annot * 0.95, fill: pal.ink }));
  }

  // ------------------------------------------------------------------ panel 'locusmap' (Figure 1A)
  const LM_ELEMENTS = ['tad', 'map', 'genes', 'chip', 'scale'];
  const LM_NAMES = { tad: 'TAD bracket', map: 'Contact map', genes: 'Genes', chip: 'ChIP-seq tracks', scale: 'Scale bar and coordinates' };
  const lmElements = o => (Array.isArray(o.elements) && o.elements.length ? o.elements.filter(e => LM_ELEMENTS.includes(e)) : ['tad', 'map', 'genes', 'chip', 'scale']);
  const chipList = o => (Array.isArray(o.chip) ? o.chip : DEFAULT_CHIP).filter(k => CHIP_KEYS.includes(k));
  function locusmap(o, ctx) {
    const W = ctx.width, st = P.sty(o, ctx, 'circle'), pal = ctx.pal, f = st.F;
    const src = o.source === 'rcmc' ? 'rcmc' : 'jusuf', reso = resOptions(src);
    if (!FD || !reso.length) return P.emptyPanel(W, 80, pal, ctx.font, 'fig1_data.js is not loaded: run tools/fig1_export.py');
    const res = reso.includes(+o.res) ? +o.res : (src === 'rcmc' ? 1000 : 1000), m = mapOf(src, res);
    const x0 = num(o.start, src === 'rcmc' ? 122480000 : 122240000), x1 = num(o.end, src === 'rcmc' ? 122915000 : 122960000);
    const els = lmElements(o), chips = els.includes('chip') ? chipList(o) : [];
    const classic = o.chipStyle === 'classic', cbT = o.mapTitle != null ? o.mapTitle : (src === 'rcmc' ? 'RCMC\n(Goel 2023)' : 'Micro-C\n(Jusuf 2026)');
    // room for the colour bar and its title (the y-axis fit measures only tick labels, which the other ChIP look has few of)
    const cbMin = o.colorbar !== false && els.includes('map') ? f * 2.7 + Math.max(0, ...String(cbT || '').split('\n').map(l => P.textW(l, st.annot * 0.95))) / 2 : 0, ytRoom = chipTitleRoom(els.includes('chip') ? chipList(o) : [], st, o, true), ml0 = Math.max(f * 5.2, cbMin, ytRoom);
    const ml = Math.max(P.ml ? P.ml(st, ml0) : ml0, cbMin), mr = f * (o.chipRange === false || classic ? 0.6 : 2.6);
    const x = P.lin(x0, x1, ml, W - mr);
    const genes = els.includes('genes') ? genesIn(ctx, x0, x1, o) : [], lay = genesLayout(genes.length ? genes : [{ gene: 'Nanog' }], x, st, o, x0, x1, { enh: true, label5: false, pos: 'below', gap: 0.1 });
    const maxD = Math.min(num(o.maxDist, 250) * 1000, (m.nd - 1) * m.res, o.shape === 'triangle' ? (x1 - x0) : Infinity);
    const mapH = o.shape === 'triangle' && o.mapHeight == null ? (x(x0 + maxD / 2) - x(x0)) : num(o.mapHeight, 120);
    const tadH = els.includes('tad') ? f * 2.3 : 0, chipH = num(o.chipHeight, classic ? 28 : 15), chipGap = f * num(o.chipGap, classic ? 0.3 : 0.25), ctop = f * num(o.chipTopGap, 0.15);
    const hOf = e => e === 'tad' ? tadH : e === 'map' ? mapH : e === 'genes' ? lay.H : e === 'chip' ? chips.length * (chipH + chipGap) + (chips.length ? ctop : 0) : e === 'scale' ? f * 1.9 : 0;
    const top0 = o.label ? st.letter * num(o.topGap, 1.0) : st.F * 0.4;
    const H = top0 + els.reduce((a, e) => a + hOf(e), 0) + f * 0.3;
    const s = P.svgRoot(W, H, pal);
    P.panelLabel(s, o.label, st, pal);
    const lim0 = autoLimits(m, x0, x1, maxD), lim = [num(o.vmin, lim0[0]), num(o.vmax, lim0[1])];
    const cmap = CMAPS[o.cmap] ? o.cmap : 'fall';
    let y = top0, mapBox = null;
    const zoom = o.zoom !== false ? [num(o.zoomStart, 122700000), num(o.zoomEnd, 122716000)] : null;
    // the zoom window (the region panel B draws; the grey area that the connector to B starts from): a box over the gene and ChIP tracks, open at the bottom towards the connector.
    // Options: o.zoomColor (fill and outline), zoomFillColor, zoomFill (opacity), zoomEdgeColor / zoomEdgeW / zoomEdgeAlpha / zoomDash, zoomEdges ('open' top and sides, 'sides', 'box', 'none'),
    // zoomPad (px added each side), zoomTop (where it starts: 'map' below the contact map, 'mapTop', 'genes', 'panel'), zoomLayer ('over' the tracks, or 'behind' them)
    const ys = {}; { let yy = top0; els.forEach(e => { ys[e] = [yy, yy + hOf(e)]; yy += hOf(e); }); }
    const drawZoom = () => {
      if (!(zoom && zoom[1] > x0 && zoom[0] < x1)) return;
      const pad = num(o.zoomPad, 0), a = x(Math.max(x0, zoom[0])) - pad, b = x(Math.min(x1, zoom[1])) + pad, by = H - f * 0.15, zc = o.zoomColor || '#231f20';
      const gy = o.zoomTop === 'panel' ? top0 : o.zoomTop === 'mapTop' && ys.map ? ys.map[0] : o.zoomTop === 'genes' && ys.genes ? ys.genes[0] : (ys.map ? ys.map[1] : top0);
      const ec = o.zoomEdgeColor || zc, ew = num(o.zoomEdgeW, 0.6), ea = num(o.zoomEdgeAlpha, 0.7), mode = ['sides', 'box', 'none'].includes(o.zoomEdges) ? o.zoomEdges : 'open';
      const dash = ({ dashed: '4 2', dotted: '1 2' })[o.zoomDash] || null;
      const g = S('g', null, s);
      S('rect', { x: a, y: gy, width: Math.max(0, b - a), height: Math.max(0, by - gy), fill: o.zoomFillColor || zc, 'fill-opacity': num(o.zoomFill, 0.07), stroke: 'none' }, g);
      const d = mode === 'open' ? `M${a},${by}V${gy}H${b}V${by}` : mode === 'sides' ? `M${a},${by}V${gy}M${b},${gy}V${by}` : mode === 'box' ? `M${a},${gy}H${b}V${by}H${a}Z` : '';
      if (d && ew > 0) S('path', { d, fill: 'none', stroke: ec, 'stroke-width': ew, 'stroke-opacity': ea, 'stroke-dasharray': dash }, g);
    };
    if (o.zoomLayer === 'behind') drawZoom();
    els.forEach(e => {
      const h = hOf(e), yt = y;
      if (e === 'tad' && o.tad !== false) {
        const a = x(Math.max(x0, num(o.tadStart, 122300000))), b = x(Math.min(x1, num(o.tadEnd, 122890000))), yy = yt + f * 1.55;
        S('path', { d: `M${a},${yy - f * 0.35}V${yy}H${b}V${yy - f * 0.35}`, fill: 'none', stroke: pal.ink, 'stroke-width': 0.8 }, s);
        const kb = Math.round((num(o.tadEnd, 122890000) - num(o.tadStart, 122300000)) / 1000);
        T(s, (a + b) / 2, yy - f * 0.4, (o.tadLabel != null ? o.tadLabel : 'Nanog TAD') + (o.tadSize !== false ? ' · ' + kb + ' kb' : ''), { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
      } else if (e === 'map') {
        const url = mapImage(m, x0, x1, maxD, x.range[1] - x.range[0], h, lim, cmap, o.shape === 'triangle' ? 'triangle' : 'band', o.maskColor || '#e9e9e9', o.fillMasked !== false);
        const im = S('image', { x: x.range[0], y: yt, width: x.range[1] - x.range[0], height: h, preserveAspectRatio: 'none', href: url }, s);
        im.style.imageRendering = 'pixelated';
        const sfull = FD.sources[src];
        P.tip(im, sfull.label, [['bins', (res / 1000) + ' kb'], ['contacts shown', 'up to ' + Math.round(maxD / 1000) + ' kb apart'], ['colour', 'log10 ICE-balanced contacts, ' + lim[0].toFixed(2) + ' to ' + lim[1].toFixed(2)]]);
        if (o.mapFrame) S('rect', { x: x.range[0], y: yt, width: x.range[1] - x.range[0], height: h, fill: 'none', stroke: '#9a9a9a', 'stroke-width': 0.5 }, s);
        if (o.colorbar !== false) colorbar(s, f * 0.3, yt + st.annot * 2.6, Math.min(ml - f * 0.9, f * 4.2), f * 0.55, lim, cmap, st, pal, o.mapTitle != null ? o.mapTitle : (src === 'rcmc' ? 'RCMC\n(Goel 2023)' : 'Micro-C\n(Jusuf 2026)'));
        mapBox = [yt, yt + h];
      } else if (e === 'genes') {
        genesTrack(s, x, x0, x1, yt + f * 0.15, genes, st, pal, o, lay);
      } else if (e === 'chip') {
        const cc = o.chipColors || {}, cm = o.chipMax || {};
        chips.forEach((k, i) => { const ty = yt + ctop + i * (chipH + chipGap); chipTrack(s, x, x0, x1, ty, ty + chipH, { key: k, color: cc[k], max: +cm[k] }, st, pal, o, ctx); });
        chipTitleDraw(s, st, pal, o, yt + ctop, yt + ctop + chips.length * (chipH + chipGap) - chipGap, true);
      } else if (e === 'scale') {
        const len = num(o.scaleKb, 50) * 1000, a = x.range[0], b = x(x0 + len), yy = yt + f * 0.9;
        S('line', { x1: a, x2: b, y1: yy, y2: yy, stroke: pal.ink, 'stroke-width': 1.2 }, s);
        T(s, (a + b) / 2, yy + f * 0.95, Math.round(len / 1000) + ' kb', { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.ink });
        if (o.coordText !== false) T(s, x.range[1], yy + f * 0.3, `chr6:${fmtBp(x0)}–${fmtBp(x1)} (mm10)`, { 'text-anchor': 'end', 'font-size': st.annot * 0.95, fill: pal.muted || '#777' });
      }
      y += h;
    });
    if (o.zoomLayer !== 'behind') drawZoom();
    s.__gmap = { x: bp => x(bp), bottom: H, x0, x1 };
    return s;
  }

  // ------------------------------------------------------------------ virtual 4C rows
  // source: 'jusuf' | 'rcmc' (computed here from both viewpoints) | 'rcmc_dmso' | 'rcmc_iaa' (RCMC_DATA: Nanog promoter only, 500 bp, already smoothed)
  function v4c(o) {
    const src = o.c4src || 'jusuf', vp = o.vp === 'nanog' ? 'nanog' : '5SE';
    if (src === 'rcmc_dmso' || src === 'rcmc_iaa') {
      const R = window.RCMC_DATA, t = R && R.track; if (!t) return null;
      const col = src === 'rcmc_dmso' ? t.A : t.B;
      return { pos: t.start.map(s => s + 250), val: col.slice(), res: 500, vpc: R.meta.vp, unit: 'contacts per 1,000', label: src === 'rcmc_dmso' ? 'RCMC, DMSO (Goel 2023)' : 'RCMC, IAA: RAD21 depleted (Goel 2023)', fixedVp: true };
    }
    const S0 = FD && FD.v4c[src] && FD.v4c[src][vp]; if (!S0) return null;
    const ress = Object.keys(S0).map(Number).sort((a, b) => a - b), res = ress.includes(+o.c4res) ? +o.c4res : (ress.includes(1000) ? 1000 : ress[0]), r = S0[String(res)];
    const vw = FD.meta.viewpoints[vp].win, vpc = (vw[0] + vw[1]) / 2, mode = o.c4val || 'raw';
    const pos = r.bal.map((_, i) => r.start + (i + 0.5) * r.res), val = r.bal.map((b, i) => {
      if (mode === 'raw') return r.raw[i];
      if (b == null) return NaN;
      if (mode === 'oe') { const d = Math.abs(i - Math.round((vpc - r.start) / r.res - 0.5)), e = r.exp[d]; return e > 0 ? b / e : NaN; }
      return b * 1000;
    });
    const k = Math.max(1, Math.round(num(o.c4smooth, 1)));
    const sm = k > 1 ? val.map((_, i) => { let s = 0, n = 0; for (let j = i - Math.floor(k / 2); j <= i + Math.floor((k - 1) / 2); j++) if (j >= 0 && j < val.length && fin(val[j])) { s += val[j]; n++; } return n ? s / n : NaN; }) : val;
    const ex = num(o.c4excl, 2) * 1000;                                // the bins at the viewpoint itself are left out (self-ligation, the probe)
    const out = sm.map((v, i) => (Math.abs(pos[i] - vpc) < ex + r.res / 2 ? NaN : v));
    return { pos, val: out, res: r.res, vpc, vw, unit: mode === 'raw' ? 'read pairs' : mode === 'oe' ? 'observed / expected' : 'balanced contacts × 1,000', label: FD.sources[src].label };
  }

  // ------------------------------------------------------------------ integrations of the hopping pools
  const SETS = { HP2396: { label: '−5SE pool (HP2396)', color: '#4d4d4d' }, HP2715: { label: '−45SE pool (HP2715)', color: '#d1495b' }, all: { label: 'both pools (−5SE and −45SE)', color: '#4d4d4d' } };
  function integrations(o, x0, x1) {
    const H = window.HOP; if (!H || !H.ROWS) return [];
    const which = o.ints === 'HP2715' ? ['HP2715'] : o.ints === 'both' || o.ints === 'combined' ? ['HP2396', 'HP2715'] : ['HP2396'];
    const minReads = num(o.minReads, 0), out = [];
    H.withVer(o, () => which.forEach(k => {
      const seen = new Set();
      (H.ROWS[k] || []).forEach(r => {
        if (!(r.x >= x0 && r.x <= x1) || (r.reads || 0) < minReads) return;
        const key = r.x + r.strand;
        if (o.unique !== false) { if (seen.has(key)) return; seen.add(key); }
        out.push({ set: k, x: r.x, strand: r.strand, pool: r.pool, y: r.y, reads: r.reads });
      });
    }));
    return out;
  }
  // a beeswarm along x: each point at the smallest |offset| that does not overlap the ones placed before
  function swarm(pts, x, r) {
    const placed = [], out = [];
    pts.slice().sort((a, b) => a.x - b.x).forEach(p => {
      const px = x(p.x); let best = 0;
      for (let k = 0; k < 400; k++) {
        const off = (k % 2 ? 1 : -1) * Math.ceil(k / 2) * r * 0.9;
        if (!placed.some(q => Math.abs(q.px - px) < 2 * r && Math.abs(q.off - off) < 2 * r * 0.95)) { best = off; break; }
      }
      placed.push({ px, off: best }); if (placed.length > 80) placed.splice(0, placed.length - 80);
      out.push(Object.assign({}, p, { px, off: best }));
    });
    return out;
  }

  // ------------------------------------------------------------------ panel 'intmap' (Figure 1E)
  const IM_ELEMENTS = ['genes', 'chip', 'title', 'c4', 'hist', 'dots', 'axis'];
  const IM_NAMES = { genes: 'Genes', chip: 'ChIP-seq tracks', title: 'Viewpoint title and scale bar', c4: 'Virtual 4C', hist: 'Integrations per bin', dots: 'Every integration (beeswarm)', axis: 'Coordinates (Mb)' };
  const imElements = o => (Array.isArray(o.elements) && o.elements.length ? o.elements.filter(e => IM_ELEMENTS.includes(e)) : ['genes', 'title', 'c4', 'hist', 'dots']);
  function intmap(o, ctx) {
    const W = ctx.width, st = P.sty(o, ctx, 'circle'), pal = ctx.pal, f = st.F;
    const x0 = num(o.start, 122475000), x1 = num(o.end, 122900000), els = imElements(o);
    const ml0 = Math.max(st.tick * 3.4 + st.lab * 1.6, chipTitleRoom(els.includes('chip') ? chipList(o) : [], st, o, false)), ml = P.ml ? P.ml(st, ml0) : Math.max(f * 4.6, ml0), mr = f * 0.8;
    const x = P.lin(x0, x1, ml, W - mr);
    const genes = els.includes('genes') ? genesIn(ctx, x0, x1, o) : [], lay = genesLayout(genes.length ? genes : [{ gene: 'Nanog' }], x, st, o, x0, x1, { enh: false, label5: true, pos: 'above', gap: 0.5 });
    const classic = o.chipStyle === 'classic', chips = els.includes('chip') ? chipList(o) : [], chipH = num(o.chipHeight, classic ? 28 : 15), chipGap = f * num(o.chipGap, classic ? 0.3 : 0.25), ctop = f * num(o.chipTopGap, 0.15);
    const C4 = els.includes('c4') || els.includes('title') ? v4c(o) : null;
    const ints = integrations(o, x0, x1), binBp = Math.max(500, num(o.binKb, 7) * 1000);
    const vpc = C4 ? C4.vpc : (SE5[0] + SE5[1]) / 2;
    const anchor = o.binAnchor === 'start' ? x0 : vpc - binBp / 2;      // bins centred on the viewpoint (default) or starting at the left edge
    const b0 = Math.floor((x0 - anchor) / binBp), b1 = Math.ceil((x1 - anchor) / binBp), nb = b1 - b0;
    const comb = o.ints === 'combined', which = o.ints === 'HP2715' ? ['HP2715'] : o.ints === 'both' || comb ? ['HP2396', 'HP2715'] : ['HP2396'];
    const hw = comb ? ['all'] : which;        // the series of the histogram: one when the two pools are combined
    const counts = hw.map(() => new Array(nb).fill(0));
    ints.forEach(p => { const bi = Math.floor((p.x - anchor) / binBp) - b0; if (bi >= 0 && bi < nb) counts[comb ? 0 : which.indexOf(p.set)][bi]++; });
    const tot = counts[0].map((_, i) => counts.reduce((a, c) => a + c[i], 0));
    const dotR = f * 0.16 * num(o.dotSize, 1);
    const sw = els.includes('dots') ? swarm(ints, x, dotR) : [];
    const maxOff = Math.max(0, ...sw.map(p => Math.abs(p.off)));
    const dotsH = els.includes('dots') ? Math.max(f * 1.6, Math.min(num(o.dotsMaxH, 70), 2 * (maxOff + dotR) + f * 0.6)) : 0;
    const swK = maxOff > 0 ? Math.min(1, (dotsH / 2 - dotR - f * 0.2) / maxOff) : 1;    // a swarm taller than its strip is squeezed (the dots then overlap)
    // the viewpoint title and the scale bar: the sizes of the text of panel A (the scale bar like A's scale bar, the title like its TAD label); the slot is as high as they need
    const sbFs = st.annot * num(o.scaleSize, 1), vpFs = st.lab * num(o.vpTitleSize, 1), sbY = Math.max(sbFs * 1.05, vpFs * 0.8 - f * 0.4) + f * 0.4, titleH = sbY + f * 0.55;
    const hOf = e => e === 'genes' ? lay.H : e === 'chip' ? chips.length * (chipH + chipGap) + ctop : e === 'title' ? titleH : e === 'c4' ? num(o.c4Height, 110) : e === 'hist' ? num(o.histHeight, 110) : e === 'dots' ? dotsH : e === 'axis' ? st.tick * 1.6 + st.lab * 1.5 : 0;
    const top0 = o.label ? st.letter * num(o.topGap, 1.42) : st.F * 0.4, H = top0 + els.reduce((a, e) => a + hOf(e), 0) + f * 0.4;
    const s = P.svgRoot(W, H, pal);
    P.panelLabel(s, o.label, st, pal);
    const cols = { HP2396: o.color5 || SETS.HP2396.color, HP2715: o.color45 || SETS.HP2715.color, all: o.colorAll || o.color5 || SETS.all.color };
    let y = top0; const dataBand = [];
    els.forEach(e => {
      const h = hOf(e), yt = y, yb = y + h;
      if (e === 'genes') genesTrack(s, x, x0, x1, yt + f * 0.15, genes, st, pal, o, lay);
      else if (e === 'chip') { const cc = o.chipColors || {}, cm = o.chipMax || {}; chips.forEach((k, i) => { const ty = yt + ctop + i * (chipH + chipGap); chipTrack(s, x, x0, x1, ty, ty + chipH, { key: k, color: cc[k], max: +cm[k] }, st, pal, o, ctx); });
        chipTitleDraw(s, st, pal, o, yt + ctop, yt + ctop + chips.length * (chipH + chipGap) - chipGap, false); }
      else if (e === 'title') {
        const len = num(o.scaleKb, 50) * 1000, a = x.range[0] + f * 0.6, b = x(x0 + len) + f * 0.6;
        T(s, (a + b) / 2, yt + sbFs * 1.05, Math.round(len / 1000) + ' kb', { 'text-anchor': 'middle', 'font-size': sbFs, fill: pal.ink });
        S('line', { x1: a, x2: b, y1: yt + sbY, y2: yt + sbY, stroke: pal.ink, 'stroke-width': 1 }, s);
        const vpl = o.vp === 'nanog' || (C4 && C4.fixedVp) ? 'Nanog promoter' : '−5SE';
        if (o.vpTitleShow !== false) T(s, x(vpc), yt + sbY + vpFs * 0.3, o.vpTitle != null ? o.vpTitle : 'Viewpoint: ' + vpl, { 'text-anchor': 'middle', 'font-size': vpFs, fill: pal.ink });
      } else if (e === 'c4') {
        dataBand.push([yt, yb]);
        if (!C4) { T(s, x.range[0] + 4, (yt + yb) / 2, 'No virtual 4C for this source and viewpoint', { 'font-size': st.annot, fill: pal.muted || '#777' }); }
        else {
          const ii = C4.pos.map((p, i) => i).filter(i => C4.pos[i] >= x0 && C4.pos[i] <= x1 && fin(C4.val[i]));
          // auto top: the highest value more than o.c4capKb (10 kb) from the viewpoint, so the steep rise next to it does not flatten the rest (it is clipped at the top)
          const capD = num(o.c4capKb, 10) * 1000, far = ii.filter(i => Math.abs(C4.pos[i] - C4.vpc) > capD);
          const vmax = num(o.c4Max, Math.max(1e-9, ...(far.length ? far : ii).map(i => C4.val[i])) * 1.08), yy = P.lin(0, vmax, yb - f * 0.2, yt + f * 0.4);
          let d = '', pen = false;
          C4.pos.forEach((p, i) => { if (p < x0 || p > x1) return; const v = C4.val[i]; if (!fin(v)) { pen = false; return; } d += (pen ? 'L' : 'M') + x(p).toFixed(2) + ',' + yy(Math.min(v, vmax)).toFixed(2); pen = true; });
          const c4c = o.c4Color || '#111111';
          if (o.c4Fill) S('path', { d: d + `L${x(Math.min(x1, C4.pos[ii[ii.length - 1]] || x1))},${yy(0)}L${x(Math.max(x0, C4.pos[ii[0]] || x0))},${yy(0)}Z`, fill: c4c, 'fill-opacity': 0.15, stroke: 'none' }, s);
          P.tip(S('path', { d, fill: 'none', stroke: c4c, 'stroke-width': 0.7 * st.lineW, 'stroke-linejoin': 'round' }, s), C4.label, [['viewpoint', fmtBp(C4.vpc)], ['bins', C4.res + ' bp'], ['value', C4.unit]]);
          P.axisY(s, yy, x.range[0], pal, st, { n: 4 });
          S('line', { x1: x.range[0], x2: x.range[1], y1: yy(0), y2: yy(0), stroke: pal.axis, 'stroke-width': st.axisW }, s);
          const tt = o.c4Ylab != null ? o.c4Ylab : (o.c4val === 'oe' ? '4C, obs/exp' : o.c4val === 'bal' || C4.fixedVp ? '4C contacts' : '4C counts');
          if (tt) P.yTitle(s, st.lab * 0.9, (yt + yb) / 2, tt, st, pal);
          if (o.c4Source) T(s, x.range[0] + f * 0.5, yt + st.annot * 1.3, C4.label + (C4.fixedVp ? '' : ' · ' + (C4.res / 1000) + '-kb bins'), { 'font-size': st.annot, fill: pal.muted || '#666' });
          if (o.c4Leg !== false) {
            const nm = o.c4LegText ? o.c4LegText : (C4NAMES[o.c4src || 'jusuf'] || C4.label) + (o.c4LegBins && !C4.fixedVp ? ', ' + (C4.res >= 1000 ? (C4.res / 1000) + '-kb' : C4.res + '-bp') + ' bins' : '');
            cornerNote(s, st, pal, nm, { pos: o.c4LegPos, size: o.c4LegSize, color: o.c4LegColor, key: o.c4LegKey !== false, keyColor: c4c }, [x.range[0], x.range[1]], yt, yb, 'tl');
          }
        }
      } else if (e === 'hist') {
        dataBand.push([yt, yb]);
        const ymax = num(o.histMax, Math.max(1, ...tot) * 1.08), yy = P.lin(0, ymax, yb, yt + f * 0.4);
        counts.forEach((c, si) => c.forEach((n, i) => {
          if (!n) return;
          const below = counts.slice(0, si).reduce((a, cc) => a + cc[i], 0), a = anchor + (b0 + i) * binBp, b = a + binBp;
          const xa = x(Math.max(a, x0)), xb = x(Math.min(b, x1)); if (xb <= xa) return;
          P.tip(S('rect', { x: xa + 0.15, y: yy(below + n), width: Math.max(0.3, xb - xa - 0.3), height: yy(below) - yy(below + n), fill: cols[hw[si]], 'fill-opacity': num(o.histAlpha, 0.75) }, s),
            SETS[hw[si]].label, [['bin', fmtBp(a) + '–' + fmtBp(b)], ['integrations', String(n)]]);
        }));
        P.axisY(s, yy, x.range[0], pal, st, { n: 4 });
        S('line', { x1: x.range[0], x2: x.range[1], y1: yb, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
        const tt = o.histYlab != null ? o.histYlab : (o.unique === false ? 'Integrations' : 'Unique integrations');
        if (tt) P.yTitle(s, st.lab * 0.9, (yt + yb) / 2, tt, st, pal);
        const binTxt = (binBp / 1000) + '-kb bins', hTxt = o.histLegText ? String(o.histLegText).replace(/\{bin\}/g, binTxt).replace(/\{n\}/g, String(ints.length))
          : [o.histLegBins !== false ? binTxt : null, o.histLegCount !== false ? ints.length + ' integrations' : null].filter(Boolean).join(' · ');
        if (o.binNote !== false) cornerNote(s, st, pal, hTxt, { pos: o.histLegPos, size: o.histLegSize, color: o.histLegColor || pal.muted || '#666666' }, [x.range[0], x.range[1]], yt, yb, 'tr');
        if ((o.legend != null ? !!o.legend : hw.length > 1)) poolLegend(s, st, pal, o, hw, cols, [x.range[0], x.range[1]], yt, yb);
      } else if (e === 'dots') {
        dataBand.push([yt, yb]);
        const cy = (yt + yb) / 2, a = Object.assign({}, st, { ptAlpha: num(o.dotAlpha, 0.55), ptStroke: false });
        sw.forEach(p => P.tip(P.mark(s, 'circle', p.px, cy + p.off * swK, dotR, cols[comb ? 'all' : p.set], a), SETS[p.set].label + ' · ' + fmtBp(p.x), [['strand', p.strand], ['pool', p.pool], ['reads', String(p.reads)]]));
        S('rect', { x: x.range[0], y: yt, width: x.range[1] - x.range[0], height: h, fill: 'none', stroke: pal.axis, 'stroke-width': st.axisW }, s);
      } else if (e === 'axis') {
        P.axisX(s, x, yt, pal, st, { n: 6, fmt: v => (v / 1e6).toFixed(2) });
        T(s, (x.range[0] + x.range[1]) / 2, yt + st.tick * 1.6 + st.lab * 1.2, 'chr6 (Mb, mm10)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
      }
      y = yb;
    });
    // gene bodies and the viewpoint across the data tracks
    if (dataBand.length) {
      const t0 = Math.min(...dataBand.map(b => b[0])), t1 = Math.max(...dataBand.map(b => b[1]));
      const bg = S('g', null); s.insertBefore(bg, s.firstChild);
      if (o.bgGenes !== false) genes.forEach(g => S('rect', { x: x(Math.max(g.start, x0)), y: t0, width: Math.max(0.5, x(Math.min(g.end, x1)) - x(Math.max(g.start, x0))), height: t1 - t0, fill: o.bgGeneColor || '#9aa4ae', 'fill-opacity': num(o.bgGeneAlpha, 0.12) }, bg));
      if (o.vpLine !== false) S('line', { x1: x(vpc), x2: x(vpc), y1: t0, y2: t1, stroke: o.vpColor || '#2b4cc4', 'stroke-width': 1.1 }, s);
    }
    s.__gmap = { x: bp => x(bp), bottom: H, x0, x1 };
    return s;
  }

  window.FIG1 = { ok: !!FD, locusmap, intmap, v4c, integrations, genesTrack, genesLayout, chipTrack, ENH, C4NAMES, chipColorOf, CHIP_KEYS, CHIP_COLORS, DEFAULT_CHIP, CMAPS, LM_ELEMENTS, LM_NAMES, lmElements,
                  IM_ELEMENTS, IM_NAMES, imElements, resOptions, SETS, SE5 };
})();
