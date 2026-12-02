/* Nanog Locus Explorer - the sorting gates of one integration as a histogram (11 Nov 2026).
   Data: window.GATE_DATA (gate_data.js, from fig3_new/gate_shares_export.R): for every integration of every sorted pool, the share of its cells in
   each gate P1..P8 (P1..P6 for the 6-gate GFP sorts), i.e. the weights of calculate_fluorescence_score() in the processing script, which give
   its mean MFI as sum(share x gate MFI) - checked to 1e-15 for every integration. Three versions, as the sort-seq data of the explorer
   (o.ssVersion): new (v9, the default), rerun (all library reactions), orig (v8 as written).
   Used by: the tooltip of the dots in "Hopping screen along the locus" (hop.js), and the panel type 'gatehist' (Figure 1F). */
(function () {
  'use strict';
  const G = window.GATE_DATA, P = window.Plots;
  if (!G || !P) return;
  const { S, T } = P;
  const fin = Number.isFinite;
  const fmtBp = v => Math.round(v).toLocaleString('en-US');

  // ---- data
  const VER = v => (v === 'orig' || v === 'rerun' ? v : 'new');
  const poolName = p => String(p || '').replace(/_basecorr$/, '');           // the offset-corrected pools are the same sorts
  function table(v, pool) {
    const t = G[VER(v)] && G[VER(v)][poolName(pool)];
    if (!t) return null;
    if (!t.__map) {
      const m = new Map();
      t.start.forEach((s, i) => { const k = t.chr[i] + ':' + s + ':' + t.strand[i]; if (!m.has(k)) m.set(k, []); m.get(k).push(i); });
      t.__map = m; t.__s = t.s.map(x => x.split(',').map(Number));
    }
    return t;
  }
  function rec(t, pool, i, v) {
    const gm = G.gates[poolName(pool)] || { gates: [], mfi: [], abund: [] };
    return { pool: poolName(pool), v: VER(v), chr: t.chr[i], start: t.start[i], raw: t.raw[i] || null, strand: t.strand[i], mfi: t.mfi[i], share: t.share[i], y: t.y[i],
             shares: t.__s[i].map(x => x / 1000), gates: gm.gates, gmfi: gm.mfi, abund: gm.abund };
  }
  // the integration at (chr, start, strand) of a pool; positions inside the reporter tag share one coordinate, the log2 score y picks among them
  // A dot of the Old version that the emulated v8 run does not hold (the screens that exist only in the re-run, and a few dozen rows of the later
  // pools where the server's v8 run and the emulation differ) takes its shares from the re-run, then from the new data; rec.from says so.
  function find(v, pool, chr, start, strand, y) {
    const order = [VER(v)].concat(['rerun', 'new', 'orig'].filter(q => q !== VER(v)));
    for (const q of order) { const r = find1(q, pool, chr, start, strand, y); if (r) { if (q !== VER(v)) r.from = q; return r; } }
    return null;
  }
  function find1(v, pool, chr, start, strand, y) {
    const t = table(v, pool); if (!t) return null;
    const ix = t.__map.get(chr + ':' + Math.round(start) + ':' + strand); if (!ix) return null;
    let i = ix[0];
    if (ix.length > 1 && fin(y)) i = ix.reduce((b, j) => (Math.abs(t.y[j] - y) < Math.abs(t.y[b] - y) ? j : b), ix[0]);
    return rec(t, pool, i, v);
  }
  // an item of the panel: { pool, chr, start, strand, raw } (raw tells apart integrations at one corrected coordinate)
  function findItem(v, it) {
    const t = it && table(v, it.pool); if (!t) return null;
    const ix = t.__map.get(it.chr + ':' + it.start + ':' + it.strand); if (!ix) return null;
    const i = ix.find(j => (t.raw[j] || null) === (it.raw || null));
    return rec(t, it.pool, i != null ? i : ix[0], v);
  }
  const pools = v => Object.keys(G[VER(v)] || {}).sort();
  // every integration of a pool, for the menus: [{ key, label, rec-ish }] in genome order (chr6 Nanog locus first)
  function listOf(v, pool) {
    const t = table(v, pool); if (!t) return [];
    const out = t.start.map((s, i) => ({ i, chr: t.chr[i], start: s, raw: t.raw[i] || null, strand: t.strand[i], mfi: t.mfi[i], share: t.share[i] }));
    const inL = r => r.chr === 'chr6' && r.start > 122300000 && r.start < 122900000;
    const cn = c => { const m = /^chr(\d+|X|Y)$/.exec(c); return m ? (m[1] === 'X' ? 100 : m[1] === 'Y' ? 101 : +m[1]) : 200; };
    return out.sort((a, b) => (inL(b) - inL(a)) || (cn(a.chr) - cn(b.chr)) || (a.start - b.start) || ((a.raw || 0) - (b.raw || 0)));
  }

  // ---- colours of the gates: the sort's low-to-high ramp (Figure 1F: red for low Nanog-mTurquoise, blue for high)
  const RAMPS = {
    nanog: ['#c40000', '#d64545', '#d58080', '#d9b3b6', '#c2e0ef', '#83cbec', '#3fb5ea', '#00a0e2'],
    gfp: ['#b9b9b9', '#a8cfa0', '#8cc47f', '#6db65c', '#4a9f3c', '#2c7f22'],
    fig1d: ['#db0000', '#d83c3d', '#d67878', '#d4b4b5', '#b4cfda', '#78c7e5', '#3dc1f2', '#00bbff'],   // the P1–P8 swatches of the drawing in Figure 1D
    grey: ['#d9d9d9', '#bdbdbd', '#a3a3a3', '#8a8a8a', '#707070', '#575757', '#3d3d3d', '#242424'],
  };
  const hex = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
  function rampAt(ramp, t) {
    const n = ramp.length - 1, x = Math.max(0, Math.min(1, t)) * n, i = Math.min(n - 1, Math.floor(x)), f = x - i, a = hex(ramp[i]), b = hex(ramp[i + 1]);
    return '#' + a.map((c, k) => Math.round(c + (b[k] - c) * f).toString(16).padStart(2, '0')).join('');
  }
  function gateColors(n, o) {
    o = o || {};
    if (o.scheme === 'mono') return Array.from({ length: n }, () => o.monoColor || '#4d4d4d');
    if (o.scheme === 'custom' && Array.isArray(o.gateColors) && o.gateColors.length) return Array.from({ length: n }, (_, i) => o.gateColors[i] || o.gateColors[o.gateColors.length - 1]);
    const r = RAMPS[o.scheme] || RAMPS.nanog;
    return n === r.length ? r.slice() : Array.from({ length: n }, (_, i) => rampAt(r, n > 1 ? i / (n - 1) : 0));
  }

  // the colour swatches under the bars: plain boxes, or the tubes of Figure 1D (flat top, rounded bottom corners, thin black outline; their width is 0.71 of the pitch and their height 0.319 of their width)
  const TUBE = { w: 0.71, hw: 0.319, rx: 1.05 / 9.37, ry: 0.87 / 2.99, line: 0.25 / 9.37 };
  const swatchH = (opt, f, w, n) => opt.swatchStyle === 'fig1d' ? ((w - 2 * w * 0.035) / n) * TUBE.w * TUBE.hw : Math.max(2.5, f * 0.42);
  function tube(g, cx, y, w, h, fill) {
    const x = cx - w / 2, rx = w * TUBE.rx, ry = h * TUBE.ry;
    S('path', { d: `M${x},${y}h${w}v${h - ry}c0,${ry * 0.55} ${-rx * 0.45},${ry} ${-rx},${ry}h${-(w - 2 * rx)}c${-rx * 0.55},0 ${-rx},${-ry * 0.45} ${-rx},${-ry}Z`, fill, stroke: '#000000', 'stroke-width': Math.max(0.12, w * TUBE.line), 'stroke-linejoin': 'round' }, g);
  }

  // ---- one histogram, into g at (x, y), w x h for the bars; returns the height used below the bars (swatches, labels)
  // opt: { dark, colors, yMax, swatches, gateLabels, mean, share, font, ink, axis, frame, yAxis }
  function draw(g, x, y, w, h, r, opt) {
    const n = r.shares.length, cols = opt.colors || gateColors(n, {}), f = opt.font || 10;
    const bg = opt.dark ? '#000000' : (opt.bg || '#ffffff'), ink = opt.dark ? '#ffffff' : (opt.ink || '#111111');
    if (opt.dark || opt.frame !== false) S('rect', { x, y, width: w, height: h, fill: bg, stroke: opt.dark ? 'none' : (opt.frameColor || '#bdbdbd'), 'stroke-width': opt.dark ? 0 : 0.6 }, g);
    const yMax = opt.yMax > 0 ? opt.yMax : Math.max(0.05, Math.max(...r.shares) * 1.12);
    const top = y + (opt.mean !== false || opt.share !== false ? f * 1.55 : f * 0.4), base = y + h, ph = base - top;
    const pad = w * 0.035, bw = (w - 2 * pad) / n, gap = Math.min(bw * 0.12, 3);
    if (opt.yAxis) {
      const yy = P.lin(0, yMax, base, top), tk = P.ticks(0, yMax, 3);
      tk.forEach(v => { if (v > yMax + 1e-9) return; S('line', { x1: x - 2.5, x2: x, y1: yy(v), y2: yy(v), stroke: opt.axis || '#333333', 'stroke-width': 0.6 }, g);
        T(g, x - 3.5, yy(v) + f * 0.3, Math.round(v * 100) + '%', { 'text-anchor': 'end', 'font-size': f * 0.8, fill: opt.ink || '#333333' }); });
    }
    r.shares.forEach((s, i) => {
      const bh = Math.max(0, Math.min(1, s / yMax)) * ph;
      if (bh > 0) S('rect', { x: x + pad + i * bw + gap / 2, y: base - bh, width: bw - gap, height: bh, fill: cols[i] }, g);
    });
    if (opt.mean !== false) T(g, x + f * 0.4, y + f * 1.05, (opt.meanLabel != null ? opt.meanLabel : 'Mean: ') + Math.round(r.mfi).toLocaleString('en-US'), { 'font-size': f * 0.92, fill: ink });
    if (opt.share !== false && fin(r.share)) T(g, x + w - f * 0.4, y + f * 1.05, (+r.share.toPrecision(2)) + '%', { 'text-anchor': 'end', 'font-size': f * 0.92, fill: ink });
    let below = 0;
    if (opt.swatches !== false) {
      const sh = swatchH(opt, f, w, n), sy = base + f * 0.3;
      if (opt.swatchStyle === 'fig1d') { const sc = gateColors(n, { scheme: 'fig1d' }), sw = bw * TUBE.w; r.shares.forEach((_, i) => tube(g, x + pad + (i + 0.5) * bw, sy, sw, sh, sc[i])); }
      else r.shares.forEach((_, i) => S('rect', { x: x + pad + i * bw + gap / 2, y: sy, width: bw - gap, height: sh, fill: cols[i], stroke: opt.dark ? 'none' : '#00000022', 'stroke-width': 0.3 }, g));
      below = f * 0.3 + sh;
    }
    if (opt.gateLabels !== false) {
      const ly = base + below + f * 1.05, labs = r.gates.length === n ? r.gates : r.shares.map((_, i) => 'P' + (i + 1));
      // the names shrink to fit a narrow bar (down to 60% of the font); narrower still, only the first and last are written
      const wMax = Math.max(...labs.map(l => P.textW(l, f * 0.85))), fs = Math.max(f * 0.6, Math.min(f * 0.85, f * 0.85 * (bw * 0.92) / wMax)), all = P.textW(labs[0], fs) <= bw * 0.98;
      labs.forEach((lab, i) => { if (all || i === 0 || i === n - 1) T(g, x + pad + (i + 0.5) * bw, ly, lab, { 'text-anchor': 'middle', 'font-size': fs, fill: opt.ink || '#111111' }); });
      below += f * 1.25;
    }
    return below;
  }

  // ---- the tooltip of a dot (app.js showTip calls t.extra())
  function tipNode(v, pool, chr, start, strand, y) {
    const r = find(v, pool, chr, start, strand, y);
    const div = document.createElement('div');
    div.style.cssText = 'margin-top:6px;border-top:1px solid var(--line);padding-top:5px';
    if (!r) { div.className = 'hint'; div.textContent = 'No gate shares for this integration.'; return div; }
    const W = 248, H = 104, f = 11;
    const s = S('svg', { width: W, height: H + 30, viewBox: `0 0 ${W} ${H + 30}`, style: 'display:block' });
    const cs = getComputedStyle(document.documentElement), ink = (cs.getPropertyValue('--ink') || '#111').trim(), line = (cs.getPropertyValue('--line') || '#ccc').trim();
    const nG = r.shares.length, cols = gateColors(nG, { scheme: /GFP/.test(r.pool) && nG === 6 ? 'gfp' : 'nanog' });
    draw(s, 1, 2, W - 2, H, r, { colors: cols, font: f, ink, bg: 'transparent', frameColor: line, yMax: 1, mean: true, share: true, meanLabel: 'Mean MFI: ' });
    div.appendChild(s);
    const cap = document.createElement('div'); cap.style.cssText = 'font-size:11px;color:var(--muted);margin-top:2px';
    cap.textContent = `Share of this integration's cells per sorting gate (${r.gates[0] || 'P1'} lowest to ${r.gates[nG - 1] || 'P8'} highest)` + (r.raw ? `; mapped at ${fmtBp(r.raw)} before the launch-pad / tag correction` : '') +
      (r.from ? `; shares from the ${r.from === 'rerun' ? 'first re-run' : r.from === 'new' ? 'new' : 'old'} data (this version has none for it)` : '') + '.';
    div.appendChild(cap);
    return div;
  }

  // ---- panel 'gatehist' (Figure 1F): one histogram per chosen integration, side by side
  const DEFAULT_ITEMS = [
    { pool: 'HP2396#3-mT_rep1', chr: 'chr6', start: 122713548, raw: 122712707, strand: '+', title: 'ΔmTurq', sub: 'phenotype' },
    { pool: 'HP2396#3-mT_rep1', chr: 'chr17', start: 24345810, raw: null, strand: '+', title: 'Δ-5SE', sub: 'phenotype' },
    { pool: 'HP2396#3-mT_rep1', chr: 'chr6', start: 122706610, raw: 122705256, strand: '+', title: 'WT', sub: 'phenotype' },
  ];
  const itemsOf = o => (Array.isArray(o.items) && o.items.length ? o.items : DEFAULT_ITEMS);
  const coordTxt = (it, r, o) => {
    const pos = o.coord === 'raw' && (r ? r.raw : it.raw) ? (r ? r.raw : it.raw) : (r ? r.start : it.start);
    return `${it.chr}:${o.coordSep === false ? '' : ' '}${fmtBp(pos)} (${it.strand})`;
  };
  // The locus cartoons above the histograms (12 Nov 2026), copied unchanged from the drawing of Figure 1F (mv20260928_Figure1.svg, fig1_art.js part F, y 605-617 pt):
  // the enhancer (the reporter cassette) and the Nanog gene on one line, an arc where the enhancer contacts the promoter. it.cartoon names one ('dmturq' | 'd5se' | 'wt' | 'none');
  // without it the title picks one (ΔmTurq, Δ-5SE, WT). Drawn at o.cartoonScale (0.97) of the plot width, as in the drawing; o.cartoons === false turns them off.
  const CARTOONS = {
    dmturq: { x0: 309.04, svg: "<line x1=\"315.91\" y1=\"614.67\" x2=\"373.41\" y2=\"614.67\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><g><line x1=\"332.73\" y1=\"610.94\" x2=\"332.73\" y2=\"614.6\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><line x1=\"332.68\" y1=\"611.02\" x2=\"334.5\" y2=\"611.02\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><polygon points=\"334.47 610.33 335.29 611.02 334.47 611.7 334.47 610.33 334.47 610.33\" fill-rule=\"evenodd\" fill=\"#231f20\"/><\/g><polygon points=\"333.7 612.81 334.21 612.81 334.21 616.52 333.7 616.52 333.7 612.81 333.7 612.81\" fill-rule=\"evenodd\" fill=\"#262626\"/><polygon points=\"363.36 612.76 366.63 612.76 366.63 616.47 363.36 616.47 363.36 612.76 363.36 612.76\" fill-rule=\"evenodd\" fill=\"#d0d2d3\"/><polygon points=\"351.41 612.74 352.73 612.74 352.73 616.45 351.41 616.45 351.41 612.74 351.41 612.74\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"363.1 612.76 363.36 612.76 363.36 616.47 363.1 616.47 363.1 612.76 363.1 612.76\" fill-rule=\"evenodd\" fill=\"#a6a8ab\"/><polygon points=\"349.72 612.74 350 612.74 350 616.45 349.72 616.45 349.72 612.74 349.72 612.74\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"346.09 612.74 346.98 612.74 346.98 616.45 346.09 616.45 346.09 612.74 346.09 612.74\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"332.68 613.28 333.91 613.28 333.91 616.05 332.68 616.05 332.68 613.28 332.68 613.28\" fill-rule=\"evenodd\" fill=\"#262626\"/><polygon points=\"366.63 613.3 370.19 613.3 370.19 616.08 366.63 616.08 366.63 613.3 366.63 613.3\" fill-rule=\"evenodd\" fill=\"#262626\"/><polyline points=\"344.08 615.26 344.58 614.57 344.08 613.88\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"350.46 615.26 350.96 614.57 350.46 613.88\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"348.04 615.26 348.54 614.57 348.04 613.88\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"341.49 615.29 341.99 614.6 341.49 613.91\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"335.75 615.29 336.24 614.6 335.75 613.91\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"338.65 615.26 339.15 614.57 338.65 613.88\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><g><path d=\"M315.91,611.4c0-2.82,8.76-5.64,20.61-5.64,10.73,0,16.53,2.15,19.08,4.28\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><path d=\"M356.64,611.14c-.69-.32-1.63-.62-2.35-.67l1.14-.54,.54-1.14c.05,.72,.35,1.66,.67,2.35Z\" fill=\"#231f20\"/><\/g><g><polygon points=\"355.86 613.8 354.1 613.8 354.1 615.48 355.86 615.48 355.86 613.8 355.86 613.8\" fill-rule=\"evenodd\"/><polygon points=\"352.73 614.7 354.62 613.12 354.62 616.28 352.73 614.7\" fill-rule=\"evenodd\"/><\/g><polygon points=\"359.5 613.28 355.83 613.28 355.83 616.07 359.5 616.07 359.5 613.28 359.5 613.28\" fill-rule=\"evenodd\" fill=\"#fff\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><g><polygon points=\"359.47 615.54 361.22 615.54 361.22 613.86 359.47 613.86 359.47 615.54 359.47 615.54\" fill-rule=\"evenodd\"/><polygon points=\"362.6 614.64 360.7 616.22 360.7 613.07 362.6 614.64\" fill-rule=\"evenodd\"/><\/g><line x1=\"309.04\" y1=\"614.73\" x2=\"315.04\" y2=\"614.73\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><line x1=\"314.67\" y1=\"616.11\" x2=\"315.4\" y2=\"613.36\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><line x1=\"315.54\" y1=\"616.11\" x2=\"316.27\" y2=\"613.37\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><polygon points=\"362.6 612.76 363.1 612.76 363.1 616.47 362.6 616.47 362.6 612.76 362.6 612.76\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"362.6 612.49 370.19 612.49 370.19 616.84 362.6 616.84 362.6 612.49 362.6 612.49\" fill-rule=\"evenodd\" fill=\"#fff\" opacity=\".7\"/><polygon points=\"332.44 610.33 352.73 610.33 352.73 616.52 332.44 616.52 332.44 610.33 332.44 610.33\" fill-rule=\"evenodd\" fill=\"#fff\" opacity=\".7\"/>" },
    d5se: { x0: 382.67, svg: "<line x1=\"389.53\" y1=\"614.56\" x2=\"447.03\" y2=\"614.56\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><g><line x1=\"417.03\" y1=\"610.9\" x2=\"417.03\" y2=\"614.56\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><line x1=\"416.99\" y1=\"610.98\" x2=\"418.81\" y2=\"610.98\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><polygon points=\"418.78 610.29 419.6 610.98 418.78 611.66 418.78 610.29 418.78 610.29\" fill-rule=\"evenodd\" fill=\"#231f20\"/><\/g><polygon points=\"418.01 612.77 418.52 612.77 418.52 616.48 418.01 616.48 418.01 612.77 418.01 612.77\" fill-rule=\"evenodd\" fill=\"#262626\"/><polygon points=\"437.29 612.7 440.57 612.7 440.57 616.41 437.29 616.41 437.29 612.7 437.29 612.7\" fill-rule=\"evenodd\" fill=\"#0bf\"/><polygon points=\"435.72 612.7 437.04 612.7 437.04 616.41 435.72 616.41 435.72 612.7 435.72 612.7\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"437.04 612.7 437.29 612.7 437.29 616.41 437.04 616.41 437.04 612.7 437.04 612.7\" fill-rule=\"evenodd\" fill=\"#a6a8ab\"/><polygon points=\"434.03 612.7 434.31 612.7 434.31 616.41 434.03 616.41 434.03 612.7 434.03 612.7\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"430.4 612.7 431.29 612.7 431.29 616.41 430.4 616.41 430.4 612.7 430.4 612.7\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"416.99 613.24 418.22 613.24 418.22 616.01 416.99 616.01 416.99 613.24 416.99 613.24\" fill-rule=\"evenodd\" fill=\"#262626\"/><polygon points=\"440.57 613.24 444.13 613.24 444.13 616.02 440.57 616.02 440.57 613.24 440.57 613.24\" fill-rule=\"evenodd\" fill=\"#262626\"/><polyline points=\"428.39 615.22 428.89 614.53 428.39 613.84\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"434.77 615.22 435.26 614.53 434.77 613.84\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"432.35 615.22 432.84 614.53 432.35 613.84\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"425.8 615.25 426.29 614.56 425.8 613.87\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"420.05 615.25 420.55 614.56 420.05 613.87\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"422.96 615.22 423.45 614.53 422.96 613.84\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><line x1=\"382.67\" y1=\"614.62\" x2=\"388.66\" y2=\"614.62\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><line x1=\"388.29\" y1=\"615.99\" x2=\"389.03\" y2=\"613.25\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><line x1=\"389.16\" y1=\"616\" x2=\"389.9\" y2=\"613.26\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/>" },
    wt: { x0: 457.74, svg: "<line x1=\"464.6\" y1=\"614.49\" x2=\"522.1\" y2=\"614.49\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><g><line x1=\"492.1\" y1=\"610.83\" x2=\"492.1\" y2=\"614.49\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><line x1=\"492.06\" y1=\"610.91\" x2=\"493.88\" y2=\"610.91\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><polygon points=\"493.84 610.22 494.67 610.91 493.84 611.6 493.84 610.22 493.84 610.22\" fill-rule=\"evenodd\" fill=\"#231f20\"/><\/g><polygon points=\"493.07 612.71 493.59 612.71 493.59 616.42 493.07 616.42 493.07 612.71 493.07 612.71\" fill-rule=\"evenodd\" fill=\"#262626\"/><polygon points=\"512.36 612.64 515.64 612.64 515.64 616.35 512.36 616.35 512.36 612.64 512.36 612.64\" fill-rule=\"evenodd\" fill=\"#0bf\"/><polygon points=\"510.79 612.64 512.11 612.64 512.11 616.35 510.79 616.35 510.79 612.64 510.79 612.64\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"512.11 612.64 512.36 612.64 512.36 616.35 512.11 616.35 512.11 612.64 512.11 612.64\" fill-rule=\"evenodd\" fill=\"#a6a8ab\"/><polygon points=\"509.1 612.64 509.38 612.64 509.38 616.35 509.1 616.35 509.1 612.64 509.1 612.64\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"505.47 612.64 506.36 612.64 506.36 616.35 505.47 616.35 505.47 612.64 505.47 612.64\" fill-rule=\"evenodd\" fill=\"#231f20\"/><polygon points=\"492.06 613.17 493.29 613.17 493.29 615.95 492.06 615.95 492.06 613.17 492.06 613.17\" fill-rule=\"evenodd\" fill=\"#262626\"/><polygon points=\"515.64 613.18 519.2 613.18 519.2 615.95 515.64 615.95 515.64 613.18 515.64 613.18\" fill-rule=\"evenodd\" fill=\"#262626\"/><polyline points=\"503.46 615.15 503.95 614.46 503.46 613.77\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"509.83 615.15 510.33 614.46 509.83 613.77\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"507.41 615.15 507.91 614.46 507.41 613.77\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"500.86 615.18 501.36 614.49 500.86 613.8\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"495.12 615.18 495.62 614.49 495.12 613.8\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><polyline points=\"498.02 615.15 498.52 614.46 498.02 613.77\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><g><path d=\"M465.1,611.23c0-2.82,2.82-5.64,6.63-5.64,3.27,0,5.11,1.93,6,3.95\" fill=\"none\" stroke-width=\".25px\" stroke-miterlimit=\"10\" stroke=\"#231f20\"/><path d=\"M478.2,610.96c-.48-.58-1.2-1.27-1.83-1.63h1.26s.98-.78,.98-.78c-.27,.67-.4,1.65-.42,2.41Z\" fill=\"#231f20\"/><\/g><line x1=\"457.74\" y1=\"614.56\" x2=\"463.73\" y2=\"614.56\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><line x1=\"463.36\" y1=\"615.93\" x2=\"464.1\" y2=\"613.18\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><line x1=\"464.23\" y1=\"615.94\" x2=\"464.97\" y2=\"613.19\" fill=\"none\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"8\"/><g><polygon points=\"476.7 613.63 474.95 613.63 474.95 615.3 476.7 615.3 476.7 613.63 476.7 613.63\" fill-rule=\"evenodd\"/><polygon points=\"473.58 614.52 475.47 612.95 475.47 616.1 473.58 614.52\" fill-rule=\"evenodd\"/><\/g><polygon points=\"480.35 613.1 476.68 613.1 476.68 615.89 480.35 615.89 480.35 613.1 480.35 613.1\" fill-rule=\"evenodd\" fill=\"#fff\" stroke=\"#000\" stroke-width=\".25px\" stroke-miterlimit=\"10\"/><g><polygon points=\"480.32 615.36 482.07 615.36 482.07 613.68 480.32 613.68 480.32 615.36 480.32 615.36\" fill-rule=\"evenodd\"/><polygon points=\"483.44 614.46 481.55 616.04 481.55 612.89 483.44 614.46\" fill-rule=\"evenodd\"/><\/g>" },
  };
  const CARTOON_NAMES = { dmturq: 'ΔmTurq: enhancer far upstream, contact to the promoter, mTurq lost', d5se: 'Δ-5SE: no enhancer', wt: 'WT: −5SE upstream, contact to the promoter' };
  const CVB = { y0: 605.0, w: 64.8, h: 12.2 };                // the cartoon's box in the drawing's units (pt), from its own x0
  const cartoonOf = it => { if (it.cartoon) return CARTOONS[it.cartoon] ? it.cartoon : null; const t = String(it.title || '');
    return /mTurq/i.test(t) ? 'dmturq' : /^Δ\s*[-−]?\s*5SE$/.test(t.trim()) ? 'd5se' : /^WT$/i.test(t.trim()) ? 'wt' : null; };
  const CPARSED = {};
  function drawCartoon(s, key, x, y, w) {
    const c = CARTOONS[key]; if (!c) return 0;
    if (!CPARSED[key]) { const d = new DOMParser().parseFromString(`<svg xmlns="http://www.w3.org/2000/svg">${c.svg}</svg>`, 'image/svg+xml'); CPARSED[key] = d.documentElement.querySelector('parsererror') ? null : d.documentElement; }
    const src = CPARSED[key]; if (!src) return 0;
    const h = w * CVB.h / CVB.w, inner = S('svg', { x, y, width: w, height: h, viewBox: [c.x0 - 0.2, CVB.y0, CVB.w, CVB.h].join(' '), overflow: 'visible' }, s);
    Array.from(src.childNodes).forEach(n => inner.appendChild(document.importNode(n, true)));
    return h;
  }
  const topG = (o, st) => (o.label ? st.letter * (o.topGap != null ? +o.topGap : 1.42) : st.F * 0.4);   // the space above the plots: o.topGap × the height of the panel letter
  function panel(o, ctx) {
    const W = ctx.width, st = P.sty(o, ctx, 'square'), pal = ctx.pal, f = st.F;
    const v = window.HOP && window.HOP.ssVersion ? window.HOP.ssVersion(o) : 'new';
    const items = itemsOf(o), n = Math.max(1, items.length), cols = Math.max(1, Math.min(n, +o.cols || n)), rows = Math.ceil(n / cols);
    const recs = items.map(it => findItem(v, it));
    const gapX = f * (o.gapX != null ? +o.gapX : 1.6), cellW = (W - gapX * (cols - 1) - (o.yAxis ? f * 2.4 : 0)) / cols, x00 = o.yAxis ? f * 2.4 : 0;
    const dark = o.bg === 'dark';
    const titleOn = o.titles !== false, subOn = o.subtitles !== false, coordOn = o.coords !== false;
    const tF = st.lab * (+o.titleScale || 1.1), sF = +o.subPt > 0 ? o.subPt * 96 / 72 : st.lab * (+o.subScale || 0.95), cF = +o.coordPt > 0 ? o.coordPt * 96 / 72 : st.lab * (+o.coordScale || 0.9);   /* subPt / coordPt: the size in pt, as typed */   // in line with the text of the other panels (the title a little larger)
    const cScale = +o.cartoonScale > 0 ? Math.min(1.5, +o.cartoonScale) : 0.97, cW = cellW * cScale, cGap = f * 0.35;
    const cartOn = o.cartoons !== false && items.some(it => cartoonOf(it)), cH = cartOn ? cW * CVB.h / CVB.w + cGap * 2 : 0;
    const headH = topG(o, st) + (titleOn ? tF * 1.1 : 0) + (subOn ? sF * 1.25 : 0) + cH + (coordOn ? cF * 1.6 : 0) + f * 0.2;
    const hh = +o.cellHeight || 150;
    const nG = Math.max(...recs.map(r => (r ? r.shares.length : 8)));
    const below = (o.swatches !== false ? f * 0.3 + swatchH(o, f, cellW, nG) : 0) + (o.gateLabels !== false ? f * 1.25 : 0);
    const rowH = headH + hh + below + f * 0.8;
    const H = rows * rowH;
    const s = P.svgRoot(W, H, pal);
    P.panelLabel(s, o.label, st, pal);
    let yMax = +o.yMax > 0 ? +o.yMax / 100 : null;
    if (!yMax && o.yMode !== 'each') { const m = Math.max(0.05, ...recs.filter(Boolean).map(r => Math.max(...r.shares))); yMax = o.yMode === 'full' ? 1 : Math.min(1, m * 1.12); }
    items.forEach((it, i) => {
      const cx = x00 + (i % cols) * (cellW + gapX), cy = Math.floor(i / cols) * rowH + topG(o, st), r = recs[i], mid = cx + cellW / 2;
      let yy = cy;
      if (titleOn) { yy += tF; T(s, mid, yy, it.title != null ? it.title : '', { 'text-anchor': 'middle', 'font-size': tF, fill: pal.ink }); yy += tF * 0.1; }
      if (subOn) { yy += sF * 1.15; T(s, mid, yy, it.sub != null ? it.sub : '', { 'text-anchor': 'middle', 'font-size': sF, fill: pal.ink }); }
      if (cartOn) { const ck = cartoonOf(it); if (ck) drawCartoon(s, ck, mid - cW / 2, yy + cGap, cW); yy += cH; }
      if (coordOn) { yy += cF * 1.45; const ct = coordTxt(it, r, o), cfs = Math.min(cF, cF * cellW * 0.98 / Math.max(1, P.textW(ct, cF) * 1.06));   // bold: a little wider than measured
        T(s, mid, yy, ct, { 'text-anchor': 'middle', 'font-size': cfs, 'font-weight': 700, fill: pal.ink }); }
      const by = cy + headH - topG(o, st);
      if (!r) {
        S('rect', { x: cx, y: by, width: cellW, height: hh, fill: 'none', stroke: '#bdbdbd', 'stroke-dasharray': '3 2' }, s);
        T(s, mid, by + hh / 2, 'not in ' + it.pool + (v !== 'new' ? ' (' + v + ')' : ''), { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.muted || '#777' });
        return;
      }
      const g = S('g', null, s);
      const nn = r.shares.length, sc = o.scheme || (/GFP/.test(r.pool) && nn === 6 ? 'gfp' : 'nanog');
      draw(g, cx, by, cellW, hh, r, { dark, colors: gateColors(nn, Object.assign({}, o, { scheme: sc })), font: f, ink: pal.ink, axis: pal.axis, yMax: o.yMode === 'each' ? null : yMax,
        swatches: o.swatches, gateLabels: o.gateLabels, mean: o.mean, share: o.share, meanLabel: o.meanLabel, frame: o.frame, swatchStyle: o.swatchStyle, yAxis: !!o.yAxis && i % cols === 0 });
      P.tip(g, it.pool + ' · ' + coordTxt(it, r, Object.assign({}, o, { coord: 'data' })), [['mean MFI', Math.round(r.mfi).toLocaleString('en-US')], ['population share', r.share + '%'], ['log2 score', String(r.y)]]
        .concat(r.raw ? [['mapped at (before correction)', fmtBp(r.raw)]] : [], r.shares.map((q, k) => [r.gates[k] || 'P' + (k + 1), (q * 100).toFixed(1) + '%'])));
    });
    if (nG && o.yAxis && o.yTitle !== '') P.yTitle(s, f * 0.7, topG(o, st) + headH + hh / 2, o.yTitle || 'Share of cells', st, pal);
    return s;
  }

  window.GATEHIST = { ok: true, D: G, find, findItem, listOf, pools, draw, gateColors, RAMPS, tipNode, panel, DEFAULT_ITEMS, itemsOf, coordTxt, VER, CARTOONS, CARTOON_NAMES, cartoonOf };
})();
