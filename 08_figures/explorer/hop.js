/* Nanog Locus Explorer - Figures 2 and 3: the enhancer-hopping sort-seq screens.
   Data: hop_data.js (window.HOP_DATA), written by fig23_export.R from mv20260812_hp_data_list.rds, the list that
   mv20260924_Figure2A-B.Rmd and mv20260924_Figure3_A-D.Rmd read. The random parts of those scripts (bootstrap
   interpolation, bootstrap CIs of the binned medians) come from R with fixed seeds; the rest is computed here.
   This file: the screens, shared helpers and the locus panel (Figures 2A, 3B, 3D).
   hop_plots.js: the scatter, binned and bar panels. hop_hist.js: the Figure 3D histograms. hop_view.js: their settings. */
(function () {
  'use strict';
  const H = window.HOP_DATA, P = window.Plots;
  if (!H || !P) return;
  const { S, T } = P;
  const arr = v => Array.isArray(v) ? v : (v == null ? [] : [v]);
  const LP_COLOR = '#5ab560';                                       // the −5SE launch pad; gene bodies take the gene-model blue
  const EXON_COLOR = '#e69f00';                                     // the integrations in the 5' UTR and exons of Nanog, when marked (Okabe-Ito orange; not a strand or gene colour)
  const STRAND_TXT = { '+': '+', '-': '−' };
  // interpolation bands: a black (or unset) line keeps the Rmds' dark-grey band; a coloured line gets a band in its own colour.
  // Split by strand the bands are in the pale strand colours, which at the Rmd's 7% barely show: they default to 20%
  const bandCol = c => (!c || /^#0{3}(0{3})?$/i.test(c) ? '#333333' : c);
  const BAND_SPLIT = 0.2;

  // ------------------------------------------------------------------ the screens
  // enh: the enhancer that hopped; readout: the gene whose fluorescence was sorted on
  const SCREENS = {
    HP2396: { label: 'Nanog-mTurq (−5SE)', enh: '−5SE', readout: 'Nanog-mTurq', name: 'HP2396 · −5SE → Nanog-mTurquoise, pools 1–3' },
    HP2715: { label: 'Nanog-mTurq (−45SE)', enh: '−45SE', readout: 'Nanog-mTurq', name: 'HP2715 · −45SE → Nanog-mTurquoise, pools 1–3' },
    HP2396_GFP: { label: 'minCMV-GFP (−5SE)', enh: '−5SE', readout: 'minCMV-GFP', name: 'HP2396 pool 3 · −5SE → minCMV-GFP reporter' },
    HP2396_p3: { label: 'Nanog-mTurq (−5SE), pool 3', enh: '−5SE', readout: 'Nanog-mTurq', name: 'HP2396 pool 3 · −5SE → Nanog-mTurquoise (HP2396#3-mT_rep1)' },
    // the same pool in the shallower list element the Figure 3D histograms use (median 32 reads vs 122; r = 0.95 at the 502 shared sites)
    HP2396_mT3: { label: 'Nanog-mTurq (−5SE), pool 3 (#3-mT)', enh: '−5SE', readout: 'Nanog-mTurq', name: 'HP2396 pool 3 · −5SE → Nanog-mTurquoise (HP2396#3-mT)' },
    // Figure 4. Nanog-mTurquoise readout (the pipeline corrects for the mTurquoise tag); the construct is not recorded in the files, so it goes by its pool
    HP2712_sl: { label: 'HP2712 (slanted gate)', enh: 'HP2712', readout: 'Nanog-mTurq', name: 'HP2712 · Nanog-mTurquoise, slanted gate (HP2712#1-slanted)' },
    HP2712_hi: { label: 'HP2712 (histogram gate)', enh: 'HP2712', readout: 'Nanog-mTurq', name: 'HP2712 · Nanog-mTurquoise, histogram gate (HP2712#1-hist)' },
    // The next four exist only in the re-run data (hop_data_rerun.js, 1 Nov 2026), appended at the end. The offset-corrected ones put a pool's
    // baseline on the common reference (baseline_report.md section 3); they are extra screens, never a default. HP2712 = the 0.8-kb core with
    // the CTCF sites on its far side (core <<<), HP2709 = the 0.8-kb core alone; <<< points away from the Nanog promoter.
    HP2709_sl: { label: 'HP2709 (core, slanted gate)', enh: 'HP2709', readout: 'Nanog-mTurq', rerunOnly: true, name: 'HP2709 · 0.8-kb core, Nanog-mTurquoise, slanted gate (HP2709#1-slanted)' },
    HP2709_sl_bc: { label: 'HP2709 (core, offset-corrected)', enh: 'HP2709', readout: 'Nanog-mTurq', rerunOnly: true, name: 'HP2709 · core, offset-corrected (HP2709#1-slanted, baseline on the common reference)' },
    HP2712_sl_bc: { label: 'HP2712 (core <<<, offset-corrected)', enh: 'HP2712', readout: 'Nanog-mTurq', rerunOnly: true, name: 'HP2712 · core <<<, offset-corrected (HP2712#1-slanted, baseline on the common reference)' },
    HP2396_mT2_bc: { label: 'Nanog-mTurq (−5SE), pool 2 repeat, offset-corrected', enh: '−5SE', readout: 'Nanog-mTurq', rerunOnly: true, name: 'HP2396 pool 2 repeat · −5SE → Nanog-mTurquoise, offset-corrected (HP2396#2-mT, baseline on the common reference)' },
    // 3 Nov 2026: the GFP screen with what it has left out so far. They are not screens of their own: hop_ver.js draws them whenever a panel that uses HP2396_GFP says
    // "Brightest GFP integration: Included" (chr6:122,704,818, _o) and/or the Nanog 5' UTR and exon integrations are not left out (_x). Same label and name as HP2396_GFP,
    // so a panel reads the same whichever is drawn; the menus list only HP2396_GFP (variantOf). Appended last, so every seed stays.
    HP2396_GFP_o: { label: 'minCMV-GFP (−5SE)', enh: '−5SE', readout: 'minCMV-GFP', variantOf: 'HP2396_GFP', name: 'HP2396 pool 3 · −5SE → minCMV-GFP reporter' },
    HP2396_GFP_x: { label: 'minCMV-GFP (−5SE)', enh: '−5SE', readout: 'minCMV-GFP', variantOf: 'HP2396_GFP', name: 'HP2396 pool 3 · −5SE → minCMV-GFP reporter' },
    HP2396_GFP_ox: { label: 'minCMV-GFP (−5SE)', enh: '−5SE', readout: 'minCMV-GFP', variantOf: 'HP2396_GFP', name: 'HP2396 pool 3 · −5SE → minCMV-GFP reporter' },
    // 8 Nov 2026: the other hopping pools (fig23_export.R, MORE), only in the re-run data and appended last. What each pool carries is not recorded in the files beyond what the pool names say,
    // so they go by their pool. `lp` is where the SB sat before it was launched (drawn as a thin marker instead of the -5SE launch pad): HP2476 −53 kb upstream of Nanog, HP2683 at Nanog-P2A.
    HP2711_sl: { label: 'HP2711 (<<< core, slanted gate)', enh: 'HP2711', readout: 'Nanog-mTurq', rerunOnly: true, name: 'HP2711 · <<< core (3×CBS pointing away from the promoter + the 0.8-kb core), Nanog-mTurquoise, slanted gate (HP2711#1-slanted)' },
    HP2476_GFP: { label: 'HP2476 (−53 kb launch), minCMV-GFP', enh: 'HP2476', readout: 'minCMV-GFP', rerunOnly: true, lp: [122653950, 122654090], name: 'HP2476 · SB launched 53 kb upstream of Nanog · minCMV-GFP reporter (HP2476#1-GFP)' },
    HP2476_mCh: { label: 'HP2476 (−53 kb launch), Nanog-mCherry', enh: 'HP2476', readout: 'Nanog-mCherry', rerunOnly: true, lp: [122653950, 122654090], name: 'HP2476 · SB launched 53 kb upstream of Nanog · Nanog-mCherry (HP2476#1-mCherry)' },
    HP2683_all: { label: 'HP2683 (Nanog-P2A launch), pools merged', enh: 'HP2683', readout: 'fluorescence', rerunOnly: true, lp: [122713480, 122713616], name: 'HP2683 · SB launched from Nanog-P2A · pools A1-A3 and B1-3 (GFP) merged (HP2683#all)' },
    HP2683_A1: { label: 'HP2683 pool A1', enh: 'HP2683', readout: 'fluorescence (not recorded)', rerunOnly: true, lp: [122713480, 122713616], name: 'HP2683 · SB launched from Nanog-P2A · pool A1 (readout not recorded)' },
    HP2683_A2: { label: 'HP2683 pool A2', enh: 'HP2683', readout: 'fluorescence (not recorded)', rerunOnly: true, lp: [122713480, 122713616], name: 'HP2683 · SB launched from Nanog-P2A · pool A2 (readout not recorded)' },
    HP2683_A3: { label: 'HP2683 pool A3', enh: 'HP2683', readout: 'fluorescence (not recorded)', rerunOnly: true, lp: [122713480, 122713616], name: 'HP2683 · SB launched from Nanog-P2A · pool A3 (readout not recorded)' },
    HP2683_B_GFP: { label: 'HP2683 pools B1-3, GFP', enh: 'HP2683', readout: 'GFP', rerunOnly: true, lp: [122713480, 122713616], name: 'HP2683 · SB launched from Nanog-P2A · pools B1-3 sorted on GFP (HP2683#B1-3-GFP)' },
    HP2683_B_mCh: { label: 'HP2683 pools B1-3, mCherry', enh: 'HP2683', readout: 'mCherry', rerunOnly: true, lp: [122713480, 122713616], name: 'HP2683 · SB launched from Nanog-P2A · pools B1-3 sorted on mCherry (HP2683#B1-3-mCh)' },
    // the same two HP2476 sorts with the four integrations the author took out by hand (chr6:122,643,542; 122,657,479; 122,657,517; 122,669,372) left out, as the analysis Rmd has it.
    // The default screens above keep them: the audit of 8 Nov 2026 found no technical ground to remove them (suspects/hp2476/hp2476_report.md).
    HP2476_GFP_h: { label: 'HP2476 (−53 kb launch), minCMV-GFP, four set aside', enh: 'HP2476', readout: 'minCMV-GFP', rerunOnly: true, lp: [122653950, 122654090], name: 'HP2476 · minCMV-GFP, the four integrations set aside by hand left out (as the analysis Rmd)' },
    HP2476_mCh_h: { label: 'HP2476 (−53 kb launch), Nanog-mCherry, four set aside', enh: 'HP2476', readout: 'Nanog-mCherry', rerunOnly: true, lp: [122653950, 122654090], name: 'HP2476 · Nanog-mCherry, the four integrations set aside by hand left out (as the analysis Rmd)' },
  };
  // the old data (hop_data.js) hold the first seven; the re-run data (hop_data_rerun.js, hop_ver.js) all of them
  const RERUN = window.HOP_DATA_RERUN;
  const hasInts = k => (H.ints && H.ints[k]) || (RERUN && RERUN.ints && RERUN.ints[k]);
  const KEYS = Object.keys(SCREENS).filter(hasInts);
  const key = k => (H.ints[k] ? k : 'HP2396');
  const baseOf = k => (SCREENS[k] && SCREENS[k].variantOf) || k;       // HP2396_GFP_o / _x / _ox -> HP2396_GFP
  const ROWS = {};
  // the rows of an `ints` block (hop_data.js columns), and of a HOP_OUT block: also used by hop_ver.js for the other version
  // fl (only in the GFP variants that hold them): 1 = an integration in the 5' UTR or an exon of Nanog, which the pipeline sets aside as chr6filter (fig23_export.R)
  const rowsFromInts = d => { const pools = arr(d.pools), fl = d.fl ? arr(d.fl) : null; return arr(d.start).map((x, i) => { const r = { x, strand: d.strand[i], pool: pools[d.pool[i]], y: d.y[i], lo: d.lo[i], hi: d.hi[i], mb: d.mb[i], reads: d.reads[i] };
    if (fl && fl[i]) r.fl = 1; return r; }); };
  KEYS.forEach(k => { ROWS[k] = H.ints[k] ? rowsFromInts(H.ints[k]) : []; });      // a screen only the re-run data hold stays empty until hop_ver.js fills it
  // integrations outside the Nanog locus (chr6, beyond H.meta.locus_win): only drawn as dots, never used in counts, lines or tests.
  // They come from window.HOP_OUT.ints (hop_out.js, same columns as H.ints); a row of H.ints outside the window counts as outside too.
  const LOCUS_WIN = H.meta.locus_win || [122300000, 122900000];
  const inLocus = r => r.x >= LOCUS_WIN[0] && r.x <= LOCUS_WIN[1];
  const ROWS_OUT = {};
  const outRowsFrom = d => {
    if (!d) return [];
    const pools = arr(d.pools || []);
    return arr(d.start).map((x, i) => ({ x, strand: d.strand[i], pool: pools[d.pool ? d.pool[i] : -1] || '', y: d.y[i], lo: d.lo ? d.lo[i] : NaN, hi: d.hi ? d.hi[i] : NaN,
      reads: d.reads ? d.reads[i] : '', out: true })).filter(r => !inLocus(r));
  };
  KEYS.forEach(k => { ROWS_OUT[k] = outRowsFrom(window.HOP_OUT && window.HOP_OUT.ints && window.HOP_OUT.ints[SCREENS[k].variantOf || k]); });   // a GFP variant draws the outside dots of HP2396_GFP
  // The grid of an interpolation. Default: the Rmds' window (H.meta.interp_win, 100-bp steps; lines precomputed in hop_data.js).
  // o.interpWin 'custom': recalculated in the page over o.interpFrom - o.interpTo (Mb; empty = the plot's From / To), in steps of
  // 100 bp, coarser for wide windows (at most ~4,000 steps), through every integration with a value in that window - inside the
  // Nanog locus or not (o.interpOut false: only those inside).
  const DEFAULT_GRID = (() => { const w0 = H.meta.interp_win[0], w1 = H.meta.interp_win[1], g0 = H.meta.grid.start, step = H.meta.grid.step;
    return { custom: false, w0, w1, g0, step, G: Math.round((w1 - g0) / step) + 1, out: false, id: 'default' }; })();
  function gridOf(o) {
    if (!o || o.interpWin !== 'custom') return DEFAULT_GRID;
    const mbOr = (v, bp) => (v != null && v !== '' && Number.isFinite(+v) ? Math.round(+v * 1e6) : bp);
    const a = mbOr(o.interpFrom, num(o.start, H.meta.zoom[0])), b = mbOr(o.interpTo, num(o.end, H.meta.zoom[1]));
    const w0 = Math.min(a, b), w1 = Math.max(a, b);
    if (!(w1 - w0 >= 2000)) return DEFAULT_GRID;
    const step = Math.max(100, Math.ceil((w1 - w0) / 4000 / 100) * 100), G = Math.floor((w1 - w0) / step) + 1, out = o.interpOut !== false;
    return { custom: true, w0, w1, g0: w0, step, G, out, id: [w0, w1, step, out ? 1 : 0].join(':') };
  }
  // the integrations an interpolation goes through: in the window (strictly inside per strand, as make_HP_plots()), with a value
  function rowsIn(k, sd, grid) {
    const gr = grid || DEFAULT_GRID, src = gr.out ? (ROWS[k] || []).concat(ROWS_OUT[k] || []) : (ROWS[k] || []);
    return src.filter(q => Number.isFinite(q.y) && (sd ? q.strand === sd : true) && (sd ? q.x > gr.w0 && q.x < gr.w1 : q.x >= gr.w0 && q.x <= gr.w1) && (!gr.custom || gr.out || inLocus(q)));
  }
  // what distinguishes two screens: the enhancer when the readout is the same, else the readout
  function tags(xk, yk) {
    const a = SCREENS[xk], b = SCREENS[yk];
    if (a.readout === b.readout && a.enh !== b.enh) return { x: a.enh, y: b.enh, title: 'enhancer insert' };
    if (a.enh === b.enh && a.readout !== b.readout) return { x: a.readout, y: b.readout, title: 'Gene measured' };
    return { x: a.label, y: b.label, title: null };
  }
  const countOf = k => { const c = H.counts[k] || {}, n = c[(H.meta.label_n || {})[k] || 'n_locus']; return n; };
  const fmtBp = v => 'chr6:' + Math.round(v).toLocaleString('en-US');
  const f2 = v => Number.isFinite(v) ? v.toFixed(2) : 'NA';
  const num = (v, d) => (v == null || v === '' || !Number.isFinite(+v) ? d : +v);

  // ------------------------------------------------------------------ small helpers shared by the panels
  // the plot area of a panel drawn by Plots.scatterPanel (its clip rectangle)
  function plotArea(svg) {
    const r = svg && svg.querySelector && svg.querySelector('clipPath rect');
    return r ? { x: +r.getAttribute('x'), y: +r.getAttribute('y'), w: +r.getAttribute('width'), h: +r.getAttribute('height') } : null;
  }
  // o.aspect = height / width of the plot area (1 = square, as coord_equal; 0.4 = theme(aspect.ratio = 0.4)): the panel height follows the width
  function withAspect(o, build) {
    const a = +o.aspect;
    if (!(a > 0)) return build(o);
    let h = num(o.height, 240), svg = build(Object.assign({}, o, { height: h }));
    for (let i = 0; i < 3; i++) {
      const pa = plotArea(svg); if (!pa) break;
      const d = pa.w * a - pa.h; if (Math.abs(d) < 0.5) break;
      h = Math.max(60, h + d); svg = build(Object.assign({}, o, { height: h }));
    }
    return svg;
  }
  // P(T > q) = 1 - p, by bisection on the two-sided tail
  function tQuantile(p, df) {
    let lo = 0, hi = 1000; const tail = 2 * (1 - p);
    for (let i = 0; i < 100; i++) { const mid = (lo + hi) / 2; if (P.tTwoSided(mid, df) > tail) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  // lm(y ~ x) with the 95% confidence band of the mean over [a, b], as geom_smooth(method = "lm", se = TRUE)
  function lmBand(xs, ys, a, b, nOut) {
    const n = xs.length; if (n < 3) return null;
    const mx = P.mean(xs), my = P.mean(ys); let sxx = 0, sxy = 0;
    for (let i = 0; i < n; i++) { sxx += (xs[i] - mx) ** 2; sxy += (xs[i] - mx) * (ys[i] - my); }
    if (!(sxx > 0)) return null;
    const k = sxy / sxx, b0 = my - k * mx; let sse = 0;
    for (let i = 0; i < n; i++) sse += (ys[i] - b0 - k * xs[i]) ** 2;
    const s2 = sse / (n - 2), tq = tQuantile(0.975, n - 2), N = nOut || 80, line = [], band = [];
    for (let i = 0; i <= N; i++) {
      const xv = a + (b - a) * i / N, yv = b0 + k * xv, se = Math.sqrt(s2 * (1 / n + (xv - mx) ** 2 / sxx));
      line.push([xv, yv]); band.push([xv, yv - tq * se, yv + tq * se]);
    }
    return { slope: k, intercept: b0, n, line, band };
  }
  // standard normal upper tail (Abramowitz & Stegun 7.1.26 via erfc; |error| < 1.5e-7)
  function pnormUpper(z) {
    const x = Math.abs(z) / Math.SQRT2, t = 1 / (1 + 0.3275911 * x);
    const erfc = t * Math.exp(-x * x) * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    return z >= 0 ? erfc / 2 : 1 - erfc / 2;
  }
  // the 5-kb bins of two screens, joined by bin and side of the TSS; bins with one integration or fewer dropped (as the Rmd)
  // bp: another bin size (13 Nov 2026). The stored bins are the 5-kb ones; any other size is recalculated here from the integrations of the screen in the same way
  // (bins of bp counted outwards from the TSS, the integrations inside the zoom window; checked to give the stored n, median, start and end of all 429 stored bins),
  // with 1,000 bootstrap draws of the bin median (2.5 and 97.5% quantiles) where the Rmd's export has 50.
  const BINS_CUSTOM = new WeakMap();
  function binsCustom(k, w) {
    const rows = ROWS[k] || [], per = BINS_CUSTOM.get(rows) || BINS_CUSTOM.set(rows, new Map()).get(rows); if (per.has(w)) return per.get(w);
    const c = H.meta.bin_center, a = H.meta.zoom[0], b = H.meta.zoom[1], m = new Map();
    rows.forEach(r => { if (!(r.x >= a && r.x <= b) || !Number.isFinite(r.y)) return;
      const up = r.x <= c, j = up ? Math.max(0, Math.ceil((c - r.x) / w) - 1) : Math.ceil((r.x - c) / w) - 1, id = (up ? 'U' : 'D') + j;
      if (!m.has(id)) m.set(id, { up, j, v: [] }); m.get(id).v.push(r.y); });
    const out = [];
    m.forEach(o => {
      const n = o.v.length, srt = Float64Array.from(o.v).sort(), mid = n % 2 ? srt[(n - 1) / 2] : (srt[n / 2 - 1] + srt[n / 2]) / 2; let lo = mid, hi = mid;
      if (n > 1) {
        const B = 1000, rand = rng(20260924 + w + k.length * 7919 + o.j * 31 + (o.up ? 0 : 1)), md = new Float64Array(B), t = new Float64Array(n);
        for (let q = 0; q < B; q++) { for (let i = 0; i < n; i++) t[i] = o.v[Math.floor(rand() * n)]; t.sort(); md[q] = n % 2 ? t[(n - 1) / 2] : (t[n / 2 - 1] + t[n / 2]) / 2; }
        md.sort(); lo = P.quantile(md, 0.025); hi = P.quantile(md, 0.975);
      }
      out.push({ start: o.up ? c - w * (o.j + 1) : c + w * o.j + 1, end: o.up ? c - w * o.j : c + w * (o.j + 1) + 1, rel: o.up ? 'U' : 'D', n, med: mid, lo, hi });
    });
    per.set(w, out); return out;
  }
  function joinBins(xk, yk, bp) {
    const w = Math.round(+bp);
    if (w > 0 && w !== H.meta.bin_bp) {
      const idx = new Map(binsCustom(yk, w).map(r => [r.start + r.rel, r])), out = [];
      binsCustom(xk, w).forEach(x => { const y = idx.get(x.start + x.rel); if (!y || !(x.n > 1 && y.n > 1)) return;
        out.push({ start: x.start, end: x.end, mid: (x.start + x.end) / 2, rel: x.rel, x: x.med, xlo: x.lo, xhi: x.hi, nx: x.n, y: y.med, ylo: y.lo, yhi: y.hi, ny: y.n }); });
      return out.sort((p, q) => p.mid - q.mid);
    }
    const bx = H.bins[xk], by = H.bins[yk]; if (!bx || !by) return [];
    const idx = new Map(); arr(by.start).forEach((s, i) => idx.set(s + by.rel[i], i));
    const out = [];
    arr(bx.start).forEach((s, i) => {
      const j = idx.get(s + bx.rel[i]); if (j == null) return;
      const r = { start: s, end: bx.end[i], mid: (s + bx.end[i]) / 2, rel: bx.rel[i], x: bx.med[i], xlo: bx.lo[i], xhi: bx.hi[i], nx: bx.n[i],
                  y: by.med[j], ylo: by.lo[j], yhi: by.hi[j], ny: by.n[j] };
      if (Number.isFinite(r.x) && Number.isFinite(r.y) && r.nx > 1 && r.ny > 1) out.push(r);
    });
    return out.sort((a, b) => a.mid - b.mid);
  }
  // medians per bin of `bp` (floor((start - a) / bp), rows a <= start <= b), joined: the Rmd's plain binned comparison (bp = 1: per integration)
  function joinPlain(xk, yk, bp, a, b) {
    const med = k => { const m = new Map();
      ROWS[k].forEach(r => { if (r.x < a || r.x > b || !Number.isFinite(r.y)) return; const q = Math.floor((r.x - a) / bp); if (!m.has(q)) m.set(q, []); m.get(q).push(r.y); });
      const o = new Map(); m.forEach((v, q) => o.set(q, { med: P.median(v), n: v.length })); return o; };
    const mx = med(xk), my = med(yk), out = [];
    mx.forEach((v, q) => { const w = my.get(q); if (w) out.push({ start: a + q * bp, end: a + (q + 1) * bp, mid: a + (q + 0.5) * bp, x: v.med, nx: v.n, y: w.med, ny: w.n }); });
    return out.sort((p, q) => p.start - q.start);
  }

  // ------------------------------------------------------------------ binned ordinary bootstrap (computed here, cached)
  // Integrations of the screen (one strand, or both) in bins of `bp` from 122.5 Mb; each bin = its median log2 MFI at the bin centre.
  // 1,000 resamples of all bins with replacement (seeded, so it is the same every time), a linear interpolation through each
  // (approx(rule = 1): nothing outside a resample's range), then per 100-bp grid point the median and the 2.5-97.5% quantiles.
  const BIN_CACHE = new Map();
  // Which version of the sort-seq tables H and ROWS hold at the moment ('orig': hop_data.js as first processed; 'new': hop_data_rerun.js).
  // hop_ver.js switches them around each panel and sets .cur; every cache keyed by screen has to be keyed by it too (here, hop_ci.js, hop_ratio.js).
  const VER = { cur: 'orig' };
  function rng(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  function binBoot(k, sd, bp, grid) {
    const gr = grid || DEFAULT_GRID, id = VER.cur + '|' + k + '|' + (sd || '*') + '|' + bp + '|' + gr.id;   // the version of the sort-seq data is part of the key (hop_ver.js)
    if (BIN_CACHE.has(id)) return BIN_CACHE.get(id);
    const w0 = gr.w0, rows = rowsIn(k, sd, gr);
    const by = new Map(); rows.forEach(r => { const q = Math.floor((r.x - w0) / bp); if (!by.has(q)) by.set(q, []); by.get(q).push(r.y); });
    const bins = [...by.entries()].map(([q, v]) => ({ x: w0 + (q + 0.5) * bp, y: P.median(v) })), nb = bins.length;
    const g0 = gr.g0, step = gr.step, G = gr.G, B = H.meta.n_boot || 1000;
    const out = { n_rows: nb, k: nb, bins: nb, rows: rows.length, lower: new Array(G).fill(null), upper: new Array(G).fill(null), median: new Array(G).fill(null) };
    if (nb >= 3) {
      const M = new Float64Array(G * B).fill(NaN), rand = rng(20260924 + bp + (sd === '+' ? 1 : sd === '-' ? 2 : 0) + k.length * 7919);
      for (let b = 0; b < B; b++) {
        const pick = new Map();                                        // duplicated bins share a position and a value: keep one
        for (let i = 0; i < nb; i++) { const s = bins[Math.floor(rand() * nb)]; pick.set(s.x, s.y); }
        const xs = [...pick.keys()].sort((a, c) => a - c), ys = xs.map(x => pick.get(x));
        if (xs.length < 2) continue;
        let j = 0;
        for (let gi = 0; gi < G; gi++) {
          const gx = g0 + gi * step; if (gx < xs[0] || gx > xs[xs.length - 1]) continue;
          while (j < xs.length - 2 && xs[j + 1] < gx) j++;
          const t = (gx - xs[j]) / (xs[j + 1] - xs[j]); M[gi * B + b] = ys[j] + t * (ys[j + 1] - ys[j]);
        }
      }
      const col = new Float64Array(B);
      for (let gi = 0; gi < G; gi++) {
        let n = 0; for (let b = 0; b < B; b++) { const v = M[gi * B + b]; if (v === v) col[n++] = v; }
        if (!n) continue;
        const s = Array.from(col.subarray(0, n)).sort((a, c) => a - c);
        out.median[gi] = P.quantile(s, 0.5); out.lower[gi] = P.quantile(s, 0.025); out.upper[gi] = P.quantile(s, 0.975);
      }
    }
    BIN_CACHE.set(id, out);
    return out;
  }

  // ==================================================================== the locus panel
  // Elements, top to bottom (o.elements, in order; each can be left out):
  //   models  gene models with names         dots    every integration: log2 MFI with its bootstrap interval
  //   interp  bootstrap interpolation: median (or mean) and 95% ribbon, one or more screens
  //   cbs     CTCF motif orientation           chip:K  ChIP-seq, 500-bp rolling mean          axis    coordinates
  const CHIPS = Object.keys(H.chip || {});
  const ELEMENTS = ['models', 'dots', 'interp', 'diff', 'cbs'].concat(CHIPS.map(k => 'chip:' + k), ['axis']);
  const DEFAULT_ELEMENTS = ['models', 'dots', 'interp', 'cbs', 'chip:CTCF', 'chip:RAD21', 'axis'].filter(k => ELEMENTS.includes(k));
  const ELEMENT_NAMES = k => ({ models: 'gene models', dots: 'integrations (dots)', interp: 'bootstrap interpolation', diff: 'difference between two lines', cbs: 'CTCF motifs (orientation)', axis: 'x-axis (coordinates)' })[k] ||
    (k.startsWith('chip:') ? 'ChIP-seq: ' + k.slice(5) : k);
  const elementsOf = o => (Array.isArray(o.elements) ? o.elements : DEFAULT_ELEMENTS).filter(k => ELEMENTS.includes(k));
  // o.fold (this panel's screen: dots and its line) and sr.fold (one line of o.series): a stretch of the log2 values around 0, the level of
  // the integrations outside the locus. Every value (point, interval, line, band) is multiplied by fold on the log2 axis, so 0 stays 0 and a
  // peak of 2 with fold 1.5 becomes 3: two screens' trends can be matched at the baseline and at the peak. (Fold-change terms: FC^fold.)
  const foldOf = v => (Number.isFinite(+v) && +v > 0 ? +v : 1);
  const foldTxt = f => '×' + (+f.toPrecision(3));
  const scaleI = (I, f) => f === 1 || !I ? I : Object.assign({}, I, ['median', 'mean', 'lower', 'upper'].reduce((a, kk) => {
    if (Array.isArray(I[kk])) a[kk] = I[kk].map(v => (v == null || !Number.isFinite(v) ? v : v * f)); return a; }, {}));
  // split by strand, separately for the dots (o.splitDots) and the interpolation (o.splitInterp); o.splitStrand (older figures) sets both
  const splitDots = o => (o.splitDots != null ? !!o.splitDots : !!o.splitStrand);
  const splitInterp = o => (o.splitInterp != null ? !!o.splitInterp : !!o.splitStrand);
  const HOP_CI = () => window.HOP && window.HOP.CI;
  const seriesOf = (o, k) => (Array.isArray(o.series) && o.series.length ? o.series : [{ screen: k }]).filter(s => H.interp[s.screen]);

  // the lines of the interpolation track, in the order the difference track indexes them (labels only)
  function lineLabels(o) {
    const k = key(o.screen), fd = sr => (sr.axis2 && o.yScale !== 'linear' ? 1 : foldOf(sr.fold != null && sr.fold !== '' ? sr.fold : sr.screen === k ? o.fold : 1));
    const lab = sr => sr.label || SCREENS[sr.screen].label + (fd(sr) !== 1 ? ' ' + foldTxt(fd(sr)) : '');
    return splitInterp(o) ? (o.minusFirst ? ['−', '+'] : ['+', '−']).map(sd => SCREENS[k].label + ', ' + sd + ' strand').concat(seriesOf(o, k).filter(sr => sr.screen !== k).map(lab))
      : seriesOf(o, k).map(lab);
  }
  function lineColors(o) {
    const k = key(o.screen), sc = sd => sd === '-' ? (o.minusColor || '#ff0000') : (o.plusColor || '#000000');
    return splitInterp(o) ? (o.minusFirst ? ['-', '+'] : ['+', '-']).map(sc).concat(seriesOf(o, k).filter(sr => sr.screen !== k).map(sr => sr.color || '#000000'))
      : seriesOf(o, k).map(sr => sr.color || '#000000');
  }
  function locus(o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx, 'square'), f = st.F, W = ctx.width;
    const k = key(o.screen), L = ctx.D.locus;
    const ownFold = foldOf(o.fold);
    const rnaGene = o.rnaGene || (baseOf(k) === 'HP2396_GFP' ? 'GFP' : 'Nanog'), rnaCol = o.rnaColor || '#d95f02', rnaFold = foldOf(o.rnaFold);
    const rnaLabel = o.rnaLabel != null ? o.rnaLabel : 'RNA-seq (' + rnaGene + (o.rnaShrunk ? ', shrunken' : '') + ')';
    // o.rnaTrack 'interp' (12 Nov 2026): the RNA-seq points on the axis of the interpolated lines instead of the dots (when the lines are drawn), e.g. a panel of lines only
    const rnaOnLines = () => !!o.rna && o.rnaTrack === 'interp' && elementsOf(o).includes('interp');
    // The y-axis scale of the dots and the interpolated lines (o.yScale, 8 Nov 2026), set under "Plot elements". The values are log2 fold-changes; three ways to draw them:
    //   'log2'   (default, stored as nothing) the log2 axis of the Rmds, ticks and typed range in log2 units
    //   'logfc'  the same log axis, but the ticks, the title and the typed range (o.dotsMinFc ...) are in fold-change: 0.5, 1, 2, 4, 8
    //   'linear' fold-change 2^log2FC on a linear axis; 1 is the baseline and the axis starts at 0 (o.dotsMinFc ... typed in fold-change as well)
    // The difference track keeps its own axis, as a difference of log2 values has no linear counterpart.
    const ym = o.yScale === 'linear' || o.yScale === 'logfc' ? o.yScale : 'log2', isLin = ym === 'linear';
    const toAx = v => (isLin && v != null && Number.isFinite(v) ? Math.pow(2, v) : v);                // a log2 value -> its coordinate on the axis
    const base0 = isLin ? 1 : 0;                                                                       // "no change" on the axis (the zero line)
    const yTitleDef = isLin ? 'Fold-change' : ym === 'logfc' ? 'Fold-change (log scale)' : 'log2(Fold-Change)';
    const userRange = (kMin, kMax, auto) => {                                                          // typed limits: log2 in the default scale, fold-change in the other two (own keys, so a log2 range typed before is kept)
      if (ym === 'log2') return [num(o[kMin], auto[0]), num(o[kMax], auto[1])];
      const a = num(o[kMin + 'Fc'], null), b = num(o[kMax + 'Fc'], null), cv = v => (isLin ? v : Math.log2(v));
      return [a != null && (isLin || a > 0) ? cv(a) : auto[0], b != null && (isLin || b > 0) ? cv(b) : auto[1]];
    };
    const axisOpts = (d0, d1, n) => {                                                                   // ticks of the log axis labelled in fold-change (powers of two, or half steps when the range is short)
      if (ym !== 'logfc') return { n, line: false };
      const lo = Math.min(d0, d1), hi = Math.max(d0, d1), tk = [];
      for (let q = Math.ceil(lo - 1e-9); q <= Math.floor(hi + 1e-9); q++) tk.push(q);
      if (tk.length < 3) { tk.length = 0; for (let q = Math.ceil(lo * 2 - 1e-9); q <= Math.floor(hi * 2 + 1e-9); q++) tk.push(q / 2); }
      tk.step = 1;
      return { ticks: tk, line: false, fmt: v => { const x = Math.pow(2, v); return x >= 100 ? String(Math.round(x)) : String(+x.toPrecision(2)); } };
    };
    const x0 = num(o.start, H.meta.zoom[0]), x1 = num(o.end, H.meta.zoom[1]);
    // More screens as dots in the same panel (o.dotSeries, 9 Nov 2026): [{screen, label, color, shape, size, alpha, fold, err}], like o.series for the lines. Drawn on top of the screen's own dots, in list order.
    // They use the axis of the panel (stretch per screen: fold) and, in the strand view, each strand panel gets the integrations of its strand.
    const DS_COLORS = ['#0072b2', '#e69f00', '#009e73', '#cc79a7', '#56b4e9', '#d55e00', '#7f3c8d'];
    // q.gfpAf (12 Nov 2026): the minCMV-GFP screen at its own floor (a.u.), e.g. the fitted 569 over the panel's measured 365: from the stored ratios, exactly as the panel-wide floor does it
    const dsRows = (q, kk) => {
      const HP = window.HOP, af = +q.gfpAf;
      if (!(af > 0) || !/^HP2396_GFP/.test(kk) || !HP || !HP.gfpRaw || !HP.gfpFloorMap) return ROWS[kk];
      const raw = HP.gfpRaw('ROWS', kk) || ROWS[kk], mp = HP.gfpFloorMap(af, o); if (!mp) return raw;
      const T = v => { if (v == null || !Number.isFinite(v)) return v; const w = mp(v); return Number.isFinite(w) ? w : NaN; };
      return raw.map(r => Object.assign({}, r, { y: T(r.y), lo: T(r.lo), hi: T(r.hi) }));
    };
    const dsOf = () => (Array.isArray(o.dotSeries) ? o.dotSeries : []).filter(q => q && SCREENS[q.screen] && ROWS[key(q.screen)]).map((q, i) => {
      const kk = key(q.screen), fd = foldOf(q.fold);
      return { q, kk, i, fd, col: q.color || DS_COLORS[i % DS_COLORS.length], shape: q.shape || 'circle', label: q.label || SCREENS[kk].label,
        rows: dsRows(q, kk).filter(r => r.x >= x0 && r.x <= x1 && Number.isFinite(r.y)).map(r => Object.assign({}, r, { y0: r.y, lo0: r.lo, hi0: r.hi, y: toAx(r.y * fd), lo: toAx(r.lo * fd), hi: toAx(r.hi * fd) })) }; });
    const els = elementsOf(o);
    const xBreaks = P.ticks(x0, x1, o.xTicks || 6).filter(v => v >= x0 - 1e-6 && v <= x1 + 1e-6), xFmt = v => (v / 1e6).toFixed(o.xDigits != null ? o.xDigits : 2);
    const lastOn = els.includes('axis') && xBreaks.length && Math.abs(xBreaks[xBreaks.length - 1] - x1) < 1;      // a label at the right edge needs half its width
    const m = { l: P.ml(st, st.tick * 3.4 + st.lab * 1.6), r: Math.max(f * 0.6, lastOn ? P.textW(xFmt(x1), st.tick) / 2 + 1 : 0) };
    // A secondary y-axis on the right for the interpolated lines marked sr.axis2 (17 Nov 2026): such a line keeps its own log2 values (no stretch) and is drawn at k2 × value
    // on the left axis, with the right axis numbered in its own values (0 on 0). k2: o.axis2Fit 'peak' (default) puts its highest point in the window level with the highest
    // point of the other lines; 'factor' uses o.axis2K (e.g. 0.66). The right margin is only as wide as the right axis needs: ticks, the widest number and the title.
    let DOM = null;                                                   // interpDomain(), computed once per drawing
    const A2 = els.includes('interp') && !isLin && seriesOf(o, k).some(sr => sr.axis2) ? interpDomain() : null, ax2 = A2 && A2.k2 ? A2 : null;
    if (ax2) m.r = Math.max(m.r, ax2.width);
    // o.axisBalance (17 Nov 2026): the plot sits in the middle of the panel and the y-titles on both sides are equally far from it (the larger of the two
    // distances); the numbers stay next to their axis. Without a right-hand axis the right margin simply matches the left one. Not in the first, measuring
    // pass of a "fit" margin, which only sizes the left side.
    let yTx = st.lab * 0.9, a2D = null;
    const hasRT = !!(ax2 && ax2.ax2.title !== ''), finN = v => v != null && v !== '' && Number.isFinite(+v);
    if (o.axisBalance && !ctx.__measure) {
      const dL = m.l - st.lab * 0.9;
      const dR = hasRT ? st.tickLen + 2 + ax2.ax2.labW + ax2.ax2.gapT + st.lab * 0.2 : 0, D = Math.max(dL, dR);
      const M = Math.max(D + st.lab * 0.9, ax2 ? (hasRT ? D + st.lab * 0.85 : ax2.width) : 0, m.r);
      m.l = M; m.r = M; yTx = M - D; a2D = hasRT ? D : null;
    }
    // o.marginL / o.marginR (17 Nov 2026): the room beside the plot, typed in px; the y-titles stay at the panel's edges and the plot stretches towards
    // them (numbers stay next to their axis, so too small a margin lets them touch the title). With "Centre the plot" o.marginL sets both sides.
    // the first pass of a "fit" margin returns its own drawing when the fitted margin would not be smaller: mark it as skipped so that drawing
    // is made again with the balance and the typed margins applied
    if (ctx.__measure && (o.axisBalance || finN(o.marginL) || finN(o.marginR))) ctx.__skipped = true;
    if (!ctx.__measure) {
      const mL = finN(o.marginL) ? Math.max(0, +o.marginL) : null, mR = o.axisBalance ? mL : finN(o.marginR) ? Math.max(0, +o.marginR) : null;
      if (mL != null) { m.l = mL; yTx = st.lab * 0.9; }
      if (mR != null) { m.r = mR; if (hasRT) a2D = Math.max(st.tickLen + 2, mR - st.lab * 0.9); }
    }
    const x = P.lin(x0, x1, m.l, W - m.r);
    // where the green launch-pad band sits: a screen can name its own launch site (HP2476, HP2683), the others use the -5SE launch pad
    const lpOf = () => SCREENS[k].lp || H.meta.lp;
    // o.lpGene (15 Nov 2026): the reporter carried by the launch pad, drawn in the gene track as a gene of its own -- the same
    // look as the RefSeq models (body line, strand arrow in the name), a single exon and no introns, over the coordinates of the green band.
    // o.lpGeneName its name (GFP), o.lpGeneStrand the strand it is transcribed from (minus by default).
    const lpGenes = () => { const v = o.lpGene ? lpOf() : null;
      if (!v || !Number.isFinite(+v[0]) || !Number.isFinite(+v[1])) return [];
      const a = Math.min(+v[0], +v[1]), b = Math.max(+v[0], +v[1]);
      return (b > x0 && a < x1) ? [{ gene: o.lpGeneName || 'GFP', type: 'protein_coding', start: a, end: b,
        strand: o.lpGeneStrand === '+' ? '+' : '-', exons: [[a, b]], lp: true }] : []; };
    // gene models: one row when the labels fit, more only when needed
    const models = els.includes('models') ? L.genes.filter(g => g.type === 'protein_coding' && g.end > x0 && g.start < x1)
      .concat(lpGenes()).sort((a, b) => a.start - b.start) : [];
    const mLab = g => o.modelArrows === false ? g.gene : (g.strand === '+' ? g.gene + ' →' : '← ' + g.gene), mFs = st.annot * 1.05, mW = g => P.textW(mLab(g), mFs) + 2;
    const pack = models.length ? P.packRows(models.map(g => ({ a: x(Math.max(g.start, x0)), b: x(Math.min(g.end, x1)), w: mW(g),
      c: (x(Math.max(g.start, x0)) + x(Math.min(g.end, x1))) / 2, pri: g.gene === 'Nanog' || g.lp ? 1 : 0 })), o.geneRows || 2, f * 0.4, [m.l, W - m.r]) : { rows: 1, place: [] };
    const gtH = pack.rows * f * 2.1 + f * 0.2;
    const hOf = el => el === 'models' ? gtH : el === 'dots' ? num(o.dotsHeight, 150) : el === 'interp' ? num(o.interpHeight, 140) : el === 'diff' ? num(o.diffHeight, 80) :
      el === 'cbs' ? f * 1.25 * (o.cbsSize || 1) + 2 : el === 'axis' ? st.tick * 1.6 + st.lab * 1.5 : num(o.chipHeight, 30);
    const gap = el => (el === 'dots' || el === 'interp' || el === 'diff') ? f * num(o.trackGap, 0.5) : 0;      // room under a data track (the ggplot plot margin)
    const top0 = P.topOf(o, st);
    const Htot = top0 + els.reduce((a, el) => a + hOf(el) + gap(el), 0) + (els[els.length - 1] === 'axis' ? 0 : f * 0.4);
    const s = P.svgRoot(W, Htot, pal);
    P.panelLabel(s, o.label, st, pal);
    const defs = S('defs', null, s);
    const clipOf = (yt, yb) => { const id = 'h' + Math.random().toString(36).slice(2, 9); S('rect', { x: m.l, y: yt, width: W - m.l - m.r, height: yb - yt }, S('clipPath', { id }, defs)); return `url(#${id})`; };
    const sideLines = (yt, yb, bottom) => {
      const a = { stroke: pal.axis, 'stroke-width': st.axisW };
      S('line', Object.assign({ x1: m.l, x2: m.l, y1: yt, y2: yb }, a), s);
      if (o.rightLine !== false) S('line', Object.assign({ x1: W - m.r, x2: W - m.r, y1: yt, y2: yb }, a), s);
      if (bottom) S('line', Object.assign({ x1: m.l, x2: W - m.r, y1: yb, y2: yb }, a), s);
    };
    // the annotation layers under the data (a_l$annotations_genes, _5SE_LP, _ctcf_grey in the Rmds)
    const background = (g, yt, yb, withCtcf) => {
      const off = new Set(Array.isArray(o.bgGeneOff) ? o.bgGeneOff : []);         // genes without shading (o.bgGeneOff)
      if (o.bgGenes !== false) L.genes.filter(q => q.type === 'protein_coding' && q.end > x0 && q.start < x1 && !off.has(q.gene)).forEach(q =>
        P.tip(S('rect', { x: x(Math.max(q.start, x0)), y: yt, width: Math.max(0.5, x(Math.min(q.end, x1)) - x(Math.max(q.start, x0))), height: yb - yt,
          fill: o.bgGeneColor || o.modelColor || pal.gene, 'fill-opacity': num(o.bgGeneAlpha, 0.1) }, g), q.gene, [['gene body', fmtBp(q.start) + '–' + Math.round(q.end).toLocaleString('en-US')]]));
      if (withCtcf && o.bgCtcf !== false && L.motifs) arr(L.motifs.pos).forEach(pp => { if (pp >= x0 && pp <= x1)
        S('line', { x1: x(pp), x2: x(pp), y1: yt, y2: yb, stroke: o.bgCtcfColor || '#808080', 'stroke-width': 0.5, 'stroke-opacity': num(o.bgCtcfAlpha, 0.35) }, g); });
      const lpv = lpOf();
      if (o.bgLP !== false && lpv) { const [a, b] = lpv;
        P.tip(S('rect', { x: x(a), y: yt, width: Math.max(1, x(b) - x(a)), height: yb - yt, fill: o.lpColor || LP_COLOR, 'fill-opacity': num(o.lpAlpha, 0.25) }, g),
          SCREENS[k].lp ? 'SB launch site' : '−5SE launch pad', [['position', fmtBp(a) + '–' + Math.round(b).toLocaleString('en-US')]]); }
    };
    const yAxis = (y, yt, yb, title, ax) => {
      P.axisY(s, y, m.l, pal, st, ax || { n: 4, line: false });
      if (title !== '') P.yTitle(s, yTx, (yt + yb) / 2, title, st, pal);
    };
    let yCur = top0;
    const regions = [];                                                // for a right-click in the composer: which track is where
    els.forEach(el => {
      const h = hOf(el), yt = yCur, yb = yCur + h;
      regions.push({ key: el === 'axis' ? 'axes' : el.startsWith('chip:') ? 'hop:chip' : 'hop:' + el, y0: yt, y1: yb + gap(el) });
      if (el === 'models') drawModels(yt, yb);
      else if (el === 'dots') drawDots(yt, yb);
      else if (el === 'interp') drawInterp(yt, yb);
      else if (el === 'diff') drawDiff(yt, yb);
      else if (el === 'cbs') drawCbs(yt, yb);
      else if (el === 'axis') drawAxis(yt);
      else drawChip(el.slice(5), yt, yb);
      yCur = yb + gap(el);
    });
    s.__regions = regions;
    return s;

    function drawModels(yt) {
      const g = S('g', { 'clip-path': clipOf(yt, yt + gtH) }, s), gcol = o.modelColor || pal.gene, rh = (gtH - f * 0.2) / pack.rows;
      models.forEach((gn, i) => {
        const pl = pack.place[i], yy = yt + rh * (pl.row + 0.75);
        const ga = x(Math.max(gn.start, x0)), gb = Math.max(x(Math.min(gn.end, x1)), ga + 1);   // at least a pixel wide, for a gene as short as the launch pad
        S('line', { x1: ga, x2: gb, y1: yy, y2: yy, stroke: gcol, 'stroke-width': 0.6 }, g);
        arr(gn.exons).forEach(e => S('rect', { x: x(e[0]), y: yy - f * 0.35, width: Math.max(0.8, x(e[1]) - x(e[0])), height: f * 0.7, fill: gcol }, g));
        if (pl.label) T(s, pl.lc, yy - f * 0.6, mLab(gn), { 'text-anchor': 'middle', 'font-size': mFs, fill: pal.ink, 'font-style': o.italicGenes ? 'italic' : null });
        else P.tip(S('rect', { x: x(Math.max(gn.start, x0)), y: yy - f * 0.4, width: Math.max(2, x(Math.min(gn.end, x1)) - x(Math.max(gn.start, x0))), height: f * 0.8, fill: 'transparent' }, g), gn.gene, []);
      });
    }
    // every integration, as geom_point(shape = 15) + geom_errorbar(log2_lower, log2_upper). With o.dotsDrop the y-range works as
    // ggplot's scale limits (Figure 3): rows outside it are left out, and an interval reaching outside is not drawn.
    // o.splitStrand (Figure 4, make_HP_plots() of mv202600903_data_analysis_v8.Rmd): one sub-panel per strand, facet_wrap(~strand, ncol = 1),
    // each with "<strand> (<n> integrations in Nanog locus)"; without a set range, y runs from 1.05 × the lowest to 1.15 × the highest value.
    // RNA-seq overlay (o.rna, 9 Nov 2026): the allele-specific log2 fold-change of each re-integrated −5SE clone (the Locus view's data: against the Δ-5SE clones, DESeq2; o.rnaShrunk: apeglm)
    // at the clone's integration site, on the axis of the dots. Gene: o.rnaGene (default the readout of the screen: GFP for the GFP screens, else Nanog). Style: o.rnaShape / rnaColor / rnaSize / rnaAlpha /
    // rnaOutline / rnaErr (± SE) / rnaLabels. o.rnaFold stretches the values (like the screens' own factor) to match the scale of the MFI values.
    function rnaRows() {
      if (!o.rna) return [];
      const cx = typeof ctx.cloneEffects === 'function' ? ctx : (window.NLE && window.NLE.makeCtx ? window.NLE.makeCtx(o) : null);
      if (!cx || typeof cx.cloneEffects !== 'function') return [];
      const cls = ctx.D.clones.filter(c => c.chr === 'chr6' && c.pos != null && !c.control && (c.group === 'locus' || (o.rnaWT !== false && c.group === 'WT')) && c.pos >= x0 && c.pos <= x1);
      let eff = []; try { eff = cx.cloneEffects(rnaGene, cls, { shrunk: !!o.rnaShrunk }); } catch (e) { eff = []; }
      return eff.filter(r => Number.isFinite(r.lfc)).map(r => { const se = Number.isFinite(r.se) ? r.se : NaN, ly = r.lfc * rnaFold;
        return { clone: r.clone, x: r.x, y: toAx(ly), yl: ly, lo: Number.isFinite(se) ? toAx((r.lfc - se) * rnaFold) : NaN, hi: Number.isFinite(se) ? toAx((r.lfc + se) * rnaFold) : NaN, lfc: r.lfc, se, q: r.q }; })
        ;
    }
    function rnaDraw(g, y, rows) {
      if (!rows.length) return;
      const sh = o.rnaShape || 'diamond', sz = f * 0.14 * st.ptSize * num(o.rnaSize, 1.6), ea = num(o.rnaErrAlpha, 0.7), ol = o.rnaOutline || null;
      const st2 = Object.assign({}, st, { ptAlpha: num(o.rnaAlpha, 1), ptStroke: !!ol, ptStrokeCol: ol || undefined, ptStrokeW: num(o.rnaOutlineW, 0.6) });
      if (o.rnaErr) rows.forEach(r => { if (Number.isFinite(r.lo) && Number.isFinite(r.hi)) S('line', { x1: x(r.x), x2: x(r.x), y1: y(r.lo), y2: y(r.hi), stroke: rnaCol, 'stroke-width': 0.7 * st.lineW, 'stroke-opacity': ea }, g); });
      rows.forEach(r => {
        P.tip(P.mark(g, sh, x(r.x), y(r.y), sz, rnaCol, st2), 'RNA-seq · ' + r.clone + ' · ' + fmtBp(r.x),
          [['gene', rnaGene], ['log2FC vs Δ-5SE' + (o.rnaShrunk ? ' (shrunken)' : ''), f2(r.lfc)]].concat(Number.isFinite(r.se) ? [['SE', f2(r.se)]] : [], r.q != null && Number.isFinite(r.q) ? [['padj', r.q < 0.001 ? r.q.toExponential(1) : f2(r.q)]] : [],
            rnaFold !== 1 ? [['scaled', 'values ' + foldTxt(rnaFold)]] : []));
        if (o.rnaLabels) T(g, x(r.x), y(r.y) - sz - 2, r.clone, { 'text-anchor': 'middle', 'font-size': st.annot * 0.95, fill: rnaCol });
      });
    }
    function drawDots(yt, yb) {
      // the tooltip of a dot also draws the integration's sorting gates as a histogram (gate_hist.js, 11 Nov 2026), in the sort-seq version this panel draws
      const gVer = VER.cur || 'new', gateTip = (el, r) => { if (el && el.__tip && window.GATEHIST && o.gateTip !== false) {
        const yv = r.y0 != null ? r.y0 : r.yl != null ? r.yl : r.y; el.__tip.extra = () => window.GATEHIST.tipNode(gVer, r.pool, 'chr6', r.x, r.strand, yv); } return el; };
      const c = H.counts[k] || {}, split = splitDots(o);
      const autoLog = split ? splitRange(1.15) : [Math.min(-1, -ownFold), (c.ymax_all || 4) * 1.1 * ownFold];
      const auto0 = isLin ? [0, Math.pow(2, split ? splitRange(1)[1] : (c.ymax_all || 4) * ownFold) * 1.05] : autoLog;      // linear: from 0 to the highest value + 5%
      const rna = rnaRows(), dser = dsOf();                                                               // the RNA-seq overlay and the extra screens (9 Nov 2026): the axis is widened to hold them unless a range is typed
      const auto = !rna.length && !dser.length ? auto0 : (() => { const vs = rna.concat(...dser.map(q => q.rows)).flatMap(r => [r.y, r.lo, r.hi]).filter(Number.isFinite), sp = Math.max(1e-6, auto0[1] - auto0[0]);
        return vs.length ? [Math.min(auto0[0], Math.min(...vs) - 0.05 * sp), Math.max(auto0[1], Math.max(...vs) + 0.08 * sp)] : auto0; })();
      const [d0, d1] = userRange('dotsMin', 'dotsMax', auto);
      const byStrand = (o.colorBy || 'strand') === 'strand';
      // o.outMode: integrations outside the Nanog locus 'grey' (default: o.outColor), 'same' (as the others) or 'hide'
      const outMode = o.outMode === 'same' || o.outMode === 'hide' ? o.outMode : 'grey', isOut = r => r.out || !inLocus(r);
      // o.nanogExons 'mark' (GFP screens, hop_ver.js): the integrations in the 5' UTR and exons of Nanog as diamonds in their own colour, drawn last, with a legend entry
      const mark = o.nanogExons === 'mark', exCol = o.exonColor || EXON_COLOR, isEx = r => mark && !!r.fl;
      const colOf = r => isEx(r) ? exCol : outMode === 'grey' && isOut(r) ? (o.outColor || '#b3b3b3') : st.col(byStrand ? strandCol(r.strand) : (o.dotColor || '#000000'));
      const inY = v => v >= d0 && v <= d1;
      const all0 = ROWS[k].concat(outMode === 'hide' ? [] : ROWS_OUT[k] || []).filter(r => r.x >= x0 && r.x <= x1 && Number.isFinite(r.y) && !(outMode === 'hide' && isOut(r)))
        .sort((a, b) => (isOut(b) ? 1 : 0) - (isOut(a) ? 1 : 0))                                // outside ones first, under the others
        .map(r => ownFold !== 1 ? Object.assign({}, r, { y: r.y * ownFold, lo: r.lo * ownFold, hi: r.hi * ownFold, y0: r.y }) : r)      // (until 8 Nov 2026 this map sat inside the comment above, so "Stretch this screen" left the dots as they were)
        .map(r => ym === 'log2' ? r : Object.assign({}, r, { yl: r.y, y: toAx(r.y), lo: toAx(r.lo), hi: toAx(r.hi) }))                   // linear: fold-change; logfc keeps the log2 positions (yl = the log2 value for the tooltip)
        .filter(r => !o.dotsDrop || inY(r.y));
      const all = mark ? all0.filter(r => !r.fl).concat(all0.filter(r => r.fl)) : all0;
      const ea = num(o.errAlpha, 0.5), rr = f * 0.14 * st.ptSize;
      const sub = (rows, sy0, sy1, sd) => {
        const y = P.lin(d0, d1 > d0 ? d1 : d0 + 1, sy1, sy0), g = S('g', { 'clip-path': clipOf(sy0, sy1) }, s);
        background(g, sy0, sy1, o.bgCtcfDots);
        if (o.zeroLine && d0 < base0 && d1 > base0) S('line', { x1: m.l, x2: W - m.r, y1: y(base0), y2: y(base0), stroke: '#bebebe', 'stroke-width': 0.6 }, g);
        if (o.errBars !== false && ea > 0) rows.forEach(r => {
          if (!Number.isFinite(r.lo) || !Number.isFinite(r.hi) || (o.dotsDrop && !(inY(r.lo) && inY(r.hi)))) return;
          S('line', { x1: x(r.x), x2: x(r.x), y1: y(r.lo), y2: y(r.hi), stroke: colOf(r), 'stroke-width': 0.6 * st.lineW, 'stroke-opacity': ea }, g);
        });
        rows.forEach(r => gateTip(P.tip(P.mark(g, isEx(r) ? 'diamond' : st.shape, x(r.x), y(r.y), isEx(r) ? rr * 2 : rr, colOf(r), st), SCREENS[k].label + ' · ' + fmtBp(r.x),
          [['strand', r.strand]].concat(isOut(r) ? [['Nanog locus', 'outside (not counted)']] : [], r.fl ? [['region', 'Nanog 5′ UTR or exon']] : [], [['pool', r.pool]]).concat(
            (isLin ? [['fold-change MFI', f2(r.y) + ' [' + f2(r.lo) + ', ' + f2(r.hi) + ']'], ['log2(FC) MFI', f2(r.yl)]] : ym === 'logfc' ? [['log2(FC) MFI', f2(r.y) + ' [' + f2(r.lo) + ', ' + f2(r.hi) + ']'], ['fold-change MFI', f2(Math.pow(2, r.y))]]
              : [['log2(FC) MFI', f2(r.y) + ' [' + f2(r.lo) + ', ' + f2(r.hi) + ']']]).concat(ownFold !== 1 ? [['scaled', 'log2 values ' + foldTxt(ownFold) + '; measured ' + f2(r.y0)]] : [], [['reads', String(r.reads)]]))), r));
        dser.forEach(q => { const rs = sd ? q.rows.filter(r => r.strand === sd) : q.rows, sz = rr * num(q.q.size, 1), ps = Object.assign({}, st, { ptAlpha: num(q.q.alpha, 1) });
          if (q.q.err) rs.forEach(r => { if (Number.isFinite(r.lo) && Number.isFinite(r.hi)) S('line', { x1: x(r.x), x2: x(r.x), y1: y(r.lo), y2: y(r.hi), stroke: q.col, 'stroke-width': 0.6 * st.lineW, 'stroke-opacity': ea }, g); });
          rs.forEach(r => gateTip(P.tip(P.mark(g, q.shape, x(r.x), y(r.y), sz, q.col, ps), q.label + ' · ' + fmtBp(r.x), [['strand', r.strand], ['pool', r.pool], ['log2(FC) MFI', f2(r.y0) + ' [' + f2(r.lo0) + ', ' + f2(r.hi0) + ']']].concat(q.fd !== 1 ? [['scaled', 'log2 values ' + foldTxt(q.fd)]] : [], [['reads', String(r.reads)]])), r)); });
        if (!rnaOnLines()) rnaDraw(g, y, rna);
        sideLines(sy0, sy1, !!o.dotsBottom);
        P.axisY(s, y, m.l, pal, st, axisOpts(d0, d1, split ? 3 : 4));
      };
      if (split) {
        const gapS = f * num(o.strandGap, 0.5), hs = (yb - yt - gapS) / 2;
        strandOrder().forEach((sd, i) => {
          const sy0 = yt + i * (hs + gapS), sy1 = sy0 + hs;
          sub(all.filter(r => r.strand === sd), sy0, sy1, sd);
          if (o.countLabel !== false) T(s, m.l + f * 0.5, sy0 + st.annot * 1.45, `${STRAND_TXT[sd]} (${strandCount(sd)} integrations in Nanog locus)`,
            { 'font-size': st.annot * 1.15, fill: pal.ink });
        });
      } else {
        sub(all, yt, yb);
        if (o.countLabel !== false) T(s, W - m.r - f * 0.5, yt + st.annot * 1.5, `${countOf(k)} integrations in Nanog locus`,
          { 'text-anchor': 'end', 'font-size': st.annot * 1.15, fill: pal.ink });
        const outShown = outMode === 'grey' && all.some(isOut);
        const exShown = mark && o.exonLegend !== false && all.some(r => r.fl);                // the marked integrations get a legend entry of their own, also when the strand legend is off
        const keyItems = ((byStrand || outShown) && o.legend !== false ? (byStrand ? [{ label: 'Plus Strand (+)', color: strandCol('+'), shape: 'square' },
          { label: 'Minus Strand (–)', color: strandCol('-'), shape: 'square' }] : []).concat(outShown && o.outLegend !== false ? [{ label: o.outLabel || 'outside Nanog locus', color: o.outColor || '#b3b3b3', shape: 'square' }] : []) : [])
          .concat(!byStrand && o.dotsKeyLabel && o.legend !== false ? [{ label: o.dotsKeyLabel, color: o.dotColor || '#000000', shape: st.shape }] : [])   // one-colour dots: a legend entry of their own (o.dotsKeyLabel, 12 Nov 2026)
          .concat(exShown ? [{ label: o.exonLabel || 'Nanog 5′ UTR / exon', color: exCol, shape: 'diamond' }] : [])
          .concat(o.dotSeriesLegend !== false ? dser.map(q => ({ label: q.label, color: q.col, shape: q.shape })) : [])
          .concat(rna.length && o.rnaLegend !== false && !rnaOnLines() ? [{ label: rnaLabel, color: rnaCol, shape: o.rnaShape || 'diamond' }] : []);
        if (keyItems.length) P.legendBlock(s, keyItems, st, pal, { x0: m.l + f * 0.4, x1: W - m.r, y: yt + f * 0.3 }, { dir: 'v', align: 'start' });
      }
      const dt = o.dotsYlab != null ? o.dotsYlab : yTitleDef;
      if (dt !== '') P.yTitle(s, yTx, (yt + yb) / 2, dt, st, pal);
    }
    // the bootstrap interpolation: per grid point the median (or mean) and a quantile band of 1000 subsample interpolations.
    // Figures 2 and 3: one line per screen in o.series (5√n per subsample, 2.5-97.5%). o.splitStrand: one line per strand of this
    // screen, in the strand colours (n/3 per subsample, 5-95%, as make_HP_plots()).
    // the interpolation lines (shared by the interpolation track and the difference track)
    function interpLines() {
      const c = H.counts[k] || {}, binned = o.interpMethod === 'binned', binBp = Math.max(100, num(o.interpBin, 2) * 1000), boot = o.interpMethod === 'bootstrap' && !!H.interp_boot, SRC = boot ? H.interp_boot : H.interp, SRCS = boot ? H.interp_boot_strand : H.interp_strand;
      const GR = gridOf(o), cust = GR.custom;                         // o.interpWin 'custom': recalculated over another window (hop_ci.js)
      const split = splitInterp(o) && (binned || cust || (SRCS && SRCS[k]));     // o.interpMethod 'bootstrap': n of n integrations with replacement (hop_data interp_boot*)
      const auto = split ? splitRange(1.1) : [Math.min(-1, -ownFold), (c.ymax_all || 4) * 1.1 * ownFold];
      const g0 = GR.g0, step = GR.step, stat = !split && !boot && !binned && o.interpStat === 'mean' ? 'mean' : 'median';
      const foldSr = sr => foldOf(sr.fold != null && sr.fold !== '' ? sr.fold : sr.screen === k ? o.fold : 1);
      // o.interpBand 'ci': the band becomes a 95% confidence interval of the plotted line, by a bootstrap of the integrations around the
      // Rmd's resampling (hop_ci.js); the binned method's band already is a bootstrap interval of its line
      const mth = binned ? 'binned' : boot ? 'bootstrap' : 'subsample', ciB = Math.max(50, num(o.ciB, 200)), ciBin = 100;
      const useCI = o.interpBand === 'ci' && !binned && !!HOP_CI();
      const nullI = () => { const e = new Array(GR.G).fill(null); return { median: e, mean: e, lower: e, upper: e, k: 0, n_rows: 0, wait: true }; };
      let recalcPending = false;
      // the line before any interval: precomputed (Rmd window), or recalculated (null until ready: an empty line meanwhile)
      const baseI = (scr, sd) => {
        if (!cust) return sd ? SRCS[scr][sd === '+' ? 'plus' : 'minus'] : SRC[scr];
        const r = HOP_CI() ? HOP_CI().line(scr, sd, boot || o.interpMethod === 'bootstrap' ? 'bootstrap' : 'subsample', GR) : null;
        if (!r) { recalcPending = true; return nullI(); }
        return r; };
      const ciNote = `95% CI of the line: bootstrap of the integrations (${ciB} resamples), each re-running the ${boot ? 'ordinary bootstrap' : 'subsampling'} (${ciBin} lines) and taking the ${stat}`;
      let pending = false;
      const withCI = (I, scr, sd) => {
        if (!useCI || !I) return I;
        if (I.wait) return I;
        const r = HOP_CI().get(scr, sd, mth, stat, ciB, ciBin, GR);
        if (!r) { pending = true; return Object.assign({}, I, { lower: I.lower.map(() => null), upper: I.upper.map(() => null) }); }
        const ci = HOP_CI().lineCI(r); return Object.assign({}, I, { lower: ci.lower, upper: ci.upper }); };
      // a line of the minCMV-GFP screen at its own floor (sr.gfpAf, a.u.; 12 Nov 2026), e.g. the measured 365 next to the panel's fitted floor: the stored line moved point by point
      // (as the panel-wide floor does: the median and its band, approximately). Only for the precomputed lines (not binned, not another window, not the CI band).
      const floorI = sr => {
        const HP = window.HOP, af = +sr.gfpAf;
        if (!(af > 0) || binned || cust || useCI || !/^HP2396_GFP/.test(sr.screen) || !HP || !HP.gfpRaw || !HP.gfpFloorMap) return null;
        const raw = HP.gfpRaw(boot ? 'interp_boot' : 'interp', sr.screen); if (!raw) return null;
        const m = HP.gfpFloorMap(af, o); if (!m) return raw;
        return Object.assign({}, raw, ['median', 'mean', 'lower', 'upper'].reduce((a, q) => {
          if (Array.isArray(raw[q])) a[q] = raw[q].map(v => { if (v == null || !Number.isFinite(v)) return v; const w = m(v); return Number.isFinite(w) ? w : null; }); return a; }, {}));
      };
      const lineOf = (sr, alone, fd = sr.axis2 && !isLin ? 1 : foldSr(sr)) => ({ axis2: !!sr.axis2 && !isLin, I: scaleI(binned ? binBoot(sr.screen, null, binBp, GR) : floorI(sr) || withCI(baseI(sr.screen, null), sr.screen, null), fd), fold: fd, src: { screen: sr.screen, sd: null }, color: sr.color || '#000000', dash: sr.dash, alpha: sr.alpha, width: sr.width,
        ribbon: sr.ribbon !== false && (sr.ribbon || alone), ribbonColor: sr.ribbonColor || bandCol(sr.color), ribbonAlpha: sr.ribbonAlpha,
        label: sr.label || SCREENS[sr.screen].label + (fd !== 1 ? ' ' + foldTxt(fd) : ''), band: useCI ? ciNote : '2.5–97.5% quantiles' + (boot ? ', ordinary bootstrap' : binned ? ', bootstrap of ' + binBp / 1000 + '-kb bins' : ''), name: sr.label || SCREENS[sr.screen].label });
      // split: this screen per strand, then any other screen in o.series as one line each (in its own style)
      const lines = split
        ? strandOrder().map(sd => ({ I: scaleI(binned ? binBoot(k, sd, binBp, GR) : withCI(baseI(k, sd), k, sd), ownFold), fold: ownFold, src: { screen: k, sd }, color: strandCol(sd), ribbon: o.strandBands !== false, ribbonColor: strandCol(sd),
            label: STRAND_TXT[sd], band: useCI ? ciNote : boot ? '2.5–97.5% quantiles, ordinary bootstrap' : binned ? '2.5–97.5% quantiles, bootstrap of ' + binBp / 1000 + '-kb bins' : '5–95% quantiles', name: SCREENS[k].label + ', ' + STRAND_TXT[sd] + ' strand' })).filter(l => l.I)
            .concat(seriesOf(o, k).filter(sr => sr.screen !== k).map(sr => lineOf(sr, false)))
        : seriesOf(o, k).map((sr, i, all) => lineOf(sr, all.length === 1));
      return { c, lines, split, stat, auto, g0, step, boot, binned, mth, ciB, ciBin, pending, recalcPending, GR };
    }
    function busy(yt, what) {                                         // the figure is redrawn when the background work is done
      T(s, W - m.r - f * 0.5, yt + st.annot * 1.4, `computing ${what}… (a few seconds)`, { 'text-anchor': 'end', 'font-size': st.annot, fill: pal.muted, 'data-busy': '1' }); }
    // the lines of the interpolation track as drawn (a right-axis line already × k2) and the y range, shared by the margin (right axis) and the track
    function interpDomain() {
      if (DOM) return DOM;
      const IL = interpLines(), { split, stat, g0 } = IL, step = IL.step;
      // linear: every value of the lines (median, mean, band) as fold-change; the other two scales draw the log2 values
      const linI = I => !I || !isLin ? I : Object.assign({}, I, ['median', 'mean', 'lower', 'upper'].reduce((a, kk) => { if (Array.isArray(I[kk])) a[kk] = I[kk].map(toAx); return a; }, {}));
      let lines = isLin ? IL.lines.map(ln => Object.assign({}, ln, { I: linI(ln.I) })) : IL.lines;
      const inWin = i => { const xx = g0 + i * step; return xx >= x0 && xx <= x1; };
      const top = ls => ls.reduce((mx, ln) => arr(ln.I[stat]).reduce((a, v, i) => (v != null && Number.isFinite(v) && inWin(i) && v > a ? v : a), mx), -Infinity);
      const L2 = lines.filter(ln => ln.axis2), L1 = lines.filter(ln => !ln.axis2);
      let k2 = 0;
      if (L2.length) {
        const t1 = top(L1), t2 = top(L2);
        k2 = o.axis2Fit === 'factor' && +o.axis2K > 0 ? +o.axis2K : (t1 > 0 && t2 > 0 && L1.length ? t1 / t2 : 1);
        lines = lines.map(ln => (ln.axis2 ? Object.assign({}, ln, { I: scaleI(ln.I, k2), k2 }) : ln));
      }
      const auto = isLin ? [0, Math.pow(2, split ? splitRange(1)[1] : (IL.c.ymax_all || 4) * ownFold) * 1.05] : IL.auto;
      // an empty y range covers every line drawn: the automatic range, stretched where a line (its median or mean) goes past it in the window
      let a0 = auto[0], a1 = auto[1];
      const pad = () => 0.05 * (a1 - a0);
      lines.forEach(ln => arr(ln.I[stat]).forEach((v, i) => { const xx = g0 + i * step; if (v == null || !Number.isFinite(v) || xx < x0 || xx > x1) return;
        if (v > a1) a1 = v + pad(); if (v < a0) a0 = v - pad(); }));
      const rnaL = rnaOnLines() ? rnaRows() : [];                    // the RNA-seq points on this axis (o.rnaTrack 'interp'): the automatic range holds them too
      rnaL.flatMap(r => [r.y, r.lo, r.hi]).filter(Number.isFinite).forEach(v => { if (v > a1) a1 = v + pad(); if (v < a0) a0 = v - pad(); });
      const [d0, d1raw] = userRange('interpMin', 'interpMax', [a0, a1]), d1 = d1raw > d0 ? d1raw : d0 + 1;
      DOM = { IL, lines, rnaL, d0, d1, k2 };
      if (k2) {                                                       // the right axis: its ticks in the line's own values, and the room they take
        const r0 = d0 / k2, r1 = d1 / k2, tk = (+o.axis2Step > 0 && P.stepTicks([r0, r1], +o.axis2Step)) || P.ticks(r0, r1, o.axis2Ticks || 4);
        const fm = P.tickFmt(tk.step || 1), neg = st.negTicks;
        const shown = tk.filter(v => v >= Math.min(r0, r1) - 1e-9 && v <= Math.max(r0, r1) + 1e-9 && !(v < -1e-9 && neg === 'tick'));
        const labs = shown.filter(v => !(v < -1e-9 && neg === 'label')).map(fm);
        const title = o.axis2Title != null ? String(o.axis2Title).trim() : (L2.length === 1 ? L2[0].label : yTitleDef);
        const labW = labs.length ? Math.max(...labs.map(t => P.textW(t, st.tick))) : 0, gapT = f * 0.3;
        DOM.ax2 = { shown, fm, neg, title, labW, gapT };
        DOM.width = st.tickLen + 2 + labW + (title !== '' ? gapT + st.lab * 0.95 : 0) + 1;
      }
      return DOM;
    }
    function drawInterp(yt, yb) {
      const D2 = interpDomain(), IL = D2.IL, { split, stat, g0, step, pending, recalcPending, GR } = IL;
      const lines = D2.lines, rnaL = D2.rnaL, d0 = D2.d0, d1 = D2.d1, y = P.lin(d0, d1, yb, yt);
      const g = S('g', { 'clip-path': clipOf(yt, yb) }, s);
      background(g, yt, yb, true);
      if (o.interpZero) S('line', { x1: m.l, x2: W - m.r, y1: y(base0), y2: y(base0), stroke: '#bebebe', 'stroke-width': 0.6 }, g);
      const runs = vals => {                                          // [[i0..i1]] stretches with values, inside the window
        const out = []; let cur = null;
        vals.forEach((v, i) => { const xx = g0 + i * step, ok = v != null && Number.isFinite(v) && xx >= x0 - step && xx <= x1 + step;
          if (ok) { if (!cur) out.push(cur = []); cur.push(i); } else cur = null; });
        return out;
      };
      lines.slice().reverse().forEach(ln => {                          // the first line is drawn last, on top
        const I = ln.I;
        if (ln.ribbon) runs(I.lower.map((v, i) => (v != null && I.upper[i] != null ? v : null))).forEach(ix => {
          const up = ix.map(i => `${x(g0 + i * step).toFixed(2)},${y(I.upper[i]).toFixed(2)}`), dn = ix.slice().reverse().map(i => `${x(g0 + i * step).toFixed(2)},${y(I.lower[i]).toFixed(2)}`);
          S('path', { d: 'M' + up.join('L') + 'L' + dn.join('L') + 'Z', fill: ln.ribbonColor, 'fill-opacity': num(ln.ribbonAlpha, num(o.bandAlpha, split ? BAND_SPLIT : 0.07)), stroke: 'none' }, g);
        });
        runs(I[stat]).forEach(ix => {
          const e = S('path', { d: 'M' + ix.map(i => `${x(g0 + i * step).toFixed(2)},${y(I[stat][i]).toFixed(2)}`).join('L'), fill: 'none', stroke: ln.color,
            'stroke-width': num(ln.width, 1.4) * st.lineW, 'stroke-opacity': num(ln.alpha, 1), 'stroke-dasharray': ln.dash ? '4 3' : null, 'stroke-linejoin': 'round' }, g);
          P.tip(e, ln.name + ', bootstrap interpolation',
            [['statistic', stat + ' of ' + H.meta.n_boot + ' interpolations'], ['subsample', I.k + ' of ' + I.n_rows + ' integrations each'], ['band', ln.band]]
              .concat(I.recalc ? [['recalculated', (I.gr.w0 / 1e6).toFixed(3) + '–' + (I.gr.w1 / 1e6).toFixed(3) + ' Mb, ' + I.gr.step + '-bp steps' + (I.gr.out ? ', incl. integrations outside the Nanog locus' : '')]] : [])
              .concat(ln.fold && ln.fold !== 1 ? [['scaled', 'log2 values ' + foldTxt(ln.fold) + ' (stretched around 0)']] : [])
              .concat(ln.k2 ? [['axis', 'right-hand axis (its own values; drawn × ' + (+ln.k2.toPrecision(3)) + ' on the left axis)']] : []));
        });
      });
      rnaDraw(g, y, rnaL);
      sideLines(yt, yb, true);
      if (recalcPending) busy(yt, 'the interpolation for ' + (GR.w0 / 1e6).toFixed(2) + '–' + (GR.w1 / 1e6).toFixed(2) + ' Mb');
      else if (pending) busy(yt, 'the 95% intervals');
      xBreaks.forEach(v => S('line', { x1: x(v), x2: x(v), y1: yb, y2: yb + st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s));
      yAxis(y, yt, yb, o.interpYlab != null ? o.interpYlab : yTitleDef, axisOpts(d0, d1, 4));
      const rnaKey = rnaL.length && o.rnaLegend !== false ? [{ label: rnaLabel, color: rnaCol, shape: o.rnaShape || 'diamond' }] : [];
      const sep2 = D2.k2 && o.axis2Legend !== false, keyLines = sep2 ? lines.filter(ln => !ln.axis2) : lines;
      if (D2.k2) {                                                    // the right axis: ticks outward from the right frame line, numbers, title reading downwards
        const A = D2.ax2, xr = W - m.r, ry = v => y(v * D2.k2);
        A.shown.forEach(v => {
          S('line', { x1: xr, x2: xr + st.tickLen, y1: ry(v), y2: ry(v), stroke: pal.axis, 'stroke-width': st.axisW, 'data-el': 'axis2' }, s);
          if (!(v < -1e-9 && A.neg === 'label')) T(s, xr + st.tickLen + 2, ry(v) + st.tick * 0.35, A.fm(v), { 'text-anchor': 'start', 'font-size': st.tick, fill: pal.ink2, 'data-el': 'axis2' });
        });
        if (o.rightLine === false) S('line', { x1: xr, x2: xr, y1: yt, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
        if (A.title !== '') { const tx = xr + (a2D != null ? a2D : st.tickLen + 2 + A.labW + A.gapT + st.lab * 0.2), ty = (yt + yb) / 2;
          T(s, tx, ty, A.title, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink, transform: `rotate(90 ${tx.toFixed(2)} ${ty.toFixed(2)})`, 'data-el': 'axis2' }); }
        if (sep2) {
          const lg2 = P.legendBlock(s, lines.filter(ln => ln.axis2).map(ln => ({ label: ln.label, color: ln.color, line: true, dash: ln.dash ? '4 3' : null })), st, pal,
            { x0: m.l + f * 0.4, x1: W - m.r - f * 0.4, y: yt + f * 0.3 }, { dir: 'v', align: 'end', title: o.axis2LegendTitle ? String(o.axis2LegendTitle) : null },
            // its own layout (o.axis2LegendKey / Align / Dir / Scale, 17 Nov 2026); unset, the key side and size follow the panel's legend settings and it sits right, as a column
            { legendDx: o.axis2LegendDx, legendDy: o.axis2LegendDy, legendScale: +o.axis2LegendScale > 0 ? +o.axis2LegendScale : o.legendScale, legendPt: o.legendPt, legendBg: o.legendBg, legendFrame: o.legendFrame,
              legendKey: o.axis2LegendKey || o.legendKey, legendAlign: o.axis2LegendAlign || undefined, legendDir: o.axis2LegendDir || undefined });
          if (lg2.g) lg2.g.setAttribute('data-drag', 'axis2Legend');
        }
      }
      if (o.interpLegend !== false && keyLines.length && (lines.length > 1 || rnaKey.length)) {
        const lg = P.legendBlock(s, keyLines.map(ln => ({ label: ln.label, color: ln.color, line: true, dash: ln.dash ? '4 3' : null })).concat(rnaKey), st, pal,
          { x0: m.l + f * 0.4, x1: W - m.r, y: yt + f * 0.3 }, { dir: 'v', align: 'start', title: o.interpLegendTitle ? String(o.interpLegendTitle) : null },
          { legendDx: o.interpLegendDx, legendDy: o.interpLegendDy, legendScale: o.legendScale, legendPt: o.legendPt, legendBg: o.legendBg, legendFrame: o.legendFrame, legendKey: o.legendKey });
        if (lg.g) lg.g.setAttribute('data-drag', 'interpLegend');
      }
    }
    // The difference track: two interpolation lines (o.diffA, o.diffB: indices into the lines of the interpolation track, after any stretch),
    // compared at every 100-bp step where both have a value. o.diffMode:
    //   'diff'      A − B on the log2 axis (log2 of FC_A / FC_B); filled between the curve and 0.
    //   'ratio'     (FC_A − 1) / (FC_B − 1), the ratio of the enhancers' effects as in the ratio panels; log axis, filled between the curve and
    //               the common ratio. Shown only where B's effect is clearly above 0 (its band's lower edge above 0, or > o.diffMinB when no band).
    //   'log2ratio' log2FC_A / log2FC_B, the same on log2FC.
    // The common ratio (ratio modes) is the one the ratio panels estimate from bins: a hopratio panel of this figure with the same two screens
    // lends its bin settings, so the numbers agree; two strands of one screen are compared with 1. Bands: 'rough' (diff only: half-widths in
    // quadrature) or 'boot' (pointwise 95% bootstrap interval, hop_ci.js). Fill tests: 'apart' and 'band' (diff only), 'boot' (interval excludes
    // 0 / the common ratio), 'fdr' (bootstrap-SE z test, Benjamini-Hochberg over the window).
    function drawDiff(yt, yb) {
      const { lines, stat, g0, step, mth, ciB, ciBin, GR } = interpLines();
      const ia = Math.min(num(o.diffA, 0), lines.length - 1), ib = Math.min(num(o.diffB, 1), lines.length - 1);
      const A = lines[ia], B = lines[ib], nm = l => (String(l.label).length > 2 ? l.label : l.name);
      const mode = o.diffMode === 'ratio' || o.diffMode === 'log2ratio' ? o.diffMode : 'diff', isR = mode !== 'diff';
      const g = S('g', { 'clip-path': clipOf(yt, yb) }, s);
      background(g, yt, yb, true);
      const title = o.diffYlab != null ? o.diffYlab : mode === 'ratio' ? 'ratio (FC − 1)' : mode === 'log2ratio' ? 'ratio (log2FC)' : 'Δ log2(FC)';
      if (!A || !B || ia === ib) {
        T(s, (m.l + W - m.r) / 2, (yt + yb) / 2, 'Pick two different lines for the difference (the interpolation needs at least two)', { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.muted });
        sideLines(yt, yb, true); return;
      }
      const ok = v => v != null && Number.isFinite(v);
      const inWin = i => { const xx = g0 + i * step; return xx >= x0 - step && xx <= x1 + step; };
      // the compared quantity, on the drawn scale (log10 of the ratio in the ratio modes)
      const minB = num(o.diffMinB, 0.1);
      const bClear = i => { const lw = B.I.lower[i], b = B.I[stat][i]; return ok(lw) ? lw > 0 : ok(b) && b > minB; };
      const valOf = (a, b) => mode === 'diff' ? a - b : mode === 'ratio' ? Math.log10((Math.pow(2, a) - 1) / (Math.pow(2, b) - 1)) : Math.log10(a / b);
      const D = A.I[stat].map((a, i) => { const b = B.I[stat][i]; if (!ok(a) || !ok(b) || !inWin(i)) return null;
        if (isR && (!(a > 0) || !bClear(i))) return null; const v = valOf(a, b); return Number.isFinite(v) ? v : null; });
      // the reference: 0, or log10 of the common ratio
      let ref = 0, refTxt = '', kInfo = null;
      if (isR) {
        const RT = window.HOP && window.HOP.RATIO, sameScr = A.src && B.src && (A.src.sd || B.src.sd);
        if (sameScr || !RT || !A.src || !B.src) { ref = 0; refTxt = 'equal strength (1)'; }
        else {
          const brd = window.Composer && window.Composer.board && window.Composer.board(), sc = mode === 'ratio' ? 'excess' : 'log2';
          const twin = brd && Object.values(brd.panels || {}).find(p => p.type === 'hopratio' && (p.opts.a || 'HP2396') === baseOf(A.src.screen) && (p.opts.b || 'HP2715') === baseOf(B.src.screen) && (p.opts.scale === 'log2' ? 'log2' : 'excess') === sc);
          const bo = twin ? twin.opts : {};
          try { kInfo = RT.analyse({ ssVersion: o.ssVersion, a: A.src.screen, b: B.src.screen, start: x0, end: x1, scale: sc, binMode: bo.binMode, binKb: bo.binKb, minN: bo.minN, minKb: bo.minKb, binStat: bo.binStat, blockLen: bo.blockLen }).fit; } catch (e) { kInfo = null; }
          if (kInfo && kInfo.ok) { ref = Math.log10(kInfo.kHat); refTxt = 'common ratio ' + kInfo.kHat.toFixed(2); } else { ref = 0; refTxt = 'ratio 1'; }
        }
      }
      const half = I => i => (ok(I.upper[i]) && ok(I.lower[i]) ? (I.upper[i] - I.lower[i]) / 2 : null);
      const hA = half(A.I), hB = half(B.I);
      const E = D.map((d, i) => { if (isR) return null; const p = hA(i), q = hB(i); return d != null && p != null && q != null ? Math.sqrt(p * p + q * q) : null; });
      let where = o.diffFillWhere || 'all'; if (isR && (where === 'apart' || where === 'band')) where = 'all';
      let bandType = o.diffBandType || (o.diffBand ? 'rough' : ''); if (isR && bandType === 'rough') bandType = '';
      const qMax = num(o.diffQ, 0.05);
      const needBoot = bandType === 'boot' || where === 'boot' || where === 'fdr';
      const bootOk = needBoot && mth !== 'binned' && !!HOP_CI() && A.src && B.src;
      let DC = null, waiting = false;
      if (bootOk) {
        const C = HOP_CI(), rA = C.get(A.src.screen, A.src.sd, mth, stat, ciB, ciBin, GR), rB = C.get(B.src.screen, B.src.sd, mth, stat, ciB, ciBin, GR);
        if (rA && rB) DC = isR ? C.ratioCI(rA, A.fold || 1, rB, B.fold || 1, mode, D, ref, x0, x1) : C.diffCI(rA, A.fold || 1, rB, B.fold || 1, D, x0, x1); else waiting = true;
      }
      const bLo = i => bandType === 'rough' ? (E[i] != null ? D[i] - E[i] : null) : bandType === 'boot' && DC ? DC.lo[i] : null;
      const bHi = i => bandType === 'rough' ? (E[i] != null ? D[i] + E[i] : null) : bandType === 'boot' && DC ? DC.hi[i] : null;
      const band = !!bandType && (bandType === 'rough' || !!DC);
      let lo = ref, hi = ref;
      // ratio modes: the range follows the ratio line (its 1st-99th percentile, so a few edge steps do not stretch it); the band is cut at the frame
      if (isR) { const v = D.filter((d, i) => d != null && g0 + i * step >= x0 && g0 + i * step <= x1).sort((p, q) => p - q);
        if (v.length) { lo = Math.min(ref, v[Math.floor(0.01 * (v.length - 1))]) - 0.12; hi = Math.max(ref, v[Math.ceil(0.99 * (v.length - 1))]) + 0.12; } }
      else D.forEach((d, i) => { const xx = g0 + i * step; if (d == null || xx < x0 || xx > x1) return; lo = Math.min(lo, d); hi = Math.max(hi, d);
        if (band) { const a = bLo(i), b = bHi(i); if (a != null) lo = Math.min(lo, a); if (b != null) hi = Math.max(hi, b); } });
      const toAxis = v => (isR ? Math.log10(v) : v);
      const mAbs = Math.max(Math.abs(lo - ref), Math.abs(hi - ref), isR ? 0.15 : 0.25) * 1.08;
      const symDef = isR ? false : o.diffSym !== false;
      const setLim = v => v != null && v !== '' && Number.isFinite(+v) && (!isR || +v > 0);          // a ratio axis is log: only limits above 0
      let d0 = setLim(o.diffMin) ? toAxis(+o.diffMin) : (symDef ? ref - mAbs : isR ? lo : lo - 0.08 * (hi - lo || 1));
      let d1 = setLim(o.diffMax) ? toAxis(+o.diffMax) : (symDef ? ref + mAbs : isR ? hi : hi + 0.08 * (hi - lo || 1));
      if (!Number.isFinite(d0) || !Number.isFinite(d1)) { d0 = isR ? lo : lo - 0.08 * (hi - lo || 1); d1 = isR ? hi : hi + 0.08 * (hi - lo || 1); }
      const y = P.lin(d0, d1 > d0 ? d1 : d0 + 1, yb, yt), X = i => x(g0 + i * step).toFixed(2);
      const runs = []; let cur = null;
      D.forEach((d, i) => { if (d != null) { if (!cur) runs.push(cur = []); cur.push(i); } else cur = null; });
      const cPos = o.diffPosColor || A.color, cNeg = o.diffNegColor || B.color;
      const fmtV = v => isR ? (+Math.pow(10, v).toPrecision(3)).toString() : f2(v);
      if (band) runs.forEach(ix => { const q = ix.filter(i => bLo(i) != null && bHi(i) != null); if (q.length < 2) return;
        S('path', { d: 'M' + q.map(i => `${X(i)},${y(bHi(i)).toFixed(2)}`).join('L') + 'L' + q.slice().reverse().map(i => `${X(i)},${y(bLo(i)).toFixed(2)}`).join('L') + 'Z',
          fill: o.diffLineColor || '#333333', 'fill-opacity': num(o.diffBandAlpha, 0.12), stroke: 'none' }, g); });
      if (o.diffFill !== false) {
        const id = 'd' + Math.random().toString(36).slice(2, 8), y0 = y(ref);
        S('rect', { x: m.l, y: yt, width: W - m.l - m.r, height: Math.max(0, y0 - yt) }, S('clipPath', { id: id + 'p' }, defs));
        S('rect', { x: m.l, y: y0, width: W - m.l - m.r, height: Math.max(0, yb - y0) }, S('clipPath', { id: id + 'n' }, defs));
        // o.diffFillWhere: 'all' (default); 'apart', only where the two lines' bands do not overlap; 'band', only where the rough band
        // leaves out 0; 'boot' / 'fdr', the bootstrap tests against 0 (difference) or the common ratio (ratios). Stretches shorter than
        // o.diffMinRun (kb) are left unfilled, so single grid steps do not flicker.
        const minRun = Math.max(0, num(o.diffMinRun, 0)) * 1000;
        const IA = A.I, IB = B.I;
        const keep = i => where === 'apart' ? ok(IA.lower[i]) && ok(IA.upper[i]) && ok(IB.lower[i]) && ok(IB.upper[i]) && (IA.lower[i] > IB.upper[i] || IA.upper[i] < IB.lower[i])
          : where === 'band' ? E[i] != null && Math.abs(D[i]) > E[i]
          : where === 'boot' ? !!DC && DC.lo[i] != null && (DC.lo[i] > ref || DC.hi[i] < ref)
          : where === 'fdr' ? !!DC && DC.q[i] != null && DC.q[i] < qMax : true;
        const fillRuns = [];
        runs.forEach(ix => { let cur = null; ix.forEach(i => { if (keep(i)) { if (!cur) fillRuns.push(cur = []); cur.push(i); } else cur = null; }); });
        const shown = fillRuns.filter(ix => ix.length >= 2 && (ix[ix.length - 1] - ix[0]) * step >= minRun);
        shown.forEach(ix => {
          const d = `M${X(ix[0])},${y0.toFixed(2)}L` + ix.map(i => `${X(i)},${y(D[i]).toFixed(2)}`).join('L') + `L${X(ix[ix.length - 1])},${y0.toFixed(2)}Z`;
          const ext = ix.reduce((m2, i) => Math.abs(D[i] - ref) > Math.abs(m2 - ref) ? D[i] : m2, ref);
          const a0 = g0 + ix[0] * step, a1 = g0 + ix[ix.length - 1] * step, tipRows = [['stretch', fmtBp(a0) + '–' + Math.round(a1).toLocaleString('en-US') + ' (' + ((a1 - a0) / 1000).toFixed(1) + ' kb)'],
            [isR ? 'furthest ratio' : 'largest difference', fmtV(ext)]].concat(isR ? [['compared with', refTxt]] : [], DC && where === 'fdr' ? [['smallest q', P.fmtP(Math.min(...ix.map(i => DC.q[i])))]] : []);
          const vs = isR ? 'the ' + refTxt : '0';
          const why = where === 'apart' ? 'bands do not overlap' : where === 'band' ? 'rough band leaves out 0' : where === 'boot' ? `95% bootstrap interval leaves out ${vs} (pointwise)`
            : where === 'fdr' ? `differs from ${vs}: q < ${qMax} (bootstrap SE, Benjamini–Hochberg over the window)` : isR ? 'ratio' : 'difference';
          P.tip(S('path', { d, fill: cPos, 'fill-opacity': num(o.diffAlpha, 0.35), stroke: 'none', 'clip-path': `url(#${id}p)` }, g), nm(A) + (isR ? ' relatively stronger · ' : ' higher · ') + why, tipRows);
          P.tip(S('path', { d, fill: cNeg, 'fill-opacity': num(o.diffAlpha, 0.35), stroke: 'none', 'clip-path': `url(#${id}n)` }, g), nm(B) + (isR ? ' relatively stronger · ' : ' higher · ') + why, tipRows); });
      }
      if (isR) S('line', { x1: m.l, x2: W - m.r, y1: y(ref), y2: y(ref), stroke: pal.ink, 'stroke-width': 0.9 }, g);
      else S('line', { x1: m.l, x2: W - m.r, y1: y(0), y2: y(0), stroke: '#9a9a9a', 'stroke-width': 0.6 }, g);
      runs.forEach(ix => { const e = S('path', { d: 'M' + ix.map(i => `${X(i)},${y(D[i]).toFixed(2)}`).join('L'), fill: 'none', stroke: o.diffLineColor || '#333333',
        'stroke-width': num(o.diffWidth, 1.1) * st.lineW, 'stroke-linejoin': 'round' }, g);
        P.tip(e, (isR ? 'Ratio: ' + nm(A) + ' / ' + nm(B) : 'Difference: ' + nm(A) + ' − ' + nm(B)),
          [['statistic', isR ? (mode === 'ratio' ? '(FC − 1) of the two ' : 'log2FC of the two ') + stat + ' lines, divided, per ' + step + ' bp' : 'difference of the two ' + stat + ' lines, per ' + step + ' bp'],
          ['stretch', [A, B].map(l => l.fold && l.fold !== 1 ? foldTxt(l.fold) : '×1').join(' and ') + ' (log2 values)']].concat(isR ? [['reference', refTxt + (kInfo ? ' (bins of the ratio panel)' : '')], ['not shown', nm(B) + ' effect not clearly above 0']] : [],
          [['band', !band ? 'none' : bandType === 'rough' ? 'half-widths in quadrature (rough; screens independent)' : 'pointwise 95% bootstrap interval (' + DC.B + ' resamples per line)']],
          DC && where === 'fdr' ? [['test', `z = ${isR ? 'log ratio − log reference' : 'difference'} / bootstrap SE; Benjamini–Hochberg over ${DC.m} steps of the window; q < ${qMax}: ${(DC.q.filter(v => v != null && v < qMax).length * step / 1000).toFixed(1)} kb`]] : [])); });
      if (waiting) busy(yt, isR ? 'the bootstrap of the ratio' : 'the bootstrap of the difference');
      else if (needBoot && !bootOk) T(s, W - m.r - f * 0.5, yt + st.annot * 1.4, 'bootstrap: not with binned resampling', { 'text-anchor': 'end', 'font-size': st.annot, fill: pal.muted });
      sideLines(yt, yb, true);
      xBreaks.forEach(v => S('line', { x1: x(v), x2: x(v), y1: yb, y2: yb + st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s));
      if (isR) {                                                       // log ratio axis: 1-2-3-5 ticks
        const NICE = [0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 100], tv = NICE.filter(v => Math.log10(v) >= d0 - 1e-9 && Math.log10(v) <= d1 + 1e-9);
        const tk = tv.length > 6 ? tv.filter(v => [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100].includes(v)) : tv;
        P.axisY(s, y, m.l, pal, st, { ticks: Object.assign(tk.map(v => Math.log10(v)), { step: 1 }), fmt: v => String(+Math.pow(10, v).toPrecision(2)), line: false });
        if (title !== '') P.yTitle(s, yTx, (yt + yb) / 2, title, st, pal);
      } else yAxis(y, yt, yb, title);
      if (o.diffKey !== false) T(s, m.l + f * 0.5, yt + st.annot * 1.4, o.diffText || (isR ? `${nm(A)} / ${nm(B)} · ${refTxt}` : `${nm(A)} − ${nm(B)}`), { 'font-size': st.annot * 1.1, fill: pal.ink });
    }
    // strand helpers: the colours (Figure 2's defaults: plus black, minus red), the order of the sub-panels, the per-strand count
    // (distinct sites strictly inside 122.5-122.9 Mb, as make_HP_plots()), and the example's automatic y-range
    function strandCol(sd) { return sd === '-' ? (o.minusColor || '#ff0000') : (o.plusColor || '#000000'); }
    function strandOrder() { return o.minusFirst ? ['-', '+'] : ['+', '-']; }
    function strandCount(sd) { return new Set(ROWS[k].filter(r => r.strand === sd && r.x > H.meta.interp_win[0] && r.x < H.meta.interp_win[1]).map(r => r.x)).size; }
    function splitRange(top) {
      const GR = gridOf(o), v = (GR.custom ? rowsIn(k, null, GR) : ROWS[k].filter(r => r.x > H.meta.interp_win[0] && r.x < H.meta.interp_win[1] && Number.isFinite(r.y))).map(r => r.y);
      return v.length ? [Math.min(...v) * 1.05 * ownFold, Math.max(...v) * top * ownFold] : [-1, 3 * ownFold];
    }
    function drawCbs(yt, yb) {
      const g = S('g', { 'clip-path': clipOf(yt, yb) }, s), cy = (yt + yb) / 2, len = f * 0.62 * (o.cbsSize || 1), half = len * 0.52, mp = L.motifs;
      if (o.cbsLabel) T(s, m.l - f * 0.5, cy + st.tick * 0.35, o.cbsLabel, { 'text-anchor': 'end', 'font-size': st.tick * 0.9, fill: pal.ink });
      if (!mp) return;
      for (let i = 0; i < mp.pos.length; i++) {
        if (mp.pos[i] < x0 || mp.pos[i] > x1) continue;
        const dir = mp.strand[i] === '+' ? 1 : -1, px = x(mp.pos[i]);
        P.tip(S('path', { d: `M${px - dir * len / 2},${cy - half}L${px - dir * len / 2},${cy + half}L${px + dir * len / 2},${cy}Z`, fill: o.cbsColor || '#3d3d3d' }, g),
          'CTCF motif', [['position', fmtBp(mp.pos[i])], ['strand', mp.strand[i]], ['score', mp.score[i]]]);
      }
    }
    // Signac::BigwigTrack look: an area from 0 to the window maximum, ticks at 0 and 0.8 × max, a minor tick at 0.4 × max
    function drawChip(ck, yt0, yb) {
      const v = H.chip[ck]; if (!v) return;
      const yt = yt0 + 2, g0 = H.meta.chip.start, step = H.meta.chip.step;
      let vmax = 0; v.forEach((q, i) => { const xx = g0 + i * step; if (xx >= x0 && xx <= x1 && q > vmax) vmax = q; });
      const y = P.lin(0, vmax || 1, yb, yt), col = (o.chipColors && o.chipColors[ck]) || (ctx.chipColor ? ctx.chipColor(ck) : '#444444');
      const pts = []; let xa = null, xb = null;
      v.forEach((q, i) => { const xx = g0 + i * step; if (xx >= x0 && xx <= x1) { pts.push(`${x(xx).toFixed(2)},${y(Math.max(0, q)).toFixed(2)}`); if (xa == null) xa = xx; xb = xx; } });
      const g = S('g', { 'clip-path': clipOf(yt, yb) }, s);
      // the area ends where the ChIP data end (they cover only part of a wide window)
      if (pts.length) S('path', { d: `M${x(xa).toFixed(2)},${yb}L${pts.join('L')}L${x(xb).toFixed(2)},${yb}Z`, fill: col, stroke: 'none' }, g);
      sideLines(yt, yb, true);
      const lab = Math.round(vmax * 0.8);
      [[0, true], [vmax * 0.8, true], [vmax * 0.4, false]].forEach(([t, major]) => {
        S('line', { x1: m.l - st.tickLen * (major ? 1 : 0.6), x2: m.l, y1: y(t), y2: y(t), stroke: pal.axis, 'stroke-width': st.axisW }, s);
        if (major) T(s, m.l - st.tickLen - 2, y(t) + st.tick * 0.3, t ? String(lab) : '0', { 'text-anchor': 'end', 'font-size': st.tick * 0.85, fill: pal.ink2 });
      });
      if (o.chipKeys !== false) {
        S('rect', { x: m.l + f * 0.5, y: yt + f * 0.15, width: f * 0.65, height: f * 0.65, fill: col }, s);
        T(s, m.l + f * 1.35, yt + f * 0.72, ctx.chipLabel ? ctx.chipLabel(ck) : ck, { 'font-size': st.tick * 0.85, fill: pal.ink });
      }
      P.tip(g, ck + ' ChIP-seq', [['window maximum', f2(vmax)], ['smoothing', H.meta.chip.smooth + '-bp rolling mean, every ' + step + ' bp']]);
    }
    function drawAxis(yt) {
      P.axisX(s, x, yt, pal, st, { ticks: Object.assign(xBreaks.slice(), { step: 1 }), fmt: xFmt });
      T(s, (m.l + W - m.r) / 2, yt + st.tick * 1.6 + st.lab * 1.15, o.xlab || 'Genomic coordinates (chr6)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    }
  }

  window.HOP = { ok: true, D: H, ver: VER, rowsFromInts, outRowsFrom, ROWS_OUT, LOCUS_WIN, inLocus, gridOf, rowsIn, DEFAULT_GRID, MODEL_COLOR: (window.NLE && window.NLE.PAPER && window.NLE.PAPER.gene) || '#0b1f7a', LP_COLOR, BAND_SPLIT, SCREENS, KEYS, ROWS, key, tags, countOf, plotArea, withAspect, lmBand, pnormUpper, joinBins, joinPlain,
                 ELEMENTS, DEFAULT_ELEMENTS, ELEMENT_NAMES, elementsOf, seriesOf, foldOf, splitDots, splitInterp, lineLabels, lineColors, locus, fmtBp, f2, num, arr,
                 EXON_COLOR, baseOf, MENU_KEYS: KEYS.filter(k => !SCREENS[k].variantOf) };      // MENU_KEYS: the screens the menus list (the GFP variants are chosen by two settings instead)
})();
