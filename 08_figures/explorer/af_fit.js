/* Nanog Locus Explorer - how much autofluorescence belongs to the minCMV-GFP sort-seq screen? (11 Nov 2026)

   The problem. The sort-seq values of the GFP screen are y = log2((MFI - af) / (M - af)), M the median MFI of the integrations outside the locus
   (648 a.u.; the stored tables hold only y, and the histogram's baseline gives M: hop_ver.js). The control sample without a reporter gave af = 365 a.u.,
   but that is below what the screen itself says: the integrations outside the locus sit only ~280 a.u. above it, and 45 a.u. of spread there is already
   0.15 log2. The RNA-seq clones (GFP log2FC against the Δ-5SE clones, DESeq2) are a second, independent read-out of the same reporters, and they resolve
   the low end better. So af is estimated here as the value that brings the two read-outs together.

   The data. Per RNA-seq clone with a re-integrated -5SE near the locus: x = the RNA-seq log2FC (± SE) and, from the sort-seq integrations within ±w of its site
   (w = 1,500 bp: the window of the Protein vs mRNA panel, Figure 6F), the median MFI. The MFI of every integration is rebuilt from the stored ratio,
   MFI = 365 + B 2^y with B = M - 365; so the same bins can be read at any af.

   The model, 'anchored' (the default). The RNA baseline (the Δ-5SE clones) is the sort-seq baseline (outside the locus), and protein follows mRNA: a clone with RNA
   fold-change F = 2^x has MFI = af + (M - af) F. In log2 units: y(af) = log2((MFI - af)/(M - af)) = x. One parameter, found by least squares on the identity line:
   S(af) = sum_i w_i (y_i(af) - x_i)^2.
     - The slope is not fitted. Noise in x then only adds a constant to S, so it cannot pull af (a fitted slope would be diluted by it).
     - A bin at or below af has no log: its ratio is floored at 1/64 (-6 log2), which keeps S defined and makes such an af expensive.
     - Weights (optional): w_i = 1 / SE_i^2, the RNA-seq SE of the clone (at least 0.05).
   'free': the RNA baseline may differ from the outside-locus one by a constant factor 2^c, S = sum w (y_i(af) - x_i - c)^2 (c at its weighted mean). Fewer assumptions,
   a much flatter curve.

   Uncertainty: the clones are resampled with replacement (1,000 times, seeded) and af is refitted each time: the 2.5-97.5% interval; and each clone is left out once.
   What this cannot do: tell "af is higher" from "protein is a sublinear function of mRNA" - both bend the same points the same way (a power law MFI = 365 + 283 F^0.55
   fits nearly as well as af = 570, AIC 3 apart; A.compression below fits that exponent). Anything that fixes the floor independently (a reporter-less integration read in the same sort, a clone measured on
   its own by FACS) resolves it; the linear view has a place for the former. */
(function () {
  'use strict';
  const P = window.Plots, A = window.AFIT = { ok: false };
  if (!P) return;
  const arr = x => (Array.isArray(x) ? x : x == null ? [] : [x]);
  const f2 = v => (Number.isFinite(v) ? v.toFixed(2) : 'NA');
  const f0 = v => (Number.isFinite(v) ? Math.round(v).toLocaleString('en-US') : 'NA');
  const AF0 = 365, FLOOR = 1 / 64;
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const num = (v, d) => (v == null || v === '' || !Number.isFinite(+v) ? d : +v);
  function rng(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  const quant = (sorted, p) => { const n = sorted.length; if (!n) return NaN; const h = (n - 1) * p, lo = Math.floor(h), hi = Math.ceil(h); return sorted[lo] + (sorted[hi] - sorted[lo]) * (h - lo); };
  const log2ratio = (mfi, af, M) => { const v = (mfi - af) / (M - af); return Math.log2(v > FLOOR ? v : FLOOR); };

  // ---- the data: one row per clone with sort-seq integrations in its window ---------------------------------------------------------------------
  // o: ssVersion, gfpOutlier, nanogExons (as the Protein vs mRNA panel), window (bp), minN, exclude [clones]
  function gather(o, ctx) {
    const F3 = window.FIG3, HP = window.HOP;
    if (!F3 || !HP || !HP.gfpAfBase || !HP.ok) return { ok: false, why: 'The hopping and sort-seq data (hop_data.js, ss_protein_*.js) are not loaded' };
    const ds = 'HP2396_GFP', SSV = o.ssVersion === 'orig' || o.ssVersion === 'rerun' ? o.ssVersion : 'new';
    const RRS = SSV === 'rerun' ? window.FIG3_SORTSEQ_RERUN : (window.FIG3_SORTSEQ_TUBES || window.FIG3_SORTSEQ_RERUN);
    const ss = (SSV !== 'orig' && RRS && RRS.sortseq && RRS.sortseq[ds]) || (F3.sortseq && F3.sortseq[ds]);
    if (!ss) return { ok: false, why: 'No sort-seq data of the GFP screen' };
    // 28 Nov 2026: B from the scoring baseline of the pool (the paper, fit 567 a.u.); o.afBase 'histogram' = from the GFP histogram's median, as before (fit 569 a.u.)
    const legacy = o.afBase === 'histogram';
    const B = HP.withVer ? HP.withVer({ ssVersion: o.ssVersion }, () => HP.gfpAfBase(legacy)) : HP.gfpAfBase(legacy);
    if (!(B > 0)) return { ok: false, why: 'The baseline of the GFP pool is missing' };
    let pos = arr(ss.pos), val = arr(ss.lfc);
    // the brightest integration and the ones in the 5' UTR / exons of Nanog, as in the Protein vs mRNA panel (ep.js proteinSpec)
    const XR = SSV === 'orig' ? (window.FIG3_SORTSEQ_RERUN || {}).extra_orig : RRS && RRS.extra;
    const ex = ((XR || {}).HP2396_GFP || []).filter(r => (r.k === 'o' ? o.gfpOutlier !== 'excluded' : o.nanogExons !== 'left'));
    if (ex.length) { pos = pos.concat(ex.map(r => r.pos)); val = val.concat(ex.map(r => r.lfc)); }
    const w = Math.max(100, num(o.window, F3.protein_window || 1500)), minN = Math.max(1, Math.round(num(o.minN, 1)));
    const cx = ctx && typeof ctx.cloneEffects === 'function' ? ctx : (window.NLE && window.NLE.makeCtx ? window.NLE.makeCtx(o) : null);
    if (!cx) return { ok: false, why: 'The RNA-seq data are not loaded' };
    const cls = F3.clones.filter(c => (c.group === 'WT' || c.group === 'locus') && c.chr === 'chr6' && c.pos != null && c.has_gfp && !arr(o.exclude).includes(c.clone));
    const eff = new Map(cx.cloneEffects('GFP', cls, { shrunk: false }).map(r => [r.clone, r]));
    const rows = [];
    cls.forEach(c => {
      const e = eff.get(c.clone); if (!e || !Number.isFinite(e.lfc)) return;
      const v = [], ints = []; for (let i = 0; i < pos.length; i++) if (Math.abs(pos[i] - c.pos) <= w && Number.isFinite(val[i])) { v.push(AF0 + B * Math.pow(2, val[i])); ints.push({ pos: pos[i], y: val[i] }); }
      if (v.length < minN) return;
      v.sort((a, b) => a - b);
      const n = v.length, mean = v.reduce((a, b) => a + b, 0) / n;
      rows.push({ clone: c.clone, group: c.group, pos: c.pos, ints, x: e.lfc, se: Number.isFinite(e.se) ? e.se : NaN, n, mfi: quant(v, 0.5), q1: quant(v, 0.25), q3: quant(v, 0.75),
        sd: n > 1 ? Math.sqrt(v.reduce((a, b) => a + (b - mean) * (b - mean), 0) / (n - 1)) : NaN });
    });
    const ses = rows.map(r => r.se).filter(Number.isFinite).sort((a, b) => a - b), seMed = ses.length ? quant(ses, 0.5) : 0.4;
    rows.forEach(r => { if (!Number.isFinite(r.se)) r.se = seMed; });
    return { ok: true, rows, B, M: AF0 + B, af0: AF0, w, minN, ssv: SSV };
  }

  A.gather = gather;

  // ---- the objective -----------------------------------------------------------------------------------------------------------------------------
  function makeSet(rows, weighted) {
    const n = rows.length, m = new Float64Array(n), x = new Float64Array(n), wt = new Float64Array(n);
    rows.forEach((r, i) => { m[i] = r.mfi; x[i] = r.x; wt[i] = weighted ? 1 / Math.max(r.se * r.se, 0.0025) : 1; });
    return { n, m, x, w: wt };
  }
  function objAt(S, af, M, free) {
    const d = M - af; let sw = 0, sr = 0, srr = 0;
    for (let i = 0; i < S.n; i++) {
      const v = (S.m[i] - af) / d, r = Math.log2(v > FLOOR ? v : FLOOR) - S.x[i], w = S.w[i];
      sw += w; sr += w * r; srr += w * r * r;
    }
    return { obj: free ? srr - sr * sr / sw : srr, sw, c: sr / sw };
  }
  const rmsAt = (S, af, M, free) => { const q = objAt(S, af, M, free); return Math.sqrt(Math.max(0, q.obj) / q.sw); };
  function fitSet(S, M, free) {
    const top = Math.floor(M) - 1; let best = Infinity, bi = 0, bq = null;
    for (let af = 0; af <= top; af++) { const q = objAt(S, af, M, free); if (q.obj < best) { best = q.obj; bi = af; bq = q; } }
    return { af: bi, obj: best, rms: Math.sqrt(Math.max(0, best) / bq.sw), c: free ? bq.c : 0, edge: bi === 0 || bi === top };
  }
  const pct = (sorted, p) => quant(sorted, p);

  // ---- fit, bootstrap, leave-one-out (cached) ------------------------------------------------------------------------------------------------------
  const CACHE = new Map();
  function analyse(G, o) {
    const free = o.model === 'free', weighted = !!o.weighted, nBoot = clamp(Math.round(num(o.nBoot, 1000)), 100, 10000);
    const key = [G.ssv, G.w, G.minN, G.M.toFixed(3), free, weighted, nBoot, G.rows.map(r => r.clone + ':' + r.x.toFixed(4) + ':' + r.mfi.toFixed(1)).join(',')].join('|');
    if (CACHE.has(key)) return CACHE.get(key);
    const rows = G.rows, M = G.M, S = makeSet(rows, weighted), top = Math.floor(M) - 1;
    const best = fitSet(S, M, free), other = fitSet(S, M, !free);
    const curves = { anchored: [], free: [] };
    for (let af = 0; af <= top; af += 2) { curves.anchored.push([af, rmsAt(S, af, M, false)]); curves.free.push([af, rmsAt(S, af, M, true)]); }
    // bootstrap over clones
    const rand = rng(20261111), n = rows.length, afs = [];
    for (let b = 0; b < nBoot; b++) {
      const idx = new Array(n); for (let i = 0; i < n; i++) idx[i] = Math.floor(rand() * n);
      const sub = { n, m: new Float64Array(n), x: new Float64Array(n), w: new Float64Array(n) };
      idx.forEach((j, i) => { sub.m[i] = S.m[j]; sub.x[i] = S.x[j]; sub.w[i] = S.w[j]; });
      afs.push(fitSet(sub, M, free).af);
    }
    afs.sort((a, b) => a - b);
    // leave one clone out
    const loo = rows.map((r, k) => {
      const keep = rows.map((_, i) => i).filter(i => i !== k), sub = { n: keep.length, m: new Float64Array(keep.length), x: new Float64Array(keep.length), w: new Float64Array(keep.length) };
      keep.forEach((j, i) => { sub.m[i] = S.m[j]; sub.x[i] = S.x[j]; sub.w[i] = S.w[j]; });
      return { clone: r.clone, af: fitSet(sub, M, free).af };
    });
    const out = { free, weighted, nBoot, best, other, curves, S, boot: { afs, lo: pct(afs, 0.025), hi: pct(afs, 0.975), med: pct(afs, 0.5) }, loo,
      rms365: rmsAt(S, AF0, M, free), rms0: rmsAt(S, 0, M, free), rows };
    CACHE.set(key, out);
    if (CACHE.size > 40) CACHE.delete(CACHE.keys().next().value);
    return out;
  }

  // The estimate with the default settings, for the button next to the autofluorescence field of the hopping panels (hop_view.js).
  A.estimate = function (o) {
    const oo = { ssVersion: o && o.ssVersion, gfpOutlier: o && o.gfpOutlier, nanogExons: o && o.nanogExons };
    let G; try { G = gather(oo, null); } catch (e) { return null; }
    if (!G.ok || G.rows.length < 4) return null;
    const R = analyse(G, { model: 'anchored' });
    return { af: R.best.af, lo: R.boot.lo, hi: R.boot.hi, n: G.rows.length, M: G.M, rms: R.best.rms, rms365: R.rms365 };
  };

  // ---- the other reading: a compressed response (11 Nov 2026) --------------------------------------------------------------------------------------
  // MFI = af + (M - af) F^g, F the RNA-seq fold-change, g the exponent (1 = proportional). At the measured af = 365 the least-squares g is 0.55; at the af fitted above it is 1.
  // The same bins as above, the error taken as relative (log MFI), as the comparison with the offset reading was made. For each af there is a g that suits it, which is the point:
  // the RNA-seq cannot say which of the two it is (A.estimate, the header). hop_ver.js divides the stored log2 ratios by g (o.gfpGamma); the button next to that setting calls this.
  const gSSR = (S, af, M, g) => { let s = 0; for (let i = 0; i < S.n; i++) { const r = Math.log(af + (M - af) * Math.pow(2, g * S.x[i])) - Math.log(S.m[i]); s += r * r; } return s; };
  function gFit(S, af, M, fine) {
    let bg = 1, best = Infinity;
    for (let g = 0.05; g <= 4.0001; g += 0.05) { const q = gSSR(S, af, M, g); if (q < best) { best = q; bg = g; } }
    for (let g = Math.max(0.01, bg - 0.05), e = bg + 0.05; g <= e + 1e-9; g += 0.005) { const q = gSSR(S, af, M, g); if (q < best) { best = q; bg = g; } }
    if (fine) for (let g = Math.max(0.005, bg - 0.006), e = bg + 0.006; g <= e + 1e-9; g += 0.0005) { const q = gSSR(S, af, M, g); if (q < best) { best = q; bg = g; } }
    return { g: bg, ssr: best };
  }
  const GCACHE = new Map();
  A.compression = function (o, af) {
    const oo = { ssVersion: o && o.ssVersion, gfpOutlier: o && o.gfpOutlier, nanogExons: o && o.nanogExons };
    let G; try { G = gather(oo, null); } catch (e) { return null; }
    if (!G.ok || G.rows.length < 4) return null;
    af = num(af, AF0); if (!(af > 0 && af < G.M - 1)) return null;
    const key = [G.ssv, G.w, G.M.toFixed(3), af, G.rows.map(r => r.clone + ':' + r.x.toFixed(4) + ':' + r.mfi.toFixed(1)).join(',')].join('|');
    if (GCACHE.has(key)) return GCACHE.get(key);
    const S = makeSet(G.rows, false), n = S.n, f = gFit(S, af, G.M, true), rand = rng(20261112), gs = [];
    for (let b = 0; b < 500; b++) {
      const sub = { n, m: new Float64Array(n), x: new Float64Array(n), w: new Float64Array(n) };
      for (let i = 0; i < n; i++) { const j = Math.floor(rand() * n); sub.m[i] = S.m[j]; sub.x[i] = S.x[j]; sub.w[i] = S.w[j]; }
      gs.push(gFit(sub, af, G.M).g);
    }
    gs.sort((a, b) => a - b);
    const out = { gamma: f.g, lo: pct(gs, 0.025), hi: pct(gs, 0.975), n, af, M: G.M, rms: Math.sqrt(f.ssr / n), rms1: Math.sqrt(gSSR(S, af, G.M, 1) / n), edge: f.g >= 3.95 || f.g <= 0.06 };
    GCACHE.set(key, out);
    if (GCACHE.size > 40) GCACHE.delete(GCACHE.keys().next().value);
    return out;
  };

  // ---- the panel ---------------------------------------------------------------------------------------------------------------------------------
  // o.view: 'curve' (the objective against the autofluorescence tried), 'scatter' (sort-seq against RNA-seq log2FC at the fit, at 365 and at one more value),
  // 'linear' (MFI against RNA-seq fold-change: the fitted line and where it meets F = 0), 'boot' (the bootstrap fits and the leave-one-out fits)
  // Per-series style of the scatter view (o.ser[key], key 'meas' = the measured control, 'fit' = the fitted value, 'cmp' = the extra value):
  //   show (false hides the series), shape, hollow (true open / false filled; unset = the default of the series), color (fill, or the outline of an open mark), line (outline colour of a filled mark),
  //   lineW (outline width), size (× default), alpha, err (false: no error bars), lineColor / lineDash (the least-squares line of the series: solid | dashed | dotted | dashdot).
  // The least-squares line itself is switched on per series with o.trendCats ['meas', 'fit', 'cmp'] (the "Trend lines" settings; plots.js).
  A.SERIES = [['meas', 'Measured control'], ['fit', 'Fitted value'], ['cmp', 'Also-shown value']];
  A.DASHES = [['', 'solid'], ['dashed', 'dashed'], ['dotted', 'dotted'], ['dashdot', 'dash-dot']];
  const DASH = { dashed: '5 3', dotted: '1.5 2.5', dashdot: '6 2 1.5 2' };
  const serOf = (o, k) => Object.assign({}, (o && o.ser && o.ser[k]) || {});
  // the style of one series applied to a point spec (colour, shape, fill, size, opacity, outline, error bars)
  function styled(pt, st, def) {
    const hollow = st.hollow != null ? !!st.hollow : !!def.hollow, col = st.color || def.col;
    const q = Object.assign(pt, { color: col, hollow, r: (def.r != null ? def.r : (hollow ? 0.95 : 1.1)) * (+st.size > 0 ? +st.size : 1) });
    if (st.shape) q.shape = st.shape;
    if (st.alpha != null && st.alpha !== '') q.alpha = +st.alpha;
    if (!hollow && st.line) q.strokeCol = st.line;
    if (st.lineW != null && st.lineW !== '') q.strokeW = +st.lineW;
    if (st.err === false) q.noErr = true;
    return q;
  }
  A.VIEWS = [['curve', 'Fit curve: error against the autofluorescence tried'], ['scatter', 'Sort-seq against RNA-seq log2FC, at the fit'], ['linear', 'MFI against RNA-seq fold-change (linear)'], ['boot', 'Bootstrap and leave-one-out fits']];
  A.spec = function (o, ctx) {
    const pal = ctx.pal, view = A.VIEWS.some(v => v[0] === o.view) ? o.view : 'curve';
    let G; try { G = gather(o, ctx); } catch (e) { return { pts: [], empty: 'The fit failed: ' + e.message }; }
    if (!G.ok) return { pts: [], empty: G.why };
    if (G.rows.length < 4) return { pts: [], empty: `Only ${G.rows.length} clones have ≥ ${G.minN} integrations within ±${G.w} bp: widen the window` };
    const R = analyse(G, o), M = G.M, free = R.free, rows = G.rows, n = rows.length;
    const cInk = o.fitColor || pal.ink, cMark = o.fitMarkColor || cInk, cRef = o.refColor || pal.muted, cCmp = o.cmpColor || '#d95f02';
    const cGfp = ctx.geneColor ? ctx.geneColor('GFP') : pal.ink;
    const cmp = num(o.cmpAf, null), hasCmp = cmp != null && cmp > 0 && cmp < M - 1 && Math.abs(cmp - R.best.af) > 0.5 && cmp !== AF0;
    const af = R.best.af, ci = [R.boot.lo, R.boot.hi], wTxt = R.weighted ? 'weighted by 1/SE² of the RNA-seq log2FC' : 'unweighted', mTxt = free ? 'free offset' : 'anchored (identity line)';
    const nBelow = at => rows.filter(r => r.mfi <= at).length;
    const head = `${mTxt}, ${wTxt}; n = ${n} clones, integrations within ±${(G.w / 1000).toFixed(G.w % 1000 ? 1 : 0)} kb`;
    const edgeNote = R.best.edge ? ['The minimum is at the edge of the range: the data do not fix the autofluorescence under these settings'] : [];
    const fitTxt = `Best fit ${af} a.u. (95% CI ${f0(ci[0])}–${f0(ci[1])}, bootstrap over clones)`;
    // y of the sort-seq bin at a given autofluorescence; NaN when the bin lies at or below it
    const yAt = (v, a) => (v > a ? Math.log2((v - a) / (M - a)) : NaN);

    if (view === 'curve') {
      const pts = [];
      const rmsFit = R.best.rms, rms0 = R.rms0, ymax = 1.15 * Math.max(R.rms365, rms0, 2 * rmsFit);
      pts.push({ x: af, y: rmsFit, xlo: ci[0], xhi: ci[1], color: cMark, shape: 'diamond', r: 1.5, z: 3, label: String(af), labelAlways: true, labelColor: cMark,
        tip: { title: `Least-squares minimum: ${af} a.u.`, rows: [['95% CI (bootstrap over clones)', `${f0(ci[0])} – ${f0(ci[1])}`], ['RMS distance from the line', f2(rmsFit) + ' log2'], ['clones', String(n)], ['M, the median outside the locus', f0(M) + ' a.u.']] } });
      pts.push({ x: AF0, y: R.rms365, color: cRef, shape: 'circle', hollow: true, r: 1.3, z: 2, label: String(AF0), labelAlways: true, labelColor: cRef,
        tip: { title: `Measured control: ${AF0} a.u.`, rows: [['RMS distance from the line', f2(R.rms365) + ' log2'], ['at the fit', f2(rmsFit) + ' log2']] } });
      if (hasCmp) { const rc = rmsAt(R.S, cmp, M, free); pts.push({ x: cmp, y: rc, color: cCmp, shape: 'circle', hollow: true, r: 1.3, z: 2, label: String(cmp), labelAlways: true, labelColor: cCmp,
        tip: { title: `Compared value: ${cmp} a.u.`, rows: [['RMS distance from the line', f2(rc) + ' log2']] } }); }
      const curves = [{ pts: R.curves[free ? 'free' : 'anchored'], color: cInk, width: 1.3 }];
      if (o.otherModel !== false) curves.unshift({ pts: R.curves[free ? 'anchored' : 'free'], color: cRef, width: 0.9, dash: '4 3', alpha: 0.9 });
      const leg = [{ label: `floor ${AF0} a.u. (measured)`, color: cRef, shape: 'circle', hollow: true }, { label: `floor ${af} a.u. (fitted)`, color: cMark, shape: 'diamond' }]
        .concat(hasCmp ? [{ label: `floor ${cmp} a.u.`, color: cCmp, shape: 'circle', hollow: true }] : []);
      return { xlab: 'Autofluorescence subtracted (a.u.)', ylab: 'RMS distance from RNA-seq (log2)', pts, curves, vlines: [M], hlines: [], legend: leg,
        xDomain: [0, M], yDomain: [0, ymax], capX: 0,
        stats: [fitTxt, `RMS ${f2(rmsFit)} at the fit, ${f2(R.rms365)} at ${AF0} a.u.`, head + (o.otherModel !== false ? `; grey dashed: ${free ? 'anchored' : 'free offset'} model` : ''), `Vertical dashed line: M = ${f0(M)} a.u., the median outside the locus; the fold-change blows up towards it`].concat(edgeNote) };
    }

    if (view === 'scatter') {
      const defs = [{ key: 'meas', a: AF0, col: cRef, hollow: true, lab: `floor ${AF0} a.u. (measured)`, z: 1 }, { key: 'fit', a: af, col: cGfp, hollow: false, lab: `floor ${af} a.u. (fitted)`, z: 2 }]
        .concat(hasCmp ? [{ key: 'cmp', a: cmp, col: cCmp, hollow: true, lab: `floor ${cmp} a.u.`, z: 1 }] : []);
      const sets = defs.map(d => Object.assign(d, { st: serOf(o, d.key) })).filter(d => d.st.show !== false);
      const pts = [], stats = [], xs = rows.map(r => r.x);
      sets.forEach(S0 => {
        const ok = rows.filter(r => r.mfi > S0.a), ys = ok.map(r => yAt(r.mfi, S0.a)), xx = ok.map(r => r.x);
        S0.hollowNow = S0.st.hollow != null ? !!S0.st.hollow : S0.hollow;
        ok.forEach((r, i) => pts.push(styled({ x: r.x, y: ys[i], xlo: r.x - r.se, xhi: r.x + r.se, ylo: r.n > 1 ? yAt(r.q1, S0.a) : null, yhi: r.n > 1 ? yAt(r.q3, S0.a) : null,
          alpha: S0.hollowNow ? 0.75 : 0.95, z: S0.z, id: r.clone, label: r.clone, labelSig: !!o.cloneLabels && S0.key === 'fit', ser: S0.key,
          tip: { title: `${r.clone} · at ${S0.a} a.u.`, rows: [['RNA-seq log2FC', f2(r.x) + ' ± ' + f2(r.se)], ['sort-seq log2FC (median)', f2(ys[i])], ['median MFI', f0(r.mfi) + ' a.u.'], ['integrations in the window', String(r.n)]] } }, S0.st, S0)));
        if (ok.length >= 3) { const L = P.ols(xx, ys); stats.push(`${S0.a} a.u.: RMS ${f2(rmsAt(R.S, S0.a, M, free))}, slope of y on x ${f2(L.slope)}`); }
      });
      const sp = P.spearman(xs, rows.map(r => r.mfi));
      stats.push(`Spearman ρ = ${f2(sp)} (independent of the autofluorescence)`, head);
      const lo = Math.min(...xs), hi = Math.max(...xs), curves = free && R.best.c ? [{ pts: [[lo, lo + R.best.c], [hi, hi + R.best.c]], color: cInk, width: 1, dash: '5 3' }] : [];
      const dropped = sets.map(S0 => ({ a: S0.a, k: nBelow(S0.a) })).filter(q => q.k);
      if (dropped.length) stats.push(dropped.map(q => `${q.k} clone${q.k > 1 ? 's' : ''} at or below ${q.a} a.u. not drawn`).join('; '));
      return { xlab: 'GFP mRNA, log2(FC) vs Δ-5SE (RNA-seq)', ylab: 'GFP sort-seq log2(FC)', pts, curves, identity: true, hlines: [0], vlines: [], stats,
        legend: sets.map(S0 => { const t = S0.st, col = t.color || S0.col, it = { label: S0.lab, key: S0.key, color: col, shape: t.shape || 'circle', hollow: S0.hollowNow, match: p => p.ser === S0.key,
            lineColor: t.lineColor || col, lineDash: DASH[t.lineDash] || null };
          if (t.alpha != null && t.alpha !== '') it.alpha = +t.alpha; return it; }).concat(free && R.best.c ? [{ label: 'offset line (free model)', color: cInk, shape: 'circle' }] : []) };
    }

    if (view === 'linear') {
      const Fs = rows.map(r => Math.pow(2, r.x)), Fmax = Math.max(...Fs, 2) * 1.05, c = free ? R.best.c : 0, k = Math.pow(2, c);
      const slope = (M - af) * k, yMax = Math.max(...rows.map(r => (r.n > 1 ? r.q3 : r.mfi)), af + slope * Fmax) * 1.04;
      const slopeAt = a => (M - a);
      const stF = serOf(o, 'fit');                                // the dots of this view take the style of the fitted series
      const pts = rows.map((r, i) => styled({ x: Fs[i], y: r.mfi, xlo: Math.pow(2, r.x - r.se), xhi: Math.pow(2, r.x + r.se), ylo: r.n > 1 ? r.q1 : null, yhi: r.n > 1 ? r.q3 : null,
        alpha: 0.9, z: 2, id: r.clone, label: r.clone, labelSig: !!o.cloneLabels,
        tip: { title: r.clone, rows: [['RNA-seq fold-change', f2(Fs[i]) + ` (log2 ${f2(r.x)} ± ${f2(r.se)})`], ['median MFI', f0(r.mfi) + ' a.u.'], ['integrations in the window', String(r.n)]] } }, stF, { col: cGfp, hollow: false, r: 1 }));
      pts.push({ x: 0, y: af, color: cMark, shape: 'diamond', r: 1.5, z: 3, label: `${af}`, labelAlways: true, labelColor: cMark, tip: { title: `Fitted autofluorescence: ${af} a.u.`, rows: [['where the line meets zero expression', 'F = 0'], ['95% CI', `${f0(ci[0])} – ${f0(ci[1])}`]] } });
      pts.push({ x: 0, y: AF0, color: cRef, shape: 'circle', hollow: true, r: 1.2, z: 2, label: String(AF0), labelAlways: true, labelColor: cRef, tip: { title: `Measured control: ${AF0} a.u.`, rows: [] } });
      if (!free) pts.push({ x: 1, y: M, color: cInk, shape: 'diamond', hollow: true, r: 1.3, z: 2, tip: { title: 'Outside the locus (F = 1)', rows: [['median MFI, M', f0(M) + ' a.u.'], ['the line is anchored here', '']] } });
      const zm = num(o.zeroMfi, null);
      if (zm != null && zm > 0) pts.push({ x: 0, y: zm, color: '#7b3294', shape: 'triangle', r: 1.3, z: 3, label: f0(zm), labelAlways: true, labelColor: '#7b3294', tip: { title: 'Non-hopped launch site (typed)', rows: [['MFI, a.u.', f0(zm)], ['no reading frame: expected at the autofluorescence', '']] } });
      const curves = [{ pts: [[0, AF0], [Fmax, AF0 + slopeAt(AF0) * Fmax]], color: cRef, width: 0.9, dash: '4 3' }, { pts: [[0, af], [Fmax, af + slope * Fmax]], color: cInk, width: 1.3 }];
      if (hasCmp) curves.push({ pts: [[0, cmp], [Fmax, cmp + slopeAt(cmp) * Fmax]], color: cCmp, width: 0.9, dash: '2 2' });
      return { xlab: 'GFP mRNA, fold-change vs Δ-5SE (RNA-seq, 2^log2FC)', ylab: 'GFP sort-seq MFI (a.u.)', pts, curves, hlines: [], vlines: [], xDomain: [0, Fmax], yDomain: [0, yMax],
        legend: [{ label: `fit: ${af} + ${f0(slope)} F`, color: cMark, shape: 'diamond' }, { label: `${AF0} + ${f0(M - AF0)} F`, color: cRef, shape: 'circle', hollow: true }]
          .concat(hasCmp ? [{ label: `${cmp} a.u.`, color: cCmp, shape: 'circle' }] : []).concat(zm != null && zm > 0 ? [{ label: 'non-hopped launch site', color: '#7b3294', shape: 'triangle' }] : []),
        stats: [fitTxt, free ? 'free offset: the line is not forced through (1, M)' : `Anchored through F = 1 at M = ${f0(M)} a.u.; where it meets F = 0 is the autofluorescence`, head] };
    }

    // 'boot'
    const afs = R.boot.afs, nb = afs.length, mean = afs.reduce((a, b) => a + b, 0) / nb, sd = Math.sqrt(afs.reduce((a, b) => a + (b - mean) * (b - mean), 0) / Math.max(1, nb - 1));
    const h = Math.max(4, 1.06 * (sd || 5) * Math.pow(nb, -0.2)), kde = [];
    for (let a = 0; a <= Math.floor(M) - 1; a += 2) { let s = 0; for (let i = 0; i < nb; i++) { const u = (a - afs[i]) / h; s += Math.exp(-0.5 * u * u); } kde.push([a, 10 * s / (nb * h * Math.sqrt(2 * Math.PI))]); }
    const dmax = Math.max(...kde.map(q => q[1]));
    const pts = [{ x: af, y: 0, xlo: ci[0], xhi: ci[1], color: cMark, shape: 'diamond', r: 1.5, z: 3, label: String(af), labelAlways: true, labelColor: cMark,
      tip: { title: `Fit on all clones: ${af} a.u.`, rows: [['bootstrap median', f0(R.boot.med)], ['95% CI', `${f0(ci[0])} – ${f0(ci[1])}`], ['resamples', String(nb)]] } }];
    R.loo.forEach(q => pts.push({ x: q.af, y: 0, color: cGfp, hollow: true, alpha: 0.85, r: 0.9, z: 1, id: q.clone, label: q.clone, labelSig: !!o.cloneLabels,
      tip: { title: `Without ${q.clone}`, rows: [['fit', q.af + ' a.u.'], ['shift', (q.af - af >= 0 ? '+' : '') + (q.af - af)]] } }));
    const lo1 = Math.min(...R.loo.map(q => q.af)), hi1 = Math.max(...R.loo.map(q => q.af));
    const bx0 = Math.max(0, Math.min(afs[0], lo1) - 40), bx1 = Math.min(M, Math.max(afs[nb - 1], hi1) + 40);
    return { xlab: 'Autofluorescence fitted (a.u.)', ylab: 'Share of the resamples (per 10 a.u.)', pts, curves: [{ pts: kde, color: cInk, width: 1.2 }], hlines: [], vlines: bx1 >= M - 1 ? [M] : [], xDomain: [bx0, Math.max(bx1, bx0 + 60)], yDomain: [-dmax * 0.06, dmax * 1.12],
      legend: [{ label: `fit on all clones: ${af} a.u.`, color: cMark, shape: 'diamond' }, { label: 'one clone left out', color: cGfp, shape: 'circle' }],
      stats: [`${nb} bootstrap fits over clones: median ${f0(R.boot.med)}, 95% ${f0(ci[0])}–${f0(ci[1])}`, `Leaving one clone out: ${lo1}–${hi1} a.u.`, head].concat(edgeNote) };
  };

  A.ok = true;
})();
