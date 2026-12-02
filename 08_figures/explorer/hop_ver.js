/* Nanog Locus Explorer - versions of the sort-seq data (1-2 Nov 2026).

   'orig'  hop_data.js / hop_out.js: the screens as first processed (100 bootstraps, no gate-depth correction, duplicate reads compared as
           text, no autofluorescence for the Nanog-mTurquoise pools).
   'rerun' hop_data_rerun.js / hop_out_rerun.js: the same pipeline re-run (1,000 bootstraps; gate-depth and duplicate-read fixes; 50 MFI
           autofluorescence for the Nanog-mTurquoise pools).
   'new'   hop_data_tubes.js / hop_out_tubes.js: that re-run with the flagged library reactions left out (data_processing_script_v9). The default.

   Every panel that draws sort-seq data has a setting "Sort-seq data" (o.ssVersion): 'orig' is stored as such, the default (new) is stored as
   nothing, so a figure saved before this setting existed draws the re-run data. Saved figures live in the artifact's database and cannot be
   edited from here, which is why the default has to work from this code alone.

   How: rendering is synchronous, so the tables the other scripts read (H = HOP.D: ints, counts, interp*, bins, hist, check, meta; HOP.ROWS;
   HOP.ROWS_OUT) are switched around each panel, and put back afterwards. The panel functions and the other entry points that take a panel's
   options are wrapped below. Anything memoised by screen name is keyed by HOP.ver.cur as well (hop.js BIN_CACHE, hop_ci.js, hop_ratio.js).

   Screens that exist only in the re-run data (HP2709, the offset-corrected pools) are available in both versions and always draw the re-run
   numbers: the old list has no processed counterpart in the explorer. Their names say so in the screen menus.

   3 Nov 2026: the same wrapper also swaps the GFP screen (HP2396_GFP) for HP2396_GFP_o / _x / _ox, the GFP screen with the brightest integration (o.gfpOutlier)
   and the integrations in the 5' UTR and exons of Nanog (o.nanogExons), see "the GFP screen and what it has left out" below. */
(function () {
  'use strict';
  const HOP = window.HOP, H = HOP && HOP.D, RR = window.HOP_DATA_RERUN, TB = window.HOP_DATA_TUBES || RR;
  if (!HOP || !H || !HOP.ver) return;
  HOP.hasRerun = !!(RR && RR.ints);
  HOP.SS_VERSIONS = { new: 'New: re-run, flagged library reactions left out', rerun: 'First re-run: all library reactions', orig: 'Old: as first processed' };
  const verOf = v => (v === 'orig' || v === 'rerun' ? v : 'new');
  HOP.ssVersion = o => (HOP.hasRerun ? verOf(o && o.ssVersion) : 'orig');
  if (!HOP.hasRerun) { HOP.withVer = (o, fn) => fn(); return; }

  // ---- the tables of each version
  const PER_SCREEN = ['ints', 'counts', 'interp', 'interp_strand', 'interp_boot', 'interp_boot_strand', 'bins', 'hist'];
  const OLD = {}; PER_SCREEN.forEach(p => { OLD[p] = H[p] || {}; }); OLD.meta = H.meta; OLD.check = H.check;
  const DAT = { orig: {}, rerun: {}, new: {} };
  PER_SCREEN.forEach(p => {
    DAT.new[p] = Object.assign({}, OLD[p], RR[p] || {}, TB[p] || {});  // the numbers of that version for every screen it holds
    DAT.rerun[p] = Object.assign({}, OLD[p], RR[p] || {});
    DAT.orig[p] = Object.assign({}, RR[p] || {}, OLD[p]);            // the old numbers; a screen only the re-run holds comes from there
  });
  const mergeMeta = (a, b) => Object.assign({}, a, b, { label_n: Object.assign({}, a.label_n, b.label_n), sources: Object.assign({}, a.sources, b.sources) });
  DAT.new.meta = mergeMeta(OLD.meta, TB.meta || {});                 // chip and the grid stay the old file's (they do not depend on the sort-seq tables)
  DAT.rerun.meta = mergeMeta(OLD.meta, RR.meta || {});
  DAT.orig.meta = Object.assign({}, OLD.meta, { label_n: Object.assign({}, (RR.meta || {}).label_n, OLD.meta.label_n), sources: Object.assign({}, (RR.meta || {}).sources, OLD.meta.sources) });
  DAT.new.check = TB.check || OLD.check; DAT.rerun.check = RR.check || OLD.check; DAT.orig.check = OLD.check;
  // rows, per version
  const OUTS = { orig: Object.assign({}, (window.HOP_OUT_RERUN || {}).ints || {}, (window.HOP_OUT || {}).ints || {}),
                 rerun: Object.assign({}, (window.HOP_OUT || {}).ints || {}, (window.HOP_OUT_RERUN || {}).ints || {}),
                 new: Object.assign({}, (window.HOP_OUT || {}).ints || {}, (window.HOP_OUT_RERUN || {}).ints || {}, (window.HOP_OUT_TUBES || {}).ints || {}) };
  const ROWSV = { orig: {}, rerun: {}, new: {} }, OUTV = { orig: {}, rerun: {}, new: {} };
  HOP.KEYS.forEach(k => ['orig', 'rerun', 'new'].forEach(v => {
    const d = DAT[v].ints[k];
    ROWSV[v][k] = d ? HOP.rowsFromInts(d) : [];
    OUTV[v][k] = HOP.outRowsFrom(OUTS[v][HOP.baseOf ? HOP.baseOf(k) : k]);       // the GFP variants draw the outside dots of HP2396_GFP
  }));

  // ---- switching
  function use(v) {
    const D = DAT[v];
    PER_SCREEN.forEach(p => { H[p] = D[p]; });
    H.meta = D.meta; H.check = D.check;
    HOP.KEYS.forEach(k => { HOP.ROWS[k] = ROWSV[v][k]; HOP.ROWS_OUT[k] = OUTV[v][k]; });
    HOP.ver.cur = v;
  }
  let depth = 0;
  // Run fn with the version the options o ask for. A nested call whose options say nothing (a panel calling another entry point with options
  // of its own) keeps the version of the call it is in; outside any call, no setting means the default (new).
  function withVer(o, fn) {
    const nested = depth > 0, want = o && o.ssVersion != null ? verOf(o.ssVersion) : (nested ? HOP.ver.cur : 'new'), prev = HOP.ver.cur;
    if (want !== prev) use(want);
    depth++;
    try { return fn(); } finally { depth--; if (want !== prev) use(prev); }
  }
  HOP.withVer = withVer;
  HOP.useVersion = use;
  HOP.versionData = v => DAT[v];

  // ---- the GFP screen and what it has left out (3 Nov 2026)
  // HP2396_GFP is the GFP-sorted pool 3. Two settings of a panel decide what it draws (hop.js SCREENS, fig23_export.R):
  //   o.gfpOutlier  'excluded' = without chr6:122,704,818, the brightest integration (the earlier figures); anything else = included (the default, stored as nothing)
  //   o.nanogExons  'left' = without the integrations in the 5' UTR and exons of Nanog (the earlier figures); 'mark' = included and drawn in their own colour and shape
  //                 (locus panel); anything else = included, drawn as the others (the default, stored as nothing)
  // They choose among four screens of the data (HP2396_GFP = both left out, _o, _x, _ox = both in), swapped in for the key HP2396_GFP in the options of the panel
  // functions below; the Nanog-mTurquoise screens are not touched (there the reading frame is broken by those integrations, which is why they are left out).
  const GFP = 'HP2396_GFP', GVAR = { '': GFP, o: 'HP2396_GFP_o', x: 'HP2396_GFP_x', ox: 'HP2396_GFP_ox' };
  const outlierOn = o => !(o && o.gfpOutlier === 'excluded');
  const exonsMode = o => (o && (o.nanogExons === 'mark' || o.nanogExons === 'left') ? o.nanogExons : 'normal');
  HOP.hasGfpVariants = () => !!(H.ints && H.ints[GVAR.ox]);
  let gDepth = 0, gCur = null;                                       // like the sort-seq version: a nested call whose options say nothing keeps the choice of the call it is in
  const gfpId = o => (!(o && (o.gfpOutlier != null || o.nanogExons != null)) && gDepth > 0 && gCur != null ? gCur : (outlierOn(o) ? 'o' : '') + (exonsMode(o) !== 'left' ? 'x' : ''));
  HOP.gfpKey = o => { const k = GVAR[gfpId(o)]; return H.ints && H.ints[k] ? k : GFP; };             // the screen HP2396_GFP stands for under these options
  HOP.gfpHistKey = o => { const k = gfpId(o).indexOf('o') >= 0 ? 'HP2396_GFP_o' : GFP; return H.hist && H.hist[k] ? k : GFP; };   // the histogram sets: the 5' UTR / exon integrations are in both
  function remapO(o, id) {
    const vk = GVAR[id];
    if (!o || typeof o !== 'object' || vk === GFP || !(H.ints && H.ints[vk])) return o;
    let c = null; const put = (f, v) => { c = c || Object.assign({}, o); c[f] = v; };
    ['screen', 'x', 'y', 'a', 'b'].forEach(f => { if (o[f] === GFP) put(f, vk); });
    if (Array.isArray(o.dotSeries) && o.dotSeries.some(s => s && s.screen === GFP)) put('dotSeries', o.dotSeries.map(s => (s && s.screen === GFP ? Object.assign({}, s, { screen: vk }) : s)));
    if (Array.isArray(o.series) && o.series.some(s => s && s.screen === GFP)) put('series', o.series.map(s => (s && s.screen === GFP ? Object.assign({}, s, { screen: vk }) : s)));
    return c || o;
  }
  function withGfp(o, fn) {
    const id = gfpId(o), prev = gCur;
    gCur = id; gDepth++;
    try { return fn(id); } finally { gDepth--; gCur = prev; }
  }

  // ---- TEMPORARY (9 Nov 2026): a different autofluorescence for the minCMV-GFP screen, worked back from the stored values
  // The data hold only the finished log2 ratios y = log2((MFI - af) / B), with B = median(MFI - af) outside the locus (hp_data_list_rerun.rds: "median ... MFI minus af"), not the MFI of each integration.
  // B comes from the GFP histogram's baseline (median log2 MFI outside the locus, raw): B = 2^baseline - 365. Then MFI - 365 = B * 2^y, and with another value af2 (d = 365 - af2):
  //   y2 = log2((B * 2^y + d) / (B + d)).
  // Exact for the dots and their error bars (if the formula is right); the interpolated lines, their bands and the 5-kb bins were made in R from the
  // resamples and are only moved point by point here (an approximation). REMOVE once the per-integration MFI files are in the data: then the Rmd's numbers are re-exported with the new value.
  const AF0 = 365, AFC = {};
  // 28 Nov 2026: the floor of the paper is 567 a.u., fitted in R on the scoring baseline of the pool (0. Github_files, 04_rnaseq/06_gfp_floor.R; the median raw MFI outside
  // the locus that the stored ratios were divided by, 645.66 a.u.). A panel at 567 draws R's own tables at that floor (hop_gfp567.js: dots, lines, bands and bins, exactly).
  // 569 a.u. is the earlier fit, made here with the GFP histogram's median (648.23 a.u.) as the baseline: kept as it was, so a panel at 569 is drawn exactly as before 28 Nov.
  // Any other floor is moved point by point from the scoring baseline, which makes the dots exact (the lines and bins stay approximate).
  const G567 = window.HOP_GFP567, AF_PAPER = 567, AF_LEGACY = 569;
  HOP.GFP_AF_PAPER = AF_PAPER; HOP.GFP_AF_LEGACY = AF_LEGACY;
  const scoringBase = () => { const b = G567 && G567.base && G567.base[HOP.ver.cur || 'new']; return b > AF0 ? b - AF0 : NaN; };
  const exact567 = sw => !!(G567 && G567.screens && sw && sw.af === AF_PAPER && sw.g === 1 && !sw.cal && HOP.ver.cur === 'new');
  const afOf = o => { const v = o && +o.gfpAf; return v > 0 && v !== AF0 ? v : null; };
  // 11 Nov 2026: a compression correction on top of it (o.gfpGamma = the exponent g, 1 = none). If the sort-seq is a power of the RNA, MFI = af + (M - af) F^g, the stored ratio is
  // y = g log2 F, so the log2 fold-change F stands for is y / g: the values are stretched around 0 (the outside-locus median) by 1 / g. af_fit.js fits g (0.55 at af = 365).
  const gOf = o => { const v = o && +o.gfpGamma; return v > 0 && v !== 1 ? v : null; };
  // 12 Nov 2026: another way to turn the reading into a signal (o.gfpCal = 'gate'): the gate-weighted estimator (the mean of the gate means, weighted by the share of the integration's cells in each gate)
  // is not the mean of the cells; for cells log-normal around the true mean with sigma (o.gfpSig, 0.38 as the pooled sorted cells) it returns E(mu) = sum p_k(mu) phi_k / sum p_k(mu), p_k the share of the cells
  // in gate k and phi_k the gate means the pipeline uses. Inverting E turns the reading back into the true mean MFI, and the autofluorescence (365, or o.gfpAf) is subtracted from that. No fitted parameter.
  // E(365) = 412: an integration without GFP would read 412, so the estimator is nearly unbiased at the outside-locus median (648 reads 639 true) and bends only below ~500 (af_fit.js, the figure "Correcting the GFP sort-seq").
  const calOf = o => (o && o.gfpCal === 'gate' ? 'gate' : null);
  const sigOf = o => { const v = o && +o.gfpSig; return v >= 0.1 && v <= 1.5 ? v : 0.38; };
  const swOf = o => { const af = afOf(o), g = gOf(o), cal = calOf(o); return af || g || cal ? { af: af || AF0, g: g || 1, cal, sig: cal ? sigOf(o) : 0 } : null; };
  const GATE_EDGES = [[87.3, 381.8], [397.2, 638.8], [653.1, 1132.1], [1160.6, 2087.6], [2087.6, 3833.8], [3945.9, 71599.4]];     // the sorter's gates P9-P14 in a.u. (facs_data.js, ghist gates)
  const gatePhi = () => { const g = window.GATE_DATA && window.GATE_DATA.gates && window.GATE_DATA.gates['HP2396#3-GFP']; return g && g.mfi && g.mfi.length === 6 ? g.mfi : [331, 522, 817, 1470, 2644, 5821]; };
  const erf = x => { const t = 1 / (1 + 0.5 * Math.abs(x)), r = t * Math.exp(-x * x - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))); return x >= 0 ? 1 - r : r - 1; };
  const ncdf = z => 0.5 * (1 + erf(z / Math.SQRT2));
  const GTAB = {};
  function gateTable(sig) {
    const key = sig.toFixed(3); if (GTAB[key]) return GTAB[key];
    const phi = gatePhi(), N = 1400, mu = new Float64Array(N), E = new Float64Array(N), l0 = Math.log(AF0 + 0.01), l1 = Math.log(2e5);
    for (let i = 0; i < N; i++) {
      const m = l0 + (l1 - l0) * i / (N - 1); mu[i] = Math.exp(m);
      const c = a => (a > 0 ? ncdf((Math.log(a) - (m - sig * sig / 2)) / sig) : 0);
      let sw = 0, sp = 0; GATE_EDGES.forEach(([lo, hi], k) => { const p = c(hi) - (k === 0 ? 0 : c(lo)); sw += p; sp += p * phi[k]; }); E[i] = sp / sw;
    }
    return (GTAB[key] = { mu, E, inv: r => { if (!(r > E[0])) return NaN; if (r >= E[N - 1]) return mu[N - 1];
      let a = 0, b = N - 1; while (b - a > 1) { const c = (a + b) >> 1; if (E[c] <= r) a = c; else b = c; }
      const f = (r - E[a]) / (E[b] - E[a]); return Math.exp(Math.log(mu[a]) + f * (Math.log(mu[b]) - Math.log(mu[a]))); } });
  }
  // the signal S(r) of a reading r (a.u.) under a correction sw: the log2 ratio is log2(S(r) / S(M)) / g, M the median outside the locus
  const signalFn = sw => (sw.cal === 'gate' ? (T => r => T.inv(r) - sw.af)(gateTable(sw.sig)) : r => r - sw.af);
  HOP.gfpGateTable = gateTable;
  HOP.GFP_AF0 = AF0; HOP.gfpAf = afOf; HOP.gfpGamma = gOf; HOP.gfpCal = o => (calOf(o) ? { cal: 'gate', sig: sigOf(o) } : null);
  // B = the baseline minus 365: the scoring baseline where it is known (the default), the histogram's median for the legacy floor (legacy = true) or where it is not
  HOP.gfpHistBase = () => { const h = H.hist && H.hist[GFP]; return h ? Math.pow(2, h.baseline) - AF0 : NaN; };
  HOP.gfpAfBase = legacy => { if (!legacy) { const b = scoringBase(); if (b > 0) return b; } return HOP.gfpHistBase(); };
  HOP.gfpExact567 = o => exact567(swOf(o));
  // y as stored -> y at the autofluorescence the options ask for (null = unchanged), for panels that read the stored sort-seq values themselves (the Protein vs mRNA panel, ep.js)
  HOP.gfpAfMap = o => {
    const sw = swOf(o); if (!sw) return null;
    const B = withVer(o, () => HOP.gfpAfBase(sw.af === AF_LEGACY)), g = sw.g, Sg = signalFn(sw), sM = Sg(AF0 + B);
    if (!(B > 0) || !(sM > 0)) return null;
    return y => { if (y == null || !Number.isFinite(y)) return NaN; const v = Sg(AF0 + B * Math.pow(2, y)); return v > 0 ? Math.log2(v / sM) / g : NaN; };
  };
  let afOn = false, RAW = null;
  // 12 Nov 2026: one line of a locus panel at its own floor (sr.gfpAf in o.series, hop.js): the stored section as it is, whether or not the panel's own floor has swapped it out
  HOP.gfpRaw = (p, k) => (RAW && (p + '|' + k) in RAW ? RAW[p + '|' + k] : p === 'ROWS' ? HOP.ROWS[k] : H[p] && H[p][k]);   // p 'ROWS': the integrations (dots)
  // the stored values -> the values at floor af (only the floor: no compression, no gate inversion); null when af is the measured 365
  HOP.gfpFloorMap = (af, o) => (+af > 0 && +af !== AF0 ? HOP.gfpAfMap({ ssVersion: o && o.ssVersion, gfpAf: +af }) : null);
  function afSwap(sw, fn) {
    const B = HOP.gfpAfBase(sw.af === AF_LEGACY), af = sw.af, g = sw.g, Sg = signalFn(sw), sM = Sg(AF0 + B);
    if (afOn || !(B > 0) || !(sM > 0)) return fn();
    const T = y => { if (y == null || !Number.isFinite(y)) return y; const v = Sg(AF0 + B * Math.pow(2, y)); return v > 0 ? Math.log2(v / sM) / g : null; };
    const TA = a => (Array.isArray(a) ? a.map(T) : a), TO = (r, f) => { if (!r) return r; const c = Object.assign({}, r); f.forEach(q => { if (q in c) c[q] = TA(c[q]); }); return c; };
    const SEC = [['interp', ['lower', 'upper', 'median', 'mean']], ['interp_boot', ['lower', 'upper', 'median']], ['bins', ['med', 'lo', 'hi']]];
    const keys = Object.keys(GVAR).map(i => GVAR[i]).filter(k => H.ints && H.ints[k]), saved = [], exact = exact567(sw);
    keys.forEach(k => {
      const X = exact && G567.screens[k];
      const ck = [HOP.ver.cur, af, g, sw.cal || '', sw.sig || '', X ? 'R' : 'T', k].join('|'), C = AFC[ck] || (AFC[ck] = (() => {
        // the paper's floor: R's tables at 567 (the dots outside the locus, which hop_gfp567.js does not hold, are moved from the scoring baseline: exact for a single value)
        if (X) { const c = { rows: HOP.rowsFromInts(X.ints), out: (HOP.ROWS_OUT[k] || []).map(r => Object.assign({}, r, { y: T(r.y), lo: T(r.lo), hi: T(r.hi) })) };
          ['interp', 'interp_boot', 'bins', 'interp_strand', 'interp_boot_strand', 'counts'].forEach(p => { if (X[p]) c[p] = X[p]; });
          return c; }
        const c = { rows: HOP.ROWS[k].map(r => Object.assign({}, r, { y: T(r.y), lo: T(r.lo), hi: T(r.hi), mb: T(r.mb) })),
                    out: (HOP.ROWS_OUT[k] || []).map(r => Object.assign({}, r, { y: T(r.y), lo: T(r.lo), hi: T(r.hi) })) };
        SEC.forEach(([p, f]) => { if (H[p] && H[p][k]) c[p] = TO(H[p][k], f); });
        ['interp_strand', 'interp_boot_strand'].forEach(p => { const v = H[p] && H[p][k]; if (v) c[p] = { plus: TO(v.plus, ['lower', 'upper', 'median', 'mean']), minus: TO(v.minus, ['lower', 'upper', 'median', 'mean']) }; });
        if (H.counts && H.counts[k]) c.counts = Object.assign({}, H.counts[k], { ymax_all: T(H.counts[k].ymax_all) });
        return c; })());
      saved.push([k, HOP.ROWS[k], HOP.ROWS_OUT[k]].concat(['interp', 'interp_boot', 'bins', 'interp_strand', 'interp_boot_strand', 'counts'].map(p => H[p] && H[p][k])));
      HOP.ROWS[k] = C.rows; HOP.ROWS_OUT[k] = C.out;
      ['interp', 'interp_boot', 'bins', 'interp_strand', 'interp_boot_strand', 'counts'].forEach(p => { if (C[p] && H[p]) H[p][k] = C[p]; });
    });
    afOn = true; RAW = {};
    saved.forEach(sv => { RAW['ROWS|' + sv[0]] = sv[1]; ['interp', 'interp_boot', 'bins', 'interp_strand', 'interp_boot_strand', 'counts'].forEach((p, i) => { RAW[p + '|' + sv[0]] = sv[3 + i]; }); });
    try { return fn(); } finally {
      afOn = false; RAW = null;
      saved.forEach(sv => { const k = sv[0]; HOP.ROWS[k] = sv[1]; HOP.ROWS_OUT[k] = sv[2];
        ['interp', 'interp_boot', 'bins', 'interp_strand', 'interp_boot_strand', 'counts'].forEach((p, i) => { if (H[p] && sv[3 + i] !== undefined) H[p][k] = sv[3 + i]; }); });
    }
  }

  // ---- the entry points that take a panel's options
  // `remap`: the argument holding the options whose HP2396_GFP is swapped for the variant (the drawing and data functions; not the settings form)
  const wrapO = (obj, name, at, remap) => { const f = obj && obj[name]; if (typeof f !== 'function') return;
    obj[name] = function () { const a = arguments, o0 = typeof at === 'function' ? at(a) : a[at];
      return withVer(o0, () => {
        if (remap == null) return f.apply(this, a);
        const o1 = a[remap];
        return withGfp(o1, id => { const b = Array.prototype.slice.call(a); b[remap] = remapO(o1, id); const sw = swOf(o1); return sw && name !== 'hist' && name !== 'histData' ? afSwap(sw, () => f.apply(this, b)) : f.apply(this, b); });
      }); }; };
  ['locus', 'strand', 'corr', 'along', 'hist', 'strandData', 'pairRows'].forEach(n => wrapO(HOP, n, 0, 0));
  wrapO(HOP, 'histData', 1, 1);                                      // histData(k, o)
  ['content', 'lines'].forEach(n => wrapO(HOP, n, a => a[0] && a[0].opts));   // the settings of a panel p: (p, s, set, W)
  if (HOP.RATIO) ['panel', 'analyse', 'binStats', 'makeBins'].forEach(n => wrapO(HOP.RATIO, n, 0, 0));

  use('new');                                                        // at rest: the default
})();
