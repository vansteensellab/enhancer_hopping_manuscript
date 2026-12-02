/* Nanog Locus Explorer - RCMC virtual 4C from the Nanog promoter, and the sort-seq integrations against it.
   Data: window.RCMC_DATA (rcmc_data.js), exported from the "RCMC Virtual 4C Viewer v2" (session of 19 Oct 2026):
     track  the viewpoint profile along chr6:122.473-122.924 Mb at 500 bp (viewpoint 122,707,250; 3-bin viewpoint, mean; 7-bin rolling
            mean; ICE): contacts per 1000 of DMSO (A) and IAA (B, RAD21 depleted), their O/E (own distance decay), A's decay (the
            baseline), the differential 4C (baseline × 2^log2(A/B)) and log2(A/B) on O/E
     rows   every HP2396 and HP2715 integration inside that window, with its log2 MFI and, for each of the eight RCMC sets, the
            contacts, O/E and distance decay of its bin (the viewer's "correlation_joined" export)
   Four panel types:
     rcmctracks  the virtual 4C tracks (profiles, O/E, log2 A/B, differential 4C) with gene models, on the hopping plots' x scale
     rcmcdose    the response of each integration (or of each bin of the locus, as Figure 1E's histogram) against any 4C quantity (Figure 4's sort-seq panel, for every RCMC set
                 and the Micro-C / RCMC WT virtual 4C of Figure 1); the response, the integrations per bin and any 4C quantity can each be on x or y (12 Nov 2026)
     rcmccmp     which contact set explains the response best: Rho, Rho | distance and Rho O/E with paired block-bootstrap intervals,
                 every pair's difference and P(A > B) - the viewer's "Compare datasets" (without its Poisson redraw: the export has
                 no raw counts); or the per-set residual scatters
     rcmc3d      one 4C quantity against another and the response, a rotatable 3D scatter (orthographic, the viewer's projection) */
(function () {
  'use strict';
  const R = window.RCMC_DATA, P = window.Plots;
  const RC = { ok: !!(R && P) };
  window.RCMC = RC;
  if (!RC.ok) return;
  const { S, T } = P;
  const M = R.meta, VP = M.vp, RES = M.res;
  const arr = x => (Array.isArray(x) ? x : x == null ? [] : [x]);
  const fin = Number.isFinite;
  const num = (v, d) => (v == null || v === '' || !fin(+v) ? d : +v);
  const f2 = v => (fin(v) ? v.toFixed(2) : 'NA');
  const kb = v => (v / 1e3).toFixed(1) + ' kb';
  RC.D = R; RC.meta = M;

  // ------------------------------------------------------------------ sets, entries and rows
  const SETS = R.sets, SET = Object.fromEntries(SETS.map(s => [s.key, s]));
  RC.SETS = SETS; RC.SET = SET;
  RC.SCREENS = Object.keys(R.rows);
  RC.SCREEN_NAME = { HP2396: 'HP2396 (−5SE)', HP2715: 'HP2715 (−45SE)', both: '−5SE + −45SE pooled (stacked)' };
  const ROWS = {};
  Object.entries(R.rows).forEach(([k, Tb]) => {
    const n = Tb.pos.length, cols = Object.keys(Tb);
    ROWS[k] = Array.from({ length: n }, (_, i) => { const r = { i, screen: k }; cols.forEach(c => { r[c] = Tb[c][i]; }); return r; });
  });
  RC.ROWS = ROWS;
  // The sort-seq columns of these rows (y, lo, hi, reads) come in two versions (1 Nov 2026). The rows above are the old tables as first processed;
  // rcmc_rows_rerun.js holds the re-run values for the same rows, in the same order (the 4C columns do not depend on the sort-seq tables).
  // o.ssVersion 'orig' draws the old ones; the default (new) the re-run; a page without rcmc_rows_rerun.js has the old ones only.
  const ROWS_RERUN = {}, ROWS_TUBES = {};
  const overRows = (src, out) => { if (src && src.rows) Object.keys(ROWS).forEach(k => {
    const t = src.rows[k]; if (!t || t.pos.length !== ROWS[k].length || ROWS[k].some((r, i) => r.pos !== t.pos[i])) return;
    out[k] = ROWS[k].map((r, i) => Object.assign({}, r, { y: t.y[i], lo: t.lo[i], hi: t.hi[i], reads: t.reads[i] }));
  }); };
  overRows(window.RCMC_ROWS_RERUN, ROWS_RERUN); overRows(window.RCMC_ROWS_TUBES, ROWS_TUBES);
  RC.ssVersion = o => (o && o.ssVersion === 'orig') || !Object.keys(ROWS_RERUN).length ? 'orig' : (o && o.ssVersion === 'rerun' ? 'rerun' : 'new');
  const rowsVer = o => { const v = RC.ssVersion(o); return v === 'orig' ? ROWS : v === 'rerun' || !Object.keys(ROWS_TUBES).length ? ROWS_RERUN : ROWS_TUBES; };
  RC.ROWS_RERUN = ROWS_RERUN;
  const mix =(a, b) => { const h = x => { const m = String(x).match(/^#?([0-9a-f]{6})$/i), n = m ? parseInt(m[1], 16) : 0x888888; return [n >> 16 & 255, n >> 8 & 255, n & 255]; };
    const A = h(a), B = h(b); return '#' + A.map((v, i) => Math.round((v + B[i]) / 2).toString(16).padStart(2, '0')).join(''); };
  // ---- O/E combined with a ChIP-seq mark, at an integration ('xc:<mode>:<set>:<mark>:<how>')
  // The ChIP in the integration's 500-bp bin: how 's7' (default) the 7-bin rolling mean, as the 4C's own smoothing; 'bin' the bin alone;
  // 'track' the hopping plots' smoothed track (500-bp rolling mean every 100 bp; 122.5-122.9 Mb). Scaled to mean 1 over the 4C window
  // (the O/E is ~1 on average by construction), so the two are on one footing:
  //   ratio    log2((O/E + 0.1) / (ChIP scaled + 0.1))   relatively more contact than acetylation (> 0) or less (< 0)
  //   product  O/E × ChIP scaled                          the activity-by-contact idea: contacting the promoter and acetylated
  //   d4       the set's distance decay × 2^ratio         the viewer's differential 4C with the ChIP in place of set B
  const XC_EPS = 0.1, XC_MODES = { ratio: 'log2 O/E ÷ ChIP', product: 'O/E × ChIP', d4: 'differential 4C, O/E vs ChIP' };
  RC.XC_MODES = XC_MODES;
  const XCC = new Map();
  function chipXC(mark, how) {                                         // { at(pos), mean } for one mark and smoothing
    const key = mark + '|' + how; if (XCC.has(key)) return XCC.get(key);
    let out = null;
    if (how === 'track') {
      const v = ((window.HOP_DATA && window.HOP_DATA.chip) || {})[mark], mc = (window.HOP_DATA && window.HOP_DATA.meta.chip) || { start: 122500000, step: 100 };
      if (v) { let sm = 0, n = 0; v.forEach((q, i) => { const xx = mc.start + i * mc.step; if (xx >= M.from && xx < M.to && fin(q)) { sm += q; n++; } });
        out = { at: pos => { const i = Math.round((pos - mc.start) / mc.step); return i >= 0 && i < v.length && fin(v[i]) ? v[i] : NaN; }, mean: n ? sm / n : NaN }; }
    } else {
      const c = (((window.FIG3 && window.FIG3.locus) || {}).chip || {})[mark];
      if (c) {
        const mp = new Map(); c.bin.forEach((bb, j) => mp.set(bb, c.v[j]));
        const raw = bb => { const v = mp.get(bb); return v == null ? 0 : v; }, k = how === 'bin' ? 0 : Math.floor((M.smoothK || 7) / 2);
        const val = bb => { let sm = 0; for (let d = -k; d <= k; d++) sm += raw(bb + d * 500); return sm / (2 * k + 1); };
        let sm = 0, n = 0; for (let bb = M.from; bb < M.to; bb += 500) { sm += val(bb); n++; }
        out = { at: pos => val(Math.floor(pos / 500) * 500), mean: n ? sm / n : NaN };
      }
    }
    XCC.set(key, out); return out;
  }
  RC.chipXC = chipXC;
  const XC_HOW = { s7: '7-bin rolling mean of 500-bp bins (as the 4C)', bin: 'the 500-bp bin', track: 'smoothed track (100-bp steps; 122.5–122.9 Mb)' };
  RC.XC_HOW = XC_HOW;
  function xcEntry(id) {
    const [, mode, sk, mark, how0] = id.split(':'), how = XC_HOW[how0] ? how0 : 's7', S0 = SET[sk]; if (!S0 || !XC_MODES[mode]) return null;
    const ratio = r => { const ch = chipXC(mark, how), q = r[sk + '_oe']; if (!ch || !fin(q) || q < 0 || !(ch.mean > 0)) return NaN; const v = ch.at(r.pos); if (!fin(v)) return NaN;
      return Math.log2((q + XC_EPS) / (Math.max(0, v) / ch.mean + XC_EPS)); };
    const prod = r => { const ch = chipXC(mark, how), q = r[sk + '_oe']; if (!ch || !fin(q) || !(ch.mean > 0)) return NaN; const v = ch.at(r.pos); return fin(v) ? q * Math.max(0, v) / ch.mean : NaN; };
    const lab = mode === 'ratio' ? `log2 ${sk} O/E ÷ ${mark}` : mode === 'product' ? `${sk} O/E × ${mark}` : `Δ4C ${sk} vs ${mark}`;
    const val = mode === 'ratio' ? r => { const v = ratio(r); return fin(v) ? Math.pow(2, v) : NaN; } : mode === 'product' ? prod
      : r => { const d = r[sk + '_dec'], v = ratio(r); return fin(d) && d > 0 && fin(v) ? d * Math.pow(2, v) : NaN; };
    return { id, xc: true, mode, a: sk, mark, how, label: lab, short: lab, color: mix(S0.color, '#2ca25f'), c: val, oe: mode === 'd4' ? (r => { const v = ratio(r); return fin(v) ? Math.pow(2, v) : NaN; }) : val, ratio };
  }
  // an entry of the comparison: one set ('DMSO'), a differential 4C ('DMSO>IAA': A's decay × A/B on O/E, own expectation, exactly as the
  // viewer builds it; its O/E is the fold change A/B), or an O/E combined with a ChIP-seq mark ('xc:...', above)
  function entry(id) {
    if (!id) return null;
    if (id.startsWith('xc:')) return xcEntry(id);
    if (id.includes('>')) {
      const [a, b] = id.split('>'), A = SET[a], B = SET[b]; if (!A || !B || a === b) return null;
      const oe = r => { const x = r[a + '_oe'], y = r[b + '_oe']; return fin(x) && x >= 0 && fin(y) && y > 0 ? x / y : NaN; };
      return { id, diff: true, a, b, label: `Δ4C ${a} vs ${b}`, short: a === 'DMSO' && b === 'IAA' ? 'Δ4C' : a === 'DMSO_78' && b === 'IAA_78' ? 'Δ4C 7.8M' : `Δ4C ${a}/${b}`, color: mix(A.color, B.color), oe,
        c: r => { const d = r[a + '_dec'], q = oe(r); return fin(d) && d > 0 && fin(q) ? d * q : NaN; } };
    }
    const S0 = SET[id]; if (!S0) return null;
    return { id, label: S0.label, short: id, color: S0.color, c: r => num(r[id + '_c'], NaN), oe: r => num(r[id + '_oe'], NaN), dec: r => num(r[id + '_dec'], NaN) };
  }
  RC.entry = entry;
  RC.ENTRY_IDS = SETS.map(s => s.key).concat(['DMSO>IAA', 'DMSO_78>IAA_78']);
  RC.entryLabel = id => (entry(id) || { label: id }).label;

  // ---- contact probability ('p:<set>[:<ref bp>]'): a set's contacts divided by its own expected contact at a reference distance next to
  // the viewpoint, so the reference is 1 and everything else a fraction of it - the micro-C contact of the sort-seq panels, after Zuin et
  // al. 2022, on this set's 500-bp bins. The reference is the set's distance decay at ref bp (default 1 kb: the first bin outside the 3
  // masked viewpoint bins, where the viewer's decay is highest - it is flat inside the mask). The decay is a function of distance only, read
  // from the integrations' rows (every row carries its set's decay at its own 500-bp distance), log-log interpolated if no row sits at ref.
  const REFC = new Map();
  function refDecay(sk, ref) {
    const key = sk + '|' + ref; if (REFC.has(key)) return REFC.get(key);
    const byD = new Map();
    Object.values(ROWS).forEach(rs => rs.forEach(r => { const d = r.dist, v = r[sk + '_dec']; if (fin(d) && fin(v) && v > 0 && !byD.has(d)) byD.set(d, v); }));
    let out = byD.get(ref);
    if (!fin(out)) {
      const ds = [...byD.keys()].sort((a, b) => a - b), hi = ds.find(d => d > ref), lo = ds.slice().reverse().find(d => d < ref);
      if (fin(lo) && fin(hi) && lo > 0) { const t = (Math.log(ref) - Math.log(lo)) / (Math.log(hi) - Math.log(lo)); out = Math.exp(Math.log(byD.get(lo)) + t * (Math.log(byD.get(hi)) - Math.log(byD.get(lo)))); }
      else out = fin(hi) ? byD.get(hi) : fin(lo) ? byD.get(lo) : NaN;
    }
    REFC.set(key, out); return out;
  }
  RC.refDecay = refDecay;
  RC.P_REFS = [[1000, '1 kb (first bin outside the viewpoint; the decay’s maximum)'], [1500, '1.5 kb'], [2000, '2 kb'], [3000, '3 kb'], [5000, '5 kb'], [10000, '10 kb']];

  // x quantities: 'dist', 'c:<set>', 'oe:<set>', 'dec:<set>', 'd4:<A>:<B>' (differential 4C), 'l2:<A>:<B>' (log2 A/B on O/E),
  // 'xc:<mode>:<set>:<mark>:<how>' (O/E combined with ChIP-seq).
  // A quantity on the per-1000 scale (contacts, decay, differential 4C, and the ChIP version of the differential 4C) can be given as a
  // contact probability with the suffix '@p<ref>' ('@p<ref>n': not capped): divided by the reference set's own distance decay at ref bp
  // from the viewpoint, and capped at 1 (the reference is the most contact there can be). The reference set is the set itself, or A of a
  // differential 4C (which is on A's per-1000 scale). Older figures' 'p:<set>[:<ref>]' reads as 'c:<set>@p<ref>'.
  const P_UNIT = new Set(['c', 'dec', 'd4']);
  function xOf(key) {
    if (!key) return null;
    if (key === 'resp') return RESP_Q;
    if (key === 'n' || key.startsWith('n:')) return nQuantity(key, null);
    if (key.startsWith('m:')) return mQuantity(key, null);
    if (key.startsWith('p:')) { const [, a, r] = key.split(':'); key = 'c:' + a + '@p' + (+r > 0 ? +r : 1000); }
    if (key.includes('@')) {
      const [base, u] = key.split('@'), m = /^p(\d*)(n?)$/.exec(u || ''), X0 = xOf(base); if (!X0 || !m) return X0;
      const q0 = base.split(':'), probOK = P_UNIT.has(q0[0]) || (q0[0] === 'xc' && q0[1] === 'd4'); if (!probOK) return X0;
      const sk = q0[0] === 'xc' ? q0[2] : q0[1], ref = +m[1] > 0 ? +m[1] : 1000, cap = m[2] !== 'n', R0 = refDecay(sk, ref);
      const rk = ref >= 1000 ? +(ref / 1000).toFixed(1) + ' kb' : ref + ' bp', nm = X0.short;
      return { get: r => { const v = X0.get(r); if (!fin(v) || !(R0 > 0)) return NaN; const pr = v / R0; return cap ? Math.min(1, pr) : pr; },
        label: `${nm} as contact probability (÷ ${sk}'s expected contact at ${rk} from the viewpoint${cap ? ', capped at 1' : ''})`,
        short: `${nm} (prob.)`, axis: q0[0] === 'c' ? `${sk} contact probability` : `${nm}, contact prob.`, pos: true, prob: true, ref, cap, refSet: sk, refVal: R0, unit: 'sci' };
    }
    if (key === 'dist') return { get: r => Math.abs(r.pos - VP), bin: r => Math.abs(r.pos - VP), label: 'distance to the viewpoint', unit: 'bp', short: 'distance', pos: true };
    if (key.startsWith('xc:')) { const e = xcEntry(key); if (!e) return null;
      const hw = e.how === 's7' ? '' : e.how === 'bin' ? ', 500-bp bin' : ', 100-bp track';
      return e.mode === 'ratio' ? { get: e.ratio, label: `log2 ${e.a} O/E ÷ ${e.mark} (each scaled to mean 1${hw})`, short: `log2 ${e.a} O/E ÷ ${e.mark}`, signed: true }
        : e.mode === 'product' ? { get: e.c, label: `${e.a} O/E × ${e.mark} (scaled to mean 1${hw})`, short: `${e.a} O/E × ${e.mark}`, pos: true }
        : { get: e.c, label: `differential 4C, ${e.a} vs ${e.mark} (per 1000${hw})`, short: `Δ4C ${e.a} vs ${e.mark}`, axis: `Δ4C ${e.a} vs ${e.mark} per 1000`, pos: true }; }
    const [q, a, b] = key.split(':');
    if (q === 'd4' || q === 'l2') { const e = entry(a + '>' + b); if (!e) return null;
      return q === 'd4' ? { get: e.c, label: `differential 4C, ${a} vs ${b} (per 1000)`, short: `Δ4C ${a}/${b}`, axis: `Δ4C ${a}/${b} per 1000`, pos: true }
        : { get: r => { const v = e.oe(r); return v > 0 ? Math.log2(v) : NaN; }, label: `log2 ${a} / ${b} (O/E)`, short: `log2 ${a}/${b}`, signed: true }; }
    const e = entry(a); if (!e) return null;
    return q === 'oe' ? { get: e.oe, label: `${a} observed / expected`, short: `${a} O/E`, pos: true }
      : q === 'dec' ? { get: e.dec, label: `${a} distance decay (per 1000)`, short: `${a} decay`, axis: `${a} decay per 1000`, pos: true }
      : { get: e.c, label: `${a} contacts (per 1000)`, short: `${a} contacts`, axis: `${a} contacts per 1000`, pos: true };
  }
  RC.xOf = xOf;
  // ---- more quantities for the response panel (12 Nov 2026) ---------------------------------------------------------------------------------------
  // 'resp'  the sort-seq response (log2 MFI) of an integration, or of a bin (the median or mean of its integrations)
  // 'n:<set>'  the integrations per bin: the histogram of the integrations panel (Figure 1E, fig1_locus.js) as a 4C-like profile of its own - the set counted (HP2396 = −5SE pool, HP2715 = −45SE pool,
  //         both = stacked, the total), the bin size, anchor, window, minimum reads, 'once per position' and a rolling mean over bins (o.nBinKb, o.nAnchor, o.nFrom/o.nTo, o.nMinReads, o.nUnique, o.nSmooth)
  //         belong to the count and not to the response: they do not follow the screens or the bins of the points. An integration takes the count of the bin it sits in; a bin of the plot the mean of the count bins inside it.
  // 'm:<src>:<val>'  the virtual 4C of the datasets of Figure 1 (fig1_locus.js v4c): src 'jusuf' = Micro-C of Jusuf et al. 2026, 'rcmc' = RCMC of Goel et al. 2023 (WT, all-capture);
  //         val 'bal' = ICE-balanced contacts × 1000, 'oe' = observed / expected, 'raw' = read pairs. Resolution, smoothing, masking and viewpoint belong to the panel
  //         (o.c4res, o.c4smooth, o.c4excl, o.vp), so mQuantity takes the options; the key alone (xOf) stands for the defaults.
  // A quantity has get(row) for an integration and, for a bin row (binLo, binHi, pos = centre, subs = the 500-bp bins of the RCMC export inside it), bin(row);
  // without bin() the mean of get over the 500-bp bins inside the bin is taken (doseSpec).
  const RESP_Q = { get: r => r.y, label: 'sort-seq response (log2 MFI)', short: 'log2 MFI', axis: 'log2 MFI', signed: true, resp: true, dflt: 'lin' };
  const N_SETS = { HP2396: ['−5SE', '−5SE pool (HP2396)'], HP2715: ['−45SE', '−45SE pool (HP2715)'], both: ['−5SE + −45SE', 'both pools, stacked (the total)'] };
  RC.N_SETS = N_SETS;
  const nKey = k => (N_SETS[k] ? k : 'HP2396');
  RC.nSet = key => nKey(String(key || '').split(':')[1]);
  const M_SRC = { jusuf: ['Micro-C, Jusuf et al. 2026', 'Micro-C'], rcmc: ['RCMC, Goel et al. 2023 (WT)', 'RCMC WT'] };
  const M_VAL = { bal: ['balanced contacts × 1000', 'contacts × 1000'], oe: ['observed / expected', 'O/E'], raw: ['read pairs', 'read pairs'] };
  RC.M_SRC = M_SRC; RC.M_VAL = M_VAL;
  const VP5 = () => { const v = window.FIG1_DATA && window.FIG1_DATA.meta && window.FIG1_DATA.meta.viewpoints && window.FIG1_DATA.meta.viewpoints['5SE']; return v ? (v.win[0] + v.win[1]) / 2 : 122703477; };
  RC.vp5 = VP5;
  // the resolutions of a source's virtual 4C, for the menu
  RC.m4cRes = (src, vp) => { const D = window.FIG1_DATA, S0 = D && D.v4c && D.v4c[src] && D.v4c[src][vp === '5SE' ? '5SE' : 'nanog']; return S0 ? Object.keys(S0).map(Number).sort((a, b) => a - b) : []; };
  RC.m4cOK = () => !!(window.FIG1 && window.FIG1.ok && window.FIG1.v4c && window.FIG1_DATA && window.FIG1_DATA.v4c);
  const MQ = new Map();
  function mQuantity(key, o) {
    const FG = window.FIG1, p = key.split(':'), src = M_SRC[p[1]] ? p[1] : 'jusuf', val = M_VAL[p[2]] ? p[2] : 'bal';
    if (!RC.m4cOK()) return null;
    const vp = o && o.vp === '5SE' ? '5SE' : 'nanog', c4o = { c4src: src, vp, c4val: val, c4res: o && o.c4res, c4smooth: o && o.c4smooth, c4excl: o && o.c4excl };
    const ck = [src, vp, val, c4o.c4res, c4o.c4smooth, c4o.c4excl].join('|');
    if (MQ.has(ck)) return MQ.get(ck);
    const tr = FG.v4c(c4o); let Q = null;
    if (tr) {
      const res = tr.res, p0 = tr.pos[0] - res / 2, n = tr.pos.length, vv = tr.val;
      const at = pos => { const i = Math.floor((pos - p0) / res); return i >= 0 && i < n && fin(vv[i]) ? vv[i] : NaN; };
      const mean = (a, b) => { let s0 = 0, c = 0; for (let i = Math.max(0, Math.floor((a - p0) / res)); i < n && p0 + i * res < b; i++) { const mid = p0 + (i + 0.5) * res; if (mid >= a && mid < b && fin(vv[i])) { s0 += vv[i]; c++; } } return c ? s0 / c : NaN; };
      const vl = vp === '5SE' ? '−5SE' : 'Nanog promoter';
      Q = { get: r => at(r.pos), bin: r => mean(r.binLo, r.binHi), label: `${M_SRC[src][1]}, ${vl} viewpoint: ${M_VAL[val][0]}`, short: `${M_SRC[src][1]} (${vp === '5SE' ? '−5SE' : 'Nanog'}) ${M_VAL[val][1]}`,
        axis: `${M_SRC[src][1]} (${vp === '5SE' ? '−5SE' : 'Nanog'}) ${M_VAL[val][1]}`, pos: true, vpc: tr.vpc, res, m4c: true, src, val, vp, full: M_SRC[src][0] };
    }
    MQ.set(ck, Q); return Q;
  }
  // the integrations per bin as a 4C-like profile (o.n...: independent of how the response is binned). Bins of o.nBinKb kb anchored on the −5SE (default, as Figure 1E), the Nanog promoter or the left edge of
  // the window o.nFrom–o.nTo; a bin cut by the window's edge has no value; o.nSmooth: a rolling mean over that many bins (as the smoothing of the virtual 4C, 1 = none)
  const nGrid = o => { const x0 = num(o && o.nFrom, 122475000), x1 = num(o && o.nTo, 122900000), bBp = Math.max(500, num(o && o.nBinKb, 7) * 1000), an = o && (o.nAnchor === 'start' || o.nAnchor === 'nanog') ? o.nAnchor : '5SE', vpc = an === 'nanog' ? VP : VP5();
    return { x0, x1, bBp, an, vpc, anchor: an === 'start' ? x0 : vpc - bBp / 2 }; };
  RC.nGrid = nGrid;
  const NQ = new Map();
  function nQuantity(key, o) {
    const FG = window.FIG1; if (!FG || !FG.ok || !FG.integrations) return null;
    const k = nKey(String(key).split(':')[1]), g = nGrid(o), sm = Math.max(1, Math.round(num(o && o.nSmooth, 1))), minReads = num(o && o.nMinReads, 0), uniq = !(o && o.nUnique === false), ver = o && o.ssVersion;
    const ck = [k, g.x0, g.x1, g.bBp, g.anchor, sm, minReads, uniq, ver].join('|');
    if (NQ.has(ck)) return NQ.get(ck);
    const res = g.bBp, b0 = Math.floor((g.x0 - g.anchor) / res), nb = Math.max(0, Math.ceil((g.x1 - g.anchor) / res) - b0), p0 = g.anchor + b0 * res, cnt = new Array(nb).fill(0);
    FG.integrations({ ints: k, minReads, unique: uniq, ssVersion: ver }, g.x0, g.x1).forEach(q => { const j = Math.floor((q.x - p0) / res); if (j >= 0 && j < nb) cnt[j]++; });
    const raw = cnt.map((c, j) => (p0 + j * res >= g.x0 && p0 + (j + 1) * res <= g.x1 ? c : NaN));
    const hl = Math.floor(sm / 2), hr = Math.floor((sm - 1) / 2);
    const vv = sm > 1 ? raw.map((r0, i) => { if (!fin(r0)) return NaN; let s0 = 0, c = 0; for (let j = i - hl; j <= i + hr; j++) if (j >= 0 && j < nb && fin(raw[j])) { s0 += raw[j]; c++; } return c ? s0 / c : NaN; }) : raw;
    const at = pos => { const i = Math.floor((pos - p0) / res); return i >= 0 && i < nb && fin(vv[i]) ? vv[i] : NaN; };
    const mean = (a, b) => { let s0 = 0, c = 0; for (let i = Math.max(0, Math.floor((a - p0) / res)); i < nb && p0 + i * res < b; i++) { const mid = p0 + (i + 0.5) * res; if (mid >= a && mid < b && fin(vv[i])) { s0 += vv[i]; c++; } } return c ? s0 / c : at((a + b) / 2); };
    const kbT = res >= 1000 ? +(res / 1000).toFixed(1) + '-kb' : res + '-bp', nm = N_SETS[k][0];
    const axis = `integrations per ${kbT} bin (${nm})${sm > 1 ? `, ${sm}-bin mean` : ''}`;
    const Q = { get: r => at(r.pos), bin: r => mean(r.binLo, r.binHi), label: axis, short: `integrations per bin (${nm})`, axis, pos: true, count: true, dflt: 'lin', nset: k, res, smooth: sm, anchor: g.an, nb, n0: p0, vals: vv };
    NQ.set(ck, Q); return Q;
  }
  // the quantity for a panel's options: the 4C datasets of Figure 1 and the distance follow the panel's viewpoint (o.vp: 'nanog' = the RCMC viewpoint, '5SE')
  RC.xOfO = (key, o) => {
    if (!key) return null;
    if (key.startsWith('m:')) return mQuantity(key, o);
    if (key === 'n' || key.startsWith('n:')) return nQuantity(key, o);
    if (key === 'dist' && o && o.vp === '5SE') { const d = r => Math.abs(r.pos - VP5()); return { get: d, bin: d, label: 'distance to the −5SE', unit: 'bp', short: 'distance', pos: true, vpc: VP5() }; }
    return xOf(key);
  };
  RC.xOptions = () => [['dist', 'distance to the viewpoint']]
    .concat(SETS.flatMap(s => [['c:' + s.key, s.label + ' · contacts'], ['c:' + s.key + '@p1000', s.label + ' · contact probability'], ['oe:' + s.key, s.label + ' · O/E'], ['dec:' + s.key, s.label + ' · distance decay']]))
    .concat([['d4:DMSO:IAA', 'differential 4C, DMSO vs IAA'], ['l2:DMSO:IAA', 'log2 DMSO / IAA (O/E)'], ['d4:DMSO_78:IAA_78', 'differential 4C, depth-matched'], ['l2:DMSO_78:IAA_78', 'log2 DMSO / IAA, depth-matched']]);
  // the x picker of the inspector: a kind, then the set(s), or the set, mark, combination and ChIP smoothing
  RC.parseX = key => { key = key || 'c:DMSO';
    if (key.startsWith('p:')) { const [, a, r] = key.split(':'); key = 'c:' + a + '@p' + (+r > 0 ? +r : 1000); }
    let unit = 'k', ref = 1000, cap = true;
    if (key.includes('@')) { const m = /^p(\d*)(n?)$/.exec(key.split('@')[1] || ''); if (m) { unit = 'p'; ref = +m[1] > 0 ? +m[1] : 1000; cap = m[2] !== 'n'; } key = key.split('@')[0]; }
    const U = { unit, ref, cap };
    if (key === 'dist') return Object.assign({ kind: 'dist', a: 'DMSO', b: 'IAA', mode: 'ratio', mark: 'H3K27ac', how: 's7' }, U);
    if (key === 'resp') return Object.assign({ kind: key, a: 'DMSO', b: 'IAA', mode: 'ratio', mark: 'H3K27ac', how: 's7' }, U);
    if (key === 'n' || key.startsWith('n:')) return Object.assign({ kind: 'n', nset: nKey(key.split(':')[1]), a: 'DMSO', b: 'IAA', mode: 'ratio', mark: 'H3K27ac', how: 's7' }, U);
    if (key.startsWith('m:')) { const p0 = key.split(':'); return Object.assign({ kind: 'm', src: p0[1] || 'jusuf', val: p0[2] || 'bal', a: 'DMSO', b: 'IAA', mode: 'ratio', mark: 'H3K27ac', how: 's7' }, U); }
    const p = key.split(':');
    if (p[0] === 'xc') return Object.assign({ kind: 'xc', mode: p[1] || 'ratio', a: p[2] || 'WT', mark: p[3] || 'H3K27ac', how: p[4] || 's7', b: 'IAA' }, U);
    return Object.assign({ kind: p[0], a: p[1] || 'DMSO', b: p[2] || (p[1] === 'IAA' ? 'DMSO' : 'IAA'), mode: 'ratio', mark: 'H3K27ac', how: 's7' }, U); };
  // can this quantity be shown as a contact probability (it is on the per-1000 scale)?
  RC.probOK = q => P_UNIT.has(q.kind) || (q.kind === 'xc' && q.mode === 'd4');
  const unitSfx = q => (q.unit === 'p' && RC.probOK(q) ? '@p' + (+q.ref > 0 ? +q.ref : 1000) + (q.cap === false ? 'n' : '') : '');
  RC.buildX = q => unitSfx(q) ? RC.buildX0(q) + unitSfx(q) : RC.buildX0(q);
  RC.buildX0 = q => q.kind === 'dist' ? 'dist' : q.kind === 'resp' ? 'resp' : q.kind === 'n' ? 'n:' + nKey(q.nset) : q.kind === 'm' ? ['m', q.src || 'jusuf', q.val || 'bal'].join(':') : q.kind === 'xc' ? ['xc', q.mode, q.a, q.mark, q.how].join(':') : (q.kind === 'd4' || q.kind === 'l2') ? [q.kind, q.a, q.b].join(':') : q.kind + ':' + q.a;
  const SCALES = { log2p1: { name: v => `log2(${v} + 1)`, f: v => (v >= 0 ? Math.log2(v + 1) : NaN) }, log10: { name: v => v, f: v => v }, lin: { name: v => v, f: v => v } };
  RC.scaleOf = (o, X) => (X && X.signed ? 'lin' : o.xs === 'log10' || o.xs === 'lin' || o.xs === 'log2p1' ? o.xs : X && X.dflt ? X.dflt : X && X.prob ? 'log10' : 'log2p1');

  // Gene bodies: the explorer's own protein-coding gene models (TSS to transcript end), for every gene-body setting - colouring, marking,
  // leaving out and the statistics - so they always agree. (The viewer's export flags its own "inGene", from a slightly different
  // annotation: other gene ends at Nanog, Slc2a3 and Dppa3, and Gm5112, which the explorer's models do not have.)
  const genesAt = r => { if (!r.__genes) { const p0 = r.pos; r.__genes = arr(LOC().genes).filter(g => g.type === 'protein_coding' && p0 >= g.start && p0 <= g.end).map(g => g.gene).filter((g, i, a) => a.indexOf(g) === i); } return r.__genes; };
  const inAnyGene = r => genesAt(r).length > 0;
  RC.genesAt = genesAt; RC.inAnyGene = inAnyGene;
  // which rows a panel uses: screen, finite response, interpolated (gap-filled) bins, gene bodies, the viewpoint bins.
  // o.intragenic 'exclude': integrations in any gene body left out; 'excludeBody': only those in the chosen gene body (o.bodyGene)
  function rowsFor(o, screen) {
    const vpGap = num(o.vpExclude, 0) * 1000, GB = o.intragenic === 'excludeBody' ? geneBody(o.bodyGene || 'Nanog') : null;
    return (rowsVer(o)[screen] || ROWS[screen] || []).filter(r => fin(r.y) && (o.interp !== false || !r.interp) && !(o.intragenic === 'exclude' && inAnyGene(r))
      && !(GB && r.pos >= GB[0] && r.pos <= GB[1]) && (!vpGap || Math.abs(r.pos - VP) > vpGap));
  }
  RC.rowsFor = rowsFor;
  const SIDE = { up: 'upstream of the viewpoint', down: 'downstream of the viewpoint' };
  const sideCol = (o, sd) => (sd === 'up' ? o.upColor || '#d6604d' : o.downColor || '#4393c3');
  RC.sideCol = sideCol;
  const screenCol = (o, k) => ((o.screenColors || {})[k] || (k === 'HP2715' ? '#2c7fb8' : k === 'both' ? '#6a3d9a' : '#222222'));

  // ------------------------------------------------------------------ small statistics
  function rank(v) {
    const n = v.length, idx = Array.from({ length: n }, (_, i) => i).sort((a, b) => v[a] - v[b]), r = new Float64Array(n);
    let i = 0; while (i < n) { let j = i; while (j + 1 < n && v[idx[j + 1]] === v[idx[i]]) j++; const a = (i + j) / 2 + 1; for (let k = i; k <= j; k++) r[idx[k]] = a; i = j + 1; }
    return r;
  }
  function pear(a, b) {
    const n = a.length; let ma = 0, mb = 0; for (let i = 0; i < n; i++) { ma += a[i]; mb += b[i]; } ma /= n; mb /= n;
    let sab = 0, saa = 0, sbb = 0; for (let i = 0; i < n; i++) { const u = a[i] - ma, w = b[i] - mb; sab += u * w; saa += u * u; sbb += w * w; }
    return saa > 0 && sbb > 0 ? sab / Math.sqrt(saa * sbb) : NaN;
  }
  // Rho, Rho | distance (Pearson partial correlation of the ranks) and Rho O/E, as the viewer's cStats
  function stats3(x, oe, ry, rz, ryz) {
    const rx = rank(x), ro = rank(oe), rxy = pear(rx, ry), rxz = pear(rx, rz), den = Math.sqrt((1 - rxz * rxz) * (1 - ryz * ryz));
    return { rho: rxy, partial: den > 1e-12 ? (rxy - rxz * ryz) / den : NaN, oe: pear(ro, ry) };
  }
  RC.stats3 = stats3; RC.rank = rank; RC.pear = pear;
  function mulberry32(a) { return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
  const pct = (a, q) => { const s = Float64Array.from(a.filter(fin)).sort(); if (!s.length) return NaN; const p = (s.length - 1) * q, lo = Math.floor(p), hi = Math.ceil(p); return s[lo] + (s[hi] - s[lo]) * (p - lo); };
  // a two-sided p for a correlation (t with n - 2 df, normal approximation for the tail is fine at these n)
  const pCor = (r, n) => { if (!fin(r) || n < 4) return NaN; const t = r * Math.sqrt((n - 2) / Math.max(1e-15, 1 - r * r)); return P.tTwoSided ? P.tTwoSided(t, n - 2) : NaN; };
  RC.pCor = pCor;

  // ------------------------------------------------------------------ the comparison: same rows for every entry, paired block bootstrap
  const CMP_CACHE = new Map();
  function compare(o) {
    const screen = o.screen || 'HP2396', ids = (arr(o.entries).length ? arr(o.entries) : ['DMSO', 'IAA', 'DMSO>IAA']).filter(id => entry(id));
    const block = Math.max(1, num(o.block, M.cmp.block || 10)), reps = Math.max(50, Math.min(5000, num(o.reps, M.cmp.reps || 1000) | 0)), seed = num(o.seed, M.cmp.seed || 1);
    const key = JSON.stringify([RC.ssVersion(o), screen, ids, block, reps, seed, o.interp !== false, o.intragenic === 'exclude' ? 'any' : o.intragenic === 'excludeBody' ? 'body:' + (o.bodyGene || 'Nanog') : '', num(o.vpExclude, 0)]);
    if (CMP_CACHE.has(key)) return CMP_CACHE.get(key);
    const E = ids.map(entry), rows = [];
    rowsFor(o, screen).forEach(r => { const v = E.map(e => [e.c(r), e.oe(r)]); if (v.every(([c, q]) => fin(c) && fin(q))) rows.push({ r, v }); });
    const n = rows.length, y = Float64Array.from(rows, q => q.r.y), z = Float64Array.from(rows, q => Math.abs(q.r.pos - VP)), pos = Float64Array.from(rows, q => q.r.pos);
    const X = E.map((_, k) => Float64Array.from(rows, q => q.v[k][0])), OE = E.map((_, k) => Float64Array.from(rows, q => q.v[k][1]));
    const out = { screen, ids, E, n, rows, y, z, pos, X, OE, block, reps, seed };
    if (n < 8) { out.bad = true; CMP_CACHE.set(key, out); return out; }
    const ry = rank(y), rz = rank(z), ryz = pear(ry, rz);
    out.est = E.map((_, k) => stats3(X[k], OE[k], ry, rz, ryz));
    // blocks of `block` kb from the first row, drawn with replacement; every entry scored on the same draw
    const B = block * 1000, lo = Math.min(...pos), bm = new Map();
    for (let i = 0; i < n; i++) { const b = Math.floor((pos[i] - lo) / B); if (!bm.has(b)) bm.set(b, []); bm.get(b).push(i); }
    const bl = [...bm.values()], rnd = mulberry32(seed >>> 0 || 1);
    // A resample is a multiplicity w per row (how often its block was drawn). The rank of a row in the resampled data is the weight of
    // the rows below it plus half its tie group's weight (+ 1/2) - the average rank of its copies - and a correlation of the resample is
    // the w-weighted Pearson of those ranks: the same numbers as ranking the resampled vector itself, in O(n) per variable.
    const prep = v => { const ord = Array.from({ length: n }, (_, i) => i).sort((a, b) => v[a] - v[b]), grp = new Int32Array(n);
      let g = 0; for (let i = 0; i < n; i++) { if (i > 0 && v[ord[i]] !== v[ord[i - 1]]) g++; grp[i] = g; } return { ord, grp }; };
    const wrank = (pr, w, out) => { const { ord, grp } = pr; let below = 0, i = 0;
      while (i < n) { let j = i, tw = 0; while (j < n && grp[j] === grp[i]) { tw += w[ord[j]]; j++; } const rk = below + (tw + 1) / 2; for (let k = i; k < j; k++) out[ord[k]] = rk; below += tw; i = j; } };
    const wpear = (a, b, w, W) => { let ma = 0, mb = 0; for (let i = 0; i < n; i++) { if (!w[i]) continue; ma += w[i] * a[i]; mb += w[i] * b[i]; } ma /= W; mb /= W;
      let sab = 0, saa = 0, sbb = 0; for (let i = 0; i < n; i++) { const q = w[i]; if (!q) continue; const u = a[i] - ma, v = b[i] - mb; sab += q * u * v; saa += q * u * u; sbb += q * v * v; }
      return saa > 0 && sbb > 0 ? sab / Math.sqrt(saa * sbb) : NaN; };
    const PY = prep(y), PZ = prep(z), PX = X.map(prep), PO = OE.map(prep);
    const w = new Float64Array(n), rY = new Float64Array(n), rZ = new Float64Array(n), rX = new Float64Array(n), rO = new Float64Array(n);
    const bs = E.map(() => ({ rho: new Float64Array(reps), partial: new Float64Array(reps), oe: new Float64Array(reps) }));
    for (let t = 0; t < reps; t++) {
      w.fill(0); for (let k = 0; k < bl.length; k++) { const b = bl[Math.floor(rnd() * bl.length)]; for (const i of b) w[i]++; }
      let Wt = 0; for (let i = 0; i < n; i++) Wt += w[i];
      wrank(PY, w, rY); wrank(PZ, w, rZ); const ryz2 = wpear(rY, rZ, w, Wt);
      for (let k = 0; k < E.length; k++) {
        wrank(PX[k], w, rX); wrank(PO[k], w, rO);
        const rxy = wpear(rX, rY, w, Wt), rxz = wpear(rX, rZ, w, Wt), den = Math.sqrt((1 - rxz * rxz) * (1 - ryz2 * ryz2));
        bs[k].rho[t] = rxy; bs[k].partial[t] = den > 1e-12 ? (rxy - rxz * ryz2) / den : NaN; bs[k].oe[t] = wpear(rO, rY, w, Wt);
      }
    }
    out.boot = bs; out.nBlocks = bl.length;
    out.ci = bs.map(b => Object.fromEntries(['rho', 'partial', 'oe'].map(s => [s, [pct(Array.from(b[s]), 0.025), pct(Array.from(b[s]), 0.975)]])));
    out.pair = (s, i, j) => { const d = Array.from(bs[i][s], (v, t) => v - bs[j][s][t]).filter(fin);
      return { d: out.est[i][s] - out.est[j][s], lo: pct(d, 0.025), hi: pct(d, 0.975), pGt: d.filter(v => v > 0).length / (d.length || 1) }; };
    CMP_CACHE.set(key, out);
    return out;
  }
  RC.compare = compare;
  RC.STAT_NAME = { rho: 'Rho', partial: 'Rho | distance', oe: 'Rho O/E' };
  RC.STAT_LONG = { rho: 'Spearman ρ, contacts vs response', partial: 'ρ | distance (distance partialled out)', oe: 'Spearman ρ, O/E vs response' };

  // a local-linear loess (tricube, span × n nearest) on the plotted x, for the trend curve of the scatter
  function loess(xs, ys, span, at) {
    const n = xs.length, ord = Array.from({ length: n }, (_, i) => i).sort((a, b) => xs[a] - xs[b]), X = ord.map(i => xs[i]), Y = ord.map(i => ys[i]);
    const q = Math.min(n, Math.max(4, Math.ceil(span * n)));
    return at.map(x0 => {
      let lo = 0, hi = n; while (lo < hi) { const md = (lo + hi) >> 1; X[md] < x0 ? lo = md + 1 : hi = md; }
      let a = lo - 1, b = lo; while (b - a - 1 < q) { if (a < 0) b++; else if (b >= n) a--; else (x0 - X[a] <= X[b] - x0 ? a-- : b++); }
      const i0 = a + 1, i1 = b - 1, h = Math.max(x0 - X[i0], X[i1] - x0) * 1.0001 || 1;
      let W = 0, Sx = 0; const w = [];
      for (let i = i0; i <= i1; i++) { const d = Math.abs(X[i] - x0) / h, ww = (1 - d * d * d) ** 3; w.push(ww); W += ww; Sx += ww * X[i]; }
      if (!(W > 0)) return NaN;
      const xw = Sx / W; let Sxx = 0, Sxy = 0, Sy = 0;
      for (let i = i0; i <= i1; i++) { const ww = w[i - i0], dx = X[i] - xw; Sxx += ww * dx * dx; Sxy += ww * dx * Y[i]; Sy += ww * Y[i]; }
      return Sy / W + (Sxx > 1e-300 ? (x0 - xw) * Sxy / Sxx : 0);
    });
  }
  RC.loess = loess;

  // ---- colour by ChIP signal at the integration, or by lying in a gene body
  // ChIP at a position: the hopping plots' smoothed track (500-bp rolling mean every 100 bp, 122.5-122.9 Mb) or the 500-bp bins of the
  // locus data (the whole window); NaN where the chosen data do not reach
  // source 'bins': the mean of the 500-bp bins in a bin of binBp (500 by default; 1, 2, 5 or 10 kb), either a fixed genome bin
  // (floor(pos / binBp)) or, centred, the binBp around the integration's own 500-bp bin. Same unit as the 500-bp bins (signal per 500 bp).
  // source 'int' (28 Nov 2026): the mean of the per-base signal over the 500 bp centred on the integration itself, from the code release (rcmc_k27c.js; H3K27ac only)
  RC.chipAt = (mark, pos, source, binBp, centred) => {
    if (source === 'int') { const K = window.RCMC_K27C; if (!K || K.mark !== mark) return NaN;
      if (!K.__m) { K.__m = new Map(); K.pos.forEach((p, j) => K.__m.set(p, K.v[j])); }
      const v = K.__m.get(pos); return v == null ? NaN : v; }
    if (source === 'bins') { const c = (LOC().chip || {})[mark]; if (!c) return NaN;
      if (!c.__m) { c.__m = new Map(); c.bin.forEach((b, j) => c.__m.set(b, c.v[j])); }
      const raw = b => { const v = c.__m.get(b); return v == null ? 0 : v; };                   // a bin missing from the export holds no reads
      const w = Math.max(500, Math.round((binBp || 500) / 500) * 500), n = w / 500;
      if (n === 1) return raw(Math.floor(pos / 500) * 500);
      const b0 = centred ? Math.floor(pos / 500) * 500 - Math.floor((n - 1) / 2) * 500 : Math.floor(pos / w) * w;
      let sm = 0; for (let k = 0; k < n; k++) sm += raw(b0 + k * 500); return sm / n; }
    const v = HCH()[mark], mc = (window.HOP_DATA && window.HOP_DATA.meta.chip) || { start: 122500000, step: 100 };
    if (!v) return NaN; const i = Math.round((pos - mc.start) / mc.step); return i >= 0 && i < v.length && fin(v[i]) ? v[i] : NaN;
  };
  const PALS = { viridis: ['#440154', '#3b528b', '#21918c', '#5ec962', '#fde725'], magma: ['#000004', '#51127c', '#b73779', '#fc8961', '#fcfdbf'],
    reds: ['#fee5d9', '#fcae91', '#fb6a4a', '#de2d26', '#a50f15'], greys: ['#f0f0f0', '#bdbdbd', '#969696', '#636363', '#1a1a1a'],
    greens: ['#edf8e9', '#bae4b3', '#74c476', '#31a354', '#006d2c'], blueyellow: ['#2c7bb6', '#abd9e9', '#ffffbf', '#fdae61', '#d7191c'],
    plasma: ['#0d0887', '#7e03a8', '#cc4778', '#f89540', '#f0f921'], inferno: ['#000004', '#57106e', '#bc3754', '#f98e09', '#fcffa4'],
    cividis: ['#00224e', '#3d4d6f', '#7c7b78', '#bcaf6f', '#fee838'], turbo: ['#30123b', '#4686fb', '#1be5b5', '#a3fd3d', '#fb8022', '#7a0403'],
    blues: ['#eff3ff', '#bdd7e7', '#6baed6', '#3182bd', '#08519c'], purples: ['#f2f0f7', '#cbc9e2', '#9e9ac8', '#756bb1', '#54278f'],
    oranges: ['#feedde', '#fdbe85', '#fd8d3c', '#e6550d', '#a63603'], ylgnbu: ['#ffffcc', '#a1dab4', '#41b6c4', '#2c7fb8', '#253494'],
    ylorrd: ['#ffffb2', '#fecc5c', '#fd8d3c', '#f03b20', '#bd0026'], rdpu: ['#feebe2', '#fbb4b9', '#f768a1', '#c51b8a', '#7a0177'],
    greyred: ['#d9d9d9', '#bdbdbd', '#fc9272', '#de2d26', '#67000d'], coolwarm: ['#3b4cc0', '#8db0fe', '#dddddd', '#f49a7b', '#b40426'] };
  RC.PAL_NAMES = [['viridis', 'viridis'], ['magma', 'magma'], ['plasma', 'plasma'], ['inferno', 'inferno'], ['cividis', 'cividis (colour-blind safe)'], ['turbo', 'turbo (rainbow)'],
    ['reds', 'reds'], ['oranges', 'oranges'], ['greens', 'greens'], ['blues', 'blues'], ['purples', 'purples'], ['greys', 'greys'], ['rdpu', 'pink–purple'],
    ['ylorrd', 'yellow–orange–red'], ['ylgnbu', 'yellow–green–blue'], ['greyred', 'grey–red'], ['blueyellow', 'blue–yellow–red'], ['coolwarm', 'blue–grey–red'], ['custom', 'my own colours…']];
  // the stops of the ChIP colouring: a named scale or o.chipLow (→ o.chipMid) → o.chipHigh, optionally reversed
  RC.chipStops = o => { const v = o.chipPal === 'custom' ? [o.chipLow || '#f0f0f0'].concat(o.chipMid ? [o.chipMid] : [], [o.chipHigh || '#b2182b']) : (PALS[o.chipPal] || PALS.viridis).slice();
    return o.chipRev ? v.reverse() : v; };
  RC.PALS = PALS;
  const hexRGB = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
  const rampAt = (stops, t) => { t = Math.max(0, Math.min(1, t)); const n = stops.length - 1, i = Math.min(n - 1, Math.floor(t * n)), u = t * n - i, a = hexRGB(stops[i]), b = hexRGB(stops[i + 1]);
    return '#' + a.map((v, k) => Math.round(v + (b[k] - v) * u).toString(16).padStart(2, '0')).join(''); };
  RC.rampAt = rampAt;
  const geneBody = name => { const g = arr(LOC().genes).find(q => q.gene === (name || 'Nanog')); return g ? [g.start, g.end] : null; };
  RC.geneBody = geneBody;
  RC.bodyGenes = () => [...new Set(arr(LOC().genes).filter(g => g.type === 'protein_coding' && g.end > M.from && g.start < M.to).map(g => g.gene))];

  // ------------------------------------------------------------------ Hill curve with a bootstrap band (rcmcdose)
  // The model of the sort-seq panels (sortseq_panels.R, ss.js): log2 MFI = log2(1 + Emax x^n / (K^n + x^n)), x the contact quantity in its
  // own units (1 / distance for distance), least squares by Nelder-Mead from a 3 x 3 grid of starts, n within [0.1, 12] (fitting.js).
  // Changing the units of x (per 1000 or a probability, any reference) moves K only: n and the curve's shape do not change.
  // The band: the 2.5-97.5% pointwise quantiles of the curves refitted to B resamples, each started from the full fit, over the x range
  // of the data only (never extrapolated). Resampling (o.hillBoot):
  //   'strat'  10-kb blocks of integrations (neighbours share 4C bins), drawn with replacement WITHIN strata of contact (blocks grouped by
  //            their median contact into up to four strata of equal block count, each stratum keeping its number of blocks), so every
  //            resample covers the whole contact range. Default.
  //   'block'  the same blocks without strata, as sortseq_panels.R. The high-contact integrations sit in a few blocks around the TSS, so
  //            some resamples have none. (The R script's ribbon also counted those curves above their data, where they are free: that is
  //            what put its upper edge far above any measurement. Here no curve is extrapolated, in any mode.)
  //   'case'   single integrations, with replacement.
  // The work runs in the background in slices; the figure is redrawn when it is done. Cached per data and settings.
  const HILL = new Map(), HJOBS = [], hillModel = (x, E, K, n) => Math.log2(1 + E * Math.pow(x, n) / (Math.pow(K, n) + Math.pow(x, n)));
  let hillPumping = false;
  const hashStr = t => { let h = 2166136261; for (let i = 0; i < t.length; i++) h = Math.imul(h ^ t.charCodeAt(i), 16777619); return (h >>> 0).toString(36); };
  function hillSSE(xs, ys) { return th => { const E = Math.exp(th[0]), K = Math.exp(th[1]), n = Math.exp(th[2]); if (n < 0.1 || n > 12) return 1e18;
    let sm = 0; for (let i = 0; i < xs.length; i++) { const r = ys[i] - hillModel(xs[i], E, K, n); sm += r * r; } return fin(sm) ? sm : 1e18; }; }
  function hillGet(pts, opt) {                                         // pts [{x, y, pos}]; returns { fit, boot (null while running), key }
    const B = opt.B, mode = opt.mode, blk = opt.block;
    const key = hashStr(pts.map(p => p.x.toPrecision(6) + ',' + p.y.toFixed(4) + ',' + p.pos).join(';')) + '|' + [B, mode, blk].join('|');
    let H0 = HILL.get(key);
    if (!H0) {
      const xs = pts.map(p => p.x), ys = pts.map(p => p.y), FT = window.Fitting, fit = FT && xs.length >= 8 ? FT.fitHill(xs, ys, 'log2') : null;
      H0 = { key, fit, boot: null, xs, ys, pts };
      HILL.set(key, H0);
      if (fit && mode !== 'none' && B > 0) { HJOBS.push(makeHillJob(H0, B, mode, blk)); if (!hillPumping) { hillPumping = true; setTimeout(hillPump, 30); } }
    }
    return H0;
  }
  function makeHillJob(H0, B, mode, blk) {
    const n = H0.xs.length, rnd = mulberry32(parseInt(H0.key.slice(0, 6), 36) || 7);
    // blocks of blk bp; strata of blocks by median log contact
    const bmap = new Map(); H0.pts.forEach((p, i) => { const b = Math.floor(p.pos / blk); if (!bmap.has(b)) bmap.set(b, []); bmap.get(b).push(i); });
    const blocks = [...bmap.values()];
    const med = b => { const v = b.map(i => Math.log(H0.xs[i])).sort((a, c) => a - c); return v[v.length >> 1]; };
    // strata: equal ranges of log contact (by each block's median), so the few blocks at the top of the range form a stratum of their own;
    // a stratum of fewer than 2 blocks joins its neighbour below
    const ordered = blocks.map(b => [med(b), b]).sort((a, c) => a[0] - c[0]);
    let strata = [ordered.map(q => q[1])];
    if (mode === 'strat' && ordered.length >= 4) {
      const lo0 = ordered[0][0], hi0 = ordered[ordered.length - 1][0], nS = 4, cut = k => lo0 + (hi0 - lo0) * k / nS;
      strata = Array.from({ length: nS }, (_, k) => ordered.filter(q => q[0] >= cut(k) && (k === nS - 1 ? q[0] <= hi0 : q[0] < cut(k + 1))).map(q => q[1]));
      for (let k = strata.length - 1; k > 0; k--) if (strata[k].length < 2) { strata[k - 1] = strata[k - 1].concat(strata[k]); strata[k] = []; }
      for (let k = 0; k < strata.length - 1; k++) if (strata[k].length && strata[k].length < 2) { strata[k + 1] = strata[k].concat(strata[k + 1]); strata[k] = []; }
      strata = strata.filter(q => q.length);
    }
    const lo = Math.min(...H0.xs), hi = Math.max(...H0.xs), G = 60, grid = Array.from({ length: G }, (_, i) => Math.exp(Math.log(lo) + (Math.log(hi) - Math.log(lo)) * i / (G - 1)));
    return { H0, B, mode, b: 0, rnd, strata, blocks, grid, curves: [], ns: [], failed: 0, start: [Math.log(H0.fit.a), Math.log(H0.fit.K), Math.log(H0.fit.n)] };
  }
  function hillStep(J) {
    const { H0, rnd } = J, n = H0.xs.length, idx = [];
    if (J.mode === 'case') for (let i = 0; i < n; i++) idx.push(Math.floor(rnd() * n));
    else J.strata.forEach(st0 => { for (let k = 0; k < st0.length; k++) idx.push(...st0[Math.floor(rnd() * st0.length)]); });
    const xs = idx.map(i => H0.xs[i]), ys = idx.map(i => H0.ys[i]);
    const r = window.Fitting.nelderMead(hillSSE(xs, ys), J.start.slice(), 700);
    const E = Math.exp(r.par[0]), K = Math.exp(r.par[1]), nn = Math.exp(r.par[2]);
    if (!(r.value < 1e17) || !fin(E) || !fin(K) || !fin(nn)) { J.failed++; J.b++; return; }
    // only where this resample has data: a curve is never extrapolated into the band
    let x0 = Infinity, x1 = -Infinity; for (const x of xs) { if (x < x0) x0 = x; if (x > x1) x1 = x; }
    J.curves.push(J.grid.map(x => (x >= x0 * 0.999 && x <= x1 * 1.001 ? hillModel(x, E, K, nn) : NaN))); J.ns.push(nn); J.b++;
  }
  function hillPump() {
    const J = HJOBS[0]; if (!J) { hillPumping = false; return; }
    const t0 = performance.now();
    while (J.b < J.B && performance.now() - t0 < 25) hillStep(J);
    if (J.b >= J.B) {
      HJOBS.shift();
      const q = (v, pr) => { const s0 = v.slice().sort((a, c) => a - c); const h = (s0.length - 1) * pr, l = Math.floor(h); return s0.length ? s0[l] + (h - l) * ((s0[Math.min(l + 1, s0.length - 1)]) - s0[l]) : NaN; };
      const band = J.grid.map((x, gi) => { const col = J.curves.map(c => c[gi]).filter(fin); return col.length >= 0.5 * J.curves.length ? [x, q(col, 0.025), q(col, 0.975)] : null; }).filter(Boolean);
      J.H0.boot = { band, nLo: q(J.ns, 0.025), nHi: q(J.ns, 0.975), B: J.B, ok: J.curves.length, failed: J.failed, mode: J.mode, strata: J.strata.map(q => q.length), blocks: J.blocks.length };
      if (!HJOBS.length) { hillPumping = false; setTimeout(() => { const N = window.NLE; if (N && N.renderBoard) N.renderBoard(); }, 0); return; }
    }
    setTimeout(hillPump, 0);
  }
  RC.hillGet = hillGet; RC.hillModel = hillModel;

  // ------------------------------------------------------------------ rcmcdose: response against a 4C quantity
  // ---- bins of the locus for the response panel (12 Nov 2026): the integrations of Figure 1E (fig1_locus.js integrations(), the same ones that its histogram counts), in
  // bins of o.binKb kb anchored on the panel's viewpoint (default), the −5SE or the Nanog promoter (o.binAnchor '5SE' | 'nanog') or the window start ('start'), as that panel. One point per bin; a bin cut by the window's edge is left out.
  // These bins carry the response (and the points); the integrations per bin as a quantity ('n:<set>', nQuantity) have bins, screens and smoothing of their own.
  //   y of a bin  the median (o.binStat 'mean': the mean) log2 MFI of its integrations (per screen, or pooled: 'both', as the stacked histogram)
  //   4C of a bin  the datasets of Figure 1: the mean of the virtual 4C bins inside it; the RCMC sets: the mean over the 500-bp bins of the export that lie inside it (the export holds
  //                a value only where an integration of either pool sits, so a bin without any has none)
  const binGrid = o => { const vpc = o.vp === '5SE' ? VP5() : VP, x0 = num(o.start, 122475000), x1 = num(o.end, 122900000), bBp = Math.max(500, num(o.binKb, 7) * 1000), anchor = o.binAnchor === 'start' ? x0 : (o.binAnchor === '5SE' ? VP5() : o.binAnchor === 'nanog' ? VP : vpc) - bBp / 2;
    return { vpc, x0, x1, bBp, anchor, b0: Math.floor((x0 - anchor) / bBp), b1: Math.ceil((x1 - anchor) / bBp) }; };
  RC.binGrid = binGrid;
  // the integrations of a screen ('both': the two pools together) in [x0, x1], after the panel's filters (gene bodies, the viewpoint's surroundings, minimum reads)
  function binInts(o, k, x0, x1) {
    const FG = window.FIG1, G = binGrid(o); if (!FG || !FG.ok || !FG.integrations) return [];
    const gap = num(o.vpExclude, 0) * 1000, GB = o.intragenic === 'excludeBody' ? geneBody(o.bodyGene || 'Nanog') : null;
    return FG.integrations({ ints: k === 'both' ? 'both' : k === 'HP2715' ? 'HP2715' : 'HP2396', minReads: o.minReads, unique: o.unique, ssVersion: o.ssVersion }, x0, x1)
      .filter(q => fin(q.y) && !(o.intragenic === 'exclude' && inAnyGene({ pos: q.x })) && !(GB && q.x >= GB[0] && q.x <= GB[1]) && !(gap && Math.abs(q.x - G.vpc) <= gap));
  }
  function binTable(o, k) {
    const G = binGrid(o), ints = binInts(o, k, G.x0, G.x1), nb = G.b1 - G.b0;
    const B = Array.from({ length: nb }, (_, j) => ({ bi: G.b0 + j, lo: G.anchor + (G.b0 + j) * G.bBp, hi: G.anchor + (G.b0 + j + 1) * G.bBp, n: 0, n5: 0, n45: 0, ys: [], reads: 0 }));
    ints.forEach(q => { const j = Math.floor((q.x - G.anchor) / G.bBp) - G.b0; if (j >= 0 && j < nb) { const b = B[j]; b.n++; if (q.set === 'HP2715') b.n45++; else b.n5++; b.ys.push(q.y); b.reads += q.reads || 0; } });
    return B.filter(b => b.lo >= G.x0 && b.hi <= G.x1);
  }
  let SUBS = null;                                                     // one row per 500-bp bin of the RCMC export that holds an integration (either pool): its 4C values
  const subRows = () => { if (!SUBS) { SUBS = new Map(); Object.values(ROWS).forEach(rs => rs.forEach(r => { const j = Math.floor((r.pos - TRK.start[0]) / RES); if (!SUBS.has(j)) SUBS.set(j, r); })); } return SUBS; };
  function binRows(o, k) {
    const G = binGrid(o), S0 = subRows(), noI = o.interp === false, gap = num(o.vpExclude, 0) * 1000, mean = o.binStat === 'mean';
    return binTable(o, k).filter(b => !(gap && Math.abs((b.lo + b.hi) / 2 - G.vpc) <= gap)).map(b => {
      const pos = (b.lo + b.hi) / 2, subs = [];
      for (let j = Math.floor((b.lo - TRK.start[0]) / RES); TRK.start[0] + j * RES < b.hi; j++) {
        const mid = TRK.start[0] + (j + 0.5) * RES, r = mid >= b.lo && mid < b.hi ? S0.get(j) : null; if (r && !(noI && r.interp)) subs.push(r);
      }
      const ys = b.ys.slice().sort((a, c) => a - c), n = ys.length;
      const y = !n ? NaN : mean ? ys.reduce((a, v) => a + v, 0) / n : (n % 2 ? ys[(n - 1) / 2] : (ys[n / 2 - 1] + ys[n / 2]) / 2);
      return { i: b.bi, screen: k, pool: '', pos, binLo: b.lo, binHi: b.hi, n: b.n, n5: b.n5, n45: b.n45, y, lo: NaN, hi: NaN, reads: b.reads, interp: 0, subs, strand: '', dist: Math.abs(pos - G.vpc), side: pos < G.vpc ? 'up' : 'down' };
    });
  }
  RC.binRows = binRows;
  const subMean = (Q, r) => { let t = 0, c = 0; r.subs.forEach(q => { const v = Q.get(q); if (fin(v)) { t += v; c++; } }); return c ? t / c : NaN; };
  const genesIn = (a, b) => { const g = arr(LOC().genes).filter(q => q.type === 'protein_coding' && q.end >= a && q.start <= b).map(q => q.gene).filter((q, i, all) => all.indexOf(q) === i); return g.length ? g.join(', ') : 'none'; };
  const SHAPES = ['circle', 'triangle', 'square', 'diamond'];
  // o.shapes: a point shape per group of the colouring ({ up, down } | { in, out } | { <screen> }); unset groups keep the default
  RC.DASHES = { solid: null, dashed: '5 3', dotted: '1.5 2.5', dotdash: '6 2 1.5 2', longdash: '9 3' };
  RC.DASH_OPTS = [['', 'default'], ['solid', 'solid'], ['dashed', 'dashed'], ['dotted', 'dotted'], ['dotdash', 'dot-dash'], ['longdash', 'long dashes']];
  RC.SHAPE_OPTS = [['', 'default'], ['circle', 'circle'], ['square', 'square'], ['triangle', 'triangle'], ['triangle-down', 'triangle, down'], ['diamond', 'diamond'], ['cross', '× (cross)'], ['plus', '+ (plus)']];
  RC.doseSpec = function (o, pal) {
    const bin = o.unit === 'bin', G0 = binGrid(o), vpc = G0.vpc, bBp = G0.bBp, unitW = bin ? 'bins' : 'integrations';
    const binTxt = (bBp >= 1000 ? +(bBp / 1000).toFixed(1) + '-kb' : bBp + '-bp') + ' bin';
    const xk = o.x || 'c:DMSO', X = RC.xOfO(xk, o) || xOf('c:DMSO'), sc = RC.scaleOf(o, X), F = SCALES[sc].f;
    const scr0 = arr(o.screens).filter(k => bin || k !== 'both'), screens = scr0.length ? scr0 : ['HP2396'], cb = ['screen', 'chip', 'body'].includes(o.colorBy) ? o.colorBy : 'side', bySide = cb === 'side';
    const gName = o.bodyGene || 'Nanog', GB = geneBody(gName), inBody = r => !!GB && r.pos >= GB[0] && r.pos <= GB[1];
    const bodyCol = o.bodyColor || '#e6550d', otherCol = o.otherColor || '#8c8c8c';
    // ChIP colouring: the value at each integration, transformed, on a range (automatic: 0 to the 99th percentile of the plotted points)
    const mark = o.colorChip || 'H3K27ac', src = o.colorChipSource === 'bins' ? 'bins' : 'smooth', tr = o.chipScale === 'lin' ? 'lin' : o.chipScale === 'rank' ? 'rank' : 'log1p';
    const stops = RC.chipStops(o), naCol = o.naColor || '#d0d0d0', binBp = num(o.colorChipBin, 500), cen = o.colorChipCentred === true;
    const pts = [], curves = [], stats = [], legend = [], bands = [];
    const allRows = [];
    const grpShape = g => (g != null && o.shapes && o.shapes[g]) || null;
    // the line style of a screen's trend curves: o.fitDash[screen], else solid for the first screen and dashed for the second
    const dashOf = (k, si) => { const v = (o.fitDash || {})[k]; return v && v in RC.DASHES ? RC.DASHES[v] : screens.length > 1 ? [null, RC.DASHES.dashed][si % 2] : null; };
    // y: the integration's response (log2 MFI), or o.yVar 'chip': a ChIP-seq mark at the integration's position (o.yChip, its data, bin and
    // scale), to compare the 4C quantity with the mark directly at the same positions
    const yChip = o.yVar === 'chip', yMark = o.yChip || 'H3K27ac', ySrc = bin || o.yChipSource === 'bins' ? 'bins' : o.yChipSource === 'int' ? 'int' : 'smooth', yBin = bin ? bBp : num(o.yChipBin, 500), yCen = bin || o.yChipCentred === true;
    const ySc = o.yChipScale === 'lin' || o.yChipScale === 'log10' ? o.yChipScale : 'log1p';
    // y: or o.yVar 'q' - any other quantity (o.yq): a 4C set or dataset, the integrations per bin, the response ... (o.yqs its scale)
    const yQ = o.yVar === 'q' ? (RC.xOfO(o.yq || 'resp', o) || RESP_Q) : null, yResp = !yChip && (!yQ || !!yQ.resp);
    const ysc = yQ && !yQ.resp ? (o.yqs === 'log10' || o.yqs === 'lin' || o.yqs === 'log2p1' ? o.yqs : yQ.dflt || (yQ.signed ? 'lin' : yQ.prob ? 'log10' : 'log2p1')) : 'lin', yF = SCALES[ysc].f;
    // the value of a quantity for a row of this panel: an integration, or a bin (its own bin value, else the mean over the 500-bp bins of the RCMC export inside it)
    const QG = Q => (Q.resp ? r => r.y : !bin ? Q.get : Q.bin ? Q.bin : r => subMean(Q, r));
    const XG = QG(X), YG = yQ ? QG(yQ) : null;
    const chipY = new Map(), rawY = r => { if (!chipY.has(r)) chipY.set(r, RC.chipAt(yMark, r.pos, ySrc, yBin, yCen)); return chipY.get(r); };
    const Y = r => { if (yChip) { const v = rawY(r); return !fin(v) ? NaN : ySc === 'log1p' ? Math.log10(Math.max(0, v) + 1) : v; } if (yQ) { const v = YG(r); return fin(v) ? yF(v) : NaN; } return r.y; };
    const yOK = r => { const v = Y(r); return fin(v) && (!yChip || ySc !== 'log10' || v > 0) && (!yQ || ysc !== 'log10' || v > 0); };
    const qNm = Q => (Q.resp ? (bin ? `${o.binStat === 'mean' ? 'mean' : 'median'} log2 MFI per ${binTxt}` : 'log2 MFI') : (Q.axis || Q.short));
    const yName = `${yMark} ChIP`, yLab = yChip ? (ySc === 'log1p' ? `log10(${yName} + 1)` : yName) : yQ ? (ysc === 'log2p1' ? `log2(${qNm(yQ)} + 1)` : qNm(yQ)) : qNm(RESP_Q);
    const sideOf = r => (bin || vpc !== VP ? (r.pos < vpc ? 'up' : 'down') : r.side);
    let yDropped = 0;
    screens.forEach((k, si) => {
      const rows0 = (bin ? binRows(o, k) : rowsFor(o, k)).filter(r => { const v = XG(r); return fin(v) && (sc === 'log10' ? v > 0 : sc === 'log2p1' ? v >= 0 : true); });
      const rows = rows0.filter(yOK); yDropped += rows0.length - rows.length;
      const shape = screens.length > 1 ? SHAPES[si % SHAPES.length] : null;
      rows.forEach(r => {
        const v = XG(r), mk = !bin && o.intragenic === 'mark' && inAnyGene(r), ch = cb === 'chip' ? (bin ? RC.chipAt(mark, r.pos, 'bins', bBp, true) : RC.chipAt(mark, r.pos, src, binBp, cen)) : NaN, ib = inBody(r), sd = sideOf(r);
        const p = { x: F(v), y: Y(r), ylo: o.ciBars && yResp && !bin ? r.lo : null, yhi: o.ciBars && yResp && !bin ? r.hi : null, side: sd, screen: k, chip: ch, body: ib,
          color: bySide ? sideCol(o, sd) : cb === 'body' ? (ib ? bodyCol : otherCol) : cb === 'chip' ? naCol : screenCol(o, k),
          shape: grpShape(bySide ? sd : cb === 'body' ? (ib ? 'in' : 'out') : cb === 'screen' ? k : null) || (mk ? 'diamond' : shape), alpha: mk ? 0.45 : cb === 'chip' ? 0.85 : 0.65, r: 0.8, hollow: !!(o.hollowInterp && r.interp), z: cb === 'body' && ib ? 1 : 0,
          tip: { title: bin ? `${RC.SCREEN_NAME[k] || k} · chr6:${Math.round(r.binLo).toLocaleString('en-US')}–${Math.round(r.binHi).toLocaleString('en-US')}` : `${k} · chr6:${r.pos.toLocaleString('en-US')} (${r.strand})`,
            rows: (bin ? [['integrations in the bin', String(r.n) + (k === 'both' ? ` (${r.n5} −5SE, ${r.n45} −45SE)` : '')], [`${o.binStat === 'mean' ? 'mean' : 'median'} log2 MFI`, r.n ? f2(r.y) : 'no integrations']]
              : [['log2 MFI', f2(r.y) + ' [' + f2(r.lo) + ', ' + f2(r.hi) + ']']]).concat(yChip ? [[yName + ' (y)', (+rawY(r)).toPrecision(3)]] : [], yQ && !yQ.resp ? [[yQ.short + ' (y)', fin(YG(r)) ? (+YG(r)).toPrecision(3) : 'NA']] : [], [[X.short, fin(v) ? (+v).toPrecision(3) : 'NA'],
              ['distance to the viewpoint', kb(Math.abs(r.pos - vpc))], ['side', SIDE[sd]], bin ? ['gene bodies in the bin', genesIn(r.binLo, r.binHi)] : ['gene', inAnyGene(r) ? genesAt(r).join(', ') : 'intergenic'], [gName + ' gene body', ib ? 'inside' : 'outside']]
              .concat(cb === 'chip' ? [[mark + ' ChIP', fin(ch) ? (+ch).toPrecision(3) : 'no data here']] : [], bin ? [] : [['4C bin', r.interp ? 'interpolated (gap-filled)' : 'measured'], ['pool', r.pool]])) } };
        pts.push(p); allRows.push(p);
      });
      // statistics: all integrations, and/or without those in the gene body (o.bodyStats 'all' | 'without' | 'both')
      const statOf = (q, tag) => {
        if (q.length < 4) return;
        const xs = q.map(r => XG(r)), ys = q.map(Y), rr = rank(ys), rx = rank(xs), rho = pear(rx, rr);
        const rz = rank(q.map(r => Math.abs(r.pos - vpc))), rxz = pear(rx, rz), ryz = pear(rr, rz), den = Math.sqrt((1 - rxz * rxz) * (1 - ryz * ryz));
        const part = xk === 'dist' ? null : den > 1e-12 ? (rho - rxz * ryz) / den : NaN;
        const lab = (screens.length > 1 ? (RC.SCREEN_NAME[k] || k) + (tag ? ', ' : ': ') : '') + (tag ? tag + ': ' : '');
        const pTxt = o.statP ? `, p = ${P.fmtP(pCor(rho, q.length))}` : '';
        stats.push({ text: `${lab}ρ = ${rho.toFixed(2)}${pTxt}${part != null && o.statPartial !== false ? `, ρ | distance = ${part.toFixed(2)}` : ''}, n = ${q.length}${bin ? ' bins' : ''}`,
          color: screens.length > 1 && cb === 'screen' ? screenCol(o, k) : tag && cb === 'body' && o.bodyStats === 'both' && tag.startsWith('without') ? otherCol : null });
      };
      const bs = o.bodyStats === 'without' || o.bodyStats === 'both' ? o.bodyStats : 'all';
      if (bs !== 'without') statOf(rows, bs === 'both' ? 'all' : '');
      if (bs !== 'all') statOf(rows.filter(r => !inBody(r)), `without ${gName} body`);
      if (rows.length >= 4) {
        const lab = screens.length > 1 ? (RC.SCREEN_NAME[k] || k) + ': ' : '';
        if (o.statSides) ['up', 'down'].forEach(sd => { const q = rows.filter(r => sideOf(r) === sd && (bs !== 'without' || !inBody(r))); if (q.length < 4) return;
          const rh = pear(rank(q.map(r => XG(r))), rank(q.map(Y))); stats.push({ text: `${lab}${sd === 'up' ? 'upstream' : 'downstream'}: ρ = ${rh.toFixed(2)}, n = ${q.length}${bin ? ' bins' : ''}`, color: bySide ? sideCol(o, sd) : null }); });
        // loess on the plotted x: one curve per colour group (one in grey-black when the colour is continuous)
        // Hill curve: one per screen, over the integrations the statistics use; with its bootstrap band once that is computed
        if (o.fit === 'hill') {
          const fitRows = bs === 'without' ? rows.filter(r => !inBody(r)) : rows;
          const hx = r => { const v = XG(r); return xk === 'dist' ? 1 / Math.max(v, 100) : v; };
          // o.hillSplit 'side' | 'body': a separate curve (and band, and n) per side of the viewpoint, or in / outside the chosen gene body
          const split = o.hillSplit === 'side' ? [['up', 'upstream', r => sideOf(r) === 'up', sideCol(o, 'up')], ['down', 'downstream', r => sideOf(r) === 'down', sideCol(o, 'down')]]
            : o.hillSplit === 'body' ? [['in', `in ${gName} body`, r => inBody(r), bodyCol], ['out', 'elsewhere', r => !inBody(r), otherCol]]
            : [[null, '', () => true, cb === 'screen' ? screenCol(o, k) : (o.fitColor || '#222222')]];
          split.forEach(([gk, gl, inG, gcol]) => {
          const hp = fitRows.filter(inG).map(r => ({ x: hx(r), y: Y(r), pos: r.pos })).filter(p => fin(p.x) && p.x > 0 && fin(p.y));
          const col = gk && (o.hillSplitColor !== false) ? gcol : cb === 'screen' ? screenCol(o, k) : (o.fitColor || '#222222');
          const lab = (screens.length > 1 ? (RC.SCREEN_NAME[k] || k) + (gl ? ', ' : ': ') : '') + (gl ? gl + ': ' : '');
          if (!yResp || X.signed || X.count) stats.push({ text: `${lab}Hill curve: needs the response on y and a positive 4C quantity on x` });
          else if (hp.length < 8) stats.push({ text: `${lab}Hill curve: too few ${unitW}` });
          else {
            const H0 = hillGet(hp, { B: num(o.hillB, 200), mode: ['block', 'case', 'none'].includes(o.hillBoot) ? o.hillBoot : 'strat', block: num(o.hillBlock, 10) * 1000 });
            const ft = H0.fit;
            if (!ft) stats.push({ text: `${lab}Hill curve: the fit did not converge` });
            else {
              // back to the plotted x: the panel's scale of the quantity (1 / distance back to distance)
              const toX = x => { const v = xk === 'dist' ? 1 / x : x; return sc === 'log10' ? v : F(v); };
              const lo = Math.min(...hp.map(p => p.x)), hi = Math.max(...hp.map(p => p.x));
              const at = Array.from({ length: 80 }, (_, i) => Math.exp(Math.log(lo) + (Math.log(hi) - Math.log(lo)) * i / 79));
              curves.push({ pts: at.map(x => [toX(x), ft.f(x)]), color: col, width: num(o.fitWidth, 1.4), dash: dashOf(k, si) });
              const bt = H0.boot, wantBand = o.hillBand !== false && o.hillBoot !== 'none';
              if (wantBand && bt) bands.push({ pts: bt.band.map(([x, l, h]) => [toX(x), l, h]), color: col, alpha: num(o.hillAlpha, 0.18) });
              const nTxt = bt ? ` [${f2(bt.nLo)}–${f2(bt.nHi)}]` : '';
              // an exponent at its bound, or a fit that explains nothing, is not constrained by this group (too narrow a range of contact)
              const loose = ft.n >= 11.9 || ft.n <= 0.11 || !(ft.r2 > 0.1);
              stats.push({ text: `${lab}Hill n = ${f2(ft.n)}${nTxt}, R² = ${f2(ft.r2)}, n = ${hp.length} ${unitW}` + (loose ? ' – n not constrained by these points' : '') + (wantBand && !bt ? ' (bootstrap running…)' : ''),
                color: gk || (screens.length > 1 && cb === 'screen') ? col : null });
            }
          }
          });
        }
        if (o.fit === 'loess') {
          const fitRows = bs === 'without' ? rows.filter(r => !inBody(r)) : rows;
          const groups = bySide ? ['up', 'down'].map(sd => ({ rows: fitRows.filter(r => sideOf(r) === sd), color: sideCol(o, sd) }))
            : cb === 'body' ? [{ rows: rows.filter(r => !inBody(r)), color: otherCol }].concat(bs === 'without' ? [] : [{ rows: rows.filter(inBody), color: bodyCol }])
            : [{ rows: fitRows, color: cb === 'chip' ? (o.fitColor || '#222222') : screenCol(o, k) }];
          groups.forEach(gp => { if (gp.rows.length < (bin ? 12 : 30)) return;                // fewer points: a loess through them only follows the noise
            const gx = gp.rows.map(r => sc === 'log10' ? Math.log10(XG(r)) : F(XG(r))), gy = gp.rows.map(Y), lo = Math.min(...gx), hi = Math.max(...gx);
            const at = Array.from({ length: 60 }, (_, i) => lo + (hi - lo) * i / 59), fy = loess(gx, gy, num(o.span, 0.45), at);
            curves.push({ pts: at.map((v, i) => [sc === 'log10' ? Math.pow(10, v) : v, fy[i]]), color: gp.color, width: num(o.fitWidth, 1.3), dash: dashOf(k, si) }); });
        }
      }
      if (screens.length > 1) legend.push({ label: RC.SCREEN_NAME[k] || k, color: cb === 'screen' ? screenCol(o, k) : '#777777', shape: cb === 'screen' ? grpShape(k) || shape : shape });
    });
    let colorbar = null;
    if (cb === 'chip') {
      const T0 = v => (tr === 'log1p' ? Math.log10(Math.max(0, v) + 1) : v), fv = allRows.filter(p => fin(p.chip));
      let rk = null; if (tr === 'rank') { const srt = fv.map(p => p.chip).sort((a, b) => a - b); rk = v => { let lo = 0, hi = srt.length; while (lo < hi) { const md = (lo + hi) >> 1; srt[md] < v ? lo = md + 1 : hi = md; } return srt.length > 1 ? lo / (srt.length - 1) : 0.5; }; }
      const tv = fv.map(p => (rk ? rk(p.chip) : T0(p.chip))).sort((a, b) => a - b);
      const q99 = tv.length ? tv[Math.floor(0.99 * (tv.length - 1))] : 1;
      const lo = rk ? 0 : (o.chipMin != null && o.chipMin !== '' && fin(+o.chipMin) ? T0(+o.chipMin) : 0), hi = rk ? 1 : (o.chipMax != null && o.chipMax !== '' && fin(+o.chipMax) ? T0(+o.chipMax) : q99 || 1);
      allRows.forEach(p => { if (!fin(p.chip)) return; const t = ((rk ? rk(p.chip) : T0(p.chip)) - lo) / ((hi - lo) || 1); p.color = rampAt(stops, t); p.z = 1 + t; });
      const nNA = allRows.length - fv.length;
      colorbar = { title: o.chipKeyTitle || `${mark} ChIP${tr === 'log1p' ? '' : tr === 'rank' ? ' (rank)' : ''}`, stops, lo, hi, tr, log: tr === 'log1p', nNA, naCol };
      if (nNA) legend.push({ label: `no ${mark} data (${nNA})`, color: naCol });
    }
    if (bySide) legend.unshift({ label: SIDE.up, color: sideCol(o, 'up'), shape: grpShape('up') }, { label: SIDE.down, color: sideCol(o, 'down'), shape: grpShape('down') });
    if (cb === 'body') legend.unshift({ label: `in the ${gName} gene body`, color: bodyCol, shape: grpShape('in') }, { label: o.bodyOutLabel || 'elsewhere', color: otherCol, shape: grpShape('out') });
    if (o.intragenic === 'mark' && pts.some(p => p.shape === 'diamond')) legend.push({ label: 'in a gene body', color: pal.muted, shape: 'diamond' });
    const xl = X.count || X.resp ? (sc === 'log2p1' ? `log2(${qNm(X)} + 1)` : qNm(X)) : sc === 'log2p1' ? SCALES.log2p1.name(X.axis || X.short) : X.prob ? X.axis + (X.ref !== 1000 ? `, ref. ${+(X.ref / 1000).toFixed(1)} kb` : '') : X.label;
    // the same integration positions count once per screen; with the mark on y, one screen is enough (the positions are what is compared)
    if (yChip && yDropped && o.yNaNote !== false) stats.push({ text: `${yDropped} without ${yMark} data left out` });
    return { xlab: xl, ylab: yLab, xlog: sc === 'log10', ylog: (yChip && ySc === 'log10') || (!!yQ && ysc === 'log10'), xunit: X.unit, pts, curves, bands, hlines: yResp ? [0] : [], vlines: X.signed ? [0] : [], stats, legend, colorbar,
      empty: bin ? 'No bins with both values' : yChip ? `No integrations with both this 4C value and ${yMark} data` : 'No integrations with this 4C value' };
  };
  // the colour key of a continuous colouring, drawn into the scatter: a bar at the top right of the plot area, draggable (o.chipKeyDx / Dy)
  RC.colorbar = function (s, o, ctx, spec) {
    const cbr = spec && spec.colorbar; if (!cbr || o.chipKey === false) return s;
    const st = P.sty(o, ctx, 'circle'), f = st.F, pal = ctx.pal, cr = s.querySelector('clipPath rect');
    if (!cr) return s;
    const px = +cr.getAttribute('x'), py = +cr.getAttribute('y'), pw = +cr.getAttribute('width');
    const sc = +o.chipKeyScale || 1, bw = num(o.chipKeyWidth, f * 6) * sc, bh = f * 0.45 * sc, fs = st.tick * 0.8 * sc;
    const x0 = px + pw - bw - f * 0.5, y0 = py + f * 0.3 + fs * 1.2;
    const g = S('g', { 'data-drag': 'chipKey', 'data-legend': '1', transform: `translate(${(+o.chipKeyDx || 0).toFixed(1)},${(+o.chipKeyDy || 0).toFixed(1)})`, style: 'cursor:move' }, s);
    if (o.chipKeyBg) S('rect', { x: x0 - f * 0.3, y: py + f * 0.1, width: bw + f * 0.6, height: fs * 2.6 + bh + f * 0.4, fill: '#ffffff', 'fill-opacity': 0.9 }, g);
    const id = 'cb' + Math.random().toString(36).slice(2, 8), gr = S('linearGradient', { id, x1: 0, x2: 1, y1: 0, y2: 0 }, S('defs', null, g));
    cbr.stops.forEach((c, i) => S('stop', { offset: (i / (cbr.stops.length - 1) * 100).toFixed(1) + '%', 'stop-color': c }, gr));
    S('rect', { x: x0, y: y0, width: bw, height: bh, fill: `url(#${id})`, stroke: pal.axis, 'stroke-width': 0.4 }, g);
    T(g, x0 + bw / 2, y0 - fs * 0.35, cbr.title, { 'text-anchor': 'middle', 'font-size': fs, fill: pal.ink });
    const lab = v => cbr.tr === 'rank' ? (v === cbr.lo ? 'low' : 'high') : String(+(cbr.log ? Math.pow(10, v) - 1 : v).toPrecision(2));
    [[cbr.lo, 'start', x0], [cbr.hi, 'end', x0 + bw]].forEach(([v, an, xx]) => T(g, xx, y0 + bh + fs * 1.05, lab(v), { 'text-anchor': an, 'font-size': fs, fill: pal.ink2 }));
    if (cbr.log) T(g, x0 + bw / 2, y0 + bh + fs * 1.05, 'log', { 'text-anchor': 'middle', 'font-size': fs * 0.85, fill: pal.muted });
    return s;
  };

  // ------------------------------------------------------------------ rcmctracks: the virtual 4C tracks
  const TRK = R.track, NB = TRK.start.length;
  // ChIP-seq and CTCF motifs, as in the hopping-screen plots: 'chip:<mark>' tracks from hop_data.js (500-bp rolling mean every 100 bp,
  // 122.5-122.9 Mb) or, o.chipSource 'bins', from the locus data (500-bp bins over the whole 4C window); motifs from the locus data
  const LOC = () => (window.FIG3 && window.FIG3.locus) || {};
  const HCH = () => (window.HOP_DATA && window.HOP_DATA.chip) || {};
  const CHIPS = [...new Set(Object.keys(HCH()).concat(Object.keys(LOC().chip || {})))];
  // single-series tracks, one per row: A's or B's contacts, A's distance decay, A's or B's O/E, the differential 4C alone
  const SINGLES = ['profA', 'profB', 'decay', 'oeA', 'oeB', 'd4only'];
  RC.SINGLES = SINGLES;
  const TRACKS = ['genes', 'prof', 'oe', 'diff', 'dmod'].concat(SINGLES, ['hop', 'cbs'], CHIPS.map(k => 'chip:' + k), ['axis']);
  RC.TRACKS = TRACKS; RC.CHIPS = CHIPS;
  const TN = { genes: 'Gene models', prof: 'Virtual 4C profiles (contacts)', oe: 'Observed / expected', diff: 'log2 DMSO / IAA', dmod: 'Differential 4C', cbs: 'CTCF motifs (orientation)', axis: 'Genomic axis',
    profA: 'Single: A contacts', profB: 'Single: B contacts', decay: 'Single: A distance decay', oeA: 'Single: A O/E', oeB: 'Single: B O/E', d4only: 'Single: differential 4C',
    hop: 'Hopping screen: interpolated lines' };
  RC.TRACK_NAMES = new Proxy(TN, { get: (t, k) => t[k] || (typeof k === 'string' && k.startsWith('chip:') ? 'ChIP-seq: ' + k.slice(5) : undefined) });
  const tval = (k, i) => { const v = TRK[k][i]; return v == null ? NaN : v; };
  const tvalRaw = tval;
  // a bin with no contacts and no O/E is masked (the viewpoint) or empty: no value
  const has = (i, w) => (w === 'A' ? fin(tval('oeA', i)) : fin(tval('oeB', i)));
  RC.trackElements = o => (o.__deriv ? o.elements : Array.isArray(o.elements) && o.elements.length ? o.elements.filter(e => TRACKS.includes(e)) : ['genes', 'prof', 'oe', 'diff', 'dmod', 'axis']);
  // ---- rcmcderiv: how the differential 4C is made, drawn as an equation down the panel:
  //   control contacts  ÷  RAD21-depleted observed/expected  =  differential 4C
  // (identical to decay × O/E control ÷ O/E depleted: the decay cancels). Bands mark the peaks of a ChIP-seq mark (H3K27ac) across every
  // row, so a contact bump can be followed from the control, to the depleted O/E (where it persists), to the result (where it is gone).
  const EQ = ['eq1', 'eq2', 'eq3', 'note'];
  // o.eqHop 'top' | 'bottom': the hopping screen's interpolated lines as a row above the equation or under its result
  RC.derivEls = o => [].concat(o.eqGenes !== false ? ['genes'] : [], o.eqChip !== false ? ['chip:' + (o.eqBandMark || 'H3K27ac')] : [], o.eqHop === 'top' ? ['hop'] : [],
    ['eq1', 'eq2', 'eq3'], o.eqHop === 'bottom' ? ['hop'] : [], ['axis'], o.eqNote !== false ? ['note'] : []);
  RC.derivPanel = (o, ctx) => RC.tracksPanel(Object.assign({}, o, { __deriv: true, elements: RC.derivEls(o), nameA: o.nameA || 'Control', nameB: o.nameB || 'RAD21-depleted' }), ctx);
  // peaks of a mark: its 500-bp bins smoothed as the 4C (7-bin rolling mean), above the q-quantile of the window; neighbours closer than
  // 1.5 kb merged, anything narrower than 1 kb dropped
  RC.acBands = (mark, a, b, q) => {
    const c = (LOC().chip || {})[mark]; if (!c) return [];
    if (!c.__m) { c.__m = new Map(); c.bin.forEach((bb, j) => c.__m.set(bb, c.v[j])); }
    const raw = bb => { const v = c.__m.get(bb); return v == null ? 0 : v; }, sm = bb => { let t = 0; for (let k = -3; k <= 3; k++) t += raw(bb + k * 500); return t / 7; };
    const bins = []; for (let bb = Math.floor(a / 500) * 500; bb < b; bb += 500) bins.push([bb, sm(bb)]);
    if (!bins.length) return [];
    const srt = bins.map(v => v[1]).sort((p, r) => p - r), thr = srt[Math.min(srt.length - 1, Math.floor(q * (srt.length - 1)))];
    const out = [];
    bins.forEach(([bb, v]) => { if (!(v > thr)) return; const last = out[out.length - 1]; if (last && bb - last[1] < 1500) last[1] = bb + 500; else out.push([bb, bb + 500]); });
    return out.filter(iv => iv[1] - iv[0] >= 1000);
  };
  RC.tracksPanel = function (o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx, 'circle'), f = st.F, W = ctx.width;
    // o.unit 'p': the per-1000 rows (A and B contacts, A's decay, the differential 4C) as contact probabilities - each divided by its set's
    // expected contact (distance decay) at o.pRef bp from the viewpoint (A's for A, its decay and the differential 4C, which is on A's
    // scale; B's for B), capped at 1 unless o.pCap is false. Their y limits are kept apart per unit (profMaxP, dmodMinP, ...), so limits
    // set in per 1000 do not apply to probabilities. O/E and log2 A/B are ratios and stay as they are.
    const isP = o.unit === 'p' && !o.__deriv, pRef = num(o.pRef, 1000), pCap = o.pCap !== false;
    const PK = isP ? { A: refDecay('DMSO', pRef), base: refDecay('DMSO', pRef), d4: refDecay('DMSO', pRef), B: refDecay('IAA', pRef) } : {};
    const tval = (k, i) => { const v = tvalRaw(k, i); if (!isP || !(k in PK) || !fin(v) || !(PK[k] > 0)) return v; const pr = v / PK[k]; return pCap ? Math.min(1, pr) : pr; };
    const LU = k => (isP ? o[k + 'P'] : o[k]);
    const x0 = num(o.start, M.from), x1 = num(o.end, M.to), els = RC.trackElements(o);
    const cA = o.colorA || SET.DMSO.color, cB = o.colorB || SET.IAA.color, nA = o.nameA || 'DMSO', nB = o.nameB || 'IAA';
    const xBreaks = P.ticks(x0, x1, o.xTicks || 6).filter(v => v >= x0 - 1e-6 && v <= x1 + 1e-6), xFmt = v => (v / 1e6).toFixed(o.xDigits != null ? o.xDigits : 2);
    const lastOn = els.includes('axis') && xBreaks.length && Math.abs(xBreaks[xBreaks.length - 1] - x1) < 1;
    const m = { l: P.ml(st, st.tick * 3.4 + st.lab * 1.6), r: Math.max(f * 0.6, lastOn ? P.textW(xFmt(x1), st.tick) / 2 + 1 : 0) };
    const x = P.lin(x0, x1, m.l, W - m.r);
    // 13 Nov 2026: one y title for adjacent rows that share a unit (contacts, distance decay and differential 4C: contact probability, or per 1000),
    // one "ChIP-seq" title for the ChIP tracks, and numbers (1), (2), … in the top right corner of the data tracks (o.trackNums). A row's own title
    // (o.singleYlabs) keeps it out of the shared one; o.sharedYlab false / o.chipYlab '' go back to a title per row / none.
    const runsOf = pred => { const runs = []; let cur = null; els.forEach(el => { if (pred(el)) { if (!cur) runs.push(cur = []); cur.push(el); } else cur = null; }); return runs; };
    const sharedRuns = !o.__deriv && o.sharedYlab !== false && o.singleYlab !== false ? runsOf(el => ['profA', 'profB', 'decay', 'd4only'].includes(el) && (o.singleYlabs || {})[el] == null).filter(r => r.length > 1) : [];
    const inShared = new Set([].concat(...sharedRuns));
    const chipRuns = !o.__deriv && o.chipYlab !== '' ? runsOf(el => el.startsWith('chip:')) : [];
    const pos = {}; let curPos = null;                                 // where each row sits: its top and bottom, and the top of its frame (set by the row's drawing function)
    const L = (window.FIG3 && window.FIG3.locus) || { genes: [] };
    const models = els.includes('genes') ? arr(L.genes).filter(g => g.type === 'protein_coding' && g.end > x0 && g.start < x1).sort((a, b) => a.start - b.start) : [];
    const mLab = g => (o.modelArrows === false ? g.gene : g.strand === '+' ? g.gene + ' →' : '← ' + g.gene), mFs = st.annot * 1.05;
    const pack = models.length ? P.packRows(models.map(g => ({ a: x(Math.max(g.start, x0)), b: x(Math.min(g.end, x1)), w: P.textW(mLab(g), mFs) + 2,
      c: (x(Math.max(g.start, x0)) + x(Math.min(g.end, x1))) / 2, pri: g.gene === 'Nanog' ? 1 : 0 })), o.geneRows || 2, f * 0.4, [m.l, W - m.r]) : { rows: 1, place: [] };
    const gtH = pack.rows * f * 2.1 + f * 0.2;
    const hOf = el => el === 'genes' ? gtH : el === 'axis' ? st.tick * 1.6 + st.lab * 1.5 : el === 'cbs' ? f * 1.25 * (o.cbsSize || 1) + 2
      : el.startsWith('chip:') ? num(o.chipHeight, 30) : SINGLES.includes(el) ? num(o[el + 'Height'], num(o.singleHeight, 60)) : el === 'hop' ? num(o.hopHeight, 100)
      : el === 'note' ? st.annot * 2.4 : EQ.includes(el) ? num(o[el + 'Height'], el === 'eq2' ? 60 : 70) : num(o[el + 'Height'], el === 'dmod' ? 120 : 100);
    const gap = el => (el === 'genes' || el === 'axis' || el === 'cbs' || el === 'note' || el.startsWith('chip:') ? (el.startsWith('chip:') && o.__deriv ? f * 0.3 : 0)
      : (el === 'eq1' || el === 'eq2') && o.operators !== false ? f * num(o.opGap, 1.9) : SINGLES.includes(el) ? f * num(o.singleGap, 0.3)
      : el === 'hop' ? f * num(o.hopGap, o.__deriv ? 0.8 : 0.5) : f * num(o.trackGap, 0.5));
    const top0 = P.topOf(o, st);
    const Htot = top0 + els.reduce((a, el) => a + hOf(el) + gap(el), 0) + (els[els.length - 1] === 'axis' ? 0 : f * 0.4);
    const s = P.svgRoot(W, Htot, pal);
    P.panelLabel(s, o.label, st, pal);
    if (o.title) T(s, (o.label ? st.letter * 1.4 : 0) + 2, top0 - st.title * 0.25, o.title, { 'font-size': st.title, fill: pal.ink });
    const defs = S('defs', null, s);
    const clipOf = (yt, yb) => { const id = 'r' + Math.random().toString(36).slice(2, 9); S('rect', { x: m.l, y: yt, width: W - m.l - m.r, height: yb - yt }, S('clipPath', { id }, defs)); return `url(#${id})`; };
    const frame = (yt, yb) => { const a = { stroke: pal.axis, 'stroke-width': st.axisW };
      S('line', Object.assign({ x1: m.l, x2: m.l, y1: yt, y2: yb }, a), s); S('line', Object.assign({ x1: m.l, x2: W - m.r, y1: yb, y2: yb }, a), s);
      if (o.rightLine !== false) S('line', Object.assign({ x1: W - m.r, x2: W - m.r, y1: yt, y2: yb }, a), s); };
    const mid = i => TRK.start[i] + RES / 2;
    const inX = i => mid(i) >= x0 - RES && mid(i) <= x1 + RES;
    const vpMark = (g, yt, yb) => { if (o.vpLine === false || VP < x0 || VP > x1) return;
      S('line', { x1: x(VP), x2: x(VP), y1: yt, y2: yb, stroke: o.vpColor || '#4daf4a', 'stroke-width': 0.8, 'stroke-dasharray': '3 2' }, g); };
    const path = (vals, y, defined) => { let d = '', pen = false;
      for (let i = 0; i < NB; i++) { const v = vals(i); if (!inX(i) || !(defined ? defined(i) : fin(v)) || !fin(v)) { pen = false; continue; }
        d += (pen ? 'L' : 'M') + x(mid(i)).toFixed(2) + ',' + y(v).toFixed(2); pen = true; }
      return d; };
    // o.keyOff (17 Nov 2026): tracks whose colour key / legend is left out, {track: true}; curEl is the row being drawn
    let curEl = null; const keyOn = el => !(o.keyOff && o.keyOff[el]);
    const legendTop = (items, yt) => o.legend !== false && keyOn(curEl) ? P.legendBlock(s, items, st, pal, { x0: m.l + f * 0.4, x1: W - m.r - f * 0.3, y: yt + f * 0.2 },
      { dir: 'h', align: 'end', fs: st.tick * 0.8, kw: f * (items.some(i => i.rect) ? 0.6 : 0.9), kh: items.some(i => i.rect) ? f * 0.6 : st.tick * 0.12 }) : null;
    const lineItem = (c, l, dash) => ({ label: l, color: c, line: true, dash });
    const yLab = (yt, yb, t) => { if (t !== '') P.yTitle(s, st.lab * 0.9, (yt + yb) / 2, t, st, pal); };
    // ---- the derivation rows
    const bandMark = o.eqBandMark || 'H3K27ac';
    // bands overlapping the (masked) viewpoint are left out: there the 4C says nothing, and the promoter's own acetylation would draw the eye
    const BANDS = o.__deriv && o.eqBands !== false ? RC.acBands(bandMark, x0, x1, num(o.eqBandQ, 0.9)).filter(([a, b]) => o.eqBandVP || !(a <= VP + 1500 && b >= VP - 1500)) : [];
    const bandCol = o.eqBandColor || (o.chipColors && o.chipColors[bandMark]) || '#f7ca26';
    const bandRects = (g, yt, yb) => BANDS.forEach(([a, b]) => { const xa = x(Math.max(a, x0)), xb = x(Math.min(b, x1)); if (xb <= xa) return;
      S('rect', { x: xa.toFixed(2), y: yt.toFixed(2), width: Math.max(0.6, xb - xa).toFixed(2), height: Math.max(0, yb - yt).toFixed(2), fill: bandCol, 'fill-opacity': num(o.eqBandAlpha, 0.22) }, g); });
    // rows 1 and 3 share one scale (both are contacts per 1000), so a bump that is divided out visibly disappears
    const eqRange = (() => { let hi = 0; for (let i = 0; i < NB; i++) { if (!inX(i) || Math.abs(mid(i) - VP) <= 15000) continue;
      ['A', 'd4', 'base'].forEach(k => { const v = tval(k, i); if (fin(v) && v > hi) hi = v; }); } return num(o.eqMax, hi * 1.05 || 1); })();
    // o.eqLog: the two contact rows on one log10 axis (from the lowest value more than 15 kb from the viewpoint, or o.eqMin);
    // o.eqOELog: the O/E row on a log2 axis, symmetric around 1
    const eqOELog = o.eqOELog === true;
    // the differential 4C row shares the control row's axis unless it has a scale or a limit of its own (o.eq3Scale, o.eq3Min, o.eq3Max)
    const isSet = v => v != null && v !== '' && fin(+v);
    const eq3Own = !!o.eq3Scale || isSet(o.eq3Min) || isSet(o.eq3Max);
    const rowAxis = el => {
      const mine = el === 'eq3' && eq3Own, log = mine && o.eq3Scale ? o.eq3Scale === 'log' : o.eqLog === true;
      const mn = mine ? o.eq3Min : o.eqMin, mx = mine ? o.eq3Max : o.eqMax, keys = !eq3Own ? ['A', 'd4', 'base'] : el === 'eq3' ? ['d4', 'base'] : ['A', 'base'];
      let lo = Infinity, hi = -Infinity;
      for (let i = 0; i < NB; i++) { if (!inX(i) || Math.abs(mid(i) - VP) <= 15000) continue;
        keys.forEach(k => { const v = tval(k, i); if (fin(v) && (!log || v > 0)) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }); }
      if (!fin(lo)) { lo = log ? 0.01 : 0; hi = 1; }
      if (!log) { const b = isSet(mn) ? +mn : 0, t = isSet(mx) ? +mx : hi * 1.05 || 1; return { log, d: t > b ? [b, t] : [0, hi * 1.05 || 1] }; }
      const L0 = Math.log10(lo), L1 = Math.log10(hi), pd = (L1 - L0) * 0.05 || 0.1;
      const t = isSet(mx) && +mx > 0 ? Math.log10(+mx) : L1 + pd, b = isSet(mn) && +mn > 0 ? Math.log10(+mn) : L0 - pd;
      return { log, d: t > b ? [b, t] : [L0 - pd, L1 + pd] }; };
    const oeLogRange = (() => { let a = 0; for (let i = 0; i < NB; i++) { if (!inX(i)) continue; const v = tval('oeB', i); if (fin(v) && v > 0) a = Math.max(a, Math.abs(Math.log2(v))); }
      const top = o.eqOEMax != null && o.eqOEMax !== '' && +o.eqOEMax > 1 ? Math.log2(+o.eqOEMax) : Math.max(0.5, a * 1.05); return [-top, top]; })();
    const L10 = v => (v > 0 ? Math.log10(v) : NaN), L2 = v => (v > 0 ? Math.log2(v) : NaN);
    const oeRange = (() => { let hi = 0; for (let i = 0; i < NB; i++) { if (!inX(i)) continue; const v = tval('oeB', i); if (fin(v) && v > hi) hi = v; } return num(o.eqOEMax, Math.max(1.2, hi * 1.05)); })();
    const resCol = o.eqResColor || '#380156', baseCol = o.baseColor || '#8a8a8a';
    let yCur = top0; const regions = [];
    els.forEach(el => {
      const h = hOf(el), yt = yCur, yb = yCur + h;
      curPos = pos[el] = { yt, yb, top: yt }; curEl = el;
      regions.push({ key: el === 'axis' ? 'axes' : el === 'hop' ? (o.__deriv ? 'rcmcd:hop' : 'rcmc:hop') : el.startsWith('chip:') ? (o.__deriv ? 'rcmcd:bands' : 'rcmc:chip') : SINGLES.includes(el) ? 'rcmc:single' : EQ.includes(el) ? 'rcmcd:rows' : 'rcmc:' + el, y0: yt, y1: yb + gap(el) });
      if (el.startsWith('chip:')) drawChip(el.slice(5), yt, yb);
      else if (el === 'note') drawNote(yt);
      else if (EQ.includes(el)) { drawEq(el, yt, yb); if ((el === 'eq1' || el === 'eq2') && o.operators !== false) drawOp(el === 'eq1' ? '÷' : '=', yb, gap(el)); }
      else if (SINGLES.includes(el)) drawSingle(el, yt, yb);
      else if (el === 'hop') drawHop(yt, yb);
      else ({ genes: drawGenes, prof: drawProf, oe: drawOE, diff: drawDiff, dmod: drawDmod, cbs: drawCbs, axis: drawAxis })[el](yt, yb);
      yCur = yb + gap(el);
    });
    sharedRuns.forEach(run => yLab(pos[run[0]].top, pos[run[run.length - 1]].yb, o.sharedYlabText ? o.sharedYlabText : isP ? 'contact probability' : 'contacts / 1000'));
    chipRuns.forEach(run => yLab(pos[run[0]].top, pos[run[run.length - 1]].yb, o.chipYlab != null ? o.chipYlab : 'ChIP-seq'));
    if (o.trackNums && !o.__deriv) {                                   // numbers in the top right corner of the data tracks, top to bottom
      const nf = o.trackNumFmt || '({n})', n0 = Math.round(num(o.trackNumStart, 1)), fs = st.tick * num(o.trackNumSize, 1);
      els.filter(el => !['genes', 'axis', 'cbs', 'note'].includes(el) && !EQ.includes(el)).forEach((el, i) =>
        T(s, W - m.r - f * 0.4, pos[el].top + f * 0.15 + fs * 0.85, nf.replace('{n}', String(n0 + i)), { 'text-anchor': 'end', 'font-size': fs, fill: pal.ink }));
    }
    s.__regions = regions;
    return s;

    // a log10 axis: the richest of powers of ten / 1-3-10 / 1-2-5-10 whose labels fit the row's height
    function log2Axis(y) {                                           // a log2 axis labelled as fold (0.25, 0.5, 1, 2, 4)
      const lo = Math.min(...y.domain), hi = Math.max(...y.domain), tk = [], stp = hi - lo > 6 ? 2 : 1;
      for (let v = Math.ceil(lo / stp) * stp; v <= hi + 1e-9; v += stp) tk.push(v);
      P.axisY(s, y, m.l, pal, st, { ticks: Object.assign(tk, { step: 1 }), fmt: v => String(+Math.pow(2, v).toPrecision(2)), line: false });
    }
    // sci: powers of ten only, labelled 10⁻³ … 10⁰ (contact probabilities)
    function logAxis(y, sci) {
      const lo = Math.min(...y.domain), hi = Math.max(...y.domain), maxN = Math.max(2, Math.floor(Math.abs(y.range[0] - y.range[1]) / (st.tick * 1.7)));
      const set = ks => { const out = []; for (let e = Math.floor(lo); e <= Math.ceil(hi); e++) ks.forEach(k => { const v = e + Math.log10(k); if (v >= lo - 1e-9 && v <= hi + 1e-9) out.push(v); }); return out; };
      let tk = set([1]);
      if (!sci) [[1, 3], [1, 2, 5]].forEach(ks => { const c = set(ks); if (c.length <= maxN && c.length > tk.length && tk.length < 3) tk = c; });
      if (tk.length > maxN) tk = tk.filter((v, i) => i % Math.ceil(tk.length / maxN) === 0);
      P.axisY(s, y, m.l, pal, st, { ticks: Object.assign(tk, { step: 1 }), fmt: sci ? (v => P.fmtPow(v, 'sci')) : (v => String(+Math.pow(10, v).toPrecision(2))), line: false });
    }
    // the hopping screen's interpolated lines (hop.js, "Interpolated lines" of the hopping-screen panel), drawn by that panel itself on
    // this panel's x scale: same left margin, and its width chosen so its right edge meets this panel's frame. o.hop: its settings.
    function drawHop(yt, yb) {
      const HP = window.HOP;
      if (!HP || !HP.ok || !HP.locus) { T(s, (m.l + W - m.r) / 2, (yt + yb) / 2, 'hop_data.js is not loaded: no hopping screens', { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.muted }); return; }
      const h = yb - yt, Wh = W - m.r + f * 0.6;
      const ho = Object.assign({ screen: 'HP2396' }, o.hop || {}, { start: x0, end: x1, elements: ['interp'], interpHeight: h, label: null, title: null,
        style: o.style, xTicks: o.xTicks, rightLine: o.rightLine });
      let hs;
      try { hs = HP.locus(ho, Object.assign({}, ctx, { width: Wh })); } catch (e) { console.error(e); return; }
      const reg = (hs.__regions || []).find(r => r.key === 'hop:interp') || { y0: P.topOf(ho, st) };
      hs.removeAttribute('width'); hs.removeAttribute('height');
      hs.setAttribute('x', 0); hs.setAttribute('y', +yt.toFixed(2)); hs.setAttribute('width', +Wh.toFixed(2)); hs.setAttribute('height', +h.toFixed(2));
      hs.setAttribute('viewBox', `0 ${(+reg.y0).toFixed(2)} ${Wh.toFixed(2)} ${h.toFixed(2)}`);
      hs.setAttribute('overflow', 'hidden');
      hs.querySelectorAll('[data-drag]').forEach(e => e.removeAttribute('data-drag'));     // its legend stays where it is drawn
      delete hs.__regions;
      s.appendChild(hs);
      // the colour key and name of the line, as in the other rows (13 Nov 2026); two or more lines keep the legend of the hopping-screen panel
      const hLabs = HP.lineLabels ? HP.lineLabels(ho) : [], hCols = HP.lineColors ? HP.lineColors(ho) : [];
      if (o.hopKey !== false && keyOn('hop') && hLabs.length === 1 && !(ho.rna && ho.rnaTrack === 'interp')) {
        const top = yt + f * 0.15, kg = S('g', { 'data-drag': 'hopKey', transform: `translate(${(+o.hopKeyDx || 0).toFixed(1)},${(+o.hopKeyDy || 0).toFixed(1)})`, style: 'cursor:move' }, s);   // draggable, like the ChIP key
        S('rect', { x: m.l + f * 0.5, y: top + f * 0.15, width: f * 0.65, height: f * 0.65, fill: hCols[0] || '#000000' }, kg);
        T(kg, m.l + f * 1.35, top + f * 0.72, o.hopKeyText || hLabs[0], { 'font-size': st.tick * 0.85, fill: pal.ink });
      }
      curPos.top = yt;
      if (o.hopVp !== false) vpMark(S('g', { 'clip-path': clipOf(yt, yb) }, s), yt, yb);   // the 4C viewpoint, dashed, as in the other rows
    }

    function drawGenes(yt) {
      const g = S('g', { 'clip-path': clipOf(yt, yt + gtH) }, s), gcol = o.modelColor || pal.gene || '#0b1f7a', rh = (gtH - f * 0.2) / pack.rows;
      models.forEach((gn, i) => {
        const pl = pack.place[i], yy = yt + rh * (pl.row + 0.75);
        S('line', { x1: x(Math.max(gn.start, x0)), x2: x(Math.min(gn.end, x1)), y1: yy, y2: yy, stroke: gcol, 'stroke-width': 0.6 }, g);
        arr(gn.exons).forEach(e => S('rect', { x: x(e[0]), y: yy - f * 0.35, width: Math.max(0.8, x(e[1]) - x(e[0])), height: f * 0.7, fill: gcol }, g));
        if (pl.label) T(s, pl.lc, yy - f * 0.6, mLab(gn), { 'text-anchor': 'middle', 'font-size': mFs, fill: pal.ink, 'font-style': o.italicGenes ? 'italic' : null });
        else P.tip(S('rect', { x: x(Math.max(gn.start, x0)), y: yy - f * 0.4, width: Math.max(2, x(Math.min(gn.end, x1)) - x(Math.max(gn.start, x0))), height: f * 0.8, fill: 'transparent' }, g), gn.gene, []);
      });
    }
    // contacts per 1000 of A and B; the viewpoint bins carry no value (masked in the viewer)
    function drawProf(yt, yb) {
      const lg = legendTop([lineItem(cA, nA), lineItem(cB, nB)].concat(o.profBase ? [lineItem(o.baseColor || '#8a8a8a', nA + ' distance decay', '3 2')] : []), yt);
      const head = lg && lg.h ? lg.h + f * 0.3 : f * 0.3; curPos.top = yt + head;
      let hi = 0; for (let i = 0; i < NB; i++) if (inX(i) && Math.abs(mid(i) - VP) > 5000) ['A', 'B'].forEach(k => { const v = tval(k, i); if (fin(v) && v > hi) hi = v; });
      const y1 = num(LU('profMax'), hi * 1.05 || 1), y = P.lin(0, y1, yb, yt + head), g = S('g', { 'clip-path': clipOf(yt + head - 1, yb) }, s);
      vpMark(g, yt + head, yb);
      if (o.profBase) S('path', { d: path(i => tval('base', i), y), fill: 'none', stroke: o.baseColor || '#8a8a8a', 'stroke-width': 0.8 * st.lineW, 'stroke-dasharray': '3 2' }, g);
      [['B', cB], ['A', cA]].forEach(([k, c]) => P.tip(S('path', { d: path(i => tval(k, i), y, i => has(i, k)), fill: 'none', stroke: c, 'stroke-width': num(o.lineWidth, 1) * st.lineW, 'stroke-linejoin': 'round' }, g),
        (k === 'A' ? nA : nB) + ', contacts per 1000', [['viewpoint', 'chr6:' + VP.toLocaleString('en-US') + ' (' + M.vpWidth + ' bins, ' + M.vpMode + ')'], ['smoothing', M.smoothK + '-bin rolling ' + M.smoothMode], ['bins', RES + ' bp, ' + M.norm]]));
      frame(yt + head, yb); P.axisY(s, y, m.l, pal, st, { n: 3, line: false });
      yLab(yt + head, yb, o.profYlab != null ? o.profYlab : isP ? 'contact probability' : 'contacts / 1000');
    }
    function drawOE(yt, yb) {
      const lg = legendTop([lineItem(cA, nA + ' O/E'), lineItem(cB, nB + ' O/E')], yt), head = lg && lg.h ? lg.h + f * 0.3 : f * 0.3; curPos.top = yt + head;
      const logS = o.oeLog === true, F = v => (logS ? Math.log2(v) : v);
      let lo = logS ? Infinity : 0, hi = logS ? -Infinity : 0;
      for (let i = 0; i < NB; i++) if (inX(i)) ['oeA', 'oeB'].forEach(k => { const v = tval(k, i); if (fin(v) && v > 0) { lo = Math.min(lo, F(v)); hi = Math.max(hi, F(v)); } });
      if (logS) { const a = Math.max(Math.abs(lo), Math.abs(hi)); lo = -a; hi = a; }
      const yl = logS ? num(o.oeMin, lo) : 0, yh = num(o.oeMax, hi * (logS ? 1 : 1.05) || 1), y = P.lin(yl, yh > yl ? yh : yl + 1, yb, yt + head), g = S('g', { 'clip-path': clipOf(yt + head - 1, yb) }, s);
      vpMark(g, yt + head, yb);
      const one = F(1); if (one >= yl && one <= yh) S('line', { x1: m.l, x2: W - m.r, y1: y(one), y2: y(one), stroke: '#9a9a9a', 'stroke-width': 0.5, 'stroke-dasharray': '1 2' }, g);
      [['oeB', cB], ['oeA', cA]].forEach(([k, c]) => S('path', { d: path(i => { const v = tval(k, i); return v > 0 ? F(v) : NaN; }, y), fill: 'none', stroke: c, 'stroke-width': num(o.lineWidth, 1) * st.lineW, 'stroke-linejoin': 'round' }, g));
      frame(yt + head, yb); P.axisY(s, y, m.l, pal, st, { n: 3, line: false });
      yLab(yt + head, yb, o.oeYlab != null ? o.oeYlab : logS ? 'log2 O/E' : 'O/E');
    }
    // log2(A/B) on O/E (own expectation): filled in A's colour where A is higher, B's where B is
    function drawDiff(yt, yb) {
      const lg = legendTop([{ label: `${nA} higher`, color: cA, rect: true }, { label: `${nB} higher`, color: cB, rect: true }], yt), head = lg && lg.h ? lg.h + f * 0.3 : f * 0.3; curPos.top = yt + head;
      let a = 0; for (let i = 0; i < NB; i++) if (inX(i)) { const v = tval('l2d', i); if (fin(v)) a = Math.max(a, Math.abs(v)); }
      const mx = num(o.diffMax, a * 1.05 || 1), y = P.lin(-mx, mx, yb, yt + head), g = S('g', { 'clip-path': clipOf(yt + head - 1, yb) }, s), y0 = y(0);
      vpMark(g, yt + head, yb);
      const halfW = (x(x0 + RES) - x(x0)) / 2;
      for (let i = 0; i < NB; i++) { const v = tval('l2d', i); if (!inX(i) || !fin(v)) continue;
        const xa = x(mid(i)) - halfW, w = Math.max(0.3, halfW * 2 + 0.15), yy = y(v);
        S('rect', { x: xa.toFixed(2), y: Math.min(yy, y0).toFixed(2), width: w.toFixed(2), height: Math.abs(yy - y0).toFixed(2), fill: v > 0 ? cA : cB, 'fill-opacity': num(o.diffAlpha, 0.85) }, g); }
      S('line', { x1: m.l, x2: W - m.r, y1: y0, y2: y0, stroke: pal.axis, 'stroke-width': 0.5 }, g);
      frame(yt + head, yb); P.axisY(s, y, m.l, pal, st, { n: 3, line: false });
      yLab(yt + head, yb, o.diffYlab != null ? o.diffYlab : `log2 ${nA}/${nB}`);
    }
    // the differential 4C: A's distance decay reshaped by A/B (decay × 2^log2(A/B)), on a log axis, over the decay itself
    function drawDmod(yt, yb) {
      const items = [lineItem(o.dmodColor || '#333333', 'differential 4C')].concat(o.dmodRef !== false ? [lineItem(o.baseColor || '#8a8a8a', `${nA} distance decay`, '3 2')] : []);
      const lg = legendTop(items, yt), head = lg && lg.h ? lg.h + f * 0.3 : f * 0.3; curPos.top = yt + head;
      const logS = o.dmodScale !== 'lin', F = v => (logS ? Math.log10(v) : v);
      let lo = Infinity, hi = -Infinity;
      for (let i = 0; i < NB; i++) if (inX(i)) ['d4', 'base'].forEach(k => { const v = tval(k, i); if (fin(v) && v > 0) { lo = Math.min(lo, F(v)); hi = Math.max(hi, F(v)); } });
      if (!fin(lo)) { lo = 0; hi = 1; }
      // a set limit counts when it can be drawn: on the log scale only above 0 (log 0 is −∞), otherwise automatic
      const lim = v => { if (v == null || v === '' || !fin(+v)) return null; if (logS && !(+v > 0)) return null; return F(+v); };
      let yh = lim(LU('dmodMax')), yl = lim(LU('dmodMin'));
      if (yh == null) yh = hi + (hi - lo) * 0.05; if (yl == null) yl = lo - (hi - lo) * 0.05;
      if (!(yh > yl)) { yl = lo - (hi - lo) * 0.05; yh = hi + (hi - lo) * 0.05; }
      const y = P.lin(yl, yh > yl ? yh : yl + 1, yb, yt + head), g = S('g', { 'clip-path': clipOf(yt + head - 1, yb) }, s);
      vpMark(g, yt + head, yb);
      if (o.dmodFill !== false) {                                    // between the decay and the differential: A's colour above, B's below
        for (let i = 0; i < NB - 1; i++) { const a = tval('d4', i), b = tval('base', i); if (!inX(i) || !(a > 0) || !(b > 0)) continue;
          const xa = x(TRK.start[i]), w = Math.max(0.3, x(TRK.start[i] + RES) - xa + 0.15);
          S('rect', { x: xa.toFixed(2), y: Math.min(y(F(a)), y(F(b))).toFixed(2), width: w.toFixed(2), height: Math.abs(y(F(a)) - y(F(b))).toFixed(2), fill: a > b ? cA : cB, 'fill-opacity': num(o.dmodAlpha, 0.35) }, g); }
      }
      if (o.dmodRef !== false) S('path', { d: path(i => { const v = tval('base', i); return v > 0 ? F(v) : NaN; }, y), fill: 'none', stroke: o.baseColor || '#8a8a8a', 'stroke-width': 0.8 * st.lineW, 'stroke-dasharray': '3 2' }, g);
      P.tip(S('path', { d: path(i => { const v = tval('d4', i); return v > 0 ? F(v) : NaN; }, y), fill: 'none', stroke: o.dmodColor || '#333333', 'stroke-width': num(o.lineWidth, 1) * st.lineW, 'stroke-linejoin': 'round' }, g),
        'Differential 4C', [['built as', `${nA}'s distance decay × 2^log2(${nA}/${nB})`], ['A / B', 'on O/E, each with its own expectation'], ['above the decay', `relatively more contact in ${nA}`]]);
      frame(yt + head, yb);
      if (logS) { if (isP) logAxis(y, true); else { const tk = P.logTicks(y.domain[0], y.domain[1]); P.axisY(s, y, m.l, pal, st, { ticks: Object.assign(tk, { step: 1 }), fmt: v => String(+Math.pow(10, v).toPrecision(2)), line: false }); } }
      else P.axisY(s, y, m.l, pal, st, { n: 3, line: false });
      yLab(yt + head, yb, o.dmodYlab != null ? o.dmodYlab : 'differential 4C');
    }
    // CTCF motifs: a triangle per motif pointing along its strand (as the hopping plots)
    function drawCbs(yt, yb) {
      const g = S('g', { 'clip-path': clipOf(yt, yb) }, s), cy = (yt + yb) / 2, len = f * 0.62 * (o.cbsSize || 1), half = len * 0.52, mp = LOC().motifs;
      if (o.cbsLabel) T(s, m.l - f * 0.5, cy + st.tick * 0.35, o.cbsLabel, { 'text-anchor': 'end', 'font-size': st.tick * 0.9, fill: pal.ink });
      if (!mp) return;
      for (let i = 0; i < mp.pos.length; i++) {
        if (mp.pos[i] < x0 || mp.pos[i] > x1) continue;
        const dir = mp.strand[i] === '+' ? 1 : -1, px = x(mp.pos[i]);
        P.tip(S('path', { d: `M${px - dir * len / 2},${cy - half}L${px - dir * len / 2},${cy + half}L${px + dir * len / 2},${cy}Z`, fill: o.cbsColor || '#3d3d3d' }, g),
          'CTCF motif', [['position', mp.pos[i].toLocaleString('en-US')], ['strand', mp.strand[i]], ['score', mp.score ? mp.score[i] : '']]);
      }
    }
    // ChIP-seq (Signac BigwigTrack look, as the hopping plots): an area from 0 to the window maximum, ticks at 0 and 0.8 × max
    function drawEq(el, yt, yb) {
      const top = yt + f * 0.15, g = S('g', { 'clip-path': clipOf(top - 1, yb) }, s);
      bandRects(g, top, yb); vpMark(g, top, yb);
      let y, title, sub, items = [], eqRowLog = false;
      if (el === 'eq2') {
        y = eqOELog ? P.lin(oeLogRange[0], oeLogRange[1], yb, top) : P.lin(0, oeRange, yb, top);
        const one = y(eqOELog ? 0 : 1);
        S('line', { x1: m.l, x2: W - m.r, y1: one, y2: one, stroke: '#7a7a7a', 'stroke-width': 0.6, 'stroke-dasharray': '2 2' }, g);
        const d = path(i => (eqOELog ? L2(tval('oeB', i)) : tval('oeB', i)), y, i => has(i, 'B'));
        if (d && o.eqFill !== false) {                                  // shaded where contact exceeds distance alone (O/E > 1)
          const cid = 'q' + Math.random().toString(36).slice(2, 8); S('rect', { x: m.l, y: top, width: W - m.l - m.r, height: Math.max(0, one - top) }, S('clipPath', { id: cid }, defs));
          const ga = S('g', { 'clip-path': `url(#${cid})` }, g);
          d.split('M').filter(Boolean).forEach(run => { const q = run.split('L'); if (q.length < 2) return;
            S('path', { d: `M${q[0].split(',')[0]},${one}L${run}L${q[q.length - 1].split(',')[0]},${one}Z`, fill: cB, 'fill-opacity': num(o.eqAlpha, 0.3), stroke: 'none' }, ga); });
        }
        P.tip(S('path', { d, fill: 'none', stroke: cB, 'stroke-width': num(o.lineWidth, 1) * st.lineW, 'stroke-linejoin': 'round' }, g), `${nB}, observed / expected`,
          [['what it is', `${nB} contacts ÷ their own distance decay`], ['above 1', 'more contact than distance alone predicts, without cohesin']]);
        title = `${nB}, observed / expected`; sub = 'contact that remains without cohesin';
        if (BANDS.length) items.push({ label: `${bandMark} peaks`, color: bandCol, rect: true, alpha: Math.min(1, num(o.eqBandAlpha, 0.22) * 2) });
      } else {
        const ax = rowAxis(el); eqRowLog = ax.log;
        y = P.lin(ax.d[0], ax.d[1], yb, top);
        const FV = ax.log ? L10 : (v => v);
        if (o.eqDecay !== false) { S('path', { d: path(i => FV(tval('base', i)), y), fill: 'none', stroke: baseCol, 'stroke-width': 0.8 * st.lineW, 'stroke-dasharray': '3 2' }, g);
          if (el === 'eq1') items.push(lineItem(baseCol, 'distance decay', '3 2')); }        // keyed once, in the top row
        if (el === 'eq1') {
          const d = path(i => FV(tval('A', i)), y, i => has(i, 'A'));
          if (d && o.eqFill !== false) d.split('M').filter(Boolean).forEach(run => { const q = run.split('L'); if (q.length < 2) return;
            S('path', { d: `M${q[0].split(',')[0]},${yb}L${run}L${q[q.length - 1].split(',')[0]},${yb}Z`, fill: cA, 'fill-opacity': num(o.eqAlpha, 0.3) * 0.6, stroke: 'none' }, g); });
          P.tip(S('path', { d, fill: 'none', stroke: cA, 'stroke-width': num(o.lineWidth, 1) * st.lineW, 'stroke-linejoin': 'round' }, g), `${nA} contacts`, [['unit', 'contacts per 1000']]);
          title = `${nA} contacts`; sub = 'as measured';
        } else {
          if (o.eqFill !== false) for (let i = 0; i < NB - 1; i++) { const a = tval('d4', i), b = tval('base', i); if (!inX(i) || !(a > 0) || !(b > 0)) continue;
            const xa = x(TRK.start[i]), w = Math.max(0.3, x(TRK.start[i] + RES) - xa + 0.15);
            S('rect', { x: xa.toFixed(2), y: Math.min(y(FV(a)), y(FV(b))).toFixed(2), width: w.toFixed(2), height: Math.abs(y(FV(a)) - y(FV(b))).toFixed(2), fill: a > b ? cA : cB, 'fill-opacity': num(o.eqAlpha, 0.3) * 0.8 }, g); }
          P.tip(S('path', { d: path(i => FV(tval('d4', i)), y), fill: 'none', stroke: resCol, 'stroke-width': num(o.lineWidth, 1) * 1.2 * st.lineW, 'stroke-linejoin': 'round' }, g), 'Differential 4C',
            [['made as', `${nA} contacts ÷ ${nB} O/E`], ['equivalently', `distance decay × ${nA} O/E ÷ ${nB} O/E`]]);
          title = 'Differential 4C'; sub = 'the decay, reshaped by cohesin';
          if (o.eqFill !== false) items.push({ label: 'lost without cohesin', color: cA, rect: true, alpha: 0.5 }, { label: 'gained without cohesin', color: cB, rect: true, alpha: 0.5 });
        }
      }
      if (o.legend !== false && items.length) legendTop(items, yt);
      S('line', { x1: m.l, x2: m.l, y1: top, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      S('line', { x1: m.l, x2: W - m.r, y1: yb, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (o.rightLine !== false) S('line', { x1: W - m.r, x2: W - m.r, y1: top, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (el === 'eq2' && eqOELog) log2Axis(y);
      else if (el !== 'eq2' && eqRowLog) logAxis(y);
      else P.axisY(s, y, m.l, pal, st, { n: el === 'eq2' ? 2 : 3, line: false });
      if (o.eqTitles !== false) {
        const fs = st.tick * 0.9, tx = m.l + f * 0.45, ty = top + fs * 1.05, tW = P.textW(title, fs) * 1.1, sW = P.textW(sub, fs * 0.92);
        // the explanation goes on its own line under the title when the row's key would not fit beside both
        const legW = o.legend !== false && keyOn(curEl) ? items.reduce((a2, it) => a2 + P.textW(it.label, st.tick * 0.8) + f * 2.2, 0) : 0;
        const below = o.eqSubtitles !== false && (tx + tW + f * 0.6 + sW + f * 1.2 + legW > W - m.r - f * 0.3);
        T(s, tx, ty, title, { 'font-size': fs, fill: pal.ink, 'font-weight': 600 });
        if (o.eqSubtitles !== false) T(s, below ? tx : tx + tW + f * 0.6, below ? ty + fs * 1.2 : ty, sub, { 'font-size': fs * 0.92, fill: pal.ink2 });
      }
      yLab(top, yb, el === 'eq2' ? (o.eqOEYlab != null ? o.eqOEYlab : 'O/E') : (o.eqYlab != null ? o.eqYlab : 'per 1000'));
    }
    // the operator between two rows, in the margin where the y-titles sit, so the rows read as one equation
    function drawOp(sym, yb, gp) {
      const fs = st.lab * num(o.opScale, 1.9), xc = o.opPos === 'centre' ? (m.l + W - m.r) / 2 : Math.max(fs * 0.45, m.l * 0.5);
      T(s, xc, yb + gp / 2 + fs * 0.34, sym, { 'text-anchor': 'middle', 'font-size': fs, fill: pal.ink, 'font-weight': 600 });
    }
    function drawNote(yt) {
      T(s, m.l, yt + st.annot * 1.5, o.eqNoteText || `Equivalent to: distance decay × (${nA} O/E ÷ ${nB} O/E); the decay cancels.`, { 'font-size': st.annot * 1.05, fill: pal.ink2 });
    }
    function drawChip(ck, yt0, yb) {
      const yt = yt0 + 2, bins = o.chipSource === 'bins', pts = []; curPos.top = yt;
      if (bins) { const c = (LOC().chip || {})[ck]; if (c) for (let j = 0; j < c.bin.length; j++) { const xx = c.bin[j] + 250; if (xx >= x0 && xx <= x1) pts.push([xx, c.v[j]]); } }
      else { const v = HCH()[ck], mc = (window.HOP_DATA && window.HOP_DATA.meta.chip) || { start: 122500000, step: 100 };
        if (v) v.forEach((q, i) => { const xx = mc.start + i * mc.step; if (xx >= x0 && xx <= x1) pts.push([xx, q]); }); }
      let vmax = 0; pts.forEach(q => { if (q[1] > vmax) vmax = q[1]; });
      const y = P.lin(0, vmax || 1, yb, yt), col = (o.chipColors && o.chipColors[ck]) || (o.__deriv && ck === bandMark ? bandCol : null) || (ctx.chipColor ? ctx.chipColor(ck) : '#444444');
      const g = S('g', { 'clip-path': clipOf(yt, yb) }, s);
      if (o.__deriv) bandRects(g, yt, yb);
      if (pts.length) {
        if (bins) { let d = ''; pts.forEach(q => { if (q[1] > 0) d += `M${x(q[0]).toFixed(2)},${yb}V${y(q[1]).toFixed(2)}`; });
          S('path', { d, stroke: col, 'stroke-width': Math.max(0.5, x(x0 + 500) - x(x0)), fill: 'none' }, g); }
        else S('path', { d: `M${x(pts[0][0]).toFixed(2)},${yb}L` + pts.map(q => `${x(q[0]).toFixed(2)},${y(Math.max(0, q[1])).toFixed(2)}`).join('L') + `L${x(pts[pts.length - 1][0]).toFixed(2)},${yb}Z`, fill: col, stroke: 'none' }, g);
      }
      if (o.vpChip && o.vpLine !== false) vpMark(g, yt, yb);
      S('line', { x1: m.l, x2: m.l, y1: yt, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      S('line', { x1: m.l, x2: W - m.r, y1: yb, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (o.rightLine !== false) S('line', { x1: W - m.r, x2: W - m.r, y1: yt, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      const lab = Math.round(vmax * 0.8);
      [[0, true], [vmax * 0.8, true], [vmax * 0.4, false]].forEach(([t, major]) => {
        S('line', { x1: m.l - st.tickLen * (major ? 1 : 0.6), x2: m.l, y1: y(t), y2: y(t), stroke: pal.axis, 'stroke-width': st.axisW }, s);
        if (major) T(s, m.l - st.tickLen - 2, y(t) + st.tick * 0.3, t ? String(lab) : '0', { 'text-anchor': 'end', 'font-size': st.tick * 0.85, fill: pal.ink2 });
      });
      if (o.chipKeys !== false && keyOn('chip:' + ck)) {
        S('rect', { x: m.l + f * 0.5, y: yt + f * 0.15, width: f * 0.65, height: f * 0.65, fill: col }, s);
        T(s, m.l + f * 1.35, yt + f * 0.72, (o.chipNames || {})[ck] || (ctx.chipLabel ? ctx.chipLabel(ck) : ck), { 'font-size': st.tick * 0.85, fill: pal.ink });
      }
      P.tip(g, ck + ' ChIP-seq', [['window maximum', f2(vmax)], ['data', bins ? '500-bp bins' : '500-bp rolling mean, every 100 bp (122.5–122.9 Mb)'], ['source', ((LOC().chip_meta || {})[ck]) || ck]]);
    }
    // one series on its own row. Its y settings are those of its kind (contacts: profMax; O/E: oeLog / oeMin / oeMax; differential 4C:
    // dmodScale / dmodMin / dmodMax); with o.singleShared (default) every single track of one kind shares one range, so rows compare
    function drawSingle(el, yt, yb) {
      const D = { profA: { k: 'A', kind: 'prof', name: nA + ' contacts', col: cA }, profB: { k: 'B', kind: 'prof', name: nB + ' contacts', col: cB },
        decay: { k: 'base', kind: 'prof', name: nA + ' distance decay', col: o.baseColor || '#8a8a8a' },
        oeA: { k: 'oeA', kind: 'oe', name: nA + ' O/E', col: cA }, oeB: { k: 'oeB', kind: 'oe', name: nB + ' O/E', col: cB },
        d4only: { k: 'd4', kind: 'dmod', name: 'differential 4C', col: o.dmodColor || '#333333' } }[el];
      const col = (o.singleColors || {})[el] || D.col, name = (o.singleNames || {})[el] || D.name;
      // contacts (A, B, the decay): o.singleLog puts them on a log10 axis, so the far contacts are not squashed against the floor.
      // o.singleY[el]: this row's own scale ('lin' | 'log') and limits, over those of its kind
      const own = (o.singleY || {})[el] || {}, ownSet = v => v != null && v !== '' && fin(+v);
      const logS = own.scale === 'log' ? true : own.scale === 'lin' ? false : D.kind === 'oe' ? o.oeLog === true : D.kind === 'dmod' ? o.dmodScale !== 'lin' : o.singleLog === true;
      const FT = v => (D.kind === 'oe' && logS ? (v > 0 ? Math.log2(v) : NaN) : (D.kind === 'dmod' || D.kind === 'prof') && logS ? (v > 0 ? Math.log10(v) : NaN) : v);
      const keysOf = o.singleShared !== false && !own.scale ? els.filter(e => SINGLES.includes(e)).map(e => ({ profA: 'A', profB: 'B', decay: 'base', oeA: 'oeA', oeB: 'oeB', d4only: 'd4' })[e])
        .filter((k2, i, a) => a.indexOf(k2) === i && ({ A: 'prof', B: 'prof', base: 'prof', oeA: 'oe', oeB: 'oe', d4: 'dmod' })[k2] === D.kind) : [D.k];
      let lo = Infinity, hi = -Infinity;
      for (let i = 0; i < NB; i++) { if (!inX(i) || (D.kind === 'prof' && Math.abs(mid(i) - VP) <= 5000)) continue;
        keysOf.forEach(k2 => { const v = FT(tval(k2, i)); if (fin(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }); }
      if (!fin(lo)) { lo = 0; hi = 1; }
      const lim = (v, fb) => { if (v == null || v === '' || !fin(+v)) return fb; if (logS && !(+v > 0)) return fb; const t = FT(+v); return fin(t) ? t : fb; };
      let y0v, y1v;
      if (D.kind === 'prof' && logS) { const pd = (hi - lo) * 0.05; y0v = lim(LU('singleLogMin'), lo - pd); y1v = lim(LU('profMax'), hi + pd); }
      else if (D.kind === 'prof') { y0v = 0; y1v = lim(LU('profMax'), hi * 1.05 || 1); }
      else if (D.kind === 'oe') { if (logS) { const a = Math.max(Math.abs(lo), Math.abs(hi)); y0v = lim(o.oeMin, -a); y1v = lim(o.oeMax, a); } else { y0v = lim(o.oeMin, 0); y1v = lim(o.oeMax, hi * 1.05 || 1); } }
      else { y0v = lim(LU('dmodMin'), lo - (hi - lo) * 0.05); y1v = lim(LU('dmodMax'), hi + (hi - lo) * 0.05); }
      const oMin = isP && D.kind !== 'oe' ? own.minP : own.min, oMax = isP && D.kind !== 'oe' ? own.maxP : own.max;    // a row's own limits, per unit too
      if (ownSet(oMin)) y0v = lim(oMin, y0v);
      if (ownSet(oMax)) y1v = lim(oMax, y1v);
      if (!(y1v > y0v)) { y0v = lo; y1v = hi > lo ? hi : lo + 1; }
      const top = yt + f * 0.15, y = P.lin(y0v, y1v, yb, top), g = S('g', { 'clip-path': clipOf(top - 1, yb) }, s); curPos.top = top;
      vpMark(g, top, yb);
      if (D.kind === 'oe') { const one = FT(1); if (one >= y0v && one <= y1v) S('line', { x1: m.l, x2: W - m.r, y1: y(one), y2: y(one), stroke: '#9a9a9a', 'stroke-width': 0.5, 'stroke-dasharray': '1 2' }, g); }
      const defd = i => (D.k === 'A' ? has(i, 'A') : D.k === 'B' ? has(i, 'B') : true);
      const d = path(i => FT(tval(D.k, i)), y, defd);
      if (d && o.singleFill !== false) {                                // a filled area down to the axis floor, run by run
        const base = y(!logS && (D.kind === 'prof' || D.kind === 'oe') ? Math.max(0, y0v) : y0v);
        d.split('M').filter(Boolean).forEach(run => { const q = run.split('L'); if (q.length < 2) return;
          const xa = q[0].split(',')[0], xb = q[q.length - 1].split(',')[0];
          S('path', { d: `M${xa},${base}L${run}L${xb},${base}Z`, fill: col, 'fill-opacity': num(o.singleAlpha, 0.35), stroke: 'none' }, g); });
      }
      P.tip(S('path', { d, fill: 'none', stroke: col, 'stroke-width': num(o.lineWidth, 1) * st.lineW, 'stroke-linejoin': 'round', 'stroke-dasharray': el === 'decay' && o.singleFill === false ? '3 2' : null }, g),
        name, [['track', RC.TRACK_NAMES[el]], ['y range', logS && D.kind !== 'oe' ? `${f2(Math.pow(10, y0v))} – ${f2(Math.pow(10, y1v))} (log10 axis)` : `${f2(y0v)} – ${f2(y1v)}${logS ? ' (log2)' : ''}`]]);
      S('line', { x1: m.l, x2: m.l, y1: top, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      S('line', { x1: m.l, x2: W - m.r, y1: yb, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (o.rightLine !== false) S('line', { x1: W - m.r, x2: W - m.r, y1: top, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if ((D.kind === 'dmod' || D.kind === 'prof') && logS) logAxis(y, isP);
      else if (D.kind === 'oe' && logS) log2Axis(y);
      else P.axisY(s, y, m.l, pal, st, { n: 2, line: false });
      if (o.singleKeys !== false && keyOn(el)) {
        S('rect', { x: m.l + f * 0.5, y: top + f * 0.15, width: f * 0.65, height: f * 0.65, fill: col }, s);
        T(s, m.l + f * 1.35, top + f * 0.72, name, { 'font-size': st.tick * 0.85, fill: pal.ink });
      }
      const yl = (o.singleYlabs || {})[el] != null ? o.singleYlabs[el] : o.singleYlab === false ? '' : D.kind === 'prof' ? (isP ? 'probability' : 'per 1000') : D.kind === 'oe' ? (logS ? 'log2 O/E' : 'O/E') : 'Δ4C';
      if (yl !== '' && !inShared.has(el)) yLab(top, yb, yl);          // adjacent rows of one unit share one title (drawn after the rows)
    }
    function drawAxis(yt) {
      P.axisX(s, x, yt, pal, st, { ticks: Object.assign(xBreaks.slice(), { step: 1 }), fmt: xFmt });
      T(s, (m.l + W - m.r) / 2, yt + st.tick * 1.6 + st.lab * 1.15, o.xlab || 'Genomic coordinates (chr6)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    }
  };

  // ------------------------------------------------------------------ rcmccmp: which contact set explains the response best
  // 'scores': one forest column per statistic (estimate and 95% paired block-bootstrap interval), then every pair's difference in the
  // headline statistic with its interval and P(A > B). 'resid': per entry, the response's rank residual after distance against the
  // entry's log2 O/E (both standardised), as the viewer's per-entry scatters.
  RC.cmpPanel = function (o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx, 'circle'), f = st.F, W = ctx.width;
    const C = compare(o);
    if (C.bad) return P.emptyPanel(W, 120, pal, f, 'Too few integrations with a value for every entry');
    return (o.view === 'resid' ? residView : scoresView)(o, ctx, st, C);
  };
  function scoresView(o, ctx, st, C) {
    const { pal } = ctx, f = st.F, W = ctx.width, E = C.E, nE = E.length;
    const cols = (arr(o.cmpStats).length ? arr(o.cmpStats) : ['rho', 'partial', 'oe']).filter(k => RC.STAT_NAME[k]);
    const head = o.stat && RC.STAT_NAME[o.stat] ? o.stat : (M.cmp.stat || 'partial');
    const pairs = []; if (o.pairs !== false) for (let i = 0; i < nE; i++) for (let j = i + 1; j < nE; j++) pairs.push([i, j]);
    const fs = st.tick, lab = e => e.label, labW = Math.max(...E.map(e => P.textW(lab(e), fs)), ...pairs.map(([i, j]) => P.textW(`${E[i].short || E[i].id} − ${E[j].short || E[j].id}`, fs))) + f * 0.8;
    const showVals = o.values != null ? !!o.values : cols.length === 1;
    const valW = showVals ? P.textW('−0.00 [−0.00, −0.00]', st.annot) + f * 0.6 : 0;
    const sh = e => e.short || e.id, pTxt = (i, j) => `P(${sh(E[i])} > ${sh(E[j])}) = 0.000`;
    const pW = pairs.length ? Math.max(...pairs.map(([i, j]) => P.textW(pTxt(i, j), st.annot))) + f * 0.8 : 0;
    const rowH = fs * num(o.rowScale, 1.55), top0 = P.topOf(o, st) + (o.title ? st.title * 1.2 : 0);
    const titleH = st.lab * 1.5, axH = st.tick * 1.5 + st.lab * 1.3;
    const blockA = titleH + nE * rowH + axH, blockB = pairs.length ? f * 0.8 + titleH + pairs.length * rowH + axH : 0;
    const foot = o.stats !== false ? st.annot * 1.25 * (W < 520 ? 4 : 3) + f * 0.3 : 0;
    const H = top0 + blockA + blockB + foot + f * 0.4;
    const s = P.svgRoot(W, H, pal); P.panelLabel(s, o.label, st, pal);
    if (o.title) T(s, (o.label ? st.letter * 1.4 : 0) + 2, top0 - st.title * 0.3, o.title, { 'font-size': st.title, fill: pal.ink });
    const x0 = labW, gapC = f * 1.2, colW = (W - x0 - f * 0.4 - (cols.length - 1) * gapC - valW * cols.length) / cols.length;
    // one range for every column: the intervals and 0
    let lo = 0, hi = 0; C.ci.forEach((c, k) => cols.forEach(sk => { [c[sk][0], c[sk][1], C.est[k][sk]].forEach(v => { if (fin(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }); }));
    const pad = (hi - lo) * 0.06 || 0.05; lo = num(o.xmin, lo - pad); hi = num(o.xmax, hi + pad);
    let y = top0;
    const forestCol = (cx, w, title, items, yTop, rng) => {
      const x = P.lin(rng[0], rng[1], cx, cx + w), y0 = yTop + titleH, y1 = y0 + items.length * rowH;
      T(s, cx + w / 2, yTop + st.lab * 0.95, title, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink, 'font-weight': 600 });
      if (rng[0] < 0 && rng[1] > 0) S('line', { x1: x(0), x2: x(0), y1: y0, y2: y1, stroke: pal.axis, 'stroke-width': 0.6, 'stroke-dasharray': '2 2' }, s);
      items.forEach((it, i) => { const cy = y0 + rowH * (i + 0.5);
        if (o.zebra !== false && i % 2 === 0) S('rect', { x: cx, y: cy - rowH / 2, width: w, height: rowH, fill: pal.ink, 'fill-opacity': 0.035 }, s);
        if (fin(it.lo) && fin(it.hi)) S('line', { x1: x(it.lo), x2: x(it.hi), y1: cy, y2: cy, stroke: it.color, 'stroke-width': 1.4 * st.lineW }, s);
        if (fin(it.v)) P.tip(P.mark(s, 'circle', x(it.v), cy, f * 0.32 * st.ptSize, it.color, Object.assign({}, st, { ptAlpha: 1 })), it.tipT, it.tipR);
        if (it.text) T(s, cx + w + f * 0.4, cy + st.annot * 0.35, it.text, { 'font-size': st.annot, fill: pal.ink2 }); });
      S('line', { x1: cx, x2: cx + w, y1: y1, y2: y1, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      P.axisX(s, x, y1, pal, st, { n: Math.max(2, Math.round(w / (f * 4.5))), line: false });
      return y1 + axH;
    };
    const ciTxt = (v, a, b) => `${f2(v)} [${f2(a)}, ${f2(b)}]`;
    // row labels
    E.forEach((e, i) => { const cy = y + titleH + rowH * (i + 0.5);
      T(s, x0 - f * 0.4, cy + fs * 0.35, lab(e), { 'text-anchor': 'end', 'font-size': fs, fill: e.color && o.colourLabels ? e.color : pal.ink }); });
    let yEnd = y;
    cols.forEach((sk, ci) => {
      const cx = x0 + ci * (colW + gapC + valW);
      yEnd = forestCol(cx, colW, RC.STAT_NAME[sk] + (sk === head && cols.length > 1 && o.markHead !== false ? ' ★' : ''), E.map((e, k) => ({ v: C.est[k][sk], lo: C.ci[k][sk][0], hi: C.ci[k][sk][1], color: e.color,
        text: showVals ? ciTxt(C.est[k][sk], C.ci[k][sk][0], C.ci[k][sk][1]) : null,
        tipT: e.label + ' · ' + RC.STAT_NAME[sk], tipR: [['estimate', f2(C.est[k][sk])], ['95% interval', `[${f2(C.ci[k][sk][0])}, ${f2(C.ci[k][sk][1])}]`], ['what', RC.STAT_LONG[sk]], ['n', String(C.n)]] })), y, [lo, hi]);
    });
    y = yEnd;
    if (pairs.length) {
      y += f * 0.8;
      const P2 = pairs.map(([i, j]) => Object.assign(C.pair(head, i, j), { i, j }));
      let a = 0; P2.forEach(q => [q.lo, q.hi, q.d].forEach(v => { if (fin(v)) a = Math.max(a, Math.abs(v)); })); a = num(o.diffRange, a * 1.08 || 0.1);
      P2.forEach((q, r) => { const cy = y + titleH + rowH * (r + 0.5);
        T(s, x0 - f * 0.4, cy + fs * 0.35, `${E[q.i].short || E[q.i].id} − ${E[q.j].short || E[q.j].id}`, { 'text-anchor': 'end', 'font-size': fs, fill: pal.ink }); });
      const wD = W - x0 - f * 0.4 - pW - (showVals ? valW : 0);
      forestCol(x0, wD, `Difference in ${RC.STAT_NAME[head]}`, P2.map(q => ({ v: q.d, lo: q.lo, hi: q.hi, color: pal.ink,
        text: (showVals ? ciTxt(q.d, q.lo, q.hi) + '   ' : '') + `P(${E[q.i].short || E[q.i].id} > ${E[q.j].short || E[q.j].id}) = ${q.pGt < 0.001 ? '<0.001' : q.pGt > 0.999 ? '>0.999' : q.pGt.toFixed(3)}`,
        tipT: `${E[q.i].label} − ${E[q.j].label}`, tipR: [['difference', f2(q.d)], ['95% interval', `[${f2(q.lo)}, ${f2(q.hi)}]`], ['P(first > second)', q.pGt.toFixed(3)], ['statistic', RC.STAT_LONG[head]]] })), y, [-a, a]);
    }
    if (o.stats !== false) P.statsBlock(s, [`${RC.SCREEN_NAME[C.screen] || C.screen}: the same ${C.n} integrations for every entry; 95% intervals from ${C.reps} paired block-bootstrap resamples (${C.nBlocks} blocks of ${C.block} kb, seed ${C.seed})`,
      'contact counts held fixed (no Poisson redraw: the export has no raw counts)'], st, pal, { x0: f * 0.2, x1: W - f * 0.2, y: H - foot }, { fs: st.annot, lh: 1.25, wrap: true });
    s.__regions = [{ key: 'rcmc:scores', y0: top0, y1: H }];
    return s;
  }
  // the viewer's per-entry scatter: rank residual of the response after a straight line on the distance ranks, against log2 O/E
  // (pseudocount: half the entry's smallest positive O/E), both standardised; r = Pearson of their ranks
  RC.residOf = function (C) {
    const n = C.n, ry = rank(C.y), rz = rank(C.z);
    const my = ry.reduce((a, b) => a + b, 0) / n, mz = rz.reduce((a, b) => a + b, 0) / n;
    let szz = 0, syz = 0; for (let i = 0; i < n; i++) { szz += (rz[i] - mz) ** 2; syz += (rz[i] - mz) * (ry[i] - my); }
    const beta = szz > 0 ? syz / szz : 0, res = Array.from(ry, (v, i) => v - my - beta * (rz[i] - mz));
    const msd = a => { const m = a.reduce((x, y) => x + y, 0) / a.length; return [m, Math.sqrt(a.reduce((x, y) => x + (y - m) ** 2, 0) / a.length) || 1]; };
    const [rm, rs] = msd(res), yr = res.map(v => (v - rm) / rs), ryr = rank(yr);
    const zs = C.OE.map(oe => { let mn = Infinity; for (const v of oe) if (v > 0 && v < mn) mn = v; const eps = fin(mn) ? mn / 2 : 1e-3;
      const l = Array.from(oe, v => Math.log2(Math.max(v, 0) + eps)), [m, sd] = msd(l); return l.map(v => (v - m) / sd); });
    return { yr, zs, r: zs.map(z => pear(rank(z), ryr)) };
  }
  function residView(o, ctx, st, C) {
    const { pal } = ctx, f = st.F, W = ctx.width, E = C.E, Rz = RC.residOf(C);
    const nc = Math.max(1, Math.min(E.length, num(o.cols, E.length))), nr = Math.ceil(E.length / nc);
    const top0 = P.topOf(o, st) + (o.title ? st.title * 1.2 : 0), cellH = num(o.cellHeight, 150), gapX = f * 0.8, gapY = f * 0.8;
    const ml = P.ml(st, st.tick * 2.6 + st.lab * 1.6), mb = st.tick * 1.6 + st.lab * 1.4, mt = st.lab * 1.6;
    const cw = (W - ml - (nc - 1) * gapX - f * 0.4) / nc, H = top0 + nr * (cellH + gapY) + f * 0.4;
    const s = P.svgRoot(W, H, pal); P.panelLabel(s, o.label, st, pal);
    if (o.title) T(s, (o.label ? st.letter * 1.4 : 0) + 2, top0 - st.title * 0.3, o.title, { 'font-size': st.title, fill: pal.ink });
    let xl = Infinity, xh = -Infinity, yl = Infinity, yh = -Infinity;
    Rz.zs.forEach(z => z.forEach(v => { xl = Math.min(xl, v); xh = Math.max(xh, v); })); Rz.yr.forEach(v => { yl = Math.min(yl, v); yh = Math.max(yh, v); });
    E.forEach((e, k) => {
      const ci = k % nc, ri = Math.floor(k / nc), cx = ml + ci * (cw + gapX), cy = top0 + ri * (cellH + gapY);
      const x = P.lin(xl - 0.2, xh + 0.2, cx, cx + cw), y = P.lin(yl - 0.2, yh + 0.2, cy + cellH - mb, cy + mt);
      T(s, cx + cw / 2, cy + st.lab * 1.05, P.textW(e.label, st.lab * 0.95) < cw ? e.label : (e.short || e.id), { 'text-anchor': 'middle', 'font-size': st.lab * 0.95, fill: pal.ink, 'font-weight': 600 });
      const g = S('g', null, s);
      S('line', { x1: x(xl - 0.2), x2: x(xh + 0.2), y1: y(0), y2: y(0), stroke: '#bdbdbd', 'stroke-width': 0.5 }, g);
      C.rows.forEach((q, i) => P.tip(P.mark(g, st.shape, x(Rz.zs[k][i]), y(Rz.yr[i]), f * 0.22 * st.ptSize, st.col(sideCol(o, q.r.side)), Object.assign({}, st, { ptAlpha: 0.6, ptStroke: false })),
        `${C.screen} · chr6:${q.r.pos.toLocaleString('en-US')}`, [['log2 MFI', f2(q.r.y)], ['rank residual (z)', f2(Rz.yr[i])], [e.label + ' log2 O/E (z)', f2(Rz.zs[k][i])]]));
      const fit = P.lsFit(Rz.zs[k], Rz.yr);
      if (fit && o.resLine !== false) S('path', { d: `M${x(xl - 0.2)},${y(fit.intercept + fit.slope * (xl - 0.2))}L${x(xh + 0.2)},${y(fit.intercept + fit.slope * (xh + 0.2))}`, stroke: e.color, 'stroke-width': 1.3 * st.lineW, fill: 'none' }, g);
      T(s, cx + f * 0.3, cy + mt + st.annot, `r = ${f2(Rz.r[k])}`, { 'font-size': st.annot, fill: pal.ink });
      S('line', { x1: cx, x2: cx, y1: cy + mt, y2: cy + cellH - mb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      P.axisX(s, x, cy + cellH - mb, pal, st, { n: 4 });
      if (ci === 0) { P.axisY(s, y, cx, pal, st, { n: 4, line: false }); P.yTitle(s, st.lab * 0.9, cy + (cellH - mb + mt) / 2, o.ylab || 'rank residual (z)', st, pal); }
      T(s, cx + cw / 2, cy + cellH - st.lab * 0.25, o.xlab || 'log2 O/E (z)', { 'text-anchor': 'middle', 'font-size': st.lab * 0.9, fill: pal.ink });
    });
    if (o.legend !== false) P.legendBlock(s, [{ label: SIDE.up, color: sideCol(o, 'up') }, { label: SIDE.down, color: sideCol(o, 'down') }], st, pal,
      { x0: ml, x1: W - f * 0.4, y: top0 - st.tick * 1.3 }, { dir: 'h', align: 'end' });
    s.__regions = [{ key: 'rcmc:resid', y0: top0, y1: H }];
    return s;
  }

  // ------------------------------------------------------------------ rcmc3d: two 4C quantities and the response, in 3D
  // The viewer's projection: box coordinates in [-1, 1], world = Rx(pitch) · Ry(yaw) · p, orthographic; far walls carry the grid.
  RC.panel3d = function (o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx, 'circle'), f = st.F, W = ctx.width, H = num(o.height, 320);
    const XA = xOf(o.x3 || 'oe:DMSO') || xOf('oe:DMSO'), ZA = xOf(o.z3 || 'oe:IAA') || xOf('oe:IAA');
    const sx = RC.scaleOf({ xs: o.xs3 }, XA), sz = RC.scaleOf({ xs: o.zs3 }, ZA), FX = v => (sx === 'log10' ? (v > 0 ? Math.log10(v) : NaN) : SCALES[sx].f(v)), FZ = v => (sz === 'log10' ? (v > 0 ? Math.log10(v) : NaN) : SCALES[sz].f(v));
    const screens = arr(o.screens).length ? arr(o.screens) : ['HP2396'], bySide = (o.colorBy || 'side') === 'side';
    const pts = [];
    screens.forEach((k, si) => rowsFor(o, k).forEach(r => { const a = FX(XA.get(r)), c = FZ(ZA.get(r)); if (fin(a) && fin(c)) pts.push({ r, X: a, Y: r.y, Z: c, si }); }));
    const s = P.svgRoot(W, H, pal); P.panelLabel(s, o.label, st, pal);
    if (!pts.length) { T(s, W / 2, H / 2, 'No integrations with both values', { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.muted }); return s; }
    const ext = k => { let lo = Infinity, hi = -Infinity; pts.forEach(p => { lo = Math.min(lo, p[k]); hi = Math.max(hi, p[k]); }); const pd = (hi - lo) * 0.04 || 0.5; return [lo - pd, hi + pd]; };
    const RX = ext('X'), RY = [num(o.ymin, ext('Y')[0]), num(o.ymax, ext('Y')[1])], RZ = ext('Z');
    const yaw = num(o.yaw, -0.65), pitch = Math.max(0, Math.min(Math.PI / 2, num(o.pitch, 0.42)));
    const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
    const top0 = P.topOf(o, st), sc = Math.min(W, H - top0) * 0.3 * num(o.zoom, 1), ox = W / 2 + num(o.panX, 0), oy = top0 + (H - top0) / 2 + num(o.panY, 0);
    const MM = [[cy, 0, sy], [sp * sy, cp, -sp * cy], [-cp * sy, sp, cp * cy]];
    const PR = (a, b, c) => { const wx = MM[0][0] * a + MM[0][2] * c, wy = MM[1][0] * a + MM[1][1] * b + MM[1][2] * c, wz = MM[2][0] * a + MM[2][1] * b + MM[2][2] * c; return [ox + wx * sc, oy - wy * sc, wz]; };
    const N = (v, r) => (v - r[0]) / (r[1] - r[0]) * 2 - 1, RR = [RX, RY, RZ];
    const faces = []; for (let a = 0; a < 3; a++) for (const sd of [-1, 1]) faces.push({ a, sd, far: MM[2][a] * sd < -1e-6 });
    const pt = (a, sd, u, v) => { const p = [0, 0, 0], oo = [0, 1, 2].filter(k => k !== a); p[a] = sd; p[oo[0]] = u; p[oo[1]] = v; return PR(...p); };
    const gg = S('g', null, s), line = (p, q, at) => S('line', Object.assign({ x1: p[0].toFixed(2), y1: p[1].toFixed(2), x2: q[0].toFixed(2), y2: q[1].toFixed(2) }, at), gg);
    if (o.grid3 !== false) faces.forEach(fc => { if (!fc.far) return; const oo = [0, 1, 2].filter(k => k !== fc.a);
      oo.forEach((ax, j) => P.ticks(RR[ax][0], RR[ax][1], 4).forEach(tv => { const u = N(tv, RR[ax]); if (u < -1 || u > 1) return;
        line(j === 0 ? pt(fc.a, fc.sd, u, -1) : pt(fc.a, fc.sd, -1, u), j === 0 ? pt(fc.a, fc.sd, u, 1) : pt(fc.a, fc.sd, 1, u), { stroke: '#e3e3e3', 'stroke-width': 0.5 }); })); });
    const edges = [];
    for (let a = 0; a < 3; a++) { const oo = [0, 1, 2].filter(k => k !== a);
      for (const s1 of [-1, 1]) for (const s2 of [-1, 1]) { const A = [0, 0, 0], B = [0, 0, 0]; A[a] = -1; B[a] = 1; A[oo[0]] = B[oo[0]] = s1; A[oo[1]] = B[oo[1]] = s2;
        const far = faces.some(fc => fc.far && ((fc.a === oo[0] && fc.sd === s1) || (fc.a === oo[1] && fc.sd === s2)));
        edges.push({ a, A, B, far, s1, s2, oo }); } }
    edges.forEach(e => line(PR(...e.A), PR(...e.B), { stroke: e.far ? '#9a9a9a' : '#bdbdbd', 'stroke-width': e.far ? 0.7 : 0.5, 'stroke-dasharray': e.far ? null : '3 3' }));
    // points, far first; nearer ones a little larger when asked
    const PP = pts.map(p => { const q = PR(N(p.X, RX), N(p.Y, RY), N(p.Z, RZ)); return Object.assign({ sx: q[0], sy: q[1], d: q[2] }, p); }).sort((a, b) => a.d - b.d);
    const dl = Math.min(...PP.map(p => p.d)), dh = Math.max(...PP.map(p => p.d));
    PP.forEach(p => { const k = p.r.screen, rr = f * 0.26 * st.ptSize * (o.depthSize !== false && dh > dl ? 0.7 + 0.6 * (p.d - dl) / (dh - dl) : 1);
      const col = bySide ? sideCol(o, p.r.side) : screenCol(o, k);
      P.tip(P.mark(gg, screens.length > 1 ? SHAPES[p.si % 4] : st.shape, p.sx, p.sy, rr, st.col(col), Object.assign({}, st, { ptAlpha: num(o.ptAlpha3, 0.85) })),
        `${k} · chr6:${p.r.pos.toLocaleString('en-US')}`, [['log2 MFI', f2(p.r.y)], [XA.short, (+XA.get(p.r)).toPrecision(3)], [ZA.short, (+ZA.get(p.r)).toPrecision(3)], ['side', SIDE[p.r.side]]]); });
    // axes: ticks and titles on the near edge lowest on the page (x, z) and the leftmost upright edge (y)
    const C0 = PR(0, 0, 0), titles = [o.xlab3 || (sx === 'log2p1' ? `log2(${XA.short} + 1)` : sx === 'log10' ? `log10 ${XA.short}` : XA.short), o.ylab3 || 'log2 MFI', o.zlab3 || (sz === 'log2p1' ? `log2(${ZA.short} + 1)` : sz === 'log10' ? `log10 ${ZA.short}` : ZA.short)];
    [0, 2, 1].forEach(a => {
      const cand = edges.filter(e => e.a === a), mid = e => { const p = PR(...e.A), q = PR(...e.B); return [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2, Math.hypot(q[0] - p[0], q[1] - p[1])]; };
      const e = a === 1 ? cand.slice().sort((u, v) => mid(u)[0] - mid(v)[0])[0] : cand.slice().sort((u, v) => mid(v)[1] - mid(u)[1])[0];
      if (mid(e)[2] < f * 2) return;                                     // seen end-on: no room for labels
      const pA = PR(...e.A), pB = PR(...e.B), mdl = [(pA[0] + pB[0]) / 2, (pA[1] + pB[1]) / 2];
      let dx = mdl[0] - C0[0], dy = mdl[1] - C0[1]; const dn = Math.hypot(dx, dy) || 1; dx /= dn; dy /= dn;
      P.ticks(RR[a][0], RR[a][1], 4).forEach(tv => { const u = N(tv, RR[a]); if (u < -1 || u > 1) return;
        const p = [0, 0, 0]; p[a] = u; p[e.oo[0]] = e.s1; p[e.oo[1]] = e.s2; const q = PR(...p);
        line(q, [q[0] + dx * st.tickLen, q[1] + dy * st.tickLen], { stroke: pal.axis, 'stroke-width': st.axisW });
        T(s, q[0] + dx * (st.tickLen + st.tick * 0.9), q[1] + dy * (st.tickLen + st.tick * 0.9) + st.tick * 0.33, String(+tv.toPrecision(3)), { 'text-anchor': Math.abs(dx) < 0.35 ? 'middle' : dx > 0 ? 'start' : 'end', 'font-size': st.tick * 0.9, fill: pal.ink2 }); });
      const off = st.tickLen + st.tick * 2.9 + st.lab * 0.5;
      if (a === 1) {                                                    // the response: its title above the upright edge it labels
        const tp = pA[1] < pB[1] ? pA : pB;
        T(s, Math.max(f * 0.3 + P.textW(titles[1], st.lab) / 2, tp[0]), Math.max(top0 + st.lab, tp[1] - st.lab * 0.7), titles[1], { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
        return;
      }
      { const tw = P.textW(titles[a], st.lab), an = Math.abs(dx) < 0.35 ? 'middle' : dx > 0 ? 'start' : 'end';
        let tx = mdl[0] + dx * off; const left = an === 'start' ? tx : an === 'end' ? tx - tw : tx - tw / 2;
        if (left < f * 0.3) tx += f * 0.3 - left; if (left + tw > W - f * 0.3) tx -= left + tw - (W - f * 0.3);
        T(s, tx, Math.min(H - f * 0.3, Math.max(top0 + st.lab, mdl[1] + dy * off + st.lab * 0.35)), titles[a], { 'text-anchor': an, 'font-size': st.lab, fill: pal.ink }); }
    });
    const leg = (bySide ? [{ label: SIDE.up, color: sideCol(o, 'up') }, { label: SIDE.down, color: sideCol(o, 'down') }] : [])
      .concat(screens.length > 1 ? screens.map((k, i) => ({ label: RC.SCREEN_NAME[k] || k, color: bySide ? '#777777' : screenCol(o, k), shape: SHAPES[i % 4] })) : []);
    if (o.legend !== false && leg.length) P.legendBlock(s, leg, st, pal, { x0: (o.label ? st.letter * 1.4 : 0) + f * 0.3, x1: W - f * 0.3, y: top0 }, { dir: 'v', align: 'start' });
    if (o.stats !== false) P.statsBlock(s, [`n = ${pts.length}`], st, pal, { x0: f * 0.3, x1: W - f * 0.3, y: top0 }, { fs: st.annot, align: 'end' });
    s.__regions = [{ key: 'rcmc:3d', y0: top0, y1: H }];
    return s;
  };
  RC.VIEWS3D = { home: { yaw: -0.65, pitch: 0.42 }, session: { yaw: M.d3.yaw, pitch: M.d3.pitch }, xy: { yaw: 0, pitch: 0 }, zy: { yaw: Math.PI / 2, pitch: 0 }, xz: { yaw: 0, pitch: Math.PI / 2 } };

  // ------------------------------------------------------------------ rcmcac: a ChIP-seq mark against a 4C quantity, bin by bin
  // One point per bin of the virtual 4C window (the 500-bp bins of the export, optionally pooled): the mark's signal in that bin against
  // one 4C quantity. Not the integrations - the locus itself. The pair view puts two quantities side by side, which is the panel behind
  // the claim that H3K27ac tracks the contact left after cohesin depletion but not the cohesin-dependent ratio: dividing by the depleted
  // O/E removes what acetylation explains. Every quantity uses the same bins (a bin counts only where all of them are defined), so the
  // correlations are directly comparable.
  const nmA = o => o.nameA || 'control', nmB = o => o.nameB || 'RAD21-depleted';
  const AC_Y = {
    oeB: { k: 'oeB', lab: o => `${nmB(o)} observed / expected`, short: o => `${nmB(o)} O/E`, pos: true, col: o => o.colorB || SET.IAA.color },
    oeA: { k: 'oeA', lab: o => `${nmA(o)} observed / expected`, short: o => `${nmA(o)} O/E`, pos: true, col: o => o.colorA || SET.DMSO.color },
    l2d: { k: 'l2d', lab: o => `log2 ${nmA(o)} / ${nmB(o)} (O/E)`, short: o => `log2 ${nmA(o)}/${nmB(o)} ratio`, signed: true, col: o => o.eqResColor || '#380156' },
    d4: { k: 'd4', lab: () => 'differential 4C (per 1000)', short: () => 'differential 4C', pos: true, col: o => o.eqResColor || '#380156' },
    A: { k: 'A', lab: o => `${nmA(o)} contacts (per 1000)`, short: o => `${nmA(o)} contacts`, pos: true, col: o => o.colorA || SET.DMSO.color },
    B: { k: 'B', lab: o => `${nmB(o)} contacts (per 1000)`, short: o => `${nmB(o)} contacts`, pos: true, col: o => o.colorB || SET.IAA.color },
    base: { k: 'base', lab: () => 'distance decay (per 1000)', short: () => 'distance decay', pos: true, col: () => '#8c8c8c' },
  };
  RC.AC_Y = AC_Y;
  RC.AC_Y_OPTS = [['oeB', 'observed / expected of the depleted condition'], ['oeA', 'observed / expected of the control'],
    ['l2d', 'log2 control / depleted (O/E) - the cohesin-dependent ratio'], ['d4', 'differential 4C'],
    ['A', 'contacts of the control'], ['B', 'contacts of the depleted condition'], ['base', 'distance decay']];
  const AC_XS = [['log2p1', 'log2(signal + 1)'], ['lin', 'linear'], ['log10', 'log10'], ['rank', 'rank']];
  RC.AC_XS = AC_XS;
  const ACC = new Map();                                               // the pooled bins, by every setting that changes them
  function acBins(o) {
    const x0 = num(o.start, M.from), x1 = num(o.end, M.to), mark = o.acMark || 'H3K27ac', how = o.acHow === 'bin' ? 'bin' : 's7';
    const w = Math.max(RES, Math.round(num(o.acBin, RES) / RES) * RES), gap = num(o.acVpExclude, 0) * 1000;
    const ck = [x0, x1, mark, how, w, gap].join('|'); if (ACC.has(ck)) return ACC.get(ck);
    const ch = chipXC(mark, how), KS = Object.keys(AC_Y);
    let out = [];
    if (ch) {
      const groups = new Map();
      for (let i = 0; i < NB; i++) {
        const b = TRK.start[i], mid = b + RES / 2;
        if (mid < x0 || mid > x1 || (gap && Math.abs(mid - VP) <= gap)) continue;
        const c = ch.at(b); if (!fin(c)) continue;
        if (!KS.every(k => fin(TRK[AC_Y[k].k][i]))) continue;           // the same bins for every quantity
        const g0 = Math.floor(b / w) * w;
        let g = groups.get(g0); if (!g) { g = { pos: g0 + w / 2, n: 0, c: 0, v: {} }; groups.set(g0, g); KS.forEach(k => { g.v[k] = 0; }); }
        g.n++; g.c += c; KS.forEach(k => { g.v[k] += TRK[AC_Y[k].k][i]; });
      }
      out = [...groups.values()].sort((a, b) => a.pos - b.pos).map(g => {
        const r = { pos: g.pos, n: g.n, chip: g.c / g.n, dist: Math.abs(g.pos - VP), side: g.pos < VP ? 'up' : 'down', v: {} };
        KS.forEach(k => { r.v[k] = g.v[k] / g.n; }); return r;
      });
    }
    ACC.set(ck, out); return out;
  }
  RC.acBins = acBins;
  // ρ, ρ | distance and Pearson r for one quantity over those bins
  RC.acStats = function (o, yk) {
    const B = acBins(o), c = B.map(b => b.chip), y = B.map(b => b.v[yk]), d = B.map(b => b.dist);
    if (B.length < 4) return { n: B.length };
    const rc = rank(Float64Array.from(c)), ry = rank(Float64Array.from(y)), rd = rank(Float64Array.from(d));
    const rho = pear(rc, ry), rcd = pear(rc, rd), ryd = pear(ry, rd), den = Math.sqrt((1 - rcd * rcd) * (1 - ryd * ryd));
    return { n: B.length, rho, p: pCor(rho, B.length), partial: den > 1e-12 ? (rho - rcd * ryd) / den : NaN, r: pear(Float64Array.from(c), Float64Array.from(y)) };
  };
  RC.acSpec = function (o, pal, yk) {
    const B = acBins(o), Y = AC_Y[yk] || AC_Y.oeB, mark = o.acMark || 'H3K27ac';
    const xsK = AC_XS.some(q => q[0] === o.acXs) ? o.acXs : 'log2p1', ylog = o.acYs === 'log10' && Y.pos;
    const w = Math.max(RES, Math.round(num(o.acBin, RES) / RES) * RES);
    const cb = ['none', 'side', 'dist'].includes(o.acColorBy) ? o.acColorBy : 'side';
    const base = o.acColor || Y.col(o);
    const rk = xsK === 'rank' ? rank(Float64Array.from(B.map(b => b.chip))) : null;
    const FX = (v, i) => (xsK === 'rank' ? rk[i] : xsK === 'log2p1' ? (v >= 0 ? Math.log2(v + 1) : NaN) : v);
    const dists = B.map(b => b.dist), dLo = Math.min(...dists), dHi = Math.max(...dists), stops = RC.chipStops(o);
    const pts = B.map((b, i) => ({
      x: FX(b.chip, i), y: b.v[yk], side: b.side, r: 0.8, alpha: num(o.acAlpha, 0.7),
      color: cb === 'side' ? sideCol(o, b.side) : cb === 'dist' ? rampAt(stops, dHi > dLo ? (b.dist - dLo) / (dHi - dLo) : 0.5) : base,
      tip: { title: `chr6:${Math.round(b.pos - w / 2).toLocaleString('en-US')}–${Math.round(b.pos + w / 2).toLocaleString('en-US')}`,
        rows: [[mark, b.chip.toPrecision(3)], [Y.short(o), (+b.v[yk]).toPrecision(3)], ['to the viewpoint', kb(b.dist)], ['500-bp bins pooled', String(b.n)]] },
    }));
    const S0 = RC.acStats(o, yk), cor = [], lines = [], n2 = v => v.toFixed(2).replace('-', '−');
    if (o.acStatRho !== false && fin(S0.rho)) cor.push(`ρ = ${n2(S0.rho)}${o.acStatP === true ? ` (p ${P.fmtP(S0.p)})` : ''}`);
    if (o.acStatPartial !== false && fin(S0.partial)) cor.push(`ρ | distance = ${n2(S0.partial)}`);
    if (o.acStatPearson === true && fin(S0.r)) cor.push(`r = ${n2(S0.r)}`);
    if (cor.length) lines.push(cor.join(', '));
    if (o.acStatN !== false) lines.push(`n = ${S0.n} bins of ${w >= 1000 ? w / 1000 + ' kb' : w + ' bp'}`);
    const curves = [];
    if (o.acLoess === true && pts.length > 8) {
      const gx = pts.map(p => p.x), gy = pts.map(p => (ylog ? (p.y > 0 ? Math.log10(p.y) : NaN) : p.y));
      const ok = gx.map((v, i) => fin(v) && fin(gy[i])), ax = gx.filter((_, i) => ok[i]), ay = gy.filter((_, i) => ok[i]);
      if (ax.length > 8) { const lo = Math.min(...ax), hi = Math.max(...ax), at = Array.from({ length: 60 }, (_, i) => lo + (hi - lo) * i / 59);
        const fy = loess(ax, ay, num(o.acSpan, 0.45), at);
        curves.push({ pts: at.map((v, i) => [v, ylog ? Math.pow(10, fy[i]) : fy[i]]).filter(q => fin(q[1])), color: o.acLoessColor || '#111111', width: 1.3 }); }
    }
    const legend = cb === 'side' ? [{ label: SIDE.up, color: sideCol(o, 'up') }, { label: SIDE.down, color: sideCol(o, 'down') }] : [];
    const xlab = (xsK === 'rank' ? `${mark} rank` : xsK === 'log2p1' ? `log2(${mark} + 1)` : mark)
      + (xsK === 'rank' ? '' : ` (${o.acHow === 'bin' ? '500-bp bins' : '7-bin rolling mean'}${w > RES ? `, pooled to ${w >= 1000 ? w / 1000 + ' kb' : w + ' bp'}` : ''})`);
    return {
      pts, legend, curves, xlab: xlab, ylab: Y.lab(o), xlog: xsK === 'log10', ylog,
      title: o.acTitle != null ? o.acTitle || null : `${mark} against the ${Y.short(o)}`, titleInline: o.acTitleInline === true,
      stats: lines, hlines: yk === 'l2d' ? [0] : [], empty: 'No bins with both values',
      colorbar: cb === 'dist' ? { stops, lo: dLo, hi: dHi, title: o.acKeyTitle || 'distance to the viewpoint (bp)', tr: 'lin', log: false } : null,
    };
  };
  RC.acPanel = function (o, ctx) {
    const yk1 = AC_Y[o.acY] ? o.acY : 'oeB', yk2 = AC_Y[o.acY2] ? o.acY2 : 'l2d';
    if (o.acPair !== true) { const sp = RC.acSpec(o, ctx.pal, yk1); return RC.colorbar(P.scatterPanel(o, ctx, sp), o, ctx, sp); }
    const W = ctx.width, H = num(o.height, 240), gap = ctx.font * num(o.acGap, 1.4), w = (W - gap) / 2;
    const s = P.svgRoot(W, H, ctx.pal), c2 = Object.assign({}, ctx, { width: w, compactY: false });
    [[yk1, 0, o.label], [yk2, w + gap, o.label2 || null]].forEach(([yk, dx, lab]) => {
      const oo = Object.assign({}, o, { label: lab, height: H });
      const sp = RC.acSpec(oo, ctx.pal, yk);
      const inner = RC.colorbar(P.scatterPanel(oo, c2, sp), oo, c2, sp);
      const g = S('g', dx ? { transform: `translate(${dx.toFixed(1)},0)` } : null, s);
      while (inner.firstChild) g.appendChild(inner.firstChild);
    });
    s.__regions = [{ key: 'rcmc:ac', y0: 0, y1: H }];
    return s;
  };

  // ------------------------------------------------------------------ settings (shown by inspector.js under Data / Plot elements)
  RC.TYPES = ['rcmctracks', 'rcmcderiv', 'rcmcdose', 'rcmcac', 'rcmccmp', 'rcmc3d'];
  RC.content = function (p, s, set, W) {
    const o = p.opts, t = (label, k, def, hint) => W.field(label, W.chk(o[k] != null ? o[k] : def, v => set(k, v === def ? null : v)), true, hint);
    const mb = (label, k, def) => W.field(label, W.num(((o[k] != null ? o[k] : def) / 1e6).toFixed(3), v => set(k, v == null ? null : Math.round(v * 1e6)), { step: 0.01 }), true);
    const optNum = (k, ph, a) => W.num(o[k], v => set(k, v), Object.assign({ placeholder: ph, title: ph, step: 'any' }, a || {}));
    const pair = (a, b) => { const r = W.el('div', 'row'); r.append(a, b); return r; };
    const scrOpts = RC.SCREENS.map(k => [k, RC.SCREEN_NAME[k] || k]);
    const setOpts = SETS.map(s0 => [s0.key, s0.label]);
    const bandMark0 = () => o.eqBandMark || 'H3K27ac';
    // a 4C quantity: kind, then set A (and B), or the set, ChIP mark, combination and ChIP smoothing
    const qPicker = (key, def, label, extra) => {
      const q = RC.parseX(o[key] || def), upd = ch => set(key, RC.buildX(Object.assign({}, q, ch)));
      const out = [W.field(label, W.sel([['dist', 'distance to the viewpoint'], ['c', 'contacts'], ['oe', 'observed / expected'], ['dec', 'distance decay'],
        ['d4', 'differential 4C, A vs B'], ['l2', 'log2 A / B (O/E)'], ['xc', 'O/E combined with ChIP-seq']]
        .concat(extra ? (RC.m4cOK() ? [['m', 'virtual 4C of Figure 1: Micro-C (Jusuf 2026) or RCMC WT (Goel 2023)']] : []).concat([['resp', 'sort-seq response (log2 MFI)'], ['n', 'integrations per bin (as Figure 1E)']]) : []), q.kind,
        v => upd(v === 'xc' ? { kind: v, a: q.kind === 'xc' ? q.a : 'WT' } : (v === 'd4' || v === 'l2') && q.a === q.b ? { kind: v, b: q.a === 'IAA' ? 'DMSO' : 'IAA' } : { kind: v })), false)];
      if (q.kind === 'dist') return out;
      if (q.kind === 'resp') return out.concat([W.el('p', 'hint', 'The log2 MFI of the integration (with bins: the median or mean of the integrations in the bin, set under Bins). 0 is the median outside the locus.')]);
      if (q.kind === 'n') return out.concat([
        W.field('Integrations counted', W.sel(Object.entries(RC.N_SETS).map(([k, v]) => [k, v[1]]), q.nset, v => upd({ nset: v })), false, 'As “Integrations” of Figure 1E: the −5SE pool, the −45SE pool, or both stacked (their total)'),
        W.el('p', 'hint', 'The integrations per bin of “Where the integrations landed” (Figure 1E), used as a 4C-like profile of its own. Its bins (size, anchor, window), smoothing and read filter are set below under “Integrations per bin”, ' +
          'separately from the bins of the points and from the screens of the response. An integration takes the count of the bin it sits in; with bins, a bin of the plot takes the mean of the count bins inside it.')]);
      if (q.kind === 'm') return out.concat([
        W.field('Dataset', W.sel(Object.entries(RC.M_SRC).map(([k, v]) => [k, v[0]]), q.src, v => upd({ src: v })), false),
        W.field('Value', W.sel(Object.entries(RC.M_VAL).map(([k, v]) => [k, v[0]]), q.val, v => upd({ val: v })), false,
          'Balanced: the ICE-balanced contacts × 1000 (the RCMC sets’ “per 1000” scale); O/E: over the distance decay of the same virtual 4C; read pairs: the raw counts'),
        W.el('p', 'hint', 'The virtual 4C of Figure 1E (Micro-C: Jusuf et al. 2026, GSE286495; RCMC: Goel et al. 2023, WT all-capture), from the viewpoint chosen under Viewpoint. Resolution, smoothing and the masked viewpoint bins are set under “Virtual 4C of Figure 1”.')]);
      const pairQ = q.kind === 'd4' || q.kind === 'l2';
      out.push(W.field(pairQ ? 'A' : 'RCMC set', W.sel(setOpts, q.a, v => upd(pairQ && v === q.b ? { a: v, b: q.a } : { a: v })), true));
      if (pairQ) out.push(W.field('B', W.sel(setOpts.filter(x => x[0] !== q.a), q.b, v => upd({ b: v })), true),
        W.el('p', 'hint', q.kind === 'd4' ? 'A’s distance decay × A/B, the O/E of each over its own expectation: the viewer’s differential 4C, for any pair of sets' : 'log2 of A’s O/E over B’s'));
      if (q.kind === 'xc') out.push(W.field('ChIP-seq', W.sel(RC.CHIPS.map(k => [k, k]), q.mark, v => upd({ mark: v })), true),
        W.field('Combined as', W.sel(Object.entries(RC.XC_MODES), q.mode, v => upd({ mode: v })), true),
        W.field('ChIP at the integration', W.sel(Object.entries(RC.XC_HOW), q.how, v => upd({ how: v })), false),
        W.el('p', 'hint', 'The ChIP and the O/E are each scaled to mean 1 over the 4C window. log2 O/E ÷ ChIP = log2((O/E + 0.1) / (ChIP + 0.1)): relatively more contact than acetylation (> 0) or less. ' +
          'O/E × ChIP: contact and acetylation together (as the activity-by-contact model). Differential 4C: the set’s distance decay × 2^(that log2 ratio), the viewer’s construction with the ChIP in place of set B.'));
      // the unit of a per-1000 quantity: as the viewer, or as a contact probability (÷ the reference set's expected contact at a distance)
      if (RC.probOK(q)) {
        const refSet = q.a, R0 = RC.refDecay(refSet, q.ref);
        out.push(W.field('Unit', W.sel([['k', 'per 1000 (the viewer’s scale)'], ['p', 'contact probability (as micro-C)']], q.unit, v => upd({ unit: v })), true));
        if (q.unit === 'p') out.push(
          W.field('Reference distance', W.sel(RC.P_REFS.map(([v, l]) => [String(v), l]), String(q.ref), v => upd({ ref: +v })), false,
            `Divided by ${refSet}'s expected contact (its distance decay) at this distance from the viewpoint: ${fin(R0) ? R0.toFixed(1) : '—'} per 1000 = 1.` +
            (q.kind === 'd4' || q.kind === 'xc' ? ` A differential 4C is on ${refSet}'s scale, so ${refSet}'s decay is the reference.` : '')),
          W.field('Cap at 1', W.chk(q.cap !== false, v => upd({ cap: v })), true,
            'The reference is taken as the most contact there can be, so anything above it (bins closer to the viewpoint than the reference, or above the decay) is set to 1. Off: shown as measured, above 1'));
      }
      return out;
    };
    const src = W.el('p', 'hint', `From the RCMC Virtual 4C Viewer v2 (${M.source.replace('RCMC Virtual 4C Viewer v2, ', '')}): viewpoint chr6:${VP.toLocaleString('en-US')} (${M.vpWidth} bins of ${RES} bp, ${M.vpMode}), ${M.smoothK}-bin rolling ${M.smoothMode}, ${M.norm}; ${M.ref}.`);
    const rowFilters = () => [...(Object.keys(RC.ROWS_RERUN || {}).length && window.HOP && window.HOP.SS_VERSIONS
        ? [W.field('Sort-seq data', W.sel(Object.entries(window.HOP.SS_VERSIONS), RC.ssVersion(o), v => set('ssVersion', v === 'new' ? null : v)), false,
          'New (the default): the integrations of the sort-seq screens re-processed (1,000 bootstraps, read depth of each gate per gate, duplicate reads compared as numbers, 50 MFI autofluorescence for the Nanog-mTurquoise pools). Old: as first processed. The 4C values are the same in both.')] : []),
      t('Interpolated (gap-filled) 4C bins', 'interp', true, 'Integrations whose bin had no 4C value and took the gap-filled one, as in the viewer'),
      W.field('Integrations in gene bodies', W.sel([['all', 'included'], ...(p.type === 'rcmcdose' ? [['mark', 'included, marked']] : []), ['exclude', 'left out: any gene body'],
        ['excludeBody', `left out: the ${o.bodyGene || 'Nanog'} gene body only`]], o.intragenic || 'all', v => set('intragenic', v === 'all' ? null : v)), false,
        'Left out of the plot and of every statistic. Gene bodies are those of the explorer’s gene models (TSS to transcript end, protein-coding), the same as the colouring and the gene-body statistics use. The gene for “only” is the one chosen under Gene body'),
      W.field('Leave out within ± kb of the viewpoint', W.num(o.vpExclude || 0, v => set('vpExclude', v || null), { min: 0, max: 100, step: 1 }), true, 'The viewpoint bins themselves carry no 4C value (masked)')];
    // the hopping screen's interpolated lines as a row of this panel (o.hop holds that panel's interpolation settings)
    const hopFields = () => {
      const HP = window.HOP;
      if (!HP || !HP.ok) return [W.el('p', 'hint', 'hop_data.js is not loaded: no hopping screens to draw.')];
      if (!o.hop) o.hop = {};
      const ho = o.hop, setH = (k, v) => { const h = Object.assign({}, o.hop || {}); if (v == null || v === '') delete h[k]; else h[k] = v; set('hop', h); };
      const tH = (label, k, def, hint) => W.field(label, W.chk(ho[k] != null ? ho[k] : def, v => setH(k, v === def ? null : v)), true, hint);
      const optH = (k, ph) => W.num(ho[k], v => setH(k, v), { placeholder: ph, title: ph, step: 'any' });
      return [W.field('Height (px)', W.num(num(o.hopHeight, 100), v => set('hopHeight', v === 100 ? null : v), { min: 30, max: 600, step: 5 }), true),
        ...(HP.ssField ? HP.ssField(W, ho, setH) : []),          // "Sort-seq data": the new (re-run) or the old tables, stored in o.hop.ssVersion (hop_view.js, hop_ver.js)
        W.field('Screen', W.sel((HP.MENU_KEYS || HP.KEYS).map(k => [k, HP.SCREENS[k].label + (HP.SCREENS[k].rerunOnly ? '  [re-run data only]' : '')]), HP.key(ho.screen), v => setH('screen', v === 'HP2396' ? null : v)), true),
        ...(HP.seriesList ? [W.field('Screens drawn', HP.seriesList(ho, setH, W), false, 'The first is drawn on top; a second screen gives a legend')] : []),
        ...(HP.interpWindowFields ? HP.interpWindowFields(ho, setH, W) : []),
        W.field('Line', W.sel([['median', 'median'], ['mean', 'mean']], ho.interpStat || 'median', v => setH('interpStat', v === 'median' ? null : v)), true),
        W.field('Band', W.sel([['spread', 'spread of the resampled lines (as the Rmds)'], ['ci', '95% confidence interval of the line']], ho.interpBand === 'ci' ? 'ci' : 'spread', v => setH('interpBand', v === 'ci' ? 'ci' : null)), false,
          'The confidence interval is computed in this page in the background (a few seconds); the figure is redrawn when it is ready'),
        W.field('y range', pair(optH('interpMin', 'min (auto)'), optH('interpMax', 'max (auto)'))),
        tH('One line per strand', 'splitInterp', false), tH('Zero line', 'interpZero', false), tH('Legend (two or more lines)', 'interpLegend', true),
        W.field('Colour key and name (one line)', W.chk(o.hopKey !== false, v => set('hopKey', v ? null : false)), true, 'In the top left corner of the row, as in the single tracks; drag it to move it. With two or more lines the legend above is used instead.'),
        ...(o.hopKey !== false ? [W.field('… its text', W.txt(o.hopKeyText || '', v => set('hopKeyText', v || null), { placeholder: 'the screen’s name' }), true)] : []),
        W.field('Viewpoint line (dashed)', W.chk(o.hopVp !== false, v => set('hopVp', v ? null : false)), true, 'The 4C viewpoint, as in the other rows; its colour is the panel’s viewpoint line colour'),
        tH('Gene-body shading', 'bgGenes', true),
        ...(ho.bgGenes !== false ? (() => {
          const D0 = (window.NLE && window.NLE.D && window.NLE.D.locus) || LOC(), a = num(o.start, M.from), b = num(o.end, M.to);
          const gs = arr(D0.genes).filter(g => g.type === 'protein_coding' && g.end > a && g.start < b).sort((p1, p2) => p1.start - p2.start).map(g => g.gene).filter((g, i, all) => all.indexOf(g) === i);
          const off = arr(ho.bgGeneOff), onG = gs.filter(g => !off.includes(g));
          const box = W.checks(gs.map(g => [g, g]), onG, v => setH('bgGeneOff', gs.filter(g => !v.includes(g)).length ? gs.filter(g => !v.includes(g)) : null));
          const r = W.el('div', 'row'), all = W.el('button', 'btn small', 'All'), none = W.el('button', 'btn small', 'None'); all.type = none.type = 'button';
          all.addEventListener('click', () => setH('bgGeneOff', null)); none.addEventListener('click', () => setH('bgGeneOff', gs.slice())); r.append(all, none);
          return [W.field('Shaded gene bodies', box, false, 'Protein-coding genes in this panel’s window, left to right'), r]; })() : []),
        tH('CTCF motif lines', 'bgCtcf', true), tH('−5SE launch pad', 'bgLP', true),
        W.field('y title', W.txt(ho.interpYlab != null ? ho.interpYlab : 'log2(Fold-Change)', v => setH('interpYlab', v == null ? '' : v))),
        W.el('p', 'hint', 'Drawn by the hopping-screen panel itself on this panel’s coordinates, so it lines up with the 4C rows. Settings not listed here are those of “Interpolated lines” in a “Hopping screen along the locus” panel.')];
    };
    const sides = () => [W.field('Upstream colour', W.inp('color', o.upColor || '#d6604d', v => set('upColor', v)), true), W.field('Downstream colour', W.inp('color', o.downColor || '#4393c3', v => set('downColor', v)), true)];
    switch (p.type) {
      case 'rcmcderiv': {
        const hF = (k, def) => W.field('Height (px)', W.num(num(o[k + 'Height'], def), v => set(k + 'Height', v === def ? null : v), { min: 20, max: 400, step: 2 }), true);
        s.append(mb('From (Mb)', 'start', 122550000), mb('To (Mb)', 'end', 122850000),
          W.field('Name of the control', W.txt(o.nameA || 'Control', v => set('nameA', v || null)), true), W.field('Its colour', W.inp('color', o.colorA || SET.DMSO.color, v => set('colorA', v)), true),
          W.field('Name of the depleted condition', W.txt(o.nameB || 'RAD21-depleted', v => set('nameB', v || null)), true), W.field('Its colour', W.inp('color', o.colorB || SET.IAA.color, v => set('colorB', v)), true),
          t('Viewpoint line', 'vpLine', true), W.field('Viewpoint line colour', W.inp('color', o.vpColor || '#4daf4a', v => set('vpColor', v)), true),
          W.el('p', 'hint', 'Shows how the differential 4C is made, as an equation read top to bottom: control contacts ÷ the depleted condition’s observed/expected = differential 4C. ' +
            'This is the same profile as Figure 4D’s construction (distance decay × control O/E ÷ depleted O/E): the distance decay cancels. Shaded bands mark the H3K27ac peaks across every row.'), src);
        W.elementSection('Equation rows', b => b.append(
          hF('eq1', 70), W.field('… depleted O/E row (px)', W.num(num(o.eq2Height, 60), v => set('eq2Height', v === 60 ? null : v), { min: 20, max: 400, step: 2 }), true),
          W.field('… differential 4C row (px)', W.num(num(o.eq3Height, 70), v => set('eq3Height', v === 70 ? null : v), { min: 20, max: 400, step: 2 }), true),
          t('Operators (÷, =) between the rows', 'operators', true),
          W.field('Operators placed', W.sel([['left', 'in the left margin'], ['centre', 'centred over the plot']], o.opPos || 'left', v => set('opPos', v === 'left' ? null : v)), true),
          W.field('Operator size (×)', W.num(num(o.opScale, 1.9), v => set('opScale', v === 1.9 ? null : v), { min: 0.8, max: 4, step: 0.1 }), true),
          W.field('Gap between rows (× font)', W.num(num(o.opGap, 1.9), v => set('opGap', v === 1.9 ? null : v), { min: 0.3, max: 5, step: 0.1 }), true),
          t('Row titles', 'eqTitles', true), t('… with a short explanation', 'eqSubtitles', true),
          t('Distance decay (dashed) in the contact rows', 'eqDecay', true), t('Fills', 'eqFill', true),
          W.field('Fill opacity', W.num(num(o.eqAlpha, 0.3), v => set('eqAlpha', v === 0.3 ? null : v), { min: 0, max: 1, step: 0.05 }), true),
          W.field('Differential 4C line colour', W.inp('color', o.eqResColor || '#380156', v => set('eqResColor', v)), true),
          W.field('Control contacts row: y range', pair(optNum('eqMin', 'min (auto)'), optNum('eqMax', 'max (auto)')), false,
            'Unless the differential 4C row has a scale or limits of its own (below), it shares this axis, so a bump that is divided out visibly disappears. Automatic: from the values more than 15 kb from the viewpoint; the viewpoint peak is cut at the frame. On a log scale a limit must be above 0.'),
          W.field('O/E row: y max (empty = automatic)', optNum('eqOEMax', 'auto'), true),
          t('Control contacts row on a log scale', 'eqLog', false, 'log10 axis, so the far contacts show. The differential 4C row follows unless it has its own scale'),
          W.field('Differential 4C row: scale', W.sel([['', 'same axis as the control row'], ['lin', 'its own, linear'], ['log', 'its own, log']], o.eq3Scale || '', v => set('eq3Scale', v || null)), true),
          W.field('Differential 4C row: y range', pair(optNum('eq3Min', 'min (auto)'), optNum('eq3Max', 'max (auto)')), false, 'Setting a limit gives the row its own axis. On a log scale a limit must be above 0'),
          t('O/E row on a log2 scale', 'eqOELog', false, 'Symmetric around 1, so gains and losses of the same fold look the same size'),
          t('Note: the equivalent formula', 'eqNote', true), W.field('Note text', W.txt(o.eqNoteText || '', v => set('eqNoteText', v || null), { placeholder: 'Equivalent to: distance decay × (… O/E ÷ … O/E)' }))),
          { keys: ['rcmcd:rows'] });
        W.elementSection('Highlighted peaks and ChIP-seq', b => b.append(
          t('Bands at the peaks across every row', 'eqBands', true),
          W.field('Peaks of', W.sel(RC.CHIPS.map(k => [k, k]), bandMark0(), v => set('eqBandMark', v === 'H3K27ac' ? null : v)), true),
          W.field('Peaks: the top … of the window', W.sel([['0.95', '5%'], ['0.9', '10%'], ['0.85', '15%'], ['0.8', '20%']], String(num(o.eqBandQ, 0.9)), v => set('eqBandQ', +v === 0.9 ? null : +v)), true,
            '500-bp bins smoothed as the 4C (7-bin rolling mean); neighbouring peaks closer than 1.5 kb are joined, narrower than 1 kb dropped'),
          W.field('Band colour (also the ChIP track)', W.inp('color', o.eqBandColor || '#f7ca26', v => set('eqBandColor', v)), true),
          W.field('Band opacity', W.num(num(o.eqBandAlpha, 0.22), v => set('eqBandAlpha', v === 0.22 ? null : v), { min: 0, max: 1, step: 0.02 }), true),
          t('Also mark a peak at the viewpoint', 'eqBandVP', false, 'Off: the promoter’s own acetylation is not banded, as the 4C is masked there'),
          t('ChIP-seq track of that mark', 'eqChip', true), W.field('Its height (px)', W.num(num(o.chipHeight, 30), v => set('chipHeight', v === 30 ? null : v), { min: 12, max: 200, step: 2 }), true),
          t('Gene models', 'eqGenes', true)), { keys: ['rcmcd:bands'] });
        W.elementSection('Hopping screen: interpolated lines', b => b.append(
          W.field('Show', W.sel([['', 'no'], ['top', 'above the equation'], ['bottom', 'under the differential 4C']], o.eqHop || '', v => set('eqHop', v || null)), true),
          ...(o.eqHop ? hopFields() : [])), { keys: ['rcmcd:hop'], inactive: !o.eqHop, enable: () => set('eqHop', 'bottom') });
        break;
      }
      case 'rcmctracks': {
        const els = RC.trackElements(o), on = k => els.includes(k);
        // limits of the per-1000 rows are kept per unit: in contact-probability mode they are the keys + 'P'
        const isPu = o.unit === 'p', uk = k => (isPu ? k + 'P' : k);
        const enable = k => () => { const cur = els.slice(); if (cur.includes(k)) return; const at = cur.findIndex(x => TRACKS.indexOf(x) > TRACKS.indexOf(k)); cur.splice(at < 0 ? cur.length : at, 0, k); set('elements', cur); };
        const E = (k, title, build) => W.elementSection(title, build, { keys: ['rcmc:' + k], inactive: !on(k), enable: enable(k) });
        const hF = (k, def) => W.field('Height (px)', W.num(num(o[k + 'Height'], def), v => set(k + 'Height', v), { min: 20, max: 600, step: 2 }), true);
        s.append(mb('From (Mb)', 'start', M.from), mb('To (Mb)', 'end', M.to),
          W.el('p', 'hint', `The 4C data cover ${(M.from / 1e6).toFixed(3)}–${(M.to / 1e6).toFixed(3)} Mb. The hopping-screen panels use the same left margin, so equal-width panels stacked in one column line up.`),
          W.field('Tracks, top to bottom', W.orderList(els, TRACKS, v => set('elements', v), false, k => RC.TRACK_NAMES[k] || k)),
          W.field('Hide the colour key of', W.checks(els.filter(k => k !== 'axis' && k !== 'genes' && k !== 'cbs' && k !== 'note').map(k => [k, (RC.TRACK_NAMES[k] || k).replace('Single: ', '')]),
            Object.keys(o.keyOff || {}).filter(k => o.keyOff[k]), v => set('keyOff', v.length ? Object.fromEntries(v.map(k => [k, true])) : null)), false,
            'Tick a track to take its colour key / legend (and name) out of that track only. The switches for all keys of a kind are under each track’s section.'),
          W.field('Name of A', W.txt(o.nameA || 'DMSO', v => set('nameA', v || null)), true), W.field('Colour of A', W.inp('color', o.colorA || SET.DMSO.color, v => set('colorA', v)), true),
          W.field('Name of B', W.txt(o.nameB || 'IAA', v => set('nameB', v || null)), true), W.field('Colour of B', W.inp('color', o.colorB || SET.IAA.color, v => set('colorB', v)), true),
          W.field('Contacts as', W.sel([['k', 'per 1000 (the viewer’s scale)'], ['p', 'contact probability (as micro-C)']], isPu ? 'p' : 'k', v => set('unit', v === 'p' ? 'p' : null)), true,
            'The contact rows (A and B contacts, A’s distance decay, the differential 4C and their single rows). O/E and log2 A/B are ratios and stay as they are. The y limits are kept per unit.'),
          ...(isPu ? (() => { const ref = num(o.pRef, 1000), rA = RC.refDecay('DMSO', ref), rB = RC.refDecay('IAA', ref);
            return [W.field('Reference distance', W.sel(RC.P_REFS.map(([v, l]) => [String(v), l]), String(ref), v => set('pRef', +v === 1000 ? null : +v)), false,
                `Each set’s contacts ÷ its own expected contact (distance decay) at this distance from the viewpoint: A ${fin(rA) ? rA.toFixed(1) : '—'}, B ${fin(rB) ? rB.toFixed(1) : '—'} per 1000 = 1. A’s decay and the differential 4C (on A’s scale) use A’s.`),
              W.field('Cap at 1', W.chk(o.pCap !== false, v => set('pCap', v ? null : false)), true, 'Anything above the reference (the bins closer to the viewpoint, peaks above the decay) is set to 1. Off: as measured')]; })() : []),
          t('Viewpoint line', 'vpLine', true), W.field('Viewpoint line colour', W.inp('color', o.vpColor || '#4daf4a', v => set('vpColor', v)), true),
          W.field('Line width (×)', W.num(num(o.lineWidth, 1), v => set('lineWidth', v === 1 ? null : v), { min: 0.3, max: 4, step: 0.1 }), true),
          t('Track numbers', 'trackNums', false, 'A number in the top right corner of every data track, top to bottom: (1), (2), … Gene models, CTCF motifs and the axis are not numbered. Click a number in the figure to reword it.'),
          ...(o.trackNums ? [W.field('Number format', W.txt(o.trackNumFmt || '({n})', v => set('trackNumFmt', !v || v === '({n})' ? null : v)), true, '{n} stands for the number: (1), 1., Track 1 …'),
            W.field('First number', W.num(num(o.trackNumStart, 1), v => set('trackNumStart', v == null || v === 1 ? null : v), { min: 0, max: 99, step: 1 }), true),
            W.field('Size (×)', W.num(num(o.trackNumSize, 1), v => set('trackNumSize', v == null || v === 1 ? null : v), { min: 0.4, max: 3, step: 0.1 }), true)] : []),
          W.el('p', 'hint', 'A = DMSO and B = IAA (RAD21 depleted) of the RAD21-AID RCMC: the viewer exported this track pair only; the other sets enter the scatter, comparison and 3D panels.'), src);
        E('genes', 'Gene models', b => b.append(W.field('At most this many rows', W.num(o.geneRows || 2, v => set('geneRows', v), { min: 1, max: 6, step: 1 }), true), t('Italic gene names', 'italicGenes', false), t('Strand arrows', 'modelArrows', true)));
        E('prof', 'Virtual 4C profiles', b => b.append(hF('prof', 100),
          W.field('y max (empty = automatic)', optNum(uk('profMax'), 'auto'), true, 'Automatic: the highest value more than 5 kb from the viewpoint; nearer bins are cut at the frame' + (isPu ? '. In contact probability (kept apart from the per-1000 limit)' : ' (the viewer used 6.24)')),
          t('A’s distance decay (dashed)', 'profBase', false), W.field('y title', W.txt(o.profYlab != null ? o.profYlab : isPu ? 'contact probability' : 'contacts / 1000', v => set('profYlab', v == null ? '' : v)))));
        E('oe', 'Observed / expected', b => b.append(hF('oe', 100), t('log2 scale', 'oeLog', false), W.field('y range', pair(optNum('oeMin', 'min'), optNum('oeMax', 'max (auto)'))),
          W.el('p', 'hint', 'Each set over its own distance decay (P(s))')));
        E('diff', 'log2 A / B', b => b.append(hF('diff', 100), W.field('Range ± (empty = automatic)', optNum('diffMax', 'auto', { min: 0.1, max: 5, step: 0.1 }), true),
          W.field('Fill opacity', W.num(num(o.diffAlpha, 0.85), v => set('diffAlpha', v), { min: 0, max: 1, step: 0.05 }), true),
          W.el('p', 'hint', 'log2 of A’s O/E over B’s, each with its own expectation: the viewer’s difference track')));
        E('dmod', 'Differential 4C', b => b.append(hF('dmod', 120), W.field('Scale', W.sel([['log', 'log'], ['lin', 'linear']], o.dmodScale || 'log', v => set('dmodScale', v === 'log' ? null : v)), true),
          W.field('y range', pair(optNum(uk('dmodMin'), 'min'), optNum(uk('dmodMax'), isPu ? 'max (auto)' : 'max (the viewer: 31.7)')), false, 'On the log scale a limit must be above 0; a limit of 0 or below is ignored there (automatic) and comes back on the linear scale'),
          ...(o.dmodScale !== 'lin' && ((o[uk('dmodMin')] != null && o[uk('dmodMin')] !== '' && !(+o[uk('dmodMin')] > 0)) || (o[uk('dmodMax')] != null && o[uk('dmodMax')] !== '' && !(+o[uk('dmodMax')] > 0))) ? [W.el('p', 'hint', 'A limit of 0 or below cannot be drawn on a log scale: it is ignored until you switch to linear.')] : []),
          t('A’s distance decay (dashed)', 'dmodRef', true), t('Fill between the two', 'dmodFill', true),
          W.field('Fill opacity', W.num(num(o.dmodAlpha, 0.35), v => set('dmodAlpha', v), { min: 0, max: 1, step: 0.05 }), true), W.field('Line colour', W.inp('color', o.dmodColor || '#333333', v => set('dmodColor', v)), true),
          W.el('p', 'hint', 'A’s distance decay reshaped by A/B: decay × 2^log2(A/B). Above the decay: relatively more contact in A (filled in A’s colour); below: more in B.')));
        {
          const sing = els.filter(k => SINGLES.includes(k)), cc = W.el('div', 'opts');
          SINGLES.forEach(k => { const def = { profA: o.colorA || SET.DMSO.color, profB: o.colorB || SET.IAA.color, decay: o.baseColor || '#8a8a8a', oeA: o.colorA || SET.DMSO.color, oeB: o.colorB || SET.IAA.color, d4only: o.dmodColor || '#333333' }[k];
            const l = W.el('label'); l.append(W.inp('color', (o.singleColors || {})[k] || def, v => { const m2 = Object.assign({}, o.singleColors || {}); m2[k] = v; set('singleColors', m2); }), document.createTextNode(RC.TRACK_NAMES[k].replace('Single: ', ''))); cc.appendChild(l); });
          W.elementSection('Single tracks (one series per row)', b => b.append(
            W.field('Show', W.checks(SINGLES.map(k => [k, RC.TRACK_NAMES[k].replace('Single: ', '')]), sing, v => {
              const rest = els.filter(k => !SINGLES.includes(k)), at = rest.indexOf('cbs') >= 0 ? rest.indexOf('cbs') : rest.findIndex(k => k.startsWith('chip:') || k === 'axis');
              const cur = rest.slice(); cur.splice(at < 0 ? cur.length : at, 0, ...SINGLES.filter(k => v.includes(k))); set('elements', cur); }), false,
              'Each on its own row, A = ' + (o.nameA || 'DMSO') + ' and B = ' + (o.nameB || 'IAA') + '. Their order: “Tracks, top to bottom” under Data. They can be shown with or instead of the combined tracks (switch those off there).'),
            W.field('Height of each (px)', W.num(num(o.singleHeight, 60), v => set('singleHeight', v === 60 ? null : v), { min: 20, max: 400, step: 2 }), true),
            W.field('Gap between them (× font)', W.num(num(o.singleGap, 0.3), v => set('singleGap', v === 0.3 ? null : v), { min: 0, max: 3, step: 0.1 }), true),
            t('Same y range for the tracks of one kind', 'singleShared', true, 'A and B contacts (and the decay) share one range, as do A and B O/E, so the rows compare. y limits and scales are those of the combined tracks (Virtual 4C profiles, Observed / expected, Differential 4C).'),
            t('Contacts on a log scale', 'singleLog', false, 'A contacts, B contacts and the distance decay on a log10 axis (the O/E and differential 4C rows keep their own scales, set above)'),
            ...(o.singleLog === true ? [W.field('… y min (empty = automatic)', optNum(uk('singleLogMin'), 'auto'), true, 'Above 0. Automatic: the lowest value more than 5 kb from the viewpoint. The y max is that of Virtual 4C profiles')] : []),
            ...(sing.length ? [W.el('p', 'hint', 'Each row’s own y axis (empty = as its kind, set above). A row with its own scale has its own range too.'), ...sing.map(k => {
              const cur = (o.singleY || {})[k] || {}, setY = (key, v) => { const all = Object.assign({}, o.singleY || {}), r = Object.assign({}, all[k] || {});
                if (v == null || v === '') delete r[key]; else r[key] = v; if (Object.keys(r).length) all[k] = r; else delete all[k]; set('singleY', Object.keys(all).length ? all : null); };
              const kind = k === 'oeA' || k === 'oeB' ? 'O/E' : k === 'd4only' ? 'Δ4C' : 'contacts';
              const r = W.el('div', 'row'), sc = W.sel([['', 'as its kind'], ['lin', 'linear'], ['log', kind === 'O/E' ? 'log2' : 'log10']], cur.scale || '', v => setY('scale', v || null));
              const kMin = isPu && kind !== 'O/E' ? 'minP' : 'min', kMax = isPu && kind !== 'O/E' ? 'maxP' : 'max';
              const mn = W.num(cur[kMin], v => setY(kMin, v), { placeholder: 'min', title: 'min', step: 'any' }), mx = W.num(cur[kMax], v => setY(kMax, v), { placeholder: 'max', title: 'max', step: 'any' });
              mn.style.width = mx.style.width = '64px'; r.append(sc, mn, mx);
              return W.field(RC.TRACK_NAMES[k].replace('Single: ', ''), r, false); })] : []),
            t('Filled', 'singleFill', true), W.field('Fill opacity', W.num(num(o.singleAlpha, 0.35), v => set('singleAlpha', v), { min: 0, max: 1, step: 0.05 }), true),
            t('Colour key and name in each row', 'singleKeys', true), t('y titles', 'singleYlab', true),
            t('One shared y title for neighbouring rows of one unit', 'sharedYlab', true, 'A and B contacts, the distance decay and the differential 4C are all contact probability (or per 1000): rows of these side by side get one title across them instead of one each. Click the title in the figure to reword it.'),
            W.field('… the shared title', W.txt(o.sharedYlabText || '', v => set('sharedYlabText', v || null), { placeholder: isPu ? 'contact probability' : 'contacts / 1000' }), true),
            W.field('Colours', cc, false, 'Unchanged: A’s and B’s colours, the decay’s grey, the differential 4C’s line colour'),
            (() => { const bt = W.el('button', 'btn small', 'Back to the default colours'); bt.type = 'button'; bt.disabled = !o.singleColors; bt.addEventListener('click', () => set('singleColors', null)); return bt; })()),
            { keys: ['rcmc:single'], inactive: !sing.length, enable: () => { const at = els.indexOf('cbs') >= 0 ? els.indexOf('cbs') : els.findIndex(k => k.startsWith('chip:') || k === 'axis'); const cur = els.slice(); cur.splice(at < 0 ? cur.length : at, 0, 'profA', 'profB'); set('elements', cur); } });
        }
        E('hop', 'Hopping screen: interpolated lines', b => b.append(...hopFields()));
        E('cbs', 'CTCF motifs', b => b.append(
          W.field('Triangle size (×)', W.num(o.cbsSize || 1, v => set('cbsSize', v), { min: 0.4, max: 3, step: 0.1 }), true),
          W.field('Colour', W.inp('color', o.cbsColor || '#3d3d3d', v => set('cbsColor', v)), true),
          W.field('Track label', W.txt(o.cbsLabel || '', v => set('cbsLabel', v || null), { placeholder: 'none' }), true)));
        {
          const hasChip = els.some(k => k.startsWith('chip:')), FC = (C0 => C0 && C0.board ? C0.board().chipColors || {} : {})(window.Composer);
          const defCol = k => FC[k] || ({ CTCF: '#1f2f8f', RAD21: '#d7261e' })[k] || '#555555';
          const cc = W.el('div', 'opts');
          CHIPS.forEach(k => { const l = W.el('label'); const c = W.inp('color', (o.chipColors || {})[k] || defCol(k), v => { const m2 = Object.assign({}, o.chipColors || {}); m2[k] = v; set('chipColors', m2); });
            l.append(c, document.createTextNode(k)); cc.appendChild(l); });
          const rs = W.el('button', 'btn small', 'Back to the figure’s colours'); rs.type = 'button'; rs.disabled = !o.chipColors; rs.addEventListener('click', () => set('chipColors', null));
          W.elementSection('ChIP-seq tracks', b => b.append(
            W.field('Show', W.checks(CHIPS.map(k => [k, k]), els.filter(k => k.startsWith('chip:')).map(k => k.slice(5)), v => {
              const rest = els.filter(k => !k.startsWith('chip:')), add = v.map(k => 'chip:' + k), ai = rest.indexOf('axis');
              const cur = rest.slice(); cur.splice(ai < 0 ? cur.length : ai, 0, ...add); set('elements', cur); }), false, 'Their order: “Tracks, top to bottom” under Data'),
            W.field('Height of each track (px)', W.num(num(o.chipHeight, 30), v => set('chipHeight', v), { min: 12, max: 200, step: 2 }), true),
            W.field('Data', W.sel([['smooth', '500-bp rolling mean every 100 bp (as the hopping plots; 122.5–122.9 Mb)'], ['bins', '500-bp bins (the whole 4C window)']], o.chipSource || 'smooth', v => set('chipSource', v === 'smooth' ? null : v)), false),
            t('Colour keys and names', 'chipKeys', true), t('Viewpoint line through the ChIP tracks', 'vpChip', false),
            W.field('y title (across the ChIP tracks)', W.txt(o.chipYlab != null ? o.chipYlab : 'ChIP-seq', v => set('chipYlab', v == null ? '' : v)), true, 'Neighbouring ChIP tracks share one title. Empty: none'),
            W.field('Colours (this panel)', cc, false, 'Unchanged, a track takes the figure’s colour (Figure settings → Colours), as in the other figures'), rs),
            { keys: ['rcmc:chip'], inactive: !hasChip, enable: () => { const cur = els.slice(), ai = cur.indexOf('axis'); cur.splice(ai < 0 ? cur.length : ai, 0, 'chip:CTCF', 'chip:RAD21'); set('elements', cur.filter((k, i) => cur.indexOf(k) === i && TRACKS.includes(k))); } });
        }
        break;
      }
      case 'rcmcdose':
        s.append(...(() => {
          // what a point is, and the bins (12 Nov 2026): the integrations of Figure 1E in bins of the locus, with the response, the integrations per bin and any 4C quantity on either axis
          const isN = k => k === 'n' || String(k || '').startsWith('n:');
          const subHead = txt => { const h = W.el('div', 'hint', txt); h.style.cssText = 'text-transform:uppercase;letter-spacing:.08em;font-weight:600;font-size:10.5px;margin:6px 0 -2px'; return h; };
          const binOn = o.unit === 'bin', qx = o.x || 'c:DMSO', qy = o.yVar === 'q' ? (o.yq || 'resp') : null, usesM = [qx, qy].some(k => k && k.startsWith('m:')), usesN = [qx, qy].some(isN);
          const out = [W.field('A point is', W.sel([['int', 'one integration'], ['bin', 'one bin of the locus (as Figure 1E)']], binOn ? 'bin' : 'int', v => set('unit', v === 'bin' ? 'bin' : null)), true,
            'Bins: the integrations of the screens (below) in bins of the size set below; the response of a bin is the median log2 MFI of its integrations. Any quantity can be on either axis (the response, the integrations per bin, a 4C set or dataset, the distance). ' +
            'The integrations per bin, used as a quantity, have bins and screens of their own (set when you choose them), separate from the bins of the points.')];
          if (RC.m4cOK() || o.vp === '5SE') out.push(W.field('Viewpoint', W.sel([['nanog', 'Nanog promoter (the RCMC viewpoint)'], ['5SE', '−5SE (the launch pad)']], o.vp === '5SE' ? '5SE' : 'nanog', v => set('vp', v === '5SE' ? '5SE' : null)), false,
            'For the Micro-C and RCMC of Figure 1, the distance and the side (up- or downstream). The RCMC sets of the export are from the Nanog promoter only.'));
          if (binOn) {
            out.push(subHead('Bins of the points'),
              W.field('Bin size (kb)', W.num(num(o.binKb, 7), v => set('binKb', v == null || v === 7 ? null : v), { min: 0.5, max: 100, step: 0.5 }), true, 'Default 7 kb, as the integrations panel'),
              W.field('Bins anchored on', W.sel([['vp', 'the viewpoint chosen above'], ['5SE', 'the −5SE (as Figure 1E)'], ['nanog', 'the Nanog promoter'], ['start', 'the left edge of the window']], ['5SE', 'nanog', 'start'].includes(o.binAnchor) ? o.binAnchor : 'vp', v => set('binAnchor', v === 'vp' ? null : v)), false),
              mb('Window from (Mb)', 'start', 122475000), mb('Window to (Mb)', 'end', 122900000),
              W.field('Response of a bin', W.sel([['median', 'median log2 MFI'], ['mean', 'mean log2 MFI']], o.binStat === 'mean' ? 'mean' : 'median', v => set('binStat', v === 'mean' ? 'mean' : null)), true),
              W.field('Minimum reads per integration', W.num(num(o.minReads, 0), v => set('minReads', v ? v : null), { min: 0, step: 1 }), true),
              t('Count each position and strand once', 'unique', true, 'As Figure 1E: integrations at one coordinate and strand (the reporter tag shares one) count once'),
              W.el('p', 'hint', 'These bins carry the response: a bin cut by the window’s edge is left out. Integrations in gene bodies and near the viewpoint are left out as set under “Integrations in gene bodies” and “Leave out within ± kb of the viewpoint”. ' +
                'The RCMC sets of the export hold a value only at the 500-bp bins that contain an integration of either pool; a bin takes the mean of those inside it, and a bin without any has no value for them (the Micro-C and RCMC WT of Figure 1 are complete).'));
          }
          if (usesN) {
            out.push(subHead('Integrations per bin'),
              W.el('p', 'hint', 'The integrations per bin as a 4C-like profile of their own: counted from the integrations of Figure 1E, whatever the bins and screens of the points above. The pools counted are chosen with the quantity (x or y).'),
              W.field('Counts: bin size (kb)', W.num(num(o.nBinKb, 7), v => set('nBinKb', v == null || v === 7 ? null : v), { min: 0.5, max: 100, step: 0.5 }), true, 'The width of the bars of the integration histogram (default 7 kb)'),
              W.field('Counts: bins anchored on', W.sel([['5SE', 'the −5SE (as Figure 1E)'], ['nanog', 'the Nanog promoter'], ['start', 'the left edge of the window']], ['nanog', 'start'].includes(o.nAnchor) ? o.nAnchor : '5SE', v => set('nAnchor', v === '5SE' ? null : v)), false),
              W.field('Counts: smoothing (bins)', W.num(num(o.nSmooth, 1), v => set('nSmooth', v == null || v === 1 ? null : v), { min: 1, max: 31, step: 2 }), true, 'A rolling mean over this many bins (1 = none), as the smoothing of the Micro-C and RCMC profiles'),
              mb('Counts: window from (Mb)', 'nFrom', 122475000), mb('Counts: window to (Mb)', 'nTo', 122900000),
              W.field('Counts: minimum reads per integration', W.num(num(o.nMinReads, 0), v => set('nMinReads', v ? v : null), { min: 0, step: 1 }), true),
              t('Counts: each position and strand once', 'nUnique', true, 'As Figure 1E: an integration at one coordinate and strand counts once'),
              W.el('p', 'hint', 'A bin cut by the window’s edge has no count. An integration takes the (smoothed) count of the bin it sits in; a bin of the points takes the mean of the count bins whose centre lies inside it (a bin of the same size and anchor: its own count).'));
          }
          if (usesM) {
            const mk = [qx, qy].find(k => k && k.startsWith('m:')), src = (mk || 'm:jusuf').split(':')[1], rs = RC.m4cRes(src, o.vp === '5SE' ? '5SE' : 'nanog');
            out.push(W.field('Virtual 4C of Figure 1: resolution', W.sel([['', 'default (1 kb)']].concat(rs.map(v => [String(v), v >= 1000 ? v / 1000 + ' kb' : v + ' bp'])), o.c4res ? String(o.c4res) : '', v => set('c4res', v ? +v : null)), true,
              'The bin size of the virtual 4C the values are read from. The value of an integration is that of the bin it sits in; a bin of the plot takes the mean of the virtual 4C bins inside it.'),
              W.field('… smoothing (bins)', W.num(num(o.c4smooth, 1), v => set('c4smooth', v == null || v === 1 ? null : v), { min: 1, max: 31, step: 2 }), true, 'A rolling mean over this many bins (1 = none)'),
              W.field('… masked around the viewpoint (± kb)', W.num(num(o.c4excl, 2), v => set('c4excl', v == null || v === 2 ? null : v), { min: 0, max: 20, step: 0.5 }), true, 'The probe and its self-ligation fill the bins at the viewpoint; they have no value'));
          }
          return out;
        })(),
          W.field(o.unit === 'bin' ? 'Screens (response of the bins)' : 'Screens', W.checks(o.unit === 'bin' ? scrOpts.concat([['both', RC.SCREEN_NAME.both]]) : scrOpts, arr(o.screens).length ? arr(o.screens) : ['HP2396'], v => set('screens', v.length ? v : null)), false,
            o.unit === 'bin' ? 'The integrations whose response is taken per bin; pooled: both screens together in one set of bins (the stacked histogram’s total). The integrations per bin, as a quantity, choose their pools separately.' : undefined),
          ...qPicker('x', 'c:DMSO', 'x', true),
          (() => { const X0 = RC.xOf(o.x || 'c:DMSO'), dflt = X0 && X0.prob ? 'log10' : X0 && X0.dflt ? X0.dflt : 'log2p1';
            return W.field('x scale', W.sel([['log2p1', 'log2(x + 1), as the viewer'], ['log10', 'log axis (x > 0)'], ['lin', 'linear']], o.xs || dflt, v => set('xs', v === dflt ? null : v)), true,
              'A log2 ratio is always drawn linear. A contact probability is drawn on a log axis by default, as the micro-C panels'); })(),
          t('Reverse the x axis (high to low)', 'xReverse', false, 'The highest value on the left, falling to the right'),
          W.field('y', W.sel([['mfi', 'response: log2 MFI of the integration (of the bin: its median)'], ['chip', 'ChIP-seq at the integration'], ['q', 'another quantity: a 4C set or dataset, integrations per bin …']], o.yVar === 'chip' ? 'chip' : o.yVar === 'q' ? 'q' : 'mfi', v => set('yVar', v === 'chip' ? 'chip' : v === 'q' ? 'q' : null)), true,
            'ChIP-seq: the mark’s signal at each integration’s position (with bins: in the bin), so the 4C quantity on x can be compared with the mark at the same places (ρ, trend and tooltips follow). For every 500-bp bin of the window instead of the integrations, use the panel “ChIP-seq against the virtual 4C”.'),
          ...(o.yVar === 'q' ? [...qPicker('yq', 'resp', 'y quantity', true), (() => { const Y0 = RC.xOfO(o.yq || 'resp', o), dflt = Y0 && Y0.prob ? 'log10' : Y0 && Y0.dflt ? Y0.dflt : Y0 && Y0.signed ? 'lin' : 'log2p1';
            return W.field('y scale', W.sel([['log2p1', 'log2(y + 1)'], ['log10', 'log axis (y > 0)'], ['lin', 'linear']], o.yqs || dflt, v => set('yqs', v === dflt ? null : v)), true, 'The response is always drawn linear. Spearman ρ is the same on every scale'); })()] : []),
          ...(o.yVar === 'chip' ? [
            W.field('… mark', W.sel(RC.CHIPS.map(k => [k, k]), o.yChip || 'H3K27ac', v => set('yChip', v === 'H3K27ac' ? null : v)), true),
            W.field('… data', W.sel([['smooth', '500-bp rolling mean every 100 bp (122.5–122.9 Mb)'], ['int', '500 bp centred on the integration (H3K27ac; Figure 4G)'], ['bins', 'binned (the whole 4C window)']], o.yChipSource || 'smooth', v => set('yChipSource', v === 'smooth' ? null : v)), false,
              'The smoothed track does not reach the few integrations below 122.5 Mb; they are left out (counted under the statistics). Centred on the integration: the mean of the per-base signal over the 500 bp around it, ' +
              'computed in the code release from the bigWig (H3K27ac only; Figure 4G since 28 Nov 2026). Binned at 500 bp, fixed: the maximum in the 500-bp bin of the contact map, which Figure 4G used before.'),
            ...(o.yChipSource === 'bins' ? [
              W.field('… bin size', W.sel([['500', '500 bp'], ['1000', '1 kb'], ['2000', '2 kb'], ['3500', '3.5 kb (as the 4C smoothing)'], ['5000', '5 kb'], ['10000', '10 kb']], String(num(o.yChipBin, 500)), v => set('yChipBin', +v === 500 ? null : +v)), true,
                'The mean of the 500-bp bins inside it. 3.5 kb matches the 7-bin smoothing of the 4C profiles'),
              W.field('… bins', W.sel([['fixed', 'fixed along the genome'], ['centred', 'centred on each integration']], o.yChipCentred ? 'centred' : 'fixed', v => set('yChipCentred', v === 'centred' || null)), true)] : []),
            W.field('… y scale', W.sel([['log1p', 'log10(signal + 1)'], ['log10', 'log axis (signal > 0)'], ['lin', 'linear']], o.yChipScale || 'log1p', v => set('yChipScale', v === 'log1p' ? null : v)), true,
              'Spearman ρ is the same on every scale; only the picture changes'),
            t('Note the integrations left out', 'yNaNote', true)] : []),
          W.field('Colour by', W.sel([['side', 'side of the viewpoint'], ['screen', 'screen'], ['chip', 'ChIP-seq signal at the integration'], ['body', 'in a gene body or not']], o.colorBy || 'side', v => set('colorBy', v === 'side' ? null : v)), true),
          ...((o.colorBy || 'side') === 'side' ? sides() : []),
          ...(() => { const cb0 = o.colorBy || 'side'; if (cb0 === 'chip') return [];
            const groups = cb0 === 'side' ? [['up', 'Upstream points'], ['down', 'Downstream points']] : cb0 === 'body' ? [['in', `In the ${o.bodyGene || 'Nanog'} gene body`], ['out', 'Elsewhere']]
              : (arr(o.screens).length ? arr(o.screens) : ['HP2396']).map(k => [k, RC.SCREEN_NAME[k] || k]);
            const setSh = (g, v) => { const m2 = Object.assign({}, o.shapes || {}); if (v) m2[g] = v; else delete m2[g]; set('shapes', Object.keys(m2).length ? m2 : null); };
            return groups.map(([g, l]) => W.field(l + ': shape', W.sel(RC.SHAPE_OPTS, (o.shapes || {})[g] || '', v => setSh(g, v)), true)); })(),
          ...(o.colorBy === 'chip' ? [
            W.field('ChIP-seq', W.sel(RC.CHIPS.map(k => [k, k]), o.colorChip || 'H3K27ac', v => set('colorChip', v === 'H3K27ac' ? null : v)), true),
            W.field('ChIP data', W.sel([['smooth', '500-bp rolling mean every 100 bp (as the tracks; 122.5–122.9 Mb)'], ['bins', 'binned (the whole 4C window)']], o.colorChipSource || 'smooth', v => set('colorChipSource', v === 'smooth' ? null : v)), false,
              'The signal at the integration’s own coordinate. The smoothed track does not reach the few integrations below 122.5 Mb; they are drawn grey (“no data”)'),
            ...(o.colorChipSource === 'bins' ? [
              W.field('Bin size', W.sel([['500', '500 bp'], ['1000', '1 kb'], ['2000', '2 kb'], ['5000', '5 kb'], ['10000', '10 kb']], String(num(o.colorChipBin, 500)), v => set('colorChipBin', +v === 500 ? null : +v)), true,
                'The mean of the 500-bp bins inside the bin (signal per 500 bp, so the numbers stay comparable between sizes)'),
              W.field('Bins', W.sel([['fixed', 'fixed along the genome'], ['centred', 'centred on each integration']], o.colorChipCentred ? 'centred' : 'fixed', v => set('colorChipCentred', v === 'centred' || null)), true,
                'Fixed: integrations in one bin share its value. Centred: each integration gets the window of that size around its own position')] : []),
            W.field('Colour scale', W.sel([['log1p', 'log10(signal + 1)'], ['lin', 'linear'], ['rank', 'rank (even use of the colours)']], o.chipScale || 'log1p', v => set('chipScale', v === 'log1p' ? null : v)), true),
            W.field('Colours', W.sel(RC.PAL_NAMES, o.chipPal || 'viridis', v => set('chipPal', v === 'viridis' ? null : v)), true),
            ...(o.chipPal === 'custom' ? [W.field('Low', W.inp('color', o.chipLow || '#f0f0f0', v => set('chipLow', v)), true),
              (() => { const r = W.el('div', 'row'), c = W.inp('color', o.chipMid || '#fdae61', v => set('chipMid', v)), on = W.chk(!!o.chipMid, v => set('chipMid', v ? (o.chipMid || '#fdae61') : null));
                c.disabled = !o.chipMid; r.append(on, c); return W.field('Middle (optional)', r, true); })(),
              W.field('High', W.inp('color', o.chipHigh || '#b2182b', v => set('chipHigh', v)), true)] : []),
            t('Reverse the colours', 'chipRev', false),
            (() => { const bar = W.el('div'); const st = RC.chipStops(o); bar.style.cssText = `height:10px;border-radius:3px;border:1px solid #ccc;margin:2px 0 6px;background:linear-gradient(90deg,${st.map((c, i) => c + ' ' + Math.round(i / (st.length - 1) * 100) + '%').join(',')})`; return bar; })(),
            ...(o.chipScale === 'rank' ? [] : [W.field('Range (signal)', pair(optNum('chipMin', 'min (0)'), optNum('chipMax', 'max (99th pct)')), false, 'Values beyond the range take the end colour')]),
            W.field('No-data colour', W.inp('color', o.naColor || '#d0d0d0', v => set('naColor', v)), true),
            t('Colour key', 'chipKey', true), t('Key background', 'chipKeyBg', false),
            W.field('Key size (×)', W.num(o.chipKeyScale || 1, v => set('chipKeyScale', v === 1 ? null : v), { min: 0.4, max: 3, step: 0.1 }), true),
            W.field('Key title', W.txt(o.chipKeyTitle || '', v => set('chipKeyTitle', v || null), { placeholder: (o.colorChip || 'H3K27ac') + ' ChIP' })),
            (() => { const r = W.el('div', 'row'), bt = W.el('button', 'btn small', 'Reset key position'); bt.type = 'button'; bt.disabled = !(o.chipKeyDx || o.chipKeyDy);
              bt.addEventListener('click', () => { delete o.chipKeyDx; set('chipKeyDy', null); }); r.append(bt); return W.field('Key position (drag it in the figure)', r, true); })()] : []),
          W.field('Gene body', W.sel(RC.bodyGenes().map(g => [g, g]), o.bodyGene || 'Nanog', v => set('bodyGene', v === 'Nanog' ? null : v)), true, 'TSS to transcript end of the gene model; used by “in a gene body or not” and by the statistics below'),
          ...(o.colorBy === 'body' ? [W.field('In the gene body', W.inp('color', o.bodyColor || '#e6550d', v => set('bodyColor', v)), true), W.field('Elsewhere', W.inp('color', o.otherColor || '#8c8c8c', v => set('otherColor', v)), true)] : []),
          W.field('Spearman ρ over', W.sel([['all', 'all integrations'], ['without', 'without those in the gene body'], ['both', 'both, one line each']], o.bodyStats || 'all', v => set('bodyStats', v === 'all' ? null : v)), true,
            'Leaves the integrations inside the chosen gene body out of ρ and ρ | distance (and, when only “without”, out of the loess curve); they stay in the plot'),
          ...rowFilters(), t('Bootstrap interval per integration', 'ciBars', false),
          W.field('Trend curve', W.sel([['none', 'none'], ['loess', 'loess (per colour)'], ['hill', 'Hill curve (logistic, per screen)']], o.fit || 'none', v => set('fit', v === 'none' ? null : v)), true),
          ...(o.fit === 'hill' ? [
            W.el('p', 'hint', 'log2 MFI = log2(1 + Emax·xⁿ / (Kⁿ + xⁿ)), as the Hill-exponent panel; x in its own units (1 / distance for distance). The units of x (per 1000, a probability, any reference) change K only, not n or the shape. With the contact probability capped at 1, the capped points all sit at x = 1.'),
            W.field('Bootstrap band', W.sel([['strat', 'blocks, stratified by contact (recommended)'], ['block', 'blocks, as sortseq_panels.R'], ['case', 'single integrations'], ['none', 'none']], ['block', 'case', 'none'].includes(o.hillBoot) ? o.hillBoot : 'strat',
              v => set('hillBoot', v === 'strat' ? null : v)), false,
              'Blocks: integrations in the same 10-kb block are resampled together (neighbours share 4C bins and are not independent). Stratified: blocks are drawn within ranges of contact, so every resample keeps high-contact integrations. Unstratified, as sortseq_panels.R: the high-contact integrations sit in two blocks around the TSS, so about one resample in eight has none. Single integrations treat neighbours as independent, which makes the interval too narrow. In every mode a refitted curve counts only over its own resample’s x range (the R script’s ribbon also counted curves extrapolated beyond it, which is what drove its upper edge far above the data). The band: the 2.5–97.5% pointwise range; n’s interval is printed with the fit.'),
            ...(o.hillBoot !== 'none' ? [W.field('Resamples', W.sel([['200', '200'], ['500', '500'], ['1000', '1000']], String(num(o.hillB, 200)), v => set('hillB', +v === 200 ? null : +v)), true, 'Computed in the background; the figure is redrawn when it is done'),
              ...(o.hillBoot !== 'case' ? [W.field('Block size (kb)', W.num(num(o.hillBlock, 10), v => set('hillBlock', v === 10 ? null : v), { min: 1, max: 50, step: 1 }), true)] : []),
              t('Show the band', 'hillBand', true), W.field('Band opacity', W.num(num(o.hillAlpha, 0.18), v => set('hillAlpha', v === 0.18 ? null : v), { min: 0, max: 1, step: 0.02 }), true)] : []),
            W.field('Separate curves', W.sel([['', 'one per screen'], ['side', 'upstream and downstream of the viewpoint'], ['body', `in and outside the ${o.bodyGene || 'Nanog'} gene body`]], o.hillSplit || '', v => set('hillSplit', v || null)), false,
              'Each group gets its own fit, band and n with its interval, so their exponents can be compared. The bootstrap resamples within each group. A group needs at least 8 integrations; its curve spans its own range of x'),
            ...(o.hillSplit ? [t('Curves in the groups’ colours', 'hillSplitColor', true, 'The side colours, or the gene-body colours, also when the points are coloured otherwise')] : []),
            W.field('Curve colour (not by screen)', W.inp('color', o.fitColor || '#222222', v => set('fitColor', v)), true)] : []),
          ...(o.fit === 'loess' ? [W.field('Loess span', W.num(num(o.span, 0.45), v => set('span', v), { min: 0.1, max: 1, step: 0.05 }), true)] : []),
          ...(o.fit === 'loess' || o.fit === 'hill' ? [
            t('Curves and bands over the points', 'curvesOnTop', false, 'Off: drawn under the points'),
            W.field('Curve width (×)', W.num(num(o.fitWidth, o.fit === 'hill' ? 1.4 : 1.3), v => set('fitWidth', v), { min: 0.3, max: 5, step: 0.1 }), true),
            ...(arr(o.screens).length ? arr(o.screens) : ['HP2396']).map((k, si, all) => W.field(`Line style: ${RC.SCREEN_NAME[k] || k}`,
              W.sel(RC.DASH_OPTS.map(([v, l]) => [v, v ? l : `default (${all.length > 1 && si % 2 ? 'dashed' : 'solid'})`]), (o.fitDash || {})[k] || '', v => {
                const m2 = Object.assign({}, o.fitDash || {}); if (v) m2[k] = v; else delete m2[k]; set('fitDash', Object.keys(m2).length ? m2 : null); }), true))] : []),
          t('ρ | distance in the statistics', 'statPartial', true, 'Spearman correlation with the distance to the viewpoint partialled out (on ranks), as the viewer'),
          t('p of ρ', 'statP', false, 'Treats integrations as independent; neighbours share 4C bins and smoothing windows, so this p is optimistic (the comparison panel uses a block bootstrap)'),
          t('ρ per side as well', 'statSides', false), src);
        break;
      case 'rcmcac': {
        const yk = RC.AC_Y[o.acY] ? o.acY : 'oeB', m0 = o.acMark || 'H3K27ac';
        s.append(W.field('ChIP-seq', W.sel(RC.CHIPS.map(k => [k, k]), m0, v => set('acMark', v === 'H3K27ac' ? null : v)), true),
          W.field('ChIP signal per bin', W.sel([['s7', '7-bin rolling mean, as the 4C'], ['bin', 'the 500-bp bin alone']], o.acHow || 's7', v => set('acHow', v === 's7' ? null : v)), true),
          W.field('y', W.sel(RC.AC_Y_OPTS, yk, v => set('acY', v === 'oeB' ? null : v)), true),
          t('Two quantities side by side', 'acPair', false, 'The contrast the panel is for: the mark against the depleted O/E, and against the cohesin-dependent ratio'),
          ...(o.acPair === true ? [W.field('… and y of the right panel', W.sel(RC.AC_Y_OPTS, RC.AC_Y[o.acY2] ? o.acY2 : 'l2d', v => set('acY2', v === 'l2d' ? null : v)), true),
            W.field('Letter of the right panel', W.txt(o.label2 || '', v => set('label2', v || null), { placeholder: 'none' }), true),
            W.field('Gap between them (× font)', W.num(num(o.acGap, 1.4), v => set('acGap', v === 1.4 ? null : v), { min: 0, max: 6, step: 0.1 }), true)] : []),
          mb('From (Mb)', 'start', M.from), mb('To (Mb)', 'end', M.to),
          W.field('Bin size', W.sel([['500', '500 bp (the export’s own bins)'], ['1000', '1 kb'], ['2000', '2 kb'], ['5000', '5 kb'], ['10000', '10 kb']], String(num(o.acBin, RES)), v => set('acBin', +v === RES ? null : +v)), true,
            'Larger bins are the mean of the 500-bp bins inside them, for both the ChIP and the 4C'),
          W.field('Leave out within ± kb of the viewpoint', W.num(num(o.acVpExclude, 0), v => set('acVpExclude', v || null), { min: 0, max: 100, step: 1 }), true,
            'The bins at the viewpoint carry no 4C value and drop out anyway; a wider gap also removes the steep shoulder'),
          W.field('x scale', W.sel(RC.AC_XS, o.acXs || 'log2p1', v => set('acXs', v === 'log2p1' ? null : v)), true, 'ρ is unchanged by any of these; only the picture changes'),
          ...(RC.AC_Y[yk].pos ? [W.field('y scale', W.sel([['lin', 'linear'], ['log10', 'log axis (y > 0)']], o.acYs || 'lin', v => set('acYs', v === 'lin' ? null : v)), true)] : []),
          W.field('Name of the control', W.txt(o.nameA || 'control', v => set('nameA', v || null)), true),
          W.field('Name of the depleted condition', W.txt(o.nameB || 'RAD21-depleted', v => set('nameB', v || null)), true),
          W.field('Title', W.txt(o.acTitle != null ? o.acTitle : '', v => set('acTitle', v == null ? null : v), { placeholder: `${m0} against the …` }), false, 'Empty: no title'),
          t('Title on the panel letter’s line', 'acTitleInline', false),
          W.field('Colour by', W.sel([['side', 'side of the viewpoint'], ['none', 'one colour'], ['dist', 'distance to the viewpoint']], o.acColorBy || 'side', v => set('acColorBy', v === 'side' ? null : v)), true),
          ...((o.acColorBy || 'side') === 'side' ? sides() : []),
          ...(o.acColorBy === 'none' ? [W.field('Point colour', W.inp('color', o.acColor || RC.AC_Y[yk].col(o), v => set('acColor', v)), true)] : []),
          ...(o.acColorBy === 'dist' ? [W.field('Colours', W.sel(RC.PAL_NAMES, o.chipPal || 'viridis', v => set('chipPal', v === 'viridis' ? null : v)), true),
            ...(o.chipPal === 'custom' ? [W.field('Low', W.inp('color', o.chipLow || '#f0f0f0', v => set('chipLow', v)), true), W.field('High', W.inp('color', o.chipHigh || '#b2182b', v => set('chipHigh', v)), true)] : []),
            t('Reverse the colours', 'chipRev', false), t('Colour key', 'chipKey', true),
            W.field('Key title', W.txt(o.acKeyTitle || '', v => set('acKeyTitle', v || null), { placeholder: 'distance to the viewpoint (bp)' }))] : []),
          W.field('Point opacity', W.num(num(o.acAlpha, 0.7), v => set('acAlpha', v === 0.7 ? null : v), { min: 0.05, max: 1, step: 0.05 }), true),
          t('Loess curve', 'acLoess', false), ...(o.acLoess === true ? [W.field('Loess span', W.num(num(o.acSpan, 0.45), v => set('acSpan', v === 0.45 ? null : v), { min: 0.1, max: 1, step: 0.05 }), true),
            W.field('Its colour', W.inp('color', o.acLoessColor || '#111111', v => set('acLoessColor', v)), true)] : []),
          W.field('Statistics', W.checks([['rho', 'Spearman ρ'], ['p', 'its p'], ['partial', 'ρ | distance'], ['pearson', 'Pearson r'], ['n', 'n']],
            ['rho', 'partial', 'n'].filter(k => o['acStat' + k[0].toUpperCase() + k.slice(1)] !== false).concat(o.acStatPearson === true ? ['pearson'] : [], o.acStatP === true ? ['p'] : []),
            v => { set('acStatRho', v.includes('rho') ? null : false); set('acStatP', v.includes('p') ? true : null); set('acStatPartial', v.includes('partial') ? null : false);
              set('acStatPearson', v.includes('pearson') ? true : null); set('acStatN', v.includes('n') ? null : false); }), false,
            'Bins are not independent: they overlap through the 7-bin smoothing and the ICE balancing, so the p is optimistic. ρ | distance is the rank partial correlation with the distance to the viewpoint, which is what tells you the association is not simply the decay.'),
          W.el('p', 'hint', `One point per bin of the 4C window — the locus itself, not the integrations. A bin is used only where every 4C quantity is defined, so the same ${RC.acStats(o, yk).n} bins stand behind each quantity and the correlations can be compared directly. ` +
            `Here ${m0} against the ${RC.AC_Y.oeB.short(o)} gives ρ = ${f2(RC.acStats(o, 'oeB').rho)}, against the ${RC.AC_Y.l2d.short(o)} ρ = ${f2(RC.acStats(o, 'l2d').rho)}.`), src);
        break;
      }
      case 'rcmccmp': {
        const ids = arr(o.entries).length ? arr(o.entries) : ['DMSO', 'IAA', 'DMSO>IAA'];
        s.append(W.field('View', W.sel([['scores', 'scores: estimates, intervals, pairwise differences'], ['resid', 'per entry: residual after distance against O/E']], o.view || 'scores', v => set('view', v === 'scores' ? null : v)), false),
          W.field('Screen', W.sel(scrOpts, o.screen || 'HP2396', v => set('screen', v)), true),
          W.field('Compare', W.checks(RC.ENTRY_IDS.concat(ids.filter(id => !RC.ENTRY_IDS.includes(id))).filter(id => entry(id)).map(id => [id, RC.entryLabel(id)]), ids, v => set('entries', v.length ? v : null)), false,
            'Every entry is scored on the same integrations: a row missing for one entry is dropped for all. A Δ4C entry is the differential 4C; its O/E is the fold change A/B.'),
          (() => { const r = W.el('div', 'row'), sa = W.sel(setOpts, 'WT', () => {}), sb = W.sel(setOpts, 'IAA', () => {}), bt = W.el('button', 'btn small', 'Add'); bt.type = 'button';
            bt.addEventListener('click', () => { if (sa.value === sb.value) return; const id = sa.value + '>' + sb.value; if (!ids.includes(id)) set('entries', ids.concat([id])); });
            r.append(sa, W.el('span', 'hint', 'vs'), sb, bt); return W.field('Add a differential 4C', r, false); })(),
          (() => { const r = W.el('div', 'row'), sa = W.sel(setOpts, 'WT', () => {}), sm = W.sel(RC.CHIPS.map(k => [k, k]), 'H3K27ac', () => {}), sx = W.sel(Object.entries(RC.XC_MODES), 'd4', () => {}), bt = W.el('button', 'btn small', 'Add'); bt.type = 'button';
            bt.addEventListener('click', () => { const id = ['xc', sx.value, sa.value, sm.value, 's7'].join(':'); if (!ids.includes(id)) set('entries', ids.concat([id])); });
            r.append(sa, W.el('span', 'hint', 'O/E with'), sm, sx, bt); return W.field('Add an O/E combined with ChIP-seq', r, false,
              'Its “contacts” are the combined value and its O/E: the ratio’s 2^ratio for the differential 4C, the value itself otherwise (so Rho and Rho O/E coincide there). ChIP: 7-bin rolling mean of 500-bp bins, scaled to mean 1.'); })());
        if ((o.view || 'scores') === 'scores') s.append(
          W.field('Statistics shown', W.checks([['rho', 'Rho'], ['partial', 'Rho | distance'], ['oe', 'Rho O/E']], arr(o.cmpStats).length ? arr(o.cmpStats) : ['rho', 'partial', 'oe'], v => set('cmpStats', v.length ? v : null)), false,
            'Rho: Spearman of contacts with the response (mostly distance). Rho | distance: the same with the distance to the viewpoint partialled out – what contacts explain that distance does not. Rho O/E: Spearman of observed/expected with the response.'),
          W.field('Pairwise differences in', W.sel([['partial', 'Rho | distance'], ['rho', 'Rho'], ['oe', 'Rho O/E']], o.stat || M.cmp.stat || 'partial', v => set('stat', v)), true),
          t('Pairwise differences', 'pairs', true), W.field('Values as text', W.sel([['', 'automatic (one column)'], ['1', 'always'], ['0', 'never']], o.values == null ? '' : o.values ? '1' : '0', v => set('values', v === '' ? null : v === '1')), true),
          W.field('x range', pair(optNum('xmin', 'min'), optNum('xmax', 'max'))));
        else s.append(W.field('Panels per row', W.num(num(o.cols, ids.length), v => set('cols', v), { min: 1, max: 10, step: 1 }), true), W.field('Panel height (px)', W.num(num(o.cellHeight, 150), v => set('cellHeight', v), { min: 60, max: 500, step: 5 }), true), t('Line (least squares)', 'resLine', true), ...sides());
        s.append(W.field('Blocks (kb)', W.num(num(o.block, M.cmp.block), v => set('block', v), { min: 1, max: 100, step: 1 }), true, 'The locus is cut into blocks of this size and blocks are resampled, not single integrations: neighbours share 4C bins and smoothing windows'),
          W.field('Resamples', W.num(num(o.reps, M.cmp.reps), v => set('reps', v), { min: 50, max: 5000, step: 50 }), true), W.field('Seed', W.num(num(o.seed, M.cmp.seed), v => set('seed', v), { min: 1, step: 1 }), true),
          ...rowFilters(),
          W.el('p', 'hint', 'As the viewer’s “Compare datasets”, with one difference: the viewer can also redraw each set’s viewpoint counts (Poisson) in every resample, which widens a shallow set’s interval. The export has no raw counts, so here the contacts are held fixed. The depth-matched (7.8 M) entries take depth out of the comparison instead.'), src);
        break;
      }
      case 'rcmc3d': {
        const V = RC.VIEWS3D, vb = W.el('div', 'row');
        [['session', 'as in the viewer'], ['home', 'oblique'], ['xy', 'y against x'], ['zy', 'y against z'], ['xz', 'from above']].forEach(([k, l]) => { const b = W.el('button', 'btn small', l); b.type = 'button';
          b.addEventListener('click', () => { o.yaw = +V[k].yaw.toFixed(4); set('pitch', +V[k].pitch.toFixed(4)); }); vb.append(b); });
        const rng = (k, lo, hi, def) => { const i = W.inp('range', num(o[k], def), v => set(k, +v)); i.min = lo; i.max = hi; i.step = 0.01; return i; };
        s.append(W.field('Screens', W.checks(scrOpts, arr(o.screens).length ? arr(o.screens) : ['HP2396'], v => set('screens', v.length ? v : null))),
          ...qPicker('x3', 'oe:DMSO', 'x'), W.field('x scale', W.sel([['log2p1', 'log2(x + 1)'], ['log10', 'log10'], ['lin', 'linear']], o.xs3 || 'log2p1', v => set('xs3', v === 'log2p1' ? null : v)), true),
          ...qPicker('z3', 'oe:IAA', 'z (depth)'), W.field('z scale', W.sel([['log2p1', 'log2(x + 1)'], ['log10', 'log10'], ['lin', 'linear']], o.zs3 || 'log2p1', v => set('zs3', v === 'log2p1' ? null : v)), true),
          W.el('p', 'hint', 'y is the response (log2 MFI).'),
          W.field('View', vb), W.field('Turn (yaw)', rng('yaw', -3.1416, 6.2832, -0.65), true), W.field('Tilt (pitch)', rng('pitch', 0, 1.5708, 0.42), true),
          W.field('Zoom', W.num(num(o.zoom, 1), v => set('zoom', v), { min: 0.3, max: 3, step: 0.05 }), true), W.field('Height (px)', W.num(num(o.height, 320), v => set('height', v), { min: 120, max: 900, step: 10 }), true),
          W.field('y range', pair(optNum('ymin', 'min'), optNum('ymax', 'max'))),
          W.field('Colour by', W.sel([['side', 'side of the viewpoint'], ['screen', 'screen']], o.colorBy || 'side', v => set('colorBy', v === 'side' ? null : v)), true), ...sides(),
          t('Nearer points larger', 'depthSize', true), t('Grid on the far walls', 'grid3', true), W.field('Point opacity', W.num(num(o.ptAlpha3, 0.85), v => set('ptAlpha3', v), { min: 0.05, max: 1, step: 0.05 }), true),
          ...rowFilters(), src);
        break;
      }
    }
  };
})();
