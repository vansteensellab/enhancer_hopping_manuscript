/* Nanog Locus Explorer - genome-wide "promoter rules" panels for the figure composer
   (data: window.EPR pairs with the promoter features of EP_rules_DESeq2.Rmd, section 5b).
     competence      which promoters respond: promoter class x micro-C contact
     responsiveness  TPM added to the enhancer allele against contact, with Nanog at the locus as the reference line
     ladder          responses by the rank of the TSS among a site's genes, one lane per site
     insulation      bound CTCF motifs between the site and the promoter
     genepos         where the site sits relative to the gene: upstream, in the body, past the 3' end
   A response is an allele-specific padj below the alpha of the analysis with log2FC > 0. */
(function () {
  'use strict';
  const E = window.EPR, P = window.Plots;
  const GW = { ok: !!(E && E.pairs && E.pairs.pclass) };
  window.GW = GW;
  if (!GW.ok) return;
  const arr = v => Array.isArray(v) ? v : (v == null ? [] : [v]);
  const rowsOf = o => { const k = Object.keys(o); return arr(o[k[0]]).map((_, i) => Object.fromEntries(k.map(kk => [kk, arr(o[kk])[i]]))); };
  const PAIRS = rowsOf(E.pairs), ALPHA = E.meta.alpha || 0.05, SITES = new Map(rowsOf(E.sites || {}).map(s => [s.clone, s]));
  if (window.EP && window.EP.applyShrinkPrior) window.EP.applyShrinkPrior(PAIRS);   // shr_enh follows the figure's apeglm prior setting (ep.js, 24 Nov 2026)
  const S = P.S, T = P.T;

  // ------------------------------------------------------------------ colours and classes
  // Two ways to class a promoter: by the marks alone (E14 2i H3K27me3 / H3K4me3, thresholds from the genome-wide
  // bimodal distributions), or by CpG island first (pclass from the Rmd).
  const MARK_CLASSES = ['Polycomb (H3K27me3)', 'active (H3K4me3 only)', 'unmarked'];
  const CGI_CLASSES = ['CGI, Polycomb', 'CGI, active', 'CGI, unmarked', 'non-CGI'];
  const CLASS_COL = { 'Polycomb (H3K27me3)': '#8B3A62', 'active (H3K4me3 only)': '#1b9e77', 'unmarked': '#9a9a9a',
                      'CGI, Polycomb': '#8B3A62', 'CGI, active': '#1b9e77', 'CGI, unmarked': '#7fa7c9', 'non-CGI': '#9a9a9a' };
  const THR = E.meta.promoter || {};
  const markClass = r => r.k4 == null || r.k27 == null ? null : r.k27 > THR.k27_threshold ? MARK_CLASSES[0] : r.k4 > THR.k4_threshold ? MARK_CLASSES[1] : MARK_CLASSES[2];
  const byCgi = o => o.classBy === 'cgi';
  const classOf = (o, r) => byCgi(o) ? r.pclass : markClass(r);
  const classList = o => byCgi(o) ? CGI_CLASSES : MARK_CLASSES;
  const isBase = (o, c) => byCgi(o) ? c === 'non-CGI' : c === 'unmarked';          // the reference class in the stratified test
  const CTCF_CLS = ['0', '1–2', '≥ 3'];
  const CTCF_COL = { '0': '#e08214', '1–2': '#6a8fc7', '≥ 3': '#2d3a8c' };
  const SIG = '#b2182b', NS = '#bdbdbd';
  GW.MARK_CLASSES = MARK_CLASSES; GW.CGI_CLASSES = CGI_CLASSES; GW.CLASS_COL = CLASS_COL; GW.CTCF_COL = CTCF_COL;
  const classCol = (o, c) => (o.classColors && o.classColors[c]) || CLASS_COL[c] || '#777777';
  const ctcfCol = (o, c) => (o.ctcfColors && o.ctcfColors[c]) || CTCF_COL[c];

  // pairs shown: sites of the chosen kinds, genes within the window, allele-specific estimate present
  // padj comes from EP.q: the family the figure's switch picks (local: every pair within ±1 Mb; or genome-wide per site). The pairs
  // drawn are always those within ±1 Mb; the distance and gene types below only choose what is drawn.
  // withUntested keeps the genes of the family that DESeq2 could not test (too few allelic reads): tested = false.
  const EPX = window.EP || {};
  const qOf = r => EPX.q ? EPX.q(r, 'ase') : r.ase_q;
  GW.window = o => { const def = EPX.window ? EPX.window() : E.meta.window, cap = EPX.maxWindow ? EPX.maxWindow() : def; return Math.min(o.window || def, cap); };
  // the class of a site / of a pair's site: Nanog TAD ('locus') or ectopic, from the figure's TAD range (ep.js EP.kindOf; 15 Nov 2026); without ep.js the exported kind
  const kindOfSite = c => { const s = SITES.get(c) || {}; return window.EP && window.EP.kindOfClone ? window.EP.kindOfClone(c, s.kind) : s.kind; };
  const kindOfRow = r => (window.EP && window.EP.kindOf ? window.EP.kindOf(r) : r.kind);
  GW.kindOfSite = kindOfSite; GW.kindOfRow = kindOfRow;
  // a clone left out of the paper (cl65; ep.js EP.LEFT_OUT, switched by board.keepLeftOut) has no pairs and no lane
  const keepClone = c => !(window.EP && window.EP.keepClone) || window.EP.keepClone(c);
  GW.pairs = function (o, withUntested) {
    const kinds = o.kinds && o.kinds.length ? o.kinds : ['ectopic'], w = GW.window(o);
    return PAIRS.filter(r => keepClone(r.clone) && (EPX.inFamily ? EPX.inFamily(r) : r.in_family) && (!EPX.typeOk || EPX.typeOk(r, o.types)) && kinds.includes(kindOfRow(r)) && r.gene !== 'GFP' && Math.abs(r.dist) <= w &&
        (withUntested || (Number.isFinite(r.lfc_enh) && qOf(r) != null)))
      .map(r => { const q = qOf(r), tested = Number.isFinite(r.lfc_enh) && q != null;
        return Object.assign({}, r, { kind: kindOfRow(r), q, tested, up: tested && q < ALPHA && r.lfc_enh > 0, site: (SITES.get(r.clone) || {}).pos }); });
  };
  // ---- the lanes of the grouped ladder, shared by the drawing (GW.ladder) and the legend (legend_text.js; 15 Nov 2026)
  // Every site of the chosen kinds with at least one gene in the window gets a lane. A site with no gene in the window at all (cl65: no protein-coding gene within ±200 kb)
  // used to be left out; with o.emptySites (on unless false) it gets an empty lane in its category, like the Δ-5SE clones that have no site (o.noInt).
  GW.ladderKinds = o => (o.ladderGroup && !(o.kinds && o.kinds.length) ? ['ectopic', 'locus', 'WT'] : (o.kinds && o.kinds.length ? o.kinds : ['ectopic']));
  GW.emptySites = (o, rows0, withUT) => {
    if (!o.ladderGroup || o.emptySites === false) return [];
    const kinds = GW.ladderKinds(o), any = new Set((withUT ? rows0 : GW.pairs(Object.assign({}, o, { kinds }), true)).map(r => r.clone));   // genes of any kind of test result count as "a gene in the window"
    return [...SITES.keys()].filter(c => keepClone(c) && kinds.includes(kindOfSite(c)) && !any.has(c));
  };
  // the category of a clone: the Δ-5SE controls, near-WT, Nanog-locus, second -5SE (MVS), else an ectopic integration
  GW.catOfClone = (c, recs) => { const r = recs.get(c), k = kindOfSite(c); if (r && r.control) return 'del'; if (k === 'WT' || (r && r.group === 'WT')) return 'wt'; if (k === 'locus') return 'locus'; if (k === 'second copy') return 'second'; return 'ectopic'; };
  // every lane the panel draws, unordered: [{c, cat, empty?, none?}]; also the window (kb) and what the sites are
  GW.ladderLanes = (o, clones) => {
    const withUT = o.untested !== 'exclude', rows0 = GW.pairs(Object.assign({}, o, { kinds: GW.ladderKinds(o) }), withUT), recs = new Map((clones || []).map(c => [c.clone, c]));
    const have = new Set(rows0.map(r => r.clone)), empty = GW.emptySites(o, rows0, withUT), lanes = [...have].concat(empty).map(c => ({ c, cat: GW.catOfClone(c, recs), empty: empty.includes(c) }));
    if (o.ladderGroup && o.noInt !== false) recs.forEach(r => { if (r.control && !r.chr && !have.has(r.clone)) lanes.push({ c: r.clone, cat: 'del', none: true }); });
    return { lanes, empty, windowKb: GW.window(o) / 1e3, site: c => SITES.get(c) || {} };
  };
  const nCtcf = (o, r) => o.strong ? r.n_ctcf_strong : r.n_ctcf;
  const ctcfClass = n => n === 0 ? '0' : n <= 2 ? '1–2' : '≥ 3';
  const kb = v => (Math.abs(v) >= 1e5 ? Math.round(v / 1e3) : +(v / 1e3).toFixed(1)) + ' kb';
  const pct = v => Math.round(v * 100) + '%';

  // ------------------------------------------------------------------ statistics
  const Z = 1.959964;
  function wilson(k, n) {
    if (!n) return [NaN, NaN];
    const p = k / n, z2 = Z * Z, d = 1 + z2 / n, c = p + z2 / (2 * n), h = Z * Math.sqrt(p * (1 - p) / n + z2 / (4 * n * n));
    return [Math.max(0, (c - h) / d), Math.min(1, (c + h) / d)];
  }
  function erf(x) {                                                  // Abramowitz & Stegun 7.1.26
    const s = Math.sign(x); x = Math.abs(x); const t = 1 / (1 + 0.3275911 * x);
    return s * (1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x));
  }
  const pnorm = z => 0.5 * (1 + erf(z / Math.SQRT2)), p2 = z => Math.min(1, 2 * (1 - pnorm(Math.abs(z))));
  function lgamma(x) {                                               // Lanczos
    const g = [676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61503916999185, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1; let a = 0.99999999999980993; const t = x + 7.5;
    g.forEach((c, i) => { a += c / (x + i + 1); });
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }
  function ibeta(a, b, x) {                                          // regularized incomplete beta (Numerical Recipes)
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    const cf = (a, b, x) => { let c = 1, d = 1 - (a + b) * x / (a + 1); d = 1 / (Math.abs(d) < 1e-30 ? 1e-30 : d); let h = d;
      for (let m = 1; m <= 200; m++) { const m2 = 2 * m; let aa = m * (b - m) * x / ((a + m2 - 1) * (a + m2));
        d = 1 + aa * d; d = 1 / (Math.abs(d) < 1e-30 ? 1e-30 : d); c = 1 + aa / c; c = Math.abs(c) < 1e-30 ? 1e-30 : c; h *= d * c;
        aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1)); d = 1 + aa * d; d = 1 / (Math.abs(d) < 1e-30 ? 1e-30 : d);
        c = 1 + aa / c; c = Math.abs(c) < 1e-30 ? 1e-30 : c; const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-12) break; } return h; };
    return x < (a + 1) / (a + b + 2) ? bt * cf(a, b, x) / a : 1 - bt * cf(b, a, 1 - x) / b;
  }
  const pt = (t, df) => { const x = df / (df + t * t), p = 0.5 * ibeta(df / 2, 0.5, x); return t > 0 ? 1 - p : p; };
  function qt(p, df) { let lo = -50, hi = 50; for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (pt(m, df) < p) lo = m; else hi = m; } return (lo + hi) / 2; }
  function solve(A, b) {                                             // Gauss-Jordan; returns {x, inv} or null
    const n = A.length, M = A.map((r, i) => r.concat(b ? [b[i]] : []).concat(r.map((_, j) => +(i === j))));
    const w = M[0].length;
    for (let c = 0; c < n; c++) {
      let piv = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
      if (Math.abs(M[piv][c]) < 1e-12) return null;
      [M[c], M[piv]] = [M[piv], M[c]];
      const d = M[c][c]; for (let j = 0; j < w; j++) M[c][j] /= d;
      for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c]; if (f) for (let j = 0; j < w; j++) M[r][j] -= f * M[c][j]; }
    }
    const off = b ? 1 : 0;
    return { x: b ? M.map(r => r[n]) : null, inv: M.map(r => r.slice(n + off)) };
  }
  // logistic regression by IRLS; rows of X start with 1. null when it does not converge (e.g. complete separation)
  function logit(X, y) {
    const p = X[0].length; let b = new Array(p).fill(0);
    for (let it = 0; it < 60; it++) {
      const A = Array.from({ length: p }, () => new Array(p).fill(0)), v = new Array(p).fill(0);
      X.forEach((xi, i) => { const eta = xi.reduce((s, x, j) => s + x * b[j], 0), mu = 1 / (1 + Math.exp(-eta)), w = Math.max(mu * (1 - mu), 1e-10), z = eta + (y[i] - mu) / w;
        for (let j = 0; j < p; j++) { v[j] += xi[j] * w * z; for (let k = 0; k < p; k++) A[j][k] += xi[j] * w * xi[k]; } });
      const s = solve(A, v); if (!s) return null;
      const d = Math.max(...s.x.map((x, j) => Math.abs(x - b[j]))); b = s.x;
      if (b.some(x => !Number.isFinite(x) || Math.abs(x) > 25)) return null;
      if (d < 1e-9) return { b, V: s.inv, se: s.inv.map((r, j) => Math.sqrt(r[j])) };
    }
    return null;
  }
  function ols(xs, ys) {                                             // y = a + b x with a 95% band for the mean
    const n = xs.length; if (n < 3) return null;
    const mx = xs.reduce((s, v) => s + v, 0) / n, my = ys.reduce((s, v) => s + v, 0) / n;
    let sxx = 0, sxy = 0; xs.forEach((x, i) => { sxx += (x - mx) ** 2; sxy += (x - mx) * (ys[i] - my); });
    if (!(sxx > 0)) return null;
    const b = sxy / sxx, a = my - b * mx, sse = xs.reduce((s, x, i) => s + (ys[i] - a - b * x) ** 2, 0), s2 = sse / (n - 2), tq = qt(0.975, n - 2);
    const seb = Math.sqrt(s2 / sxx);
    return { a, b, n, seb, lo: b - tq * seb, hi: b + tq * seb, p: 2 * (1 - pt(Math.abs(b / seb), n - 2)),
             at: x => a + b * x, band: x => tq * Math.sqrt(s2 * (1 / n + (x - mx) ** 2 / sxx)) };
  }
  function olsMulti(X, y) {                                          // least squares with several predictors (rows of X start with 1)
    const p = X[0].length, n = X.length; if (n <= p) return null;
    const A = Array.from({ length: p }, () => new Array(p).fill(0)), v = new Array(p).fill(0);
    X.forEach((xi, i) => { for (let j = 0; j < p; j++) { v[j] += xi[j] * y[i]; for (let k = 0; k < p; k++) A[j][k] += xi[j] * xi[k]; } });
    const s = solve(A, v); if (!s) return null;
    const b = s.x, sse = X.reduce((acc, xi, i) => acc + (y[i] - xi.reduce((t, x, j) => t + x * b[j], 0)) ** 2, 0), s2 = sse / (n - p);
    const se = s.inv.map((r, j) => Math.sqrt(s2 * r[j]));
    return { b, se, p: b.map((bj, j) => 2 * (1 - pt(Math.abs(bj / se[j]), n - p))) };
  }
  // exact conditional test of a common odds ratio in 2x2xK tables (as mantelhaen.test(exact = TRUE)): tables [[a,b],[c,d]]
  function cmhExact(tabs) {
    const lchoose = (n, k) => lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1);
    let dist = [1], lo0 = 0, obs = 0;
    tabs.forEach(([[a, b], [c, d]]) => {
      const r1 = a + b, c1 = a + c, n = a + b + c + d, lo = Math.max(0, r1 + c1 - n), hi = Math.min(r1, c1);
      const pm = []; for (let k = lo; k <= hi; k++) pm.push(Math.exp(lchoose(c1, k) + lchoose(n - c1, r1 - k) - lchoose(n, r1)));
      const nd = new Array(dist.length + pm.length - 1).fill(0);
      dist.forEach((u, i) => pm.forEach((v, j) => { nd[i + j] += u * v; })); dist = nd; lo0 += lo; obs += a;
    });
    const tot = dist.reduce((s, v) => s + v, 0), po = dist[obs - lo0] / tot;
    return Math.min(1, dist.reduce((s, v) => s + (v / tot <= po * (1 + 1e-7) ? v / tot : 0), 0));
  }
  function trendTest(k, n, scores) {                                 // Cochran-Armitage, as prop.trend.test
    const N = n.reduce((s, v) => s + v, 0), pbar = k.reduce((s, v) => s + v, 0) / N;
    const sx = scores.reduce((s, x, i) => s + n[i] * x, 0), sxx = scores.reduce((s, x, i) => s + n[i] * x * x, 0);
    const num = scores.reduce((s, x, i) => s + x * (k[i] - n[i] * pbar), 0), v = pbar * (1 - pbar) * (sxx - sx * sx / N);
    return v > 0 ? p2(num / Math.sqrt(v)) : NaN;
  }
  const fmtP = q => P.fmtP(q);
  GW.stat = { wilson, logit, ols, cmhExact, trendTest, qt, pt };

  // ------------------------------------------------------------------ shared drawing
  function frame(o, ctx, H, opts) {                                  // svg, style, panel letter, title and plot margins
    const pal = ctx.pal, st = P.sty(o, ctx, 'circle'), f = st.F, W = ctx.width, s = P.svgRoot(W, H, pal);
    P.panelLabel(s, o.label, st, pal);
    const title = o.showTitle === false ? null : (o.title || opts.title);
    if (title) T(s, o.label ? st.letter * 0.95 + f * 0.5 : 2, o.label ? st.letter * 0.94 : st.title, title, { 'font-size': st.title, fill: pal.ink, 'font-weight': 600 });
    const top = o.label ? P.topOf(o, st) : (title ? st.title * 1.45 : P.topOf(o, st));  // the title shares the letter's line
    const m = { l: P.ml(st, st.tick * 3.2 + st.lab * 1.6), r: f * 0.8, t: top + f * 0.4, b: st.tick * 1.7 + st.lab * 1.6 };
    return { s, st, f, W, pal, m };
  }
  // legend rows above a plot; the title goes in front when everything fits on one row, else on a line of its own.
  // Returns the y below the legend.
  function legendRow(s, st, pal, items, x0, y0, x1, title) {
    return y0 + P.legendBlock(s, items, st, pal, { x0, x1, y: y0 }, { dir: 'h', title }).h;
  }

  // stats lines above a plot; returns the y below them
  function statLines(s, st, pal, lines, x0, y0) {
    return y0 + P.statsBlock(s, lines, st, pal, { x0, x1: x0 + 1e4, y: y0 }, { fs: st.annot, lh: 1.2 }).h;
  }
  // greedy labels beside points: first of eight slots clear of points and earlier labels, inside [x0, x1] x [y0, y1]
  function placeLabels(g, items, occupied, bounds, st, pal) {
    const fs = st.annot * 0.95, gap = st.F * 0.42, boxes = occupied.slice();
    items.forEach(it => {
      const w = it.label.length * fs * 0.55, h = fs * 0.9, px = it.x, py = it.y;
      const cands = [[px + gap, py + h * 0.35, 'start'], [px - gap, py + h * 0.35, 'end'], [px - w / 2, py - gap - h * 0.1, 'start'], [px - w / 2, py + gap + h, 'start'],
        [px + gap * 0.7, py - gap * 0.7, 'start'], [px - gap * 0.7, py - gap * 0.7, 'end'], [px + gap * 0.7, py + gap * 0.7 + h, 'start'], [px - gap * 0.7, py + gap * 0.7 + h, 'end']];
      for (const [lx, ly, an] of cands) {
        const bx = an === 'end' ? lx - w : lx, bb = [bx, ly - h, bx + w, ly + h * 0.15];
        if (bb[0] < bounds[0] || bb[2] > bounds[2] || bb[1] < bounds[1] || bb[3] > bounds[3]) continue;
        if (boxes.some(q => !(bb[2] < q[0] || bb[0] > q[2] || bb[3] < q[1] || bb[1] > q[3]))) continue;
        boxes.push(bb); T(g, lx, ly, it.label, { 'text-anchor': an, 'font-size': fs, 'font-style': 'italic', fill: pal.ink }); break;
      }
    });
  }
  // dot + Wilson 95% interval per series, clustered within each category of x; data: [{ci, si, k, n}]
  function rateDots(o, ctx, spec) {
    const H = o.height || 210, { s, st, f, W, pal, m } = frame(o, ctx, H, { title: spec.title });
    const cats = spec.cats, ser = spec.series, nc = cats.length, ns = ser.length;
    let yTop = m.t;                                                    // stats and legend sit above the plot area
    if (o.stats !== false && spec.stats) yTop = statLines(s, st, pal, spec.stats, m.l, yTop) + f * 0.15;
    if (o.legend !== false && ns > 1) yTop = legendRow(s, st, pal, ser.map(q => ({ label: q.label, color: q.color })), m.l, yTop, W - m.r, spec.legendTitle) + f * 0.1;
    const band = (W - m.l - m.r) / nc, y = P.lin(0, 1, H - m.b, yTop + st.annot * 1.5);
    const g = S('g', null, s);
    [0, 0.25, 0.5, 0.75, 1].forEach(v => S('line', { x1: m.l, x2: W - m.r, y1: y(v), y2: y(v), stroke: pal.grid, 'stroke-width': 0.5 }, g));
    P.axisY(s, y, m.l, pal, st, { ticks: Object.assign([0, 0.25, 0.5, 0.75, 1], { step: 0.25 }), fmt: pct });
    S('line', { x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    const step = Math.min(band * 0.8 / Math.max(1, ns), f * 2.6), r = f * 0.36 * st.ptSize;
    cats.forEach((c, ci) => {
      const cx = m.l + band * (ci + 0.5);
      T(s, cx, H - m.b + st.tickLen + 1 + st.tick, c, { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink });
      ser.forEach((sr, si) => {
        const d = spec.data.find(q => q.ci === ci && q.si === si); if (!d || !d.n) return;
        const x = cx + (si - (ns - 1) / 2) * step, rate = d.k / d.n, [lo, hi] = wilson(d.k, d.n);
        S('line', { x1: x, x2: x, y1: y(lo), y2: y(hi), stroke: sr.color, 'stroke-width': 1.1 * st.lineW }, g);
        [lo, hi].forEach(v => S('line', { x1: x - r * 0.6, x2: x + r * 0.6, y1: y(v), y2: y(v), stroke: sr.color, 'stroke-width': 1.1 * st.lineW }, g));
        P.tip(P.mark(g, 'circle', x, y(rate), r, sr.color, Object.assign({}, st, { ptAlpha: 1 })), `${sr.label} · ${c}`,
          [['activated', `${d.k} of ${d.n} (${pct(rate)})`], ['95% interval (Wilson)', `${pct(lo)}–${pct(hi)}`]]);
        if (o.counts !== false) T(s, x, y(hi) - st.annot * 0.45, `${d.k}/${d.n}`, { 'text-anchor': 'middle', 'font-size': st.annot * 0.85, fill: pal.ink2 });
      });
    });
    if (spec.xsub) T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, spec.xsub, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    P.yTitle(s, st.lab * 0.9, (yTop + H - m.b) / 2, o.ylab || spec.ylab || 'Activated', st, pal);
    return s;
  }
  // legend block; anchor 'end' right-aligns it at x
  function legend(s, st, pal, items, x, y, anchor, title) {
    const f = st.F, w = Math.max(...items.map(i => i.label.length), title ? title.length * 0.9 : 0) * st.tick * 0.52 + f * 1.3;
    const x0 = anchor === 'end' ? x - w : x; let yy = y + st.tick * 0.9;
    if (title) { T(s, x0, yy, title, { 'font-size': st.tick * 0.85, fill: pal.ink2 }); yy += st.tick * 1.15; }
    items.forEach(it => {
      if (it.line) S('line', { x1: x0, x2: x0 + f * 0.9, y1: yy - st.tick * 0.32, y2: yy - st.tick * 0.32, stroke: it.color, 'stroke-width': 1.4 }, s);
      else P.mark(s, it.shape || 'circle', x0 + f * 0.45, yy - st.tick * 0.32, f * 0.3, it.hollow ? 'none' : it.color,
        Object.assign({}, st, { ptAlpha: 1, ptStroke: !!it.hollow || st.ptStroke, ptStrokeCol: it.hollow ? it.color : st.ptStrokeCol, ptStrokeW: it.hollow ? 0.9 : st.ptStrokeW }));
      T(s, x0 + f * 1.3, yy, it.label, { 'font-size': st.tick * 0.9, fill: pal.ink });
      yy += st.tick * 1.2;
    });
    return yy;
  }
  const tercile = (vals) => { const v = vals.filter(Number.isFinite).sort((a, b) => a - b); const q = p => v[Math.min(v.length - 1, Math.floor(p * (v.length - 1)))]; return [q(1 / 3), q(2 / 3)]; };
  const logGrid = (lo, hi, n) => Array.from({ length: n }, (_, i) => lo + (hi - lo) * i / (n - 1));

  // ================================================================== 1. promoter competence
  GW.competence = function (o, ctx) {
    const view = o.view || 'prob', xk = o.x || 'c2k';
    const rows = GW.pairs(o).map(r => Object.assign(r, { cls: classOf(o, r) })).filter(r => r.cls && Number.isFinite(r[xk]) && r[xk] > 0);
    const present = classList(o).filter(c => rows.some(r => r.cls === c));
    const cnt = c => { const rr = rows.filter(r => r.cls === c); return [rr.filter(r => r.up).length, rr.length]; };
    const leg = present.map(c => { const [k, n] = cnt(c); return { label: `${c} (${k}/${n})`, color: classCol(o, c) }; });
    const [t1, t2] = tercile(rows.map(r => r[xk])), third = v => v <= t1 ? 0 : v <= t2 ? 1 : 2;
    // CGI vs non-CGI, stratified by contact third
    const tabs = [0, 1, 2].map(ti => { const rr = rows.filter(r => third(r[xk]) === ti), cg = rr.filter(r => !isBase(o, r.cls)), nc = rr.filter(r => isBase(o, r.cls));
      return [[cg.filter(r => r.up).length, cg.filter(r => !r.up).length], [nc.filter(r => r.up).length, nc.filter(r => !r.up).length]]; })
      .filter(t => t[0][0] + t[0][1] > 0 && t[1][0] + t[1][1] > 0);
    const cmhP = tabs.length ? cmhExact(tabs) : NaN;
    const statTxt = `${byCgi(o) ? "CGI vs non-CGI" : "marked vs unmarked"}, at equal contact: p = ${fmtP(cmhP)}`;
    const xlab = xk === 'dist' ? '|TSS − site|' : `micro-C contact, site–TSS (${xk.slice(1, -1)} kb)`;
    if (view === 'rate') {
      const data = []; present.forEach((c, si) => [0, 1, 2].forEach(ci => { const rr = rows.filter(r => r.cls === c && third(r[xk]) === ci); data.push({ ci, si, k: rr.filter(r => r.up).length, n: rr.length }); }));
      return rateDots(o, ctx, { title: 'Response by promoter class', cats: ['low', 'mid', 'high'], xsub: 'micro-C contact, site–TSS (thirds)',
        series: present.map(c => ({ label: c, color: classCol(o, c) })), data, stats: [statTxt] });
    }
    if (view === 'scatter') {
      const pts = rows.map(r => ({ x: r[xk], y: r.shr_enh, color: classCol(o, r.cls), hollow: !r.up, r: r.up ? 1.15 : 0.95, alpha: r.up ? 0.95 : 0.8, z: r.up ? 1 : 0,
        label: r.gene, labelSig: r.up, italic: true, tip: tipOf(r) }));
      return P.scatterPanel(Object.assign({ height: 230, legendPos: 'top', statsPos: 'top' }, o), ctx, { title: o.showTitle === false ? null : 'Response by promoter class', xlab, ylab: 'log2FC, enhancer allele (shrunken)',
        xlog: true, pts, hlines: [0], stats: statTxt.split('; '), legend: leg.concat([{ label: 'not activated', color: '#777777', hollow: true }]), titleInline: true });
    }
    // 'prob': P(activated) against contact. One logistic fit over all promoters (black, 95% band), a thin curve per
    // class, and every pair as a dot in a strip above (activated) or below (not), one strip row per class.
    const H = o.height || 245, { s, st, f, W, pal, m } = frame(o, ctx, H, { title: 'Response by promoter class' });
    const lfit = (rr) => { const k = rr.filter(r => r.up).length; if (k < 2 || rr.length - k < 2) return null;
      return logit(rr.map(r => [1, Math.log10(r[xk])]), rr.map(r => +r.up)); };
    const pooled = lfit(rows), pContact = pooled ? p2(pooled.b[1] / pooled.se[1]) : NaN;
    let yTop = m.t;
    if (o.stats !== false) yTop = statLines(s, st, pal, [`contact: p = ${fmtP(pContact)}`, statTxt], m.l, yTop) + f * 0.1;
    if (o.legend !== false) yTop = legendRow(s, st, pal, leg.concat(pooled && o.pooled !== false ? [{ label: 'all promoters', color: pal.ink, line: true }] : []), m.l, yTop, W - m.r) + f * 0.25;
    const lx = rows.map(r => Math.log10(r[xk])), xr = [Math.min(...lx), Math.max(...lx)], padx = (xr[1] - xr[0]) * 0.04;
    const x = P.lin(xr[0] - padx, xr[1] + padx, m.l, W - m.r);
    const nS = present.length, sh = st.annot * 0.95;                           // one dot row per class in each strip
    const stripTop = yTop, yTopP = stripTop + nS * sh + f * 0.45, yBot = H - m.b - nS * sh - f * 0.45;
    const y = P.lin(0, 1, yBot, yTopP);
    const g = S('g', null, s);
    [0, 0.25, 0.5, 0.75, 1].forEach(v => S('line', { x1: m.l, x2: W - m.r, y1: y(v), y2: y(v), stroke: pal.grid, 'stroke-width': 0.5 }, g));
    S('rect', { x: m.l, y: stripTop, width: W - m.l - m.r, height: yTopP - stripTop - f * 0.25, fill: pal.grid, 'fill-opacity': 0.35 }, g);
    S('rect', { x: m.l, y: yBot + f * 0.25, width: W - m.l - m.r, height: H - m.b - yBot - f * 0.25, fill: pal.grid, 'fill-opacity': 0.35 }, g);
    const curve = (fit, xs0) => logGrid(Math.min(...xs0), Math.max(...xs0), 60).map(v => {
      const eta = fit.b[0] + fit.b[1] * v, se = Math.sqrt(fit.V[0][0] + 2 * v * fit.V[0][1] + v * v * fit.V[1][1]), inv = e => 1 / (1 + Math.exp(-e));
      return [v, inv(eta), inv(eta - Z * se), inv(eta + Z * se)]; });
    const band = (pr, col, a) => { const up = pr.map(q => x(q[0]).toFixed(2) + ',' + y(q[3]).toFixed(2)), dn = pr.slice().reverse().map(q => x(q[0]).toFixed(2) + ',' + y(q[2]).toFixed(2));
      S('path', { d: 'M' + up.join('L') + 'L' + dn.join('L') + 'Z', fill: col, 'fill-opacity': a, stroke: 'none' }, g); };
    const line = (pr, col, w, dash) => S('path', { d: 'M' + pr.map(q => x(q[0]).toFixed(2) + ',' + y(q[1]).toFixed(2)).join('L'), fill: 'none', stroke: col,
      'stroke-width': w * st.lineW, 'stroke-linecap': 'round', 'stroke-dasharray': dash || null }, g);
    const pooledPr = pooled ? curve(pooled, lx) : null;
    if (pooledPr && o.pooled !== false && o.bands !== false) band(pooledPr, pal.ink, 0.1);
    if (o.classCurves !== false) present.forEach(c => { const rr = rows.filter(r => r.cls === c), fit = lfit(rr); if (!fit) return;
      const pr = curve(fit, rr.map(r => Math.log10(r[xk])));
      if (o.classBands) band(pr, classCol(o, c), 0.12);
      line(pr, classCol(o, c), 1.2); });
    if (pooledPr && o.pooled !== false) line(pooledPr, pal.ink, 1.7);
    present.forEach((c, i) => rows.filter(r => r.cls === c).forEach(r => {
      const yy = r.up ? stripTop + (i + 0.5) * sh : H - m.b - (nS - i - 0.5) * sh;
      P.tip(P.mark(g, 'circle', x(Math.log10(r[xk])), yy, f * 0.27 * st.ptSize, classCol(o, c), Object.assign({}, st, { ptAlpha: 0.85, ptStrokeW: 0.3 })), r.gene + ' · ' + r.clone, tipOf(r).rows);
    }));
    T(s, W - m.r - f * 0.2, stripTop - f * 0.1 + sh * 0.1, 'activated', { 'text-anchor': 'end', 'font-size': st.annot * 0.8, fill: pal.ink2, 'font-style': 'italic' });
    T(s, W - m.r - f * 0.2, H - m.b - sh * nS - f * 0.1, 'not activated', { 'text-anchor': 'end', 'font-size': st.annot * 0.8, fill: pal.ink2, 'font-style': 'italic' });
    P.axisY(s, y, m.l, pal, st, { ticks: Object.assign([0, 0.25, 0.5, 0.75, 1], { step: 0.25 }), fmt: pct });
    P.axisX(s, x, H - m.b, pal, st, { ticks: P.logTicks(x.domain[0], x.domain[1]), fmt: v => P.fmtPow(v) });
    T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, o.xlab || xlab, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    P.yTitle(s, st.lab * 0.9, (yTopP + yBot) / 2, o.ylab || 'P(activated)', st, pal);
    return s;
  };
  function tipOf(r) {
    return { title: `${r.gene} · ${r.clone}`, rows: [['log2FC, enhancer allele', r.lfc_enh != null ? (+r.lfc_enh).toFixed(2) : 'NA'], ['padj', r.q != null ? fmtP(r.q) : (Number.isFinite(r.lfc_enh) ? fmtP(qOf(r)) : 'not tested (too few allelic reads)')],
      ['promoter marks', markClass(r) || 'NA'], ['CpG island', r.cgi == null ? 'NA' : r.cgi ? 'yes' : 'no'], ['TSS − site', kb(r.dist)], ['micro-C (2 kb)', r.c2k != null ? (+r.c2k).toPrecision(2) : 'NA'],
      ['bound CTCF sites between', r.n_ctcf], ['TPM added', r.add_tpm != null ? (+r.add_tpm).toPrecision(2) : 'NA']] };
  }

  // ================================================================== 3. responsiveness relative to Nanog
  GW.nanogLine = function (xk) {
    const nan = PAIRS.filter(r => Math.abs(r.dist) <= (E.meta.window || 200000) && (kindOfRow(r) === 'locus' || kindOfRow(r) === 'WT') && r.gene === 'Nanog' && r[xk] > 0 && r.add_tpm > 0);
    const fit = ols(nan.map(r => Math.log10(r[xk])), nan.map(r => Math.log10(r.add_tpm)));
    return { nan, fit };
  };
  GW.responsiveness = function (o, ctx) {
    const view = o.view || 'scatter', xk = o.x || 'c2k';
    const { nan, fit } = GW.nanogLine(xk);
    const all = GW.pairs(o).filter(r => r[xk] > 0 && r.add_tpm > 0);
    const resp = all.filter(r => r.up).map(r => Object.assign(r, { gain: fit ? Math.log2(r.add_tpm / Math.pow(10, fit.at(Math.log10(r[xk])))) : NaN }));
    const med = P.median(resp.map(r => r.gain));
    const stats = fit ? [`Nanog at the locus: slope ${fit.b.toFixed(2)} [${fit.lo.toFixed(2)}, ${fit.hi.toFixed(2)}], n = ${fit.n}`,
      `activated ectopic promoters: median ${Math.pow(2, med) >= 1 ? '×' + Math.pow(2, med).toFixed(2) : '×1/' + (1 / Math.pow(2, med)).toFixed(1)} of Nanog`] : [];
    const col = r => o.colorBy === 'none' ? SIG : classCol(o, classOf(o, r));
    if (view === 'rank') {
      const H = o.height || Math.max(170, resp.length * ctx.font * 1.45 + 80);
      const { s, st, f, W, pal, m } = frame(o, ctx, H, { title: 'Promoter responsiveness' });
      const lw = Math.max(...resp.map(r => (r.gene + ' ' + r.clone).length)) * st.tick * 0.5 + f * 0.6;
      m.l = Math.max(m.l, lw + f * 0.3);
      if (o.stats !== false && stats.length) m.t = statLines(s, st, pal, [stats[1].replace('activated ectopic promoters: ', '')], m.l - lw, m.t) + f * 0.1;
      if (o.legend !== false && o.colorBy !== 'none')
        m.t = legendRow(s, st, pal, classList(o).filter(c => resp.some(r => classOf(o, r) === c)).map(c => ({ label: c, color: classCol(o, c) })), m.l - lw, m.t, W - m.r) + f * 0.3;
      const rr = resp.slice().sort((a, b) => b.gain - a.gain), gs = rr.map(r => r.gain);
      const lo = Math.min(-1, Math.floor(Math.min(...gs))), hi = Math.max(1, Math.ceil(Math.max(...gs)));
      const x = P.lin(lo, hi, m.l, W - m.r), band = (H - m.b - m.t) / Math.max(1, rr.length);
      const every = Math.max(1, Math.ceil((hi - lo) / Math.max(2, Math.floor((W - m.l - m.r) / (st.tick * 2.9)))));
      const tk = []; for (let v = lo; v <= hi; v++) if (v % every === 0) tk.push(v);
      const g = S('g', null, s);
      tk.forEach(v => S('line', { x1: x(v), x2: x(v), y1: m.t, y2: H - m.b, stroke: v === 0 ? pal.axis : pal.grid, 'stroke-width': v === 0 ? 0.8 : 0.5, 'stroke-dasharray': v === 0 ? '3 2' : null }, g));
      rr.forEach((r, i) => {
        const yy = m.t + band * (i + 0.5);
        S('line', { x1: x(0), x2: x(r.gain), y1: yy, y2: yy, stroke: col(r), 'stroke-width': 1.2 * st.lineW, 'stroke-opacity': 0.8 }, g);
        P.tip(P.mark(g, 'circle', x(r.gain), yy, f * 0.34 * st.ptSize, col(r), Object.assign({}, st, { ptAlpha: 1 })), `${r.gene} · ${r.clone}`,
          tipOf(r).rows.concat([['relative to Nanog', '×' + Math.pow(2, r.gain).toPrecision(2)]]));
        const lab = S('text', { x: m.l - f * 0.4, y: yy + st.tick * 0.33, 'text-anchor': 'end', 'font-size': st.tick * 0.95, fill: pal.ink }, s);
        const t1 = S('tspan', { 'font-style': 'italic' }, lab); t1.textContent = r.gene;
        const t2 = S('tspan', { fill: pal.ink2, 'font-size': st.tick * 0.8 }, lab); t2.textContent = ' ' + r.clone;
      });
      P.axisX(s, x, H - m.b, pal, st, { ticks: Object.assign(tk, { step: 1 }), fmt: v => v === 0 ? '1' : v > 0 ? '×' + Math.pow(2, v) : '1/' + Math.pow(2, -v) });
      T(s, (m.l + W - m.r) / 2, H - st.lab * 0.35, o.xlab || 'TPM added, relative to Nanog', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
      return s;
    }
    const pts = [];
    if (o.nanog !== false) nan.forEach(r => pts.push({ x: r[xk], y: r.add_tpm, color: o.nanogColor || '#4d4d4d', shape: 'triangle', r: 0.85, alpha: 0.75, z: 0,
      tip: { title: `Nanog · ${r.clone} (${kindOfRow(r) === 'WT' ? 'WT' : 'locus'})`, rows: [['TPM added', (+r.add_tpm).toPrecision(3)], ['contact', (+r[xk]).toPrecision(2)], ['TSS − site', kb(r.dist)]] } }));
    if (o.showNS) all.filter(r => !r.up).forEach(r => pts.push({ x: r[xk], y: r.add_tpm, color: NS, hollow: true, r: 0.75, alpha: 0.8, z: 0, tip: tipOf(r) }));
    resp.forEach(r => pts.push({ x: r[xk], y: r.add_tpm, color: col(r), r: 1.2, alpha: 0.95, z: 2, label: r.gene, labelSig: true, italic: true,
      tip: { title: `${r.gene} · ${r.clone}`, rows: tipOf(r).rows.concat([['relative to Nanog', '×' + Math.pow(2, r.gain).toPrecision(2)]]) } }));
    const xs = pts.map(p => Math.log10(p.x)), gx = logGrid(Math.min(...xs), Math.max(...xs), 40);
    const curves = [], bands = [];
    if (fit && o.nanog !== false) {
      curves.push({ pts: gx.map(v => [Math.pow(10, v), Math.pow(10, fit.at(v))]), color: o.nanogColor || '#4d4d4d', width: 1.3 });
      bands.push({ pts: gx.map(v => [Math.pow(10, v), Math.pow(10, fit.at(v) - fit.band(v)), Math.pow(10, fit.at(v) + fit.band(v))]), color: o.nanogColor || '#4d4d4d', alpha: 0.13 });
      if (o.guides) [-3, 3].forEach(d => curves.push({ pts: gx.map(v => [Math.pow(10, v), Math.pow(10, fit.at(v)) * Math.pow(2, d)]), color: '#9a9a9a', width: 0.7, dash: '2 3' }));
    }
    const leg = (o.nanog !== false ? [{ label: 'Nanog, locus clones', color: o.nanogColor || '#4d4d4d', shape: 'triangle' }] : [])
      .concat(o.colorBy === 'none' ? [{ label: 'activated ectopic promoter', color: SIG }] : classList(o).filter(c => resp.some(r => classOf(o, r) === c)).map(c => ({ label: c, color: classCol(o, c) })))
      .concat(o.showNS ? [{ label: 'not significant', color: NS }] : []);
    return P.scatterPanel(Object.assign({ height: 235, legendPos: 'top', statsPos: 'top' }, o, { labels: o.labels === false ? false : 'sig' }), ctx,
      { title: o.showTitle === false ? null : 'Transcription added', xlab: xk === 'dist' ? '|TSS − site|' : `micro-C contact, site–TSS (${xk.slice(1, -1)} kb)`,
        ylab: 'TPM added to the enhancer allele', xlog: true, ylog: true, pts, curves, bands, stats, legend: leg, titleInline: true });
  };

  // ================================================================== 5. nearest-gene ladder
  GW.ladder = function (o, ctx) {
    // ---- what "closer" means: distance to the TSS, or micro-C contact between site and TSS (higher = closer)
    const withUT = o.untested !== 'exclude';
    const xv = o.ladderX || 'dist', byC = xv !== 'dist', stack = o.ladderSides === 'stack';
    const view = o.view || 'lanes';
    const rows0 = GW.pairs(o.ladderGroup && !(o.kinds && o.kinds.length) ? Object.assign({}, o, { kinds: ['ectopic', 'locus', 'WT'] }) : o, withUT);
    const noC = byC ? rows0.filter(r => !(r[xv] > 0)) : [];
    const rows = byC ? rows0.filter(r => r[xv] > 0) : rows0;
    const sideOf = r => Math.sign(r.tss - r.site) || 1;
    const near = r => byC ? -Math.log10(r[xv]) : Math.abs(r.dist);             // smaller = closer
    const bySite = new Map(); rows.forEach(r => { if (!bySite.has(r.clone)) bySite.set(r.clone, []); bySite.get(r.clone).push(r); });
    bySite.forEach(v => { v.sort((a, b) => near(a) - near(b)); v.forEach((r, i) => { r.rank = i + 1; }); });
    const maxR = o.maxRank || 6;
    // rates: activated / tested at each rank (an untested gene takes a rank but is not counted as a failure)
    const rk = Array.from({ length: maxR }, (_, i) => { const rr = rows.filter(r => r.tested && (i < maxR - 1 ? r.rank === i + 1 : r.rank >= maxR)); return { k: rr.filter(r => r.up).length, n: rr.length }; });
    const trendP = trendTest(rk.map(q => q.k), rk.map(q => q.n), rk.map((_, i) => i + 1));
    const sites = [...bySite.keys()];
    const nearestUp = sites.filter(c => bySite.get(c)[0].up).length, nearestUT = sites.filter(c => !bySite.get(c)[0].tested).length;
    // a skip: an activated gene with a closer gene that is not activated (not significant, or not tested) - on the same side, unless the sides are stacked
    const skips = [], skipsUT = []; rows.filter(r => r.up).forEach(r => {
      const closer = bySite.get(r.clone).filter(q => !q.up && (stack || sideOf(q) === sideOf(r)) && near(q) < near(r));
      if (closer.length) { skips.push(r); if (closer.every(q => !q.tested)) skipsUT.push(r); } });
    const what = byC ? 'highest-contact gene' : 'nearest gene';
    const statTxt = `${what} activated at ${nearestUp} of ${sites.length} sites` + (withUT && nearestUT ? ` (${what} not tested at ${nearestUT})` : '') +
      `; ${skips.length} skip${skips.length === 1 ? '' : 's'}` + (withUT && skipsUT.length ? ` (${skipsUT.length} only past untested genes)` : '') +
      (noC.length ? ` · ${noC.length} genes without contact data left out` : '');
    if (view === 'rank') {
      const cats = rk.map((_, i) => i < maxR - 1 ? String(i + 1) : `≥ ${maxR}`);
      return rateDots(o, ctx, { title: byC ? 'Highest contact first' : 'Nearest gene first', cats, xsub: byC ? 'rank of the TSS by micro-C contact with the site' : 'rank of the TSS by distance from the site',
        series: [{ label: 'activated', color: o.sigColor || SIG }], data: rk.map((q, i) => ({ ci: i, si: 0, k: q.k, n: q.n })),
        stats: [`trend p = ${fmtP(trendP)} (rates among tested genes)`, statTxt] });
    }
    // ---- sites with no gene in the window (o.emptySites, 15 Nov 2026): an empty lane each; the statistics above count only the sites that have genes
    const emptySites = GW.emptySites(o, rows0, withUT);
    emptySites.forEach(c => { if (!bySite.has(c)) bySite.set(c, []); });
    // ---- lane order
    const siteInfo = c => SITES.get(c) || {};
    const chrN = c => { const ch = String(siteInfo(c).chr || '').replace('chr', ''); return ch === 'X' ? 23 : +ch || 99; };
    const ups = c => bySite.get(c).filter(r => r.up);
    const SORT = {
      chrom: c => -(chrN(c) * 1e10 + (siteInfo(c).pos || 0)),                    // default ascending chromosome order (via desc of the negative)
      responders: c => ups(c).length,
      furthest: c => ups(c).length ? Math.max(...ups(c).map(near)) : -Infinity,  // the most distant (or lowest-contact) activated gene
      effect: c => ups(c).length ? Math.max(...ups(c).map(r => r.lfc_enh)) : -Infinity,
      nearestLfc: c => { const r = bySite.get(c)[0]; return r && r.tested ? r.lfc_enh : -Infinity; },
      genes: c => bySite.get(c).length,
      name: c => 0,
    };
    const key = SORT[o.sortBy] || SORT.chrom, asc = o.sortDir === 'asc';
    const order = sites.concat(emptySites).sort((a, b) => {
      if (o.sortBy === 'name') return (asc ? -1 : 1) * a.localeCompare(b, 'en', { numeric: true });
      const d = key(b) - key(a); return (asc ? -d : d) || chrN(a) - chrN(b) || (siteInfo(a).pos || 0) - (siteInfo(b).pos || 0);
    });
    // ---- categories of the cell lines (o.ladderGroup, 9-10 Nov 2026): near-WT (the −5SE back at its own place), ectopic and Nanog-locus integrations, and the Δ-5SE clones
    // (the controls: those with a mapped site sit among the ectopic ones in the data; three have no re-integration and no site, so they get empty lanes)
    const group = !!o.ladderGroup, show = group ? (Array.isArray(o.catShow) ? o.catShow : ['bracket', 'band']) : [];
    const GLc = g => (ctx.groupLabel ? ctx.groupLabel(g) : g), gcol = (g, d) => (ctx.groupColor ? (ctx.groupColor(g) || d) : d);
    const CAT_NAME = { wt: GLc('WT'), ectopic: 'Ectopic integrations', locus: 'Nanog locus integrations', del: GLc('Δ-5SE'), second: 'Second −5SE (MVS)' };
    const CAT_COL = { wt: gcol('WT', '#2a78d6'), ectopic: '#d9822b', locus: '#1baf7a', del: gcol('Δ-5SE', '#eb6834'), second: '#8a63b8' };
    const catName = k => ((o.catNames || {})[k]) || CAT_NAME[k], catCol = k => ((o.catColors || {})[k]) || CAT_COL[k];
    const CAT_KEYS = ['wt', 'ectopic', 'locus', 'del', 'second'];
    const catOrder = (Array.isArray(o.catOrder) ? o.catOrder.filter(k => CAT_KEYS.includes(k)) : []).concat(CAT_KEYS).filter((k, i, a) => a.indexOf(k) === i);
    const recs = new Map((((ctx.D || {}).clones) || []).map(c => [c.clone, c]));
    const catOf = c => GW.catOfClone(c, recs);
    let items = order.map(c => (emptySites.includes(c) ? { c, cat: catOf(c), empty: true } : { c, cat: catOf(c) }));
    if (group) {
      if (o.noInt !== false) recs.forEach(r => { if (r.control && !r.chr && !bySite.has(r.clone)) items.push({ c: r.clone, cat: 'del', none: true }); });
      items = items.map((it, i) => Object.assign(it, { i })).sort((a, b) => catOrder.indexOf(a.cat) - catOrder.indexOf(b.cat) || (a.none ? 1 : 0) - (b.none ? 1 : 0) || a.i - b.i);
    }
    const gapU = o.catGap != null ? Math.max(0, +o.catGap) : 0.5, wOf = e => (e.k === 'gap' ? gapU : 1);
    const seq = []; { let prev = null;
      items.forEach(it => { if (group && it.cat !== prev) { if (prev != null) seq.push({ k: 'gap' }); if (show.includes('head')) seq.push({ k: 'head', cat: it.cat }); prev = it.cat; } seq.push({ k: 'lane', it }); }); }
    // ---- one or two columns of lanes
    const nCol = +o.ladderCols === 2 && seq.length > 3 ? 2 : 1;
    let colSeq = [seq];
    if (nCol === 2) {
      const tot = seq.reduce((a, e) => a + wOf(e), 0); let acc = 0, cut = seq.length;
      if (group && o.colSplit === 'category') {                                  // at the category boundary nearest the middle
        let best = Infinity; seq.forEach((e, i) => { if (e.k === 'gap' || (i > 0 && seq[i - 1].k === 'lane' && e.k === 'head')) { const d = Math.abs(acc - tot / 2); if (d < best) { best = d; cut = i; } } acc += wOf(e); });
        if (best === Infinity) { acc = 0; cut = seq.findIndex(e => { acc += wOf(e); return acc >= tot / 2; }) + 1; }
      } else cut = seq.findIndex(e => { acc += wOf(e); return acc >= tot / 2; }) + 1;
      let c1 = seq.slice(0, cut), c2 = seq.slice(cut);
      while (c2.length && c2[0].k === 'gap') c2.shift();
      while (c1.length && c1[c1.length - 1].k !== 'lane') c1.pop();
      if (c1.length && c2.length && show.includes('head') && c1[c1.length - 1].it && c2[0].k === 'lane' && c2[0].it.cat === c1[c1.length - 1].it.cat) c2.unshift({ k: 'head', cat: c2[0].it.cat, cont: true });
      colSeq = c2.length ? [c1, c2] : [c1];
    }
    colSeq.forEach(cs => { let pos = 0; cs.forEach(e => { e.pos = pos; pos += wOf(e); }); cs.total = pos; });
    const nPos = Math.max(...colSeq.map(cs => cs.total), 1);
    // ---- x scale
    const w = GW.window(o) / 1e3, dmin = (+o.logMinKb || 1);
    const logD = !byC && o.ladderLog;
    const allC = rows.map(r => r[xv]).filter(v => v > 0), cMax = allC.length ? Math.max(...allC) : 1, cMin = allC.length ? Math.min(...allC) : 1e-3;
    const uOf = r => byC ? Math.log10(cMax / r[xv]) : logD ? Math.log10(Math.max(Math.abs(r.tss - r.site) / 1e3, dmin) / dmin) : Math.abs(r.tss - r.site) / 1e3;
    const uMax = byC ? Math.log10(cMax / cMin) * 1.03 || 1 : logD ? Math.log10(Math.max(w, dmin * 1.01) / dmin) : w;
    const xOf = r => (stack ? 1 : sideOf(r)) * uOf(r);
    // ---- colour key (draggable, like the micro-C key)
    const st0 = P.sty(o, ctx, 'circle'), laneH = o.laneH || st0.F * 2.05;
    const keyOn = o.legend !== false, kfs = st0.tick * 0.72 * (+o.lfcKeyScale || 1);
    const keyH = keyOn ? kfs * 1.2 + st0.F * 0.45 * (+o.lfcKeyScale || 1) + kfs * 1.35 + (o.lfcKeyItems !== false ? kfs * 1.4 : 0) + st0.F * 0.4 : 0;
    const statH = o.stats !== false ? st0.annot * 1.3 : 0, catKeyH = group && show.includes('key') ? st0.annot * 1.5 : 0;
    const head = Math.max(o.lfcKeyFloat ? 0 : keyH, statH + catKeyH) + st0.F * 0.3;
    const H = o.height || Math.round(P.topOf(o, st0) + st0.title * 1.25 + st0.F * 0.9 + head + nPos * laneH + st0.F * 0.8 + st0.tick * 1.7 + st0.lab * 1.6);
    const { s, st, f, W, pal, m } = frame(o, ctx, H, { title: 'Responding genes around each site' });
    // ---- lane labels: the clone and where its −5SE sits (o.siteLabel: chromosome | chr:position in mm10 | chr:position in Mb)
    const siteTxt = c => { const i = siteInfo(c), sl = o.siteLabel || 'chr'; if (!i.chr || sl === 'none') return ''; if (sl === 'pos' && i.pos) return i.chr + ':' + Math.round(i.pos).toLocaleString('en-US');
      if (sl === 'mb' && i.pos) return i.chr + ':' + (i.pos / 1e6).toFixed(2) + ' Mb'; return i.chr; };
    const barOn = group && show.includes('bar'), barW = barOn ? f * 0.55 : 0;
    const fam0 = s.getAttribute('font-family'), alignL = o.nameAlign ? o.nameAlign === 'left' : group && (show.includes('head') || barOn), x0Name = barOn ? barW : f * 0.2;
    const labW = Math.max(...items.map(it => P.textW(it.c, st.tick * 0.95, fam0) + (siteTxt(it.c) ? P.textW('  ' + siteTxt(it.c), st.tick * 0.78, fam0) : 0)), 4 * st.tick * 0.5) + f * 0.6 + (alignL ? x0Name : barW) + (alignL ? 0 : f * 0.2);
    const brOn = group && show.includes('bracket'), brFs = st.annot * 0.95, brW = brOn ? f * 0.45 + brFs * 1.25 : 0, mR0 = f * 1.6, rp = mR0 + brW;
    const colGap = nCol > 1 ? f * 1.2 : 0, cw = (W - colGap * (nCol - 1)) / nCol;
    const yHead = m.t; m.t += head; m.r = mR0;
    const yEnd = m.t + laneH * nPos;
    const lfcMax = o.lfcMax || 6, rampC = lfcRamp(o);
    // ticks: kb (linear or log), or contact powers of ten
    let tk = [];
    if (byC) { for (let k = Math.floor(Math.log10(cMax)); Math.log10(cMax) - k <= uMax + 1e-9; k--) tk.push({ u: Math.log10(cMax) - k, lab: P.fmtPow(k) }); }
    else if (logD) { for (let v = dmin; v <= w * 1.0001; v *= 10) tk.push({ u: Math.log10(v / dmin), lab: String(+v.toPrecision(3)) }); if (tk.length && Math.abs(tk[tk.length - 1].u - uMax) > 0.05) tk.push({ u: uMax, lab: String(w) }); }
    else tk = (stack ? [0, w / 2, w] : [w / 2, w]).map(v => ({ u: v, lab: String(+v.toPrecision(3)) }));
    // split: the site at 0, mirrored ticks; a tick too close to 0 would collide with its mirror image
    const tks = stack ? tk : [{ u: 0, lab: byC ? '' : '0' }].concat(tk.filter(t => t.u > uMax * 0.07).flatMap(t => [{ u: t.u, lab: (byC ? '' : '+') + t.lab }, { u: -t.u, lab: (byC ? '' : '−') + t.lab }]));
    const xl = o.xlab || (byC ? `micro-C contact with the site (${xv.replace('c', '').replace('k', ' kb')})` + (stack ? ', highest at 0' : ': ← upstream · downstream →')
      : (stack ? '|TSS − site| (kb)' : 'TSS position relative to the site (kb)') + (logD ? ', log scale' : ''));
    const g = S('g', null, s);
    colSeq.forEach((cs, ci) => {
      const x0c = ci * (cw + colGap), mL = x0c + labW, mRr = x0c + cw - rp;
      const x = P.lin(stack ? 0 : -uMax, uMax, mL, mRr);
      const laneY = e => m.t + laneH * (e.pos + 0.55);
      // runs of one category in this column: [{cat, a, b}] in lane positions
      const runs = []; cs.forEach(e => { const cat = e.k === 'lane' ? e.it.cat : e.k === 'head' ? e.cat : null; if (!cat || !group) return; const r = runs[runs.length - 1];
        if (r && r.cat === cat && (e.k !== 'head' || e.cont)) r.b = e.pos + 1; else runs.push({ cat, a: e.pos, b: e.pos + 1 }); });
      if (show.includes('band')) runs.forEach(r => S('rect', { x: x0c, y: m.t + laneH * r.a, width: mRr - x0c + (brOn ? 0 : rp - mR0), height: laneH * (r.b - r.a), fill: catCol(r.cat), 'fill-opacity': (o.bandAlpha != null ? +o.bandAlpha : 0.1) }, g));
      const DASH = { dashed: '2 2', dotted: '0.8 2', long: '5 3', solid: null };
      tks.forEach(t => { const z = Math.abs(t.u) < 1e-9;
        if (z ? o.siteLine === false : o.xGridLines === false) return;
        S('line', { x1: x(t.u), x2: x(t.u), y1: m.t - f * 0.2, y2: yEnd, stroke: z ? (o.siteLineColor || pal.ink2) : pal.grid, 'stroke-opacity': z && o.siteLineAlpha != null ? +o.siteLineAlpha : null,
          'stroke-width': z ? (+o.siteLineW > 0 ? +o.siteLineW : 0.7) : 0.5, 'stroke-dasharray': z ? DASH[o.siteLineDash || 'dashed'] : null }, g); });
      if (barOn) runs.forEach(r => S('rect', { x: x0c + f * 0.1, y: m.t + laneH * r.a + laneH * 0.1, width: barW * 0.55, height: laneH * (r.b - r.a) - laneH * 0.2, fill: catCol(r.cat), rx: barW * 0.2 }, g));
      cs.forEach(e => {
        if (e.k === 'head') {
          const yy = laneY(e);
          T(g, x0c + (barOn ? barW : f * 0.2), yy + st.tick * 0.33, catName(e.cat) + (e.cont ? ' (continued)' : ''), { 'font-size': st.tick * 0.95, 'font-weight': 600, fill: catCol(e.cat) });
          if (o.headRule) S('line', { x1: x0c + labW, x2: mRr, y1: yy + laneH * 0.4, y2: yy + laneH * 0.4, stroke: catCol(e.cat), 'stroke-opacity': 0.5, 'stroke-width': 0.8 }, g);
          return;
        }
        if (e.k !== 'lane') return;
        const c = e.it.c, yy = laneY(e), info = siteInfo(c), cc = group ? catCol(e.it.cat) : null, nameFill = show.includes('names') && cc ? cc : pal.ink;
        if (o.laneLines !== false) S('line', { x1: mL, x2: mRr, y1: yy, y2: yy, stroke: pal.grid, 'stroke-width': 0.8 }, g);
        const lab = S('text', { x: alignL ? x0c + x0Name : mL - f * 0.5, y: yy + st.tick * 0.33, 'text-anchor': alignL ? 'start' : 'end', 'font-size': st.tick * 0.95, fill: nameFill }, s);
        const a1 = S('tspan', e.it.none ? { 'font-style': 'italic' } : null, lab); a1.textContent = c;
        const st2 = siteTxt(c); if (st2) { const a2 = S('tspan', { fill: pal.ink2, 'font-size': st.tick * 0.78 }, lab); a2.textContent = '  ' + st2; }
        if (e.it.none) { T(g, (mL + mRr) / 2, yy + st.tick * 0.33, 'no −5SE re-integration', { 'text-anchor': 'middle', 'font-size': st.annot * 0.9, 'font-style': 'italic', fill: pal.ink2 }); return; }
        siteMark(g, o, pal, x(0), yy, f);
        if (e.it.empty) P.tip(lab, `${c} · no ${o.types === 'coding' ? 'protein-coding ' : ''}gene within ±${+(w).toPrecision(3)} kb`, [['site (mm10)', info.chr && info.pos != null ? info.chr + ':' + Math.round(info.pos).toLocaleString('en-US') : 'NA'], ['category', group ? catName(e.it.cat) : '—']]);
        const genes = bySite.get(c).slice().sort((a, b) => (a.up - b.up));
        const placed = [], oneLbl = o.labelMode === 'nearest' ? bySite.get(c).find(r => r.up) : null;
        // gene bodies (o.geneBody): the lane line, drawn heavier from the TSS to the 3′ end
        if (o.geneBody && !byC && info.pos != null) {
          const U = a => logD ? Math.log10(Math.max(a / 1e3, dmin) / dmin) : a / 1e3, X = d => Math.max(stack ? 0 : -uMax, Math.min(uMax, stack ? U(Math.abs(d)) : Math.sign(d) * U(Math.abs(d))));
          genes.forEach(r => { if (!Number.isFinite(r.tes)) return; const xa = x(X(r.tss - info.pos)), xb = x(X(r.tes - info.pos));
            if (Math.abs(xb - xa) > 0.2) S('line', { x1: xa, x2: xb, y1: yy, y2: yy, stroke: o.bodyByLfc && r.up ? rampC(r.lfc_enh / lfcMax) : (o.bodyColor || '#6b7886'), 'stroke-width': +o.bodyW > 0 ? +o.bodyW : 2.6, 'stroke-opacity': o.bodyAlpha != null ? +o.bodyAlpha : (o.bodyByLfc && r.up ? 0.85 : 0.55), 'stroke-linecap': 'butt' }, g); });
        }
        genes.forEach(r => {
          const gx = x(Math.max(stack ? 0 : -uMax, Math.min(uMax, xOf(r)))), rad = f * 0.3 * st.ptSize, dir = r.strand === '-' ? -1 : 1;
          const el = r.up ? tssMark(g, o, Object.assign({}, st, { ptAlpha: 1, ptStrokeW: 0.4 }), gx, yy, rad * 1.12, rampC(r.lfc_enh / lfcMax), dir, false)
            : !r.tested ? S('path', { d: `M${gx - rad * 0.6},${yy - rad * 0.6}L${gx + rad * 0.6},${yy + rad * 0.6}M${gx - rad * 0.6},${yy + rad * 0.6}L${gx + rad * 0.6},${yy - rad * 0.6}`,
                stroke: o.untestedColor || '#b0b0b0', 'stroke-width': 0.9, fill: 'none' }, g)
            : tssMark(g, o, Object.assign({}, st, { ptAlpha: 1, ptStroke: true, ptStrokeCol: '#8c8c8c', ptStrokeW: 0.7 }), gx, yy, rad * 0.85, pal.bg || '#fff', dir, true);
          P.tip(el, `${r.gene} · ${c}`, tipOf(r).rows.concat([['rank', r.rank + (byC ? ' (by contact)' : ' (by distance)')], ['side', sideOf(r) > 0 ? 'downstream (+)' : 'upstream (−)'], ['strand', r.strand || 'NA']],
            info.pos ? [['site (mm10)', info.chr + ':' + Math.round(info.pos).toLocaleString('en-US')]] : [], group ? [['category', catName(e.it.cat)]] : []));
          if (r.up && o.labels !== false && (!oneLbl || r === oneLbl)) {
            const lw = r.gene.length * st.annot * 0.52; let ly = yy - rad * (o.tssShape === 'promoter' ? 2.6 : 1) - st.annot * 0.35, tries = 0;
            while (placed.some(b => Math.abs(b.x - gx) < (b.w + lw) / 2 + 2 && Math.abs(b.y - ly) < st.annot * 0.9) && tries++ < 2) ly -= st.annot * 0.95;
            placed.push({ x: gx, y: ly, w: lw });
            T(g, gx, ly, r.gene, { 'text-anchor': 'middle', 'font-size': st.annot, 'font-style': 'italic', fill: pal.ink });
          }
        });
      });
      // the second axis on the right: a bracket per category with its name turned along it
      if (brOn) runs.forEach(r => {
        const xb = mRr + f * 0.4, ya = m.t + laneH * r.a + laneH * 0.12, yb = m.t + laneH * r.b - laneH * 0.12, span = yb - ya, nm = catName(r.cat);
        S('path', { d: `M${xb - f * 0.2},${ya}L${xb},${ya}L${xb},${yb}L${xb - f * 0.2},${yb}`, fill: 'none', stroke: catCol(r.cat), 'stroke-width': 1.3 * st.lineW }, g);
        const fs = Math.max(brFs * 0.62, Math.min(brFs, span / (nm.length * 0.55 + 0.01))), tx = xb + fs * 1.0, ty = (ya + yb) / 2;
        T(g, tx, ty, nm, { 'text-anchor': 'middle', 'font-size': fs, 'font-weight': 600, fill: catCol(r.cat), transform: `rotate(90 ${tx.toFixed(2)} ${ty.toFixed(2)})` });
      });
      // the x-axis on its own line below the last lane
      const yAx = yEnd + f * 0.5;
      S('line', { x1: mL, x2: mRr, y1: yAx, y2: yAx, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      tks.forEach(t => { S('line', { x1: x(t.u), x2: x(t.u), y1: yAx, y2: yAx + st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s);
        if (t.lab) T(s, x(t.u), yAx + st.tickLen + 1 + st.tick, t.lab, { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink2 }); });
      T(s, (mL + mRr) / 2, yAx + st.tickLen + st.tick * 1.3 + st.lab * 1.05, xl, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    });
    // the key to the categories, under the statistics line
    if (catKeyH) { let kx = labW; const ky = yHead + statH + st0.annot * 0.9;
      catOrder.filter(k => items.some(it => it.cat === k)).forEach(k => { S('rect', { x: kx, y: ky - st0.annot * 0.65, width: st0.annot * 0.8, height: st0.annot * 0.8, fill: catCol(k), rx: 1.5 }, s);
        const t = T(s, kx + st0.annot * 1.0, ky, catName(k), { 'font-size': st0.annot, fill: pal.ink }); kx += st0.annot * 1.5 + (catName(k).length + 1) * st0.annot * 0.52; }); }
    if (keyOn) lfcKey(s, o, st, pal, W - mR0, yHead, lfcMax, rampC, withUT);
    if (o.stats !== false) P.statsBlock(s, [statTxt], st, pal, { x0: labW, x1: W - mR0, y: yHead }, { fs: st.annot });
    return s;
  };
  // colour key of the ladder: log2FC of activated genes, plus the not-significant and not-tested marks; draggable (opts.lfcKeyDx / Dy)
  // colour scales for the activated genes' log2FC (o.lfcScale; 'custom' takes three colours, o.lfcColors = [low, middle, high]); stops are spread evenly,
  // the square root of the position keeps small effects visible, as before
  GW.LFC_SCALES = { reds: ['#fee0d2', '#67000d'], blues: ['#deebf7', '#08306b'], greens: ['#e5f5e0', '#00441b'], purples: ['#efedf5', '#3f007d'], oranges: ['#fee6ce', '#7f2704'],
    viridis: ['#fde725', '#21918c', '#440154'], ylgnbu: ['#ffffcc', '#41b6c4', '#0c2c84'], rdylbu: ['#fddbc7', '#f4a582', '#b2182b'] };
  const hex2rgb = h => { h = String(h || '#000000').replace('#', ''); if (h.length === 3) h = h.replace(/./g, '$&$&'); const n = parseInt(h, 16) || 0; return [n >> 16 & 255, n >> 8 & 255, n & 255]; };
  function lfcRamp(o) {
    const cols = o.lfcScale === 'custom' ? (Array.isArray(o.lfcColors) && o.lfcColors.length === 3 ? o.lfcColors : ['#fee0d2', '#e6550d', '#67000d']) : (GW.LFC_SCALES[o.lfcScale] || GW.LFC_SCALES.reds);
    const st = cols.map(hex2rgb);
    return t => { const u = Math.sqrt(Math.max(0, Math.min(1, t))) * (st.length - 1), i = Math.min(st.length - 2, Math.floor(u)), w = u - i;
      return `rgb(${st[i].map((v, k) => Math.round(v + (st[i + 1][k] - v) * w)).join(',')})`; };
  }
  // the enhancer integration site on its lane (o.siteShape diamond | circle | square | triangle | bar | none; colour, size, opacity)
  function siteMark(g, o, pal, cx, cy, f) {
    const sh = o.siteShape || 'diamond'; if (sh === 'none') return;
    const k = +o.siteSize > 0 ? +o.siteSize : 1, hh = f * 0.42 * k, hw = f * 0.3 * k, col = o.siteColor || pal.ink, a = o.siteAlpha != null ? +o.siteAlpha : null; let e;
    if (sh === 'circle') e = S('circle', { cx, cy, r: hh * 0.78 }, g);
    else if (sh === 'square') e = S('rect', { x: cx - hh * 0.68, y: cy - hh * 0.68, width: hh * 1.36, height: hh * 1.36 }, g);
    else if (sh === 'triangle') e = S('path', { d: `M${cx - hw * 1.15},${cy - hh * 0.95}L${cx + hw * 1.15},${cy - hh * 0.95}L${cx},${cy + hh * 0.6}Z` }, g);
    else if (sh === 'bar') e = S('rect', { x: cx - hw * 0.28, y: cy - hh, width: hw * 0.56, height: hh * 2 }, g);
    else e = S('path', { d: `M${cx},${cy - hh}L${cx + hw},${cy}L${cx},${cy + hh}L${cx - hw},${cy}Z` }, g);
    e.setAttribute('fill', col); if (a != null) e.setAttribute('fill-opacity', a);
  }
  // a TSS mark: a circle, or (o.tssShape 'triangle') a triangle pointing the way the gene is transcribed (dir +1 right, −1 left)
  function tssMark(g, o, st, cx, cy, rad, fill, dir, ns, outline) {
    if (o.tssShape === 'promoter') {                                               // the classical promoter symbol: a stem up from the TSS, a right angle, an arrow along the gene
      const d = dir < 0 ? -1 : 1, H = rad * 2.3, W = rad * 2.4, ah = rad * 0.75, col = ns ? (st.ptStrokeCol || '#8c8c8c') : fill, sw = Math.max(0.7, rad * 0.3);
      const e = S('g', null, g);
      S('rect', { x: cx - rad * 0.9, y: cy - H - ah * 0.6, width: W + rad * 1.2, height: H + ah * 0.6, fill: '#000', 'fill-opacity': 0.001 }, e);       // a hit area, for the tooltip
      if (d < 0) e.firstChild.setAttribute('x', cx - W - rad * 0.3);
      S('path', { d: `M${cx},${cy}L${cx},${cy - H}L${cx + d * (W - ah * 0.4)},${cy - H}`, fill: 'none', stroke: col, 'stroke-width': sw, 'stroke-linejoin': 'miter', 'stroke-linecap': 'butt' }, e);
      S('path', { d: `M${cx + d * (W + ah * 0.5)},${cy - H}L${cx + d * (W - ah)},${cy - H - ah * 0.8}L${cx + d * (W - ah)},${cy - H + ah * 0.8}Z`, fill: col }, e);
      return e;
    }
    if (o.tssShape !== 'triangle') return P.mark(g, 'circle', cx, cy, rad, fill, st, outline);
    const d = dir < 0 ? -1 : 1, h = rad * 1.15, e = S('path', { d: `M${cx + d * h * 1.15},${cy}L${cx - d * h * 0.8},${cy - h * 1.05}L${cx - d * h * 0.8},${cy + h * 1.05}Z`, fill, 'stroke-linejoin': 'round' }, g);
    if (st.ptStroke) { e.setAttribute('stroke', st.ptStrokeCol || '#111111'); e.setAttribute('stroke-width', st.ptStrokeW); }
    return e;
  }
  function lfcKey(s, o, st, pal, xRight, yTop, lfcMax, rampC, withUT) {
    // text never below 0.75 × the base font (6 pt at 8 pt); the n.s. / not-tested marks go below the bar, or beside it (lfcKeyItemsSide 'right')
    const f = st.F, sc = +o.lfcKeyScale || 1, fs = Math.max(st.tick * 0.72, f * 0.75) * sc, bw = +o.lfcKeyWidth > 0 ? +o.lfcKeyWidth : f * 6 * sc, bh = f * 0.45 * sc, pad = f * 0.35;
    const title = o.lfcKeyTitle != null ? o.lfcKeyTitle : 'log2FC, activated genes';
    const fam = s.getAttribute('font-family'), tw = title ? P.textW(title, fs, fam) : 0;
    const items = o.lfcKeyItems !== false ? [['ns', 'n.s.']].concat(withUT ? [['ut', 'not tested']] : []) : [];
    const side = o.lfcKeyItemsSide === 'right' && items.length;
    const iw = items.reduce((a, it) => a + fs * 1.2 + P.textW(it[1], fs, fam) + fs * 0.8, 0);
    const gapR = fs * 1.7;                                                       // clear of the "≥ 6" under the end of the bar
    const iwR = side ? fs * 1.2 + Math.max(...items.map(it => P.textW(it[1], fs, fam))) : 0;
    const cw = side ? bw + gapR + iwR : bw;
    const bw2 = Math.max(cw, tw, side ? 0 : iw), off = (bw2 - bw) / 2 - (side ? (cw - bw) / 2 : 0);
    const H = (title ? fs * 1.2 : 0) + bh + fs * 1.35 + (items.length && !side ? fs * 1.4 : 0);
    const g = S('g', { 'data-legend': '1', 'data-drag': 'lfcKey', transform: `translate(${(xRight - bw2 - pad + off + (+o.lfcKeyDx || 0)).toFixed(2)},${(yTop + pad * 0.7 + (+o.lfcKeyDy || 0)).toFixed(2)})` }, s);
    S('rect', { class: 'lg-bg', x: -pad - off, y: -pad * 0.7, width: bw2 + 2 * pad, height: H + pad * 1.2, fill: o.lfcKeyBg === false ? 'none' : '#ffffff', 'fill-opacity': 0.85, stroke: 'none', rx: 1 }, g);
    let yy = 0;
    if (title) { T(g, cw / 2, fs * 0.9, title, { 'text-anchor': 'middle', 'font-size': fs, fill: pal.ink }); yy = fs * 1.2; }
    const n = 40; for (let i = 0; i < n; i++) S('rect', { x: bw * i / n, y: yy, width: bw / n + 0.3, height: bh, fill: rampC(i / (n - 1)) }, g);
    S('rect', { x: 0, y: yy, width: bw, height: bh, fill: 'none', stroke: pal.axis || '#999', 'stroke-width': 0.4 }, g);
    const stp = lfcMax <= 4 ? 1 : 2, tv = []; for (let v = 0; v <= lfcMax + 1e-9; v += stp) tv.push(v);
    if (tv[tv.length - 1] < lfcMax - 1e-9) tv.push(lfcMax);
    const every = Math.max(1, Math.ceil(fs * 2 / Math.max(1e-6, bw * stp / lfcMax)));
    tv.forEach((v, i) => { const xx = v / lfcMax * bw; S('line', { x1: xx, x2: xx, y1: yy + bh, y2: yy + bh + 2, stroke: pal.ink2, 'stroke-width': 0.5 }, g);
      if (i % every === 0 || i === tv.length - 1) T(g, xx, yy + bh + fs * 1.1, (i === tv.length - 1 ? '≥ ' : '') + (+v.toFixed(1)), { 'text-anchor': 'middle', 'font-size': fs, fill: pal.ink2 }); });
    if (side) {
      const r = fs * 0.36, ix = bw + gapR;
      items.forEach(([k, lab], j) => { const iy = j === 0 ? yy + bh * 0.5 + fs * 0.35 : yy + bh + fs * 1.1;
        if (k === 'ns') tssMark(g, o, Object.assign({}, st, { ptAlpha: 1, ptStroke: true, ptStrokeCol: '#8c8c8c', ptStrokeW: 0.7 }), ix + r * 0.4, iy - fs * 0.3 + (o.tssShape === 'promoter' ? r * 1.2 : 0), r, pal.bg || '#fff', 1, true);
        else S('path', { d: `M${ix + r - r * 0.8},${iy - fs * 0.3 - r * 0.8}l${r * 1.6},${r * 1.6}m0,${-r * 1.6}l${-r * 1.6},${r * 1.6}`, stroke: o.untestedColor || '#b0b0b0', 'stroke-width': 0.9, fill: 'none' }, g);
        T(g, ix + fs * 1.2, iy, lab, { 'font-size': fs, fill: pal.ink2 }); });
    } else if (items.length) {
      let ix = (bw - iw) / 2; const iy = yy + bh + fs * 2.45, r = fs * 0.36;
      items.forEach(([k, lab]) => {
        if (k === 'ns') tssMark(g, o, Object.assign({}, st, { ptAlpha: 1, ptStroke: true, ptStrokeCol: '#8c8c8c', ptStrokeW: 0.7 }), ix + r * 0.4, iy - fs * 0.3 + (o.tssShape === 'promoter' ? r * 1.2 : 0), r, pal.bg || '#fff', 1, true);
        else S('path', { d: `M${ix + r - r * 0.8},${iy - fs * 0.3 - r * 0.8}l${r * 1.6},${r * 1.6}m0,${-r * 1.6}l${-r * 1.6},${r * 1.6}`, stroke: o.untestedColor || '#b0b0b0', 'stroke-width': 0.9, fill: 'none' }, g);
        T(g, ix + fs * 1.2, iy, lab, { 'font-size': fs, fill: pal.ink2 }); ix += fs * 1.2 + P.textW(lab, fs, fam) + fs * 0.8;
      });
    }
  }

  // ================================================================== 5b. distance and contact side by side
  // One row per site, the site in the middle. Left: the genes by linear distance (both sides of the site together), the site on the
  // right edge and distance growing to the left. Right: the same genes by micro-C contact with the site, highest contact next to the
  // site. Rows share one order (default: the furthest activated gene by distance, nearest first), one colour key and one set of row
  // labels. The question is whether the closest gene is activated: the nearest in linear distance, and the one with the most contact.
  const LFC_RAMP = t => { const a = [254, 224, 210], b = [103, 0, 13], u = Math.max(0, Math.min(1, t)); return `rgb(${a.map((v, i) => Math.round(v + (b[i] - v) * Math.sqrt(u))).join(',')})`; };
  const LADDER2_TITLE = 'Distance and 3D contact of the responding genes';
  // sites where the closest gene on one axis is activated; listOf(c) is sorted closest first
  function closestSummary(bySite, listOf) {
    const sites = [...bySite.keys()].filter(c => listOf(c).length);
    return { n: sites.length, up: sites.filter(c => listOf(c)[0].up).length };
  }
  // the colour key on one line: its title, the bar with tick labels below it, then the n.s. / not tested marks (items).
  // o.legend false leaves out the title and bar. With s null it only measures; returns { w, h }.
  function lfcKeyLine(s, o, st, pal, fam, x0, y0, lfcMax, rampC, items) {
    const f = st.F, sc = +o.lfcKeyScale || 1, fs = Math.max(st.tick * 0.72, f * 0.75) * sc, pad = f * 0.3, bar = o.legend !== false;
    const title = bar ? (o.lfcKeyTitle != null ? o.lfcKeyTitle : 'log2FC, activated') : '';
    const bw = bar ? (+o.lfcKeyWidth > 0 ? +o.lfcKeyWidth : f * 5 * sc) : 0, bh = bar ? f * 0.45 * sc : 0;
    const tw = title ? P.textW(title, fs, fam) + fs * 0.5 : 0, top = '≥ ' + (+(+lfcMax).toFixed(1));
    const over = bar ? P.textW(top, fs, fam) / 2 : 0;                             // the "≥ 6" under the end of the bar sticks out
    const iws = items.map(([, lab]) => fs * 1.2 + P.textW(lab, fs, fam));
    const w = tw + bw + over + iws.reduce((a, v, j) => a + (j || bar ? fs * 0.9 : 0) + v, 0), h = bar ? bh + fs * 1.3 : fs * 1.1;
    if (!s) return { w, h };
    const g = S('g', { 'data-legend': '1', 'data-drag': 'lfcKey', transform: `translate(${(x0 + (+o.lfcKeyDx || 0)).toFixed(2)},${(y0 + (+o.lfcKeyDy || 0)).toFixed(2)})` }, s);
    S('rect', { class: 'lg-bg', x: -pad, y: -pad, width: w + 2 * pad, height: h + 2 * pad, fill: o.lfcKeyBg === false ? 'none' : '#ffffff', 'fill-opacity': 0.85, stroke: 'none', rx: 1 }, g);
    const mid = bar ? bh / 2 + fs * 0.35 : fs * 0.85;                              // baseline of the text beside the bar
    if (title) T(g, 0, mid, title, { 'font-size': fs, fill: pal.ink });
    if (bar) {
      const n = 40; for (let i = 0; i < n; i++) S('rect', { x: tw + bw * i / n, y: 0, width: bw / n + 0.3, height: bh, fill: rampC(i / (n - 1)) }, g);
      S('rect', { x: tw, y: 0, width: bw, height: bh, fill: 'none', stroke: pal.axis || '#999', 'stroke-width': 0.4 }, g);
      const stp = lfcMax <= 4 ? 1 : 2, tv = []; for (let v = 0; v <= lfcMax + 1e-9; v += stp) tv.push(v);
      if (tv[tv.length - 1] < lfcMax - 1e-9) tv.push(lfcMax);
      const every = Math.max(1, Math.ceil(fs * 2 / Math.max(1e-6, bw * stp / lfcMax)));
      tv.forEach((v, i) => { const xx = tw + v / lfcMax * bw; S('line', { x1: xx, x2: xx, y1: bh, y2: bh + 2, stroke: pal.ink2, 'stroke-width': 0.5 }, g);
        if (i % every === 0 || i === tv.length - 1) T(g, xx, bh + fs * 1.1, i === tv.length - 1 ? top : String(+v.toFixed(1)), { 'text-anchor': 'middle', 'font-size': fs, fill: pal.ink2 }); });
    }
    let ix = tw + bw + over; const r = fs * 0.36;
    items.forEach(([k, lab], j) => {
      if (j || bar) ix += fs * 0.9;
      if (k === 'ns') P.mark(g, 'circle', ix + r, mid - fs * 0.3, r, pal.bg || '#fff', Object.assign({}, st, { ptAlpha: 1, ptStroke: true, ptStrokeCol: '#8c8c8c', ptStrokeW: 0.7 }));
      else S('path', { d: `M${ix + r - r * 0.8},${mid - fs * 0.3 - r * 0.8}l${r * 1.6},${r * 1.6}m0,${-r * 1.6}l${-r * 1.6},${r * 1.6}`, stroke: o.untestedColor || '#b0b0b0', 'stroke-width': 0.9, fill: 'none' }, g);
      T(g, ix + fs * 1.2, mid, lab, { 'font-size': fs, fill: pal.ink2 }); ix += iws[j];
    });
    return { w, h };
  }
  GW.ladder2 = function (o, ctx) {
    const withUT = o.untested !== 'exclude', xv = o.contactRes || 'c2k', resTxt = xv.replace('c', '').replace('k', ' kb');
    const rows = GW.pairs(o, withUT);
    const dNear = r => Math.abs(r.dist), cNear = r => -Math.log10(r[xv]);
    const bySite = new Map();
    rows.forEach(r => { if (!bySite.has(r.clone)) bySite.set(r.clone, { d: [], c: [] }); const b = bySite.get(r.clone); b.d.push(r); if (r[xv] > 0) b.c.push(r); });
    bySite.forEach(b => { b.d.sort((a, c) => dNear(a) - dNear(c)); b.d.forEach((r, i) => { r.rankD = i + 1; });
      b.c.sort((a, c) => cNear(a) - cNear(c)); b.c.forEach((r, i) => { r.rankC = i + 1; }); });
    const noC = rows.filter(r => !(r[xv] > 0)).length;
    // is the closest gene activated: the nearest by linear distance (either side of the site), and the one with the most contact
    const D = closestSummary(bySite, c => bySite.get(c).d), C = closestSummary(bySite, c => bySite.get(c).c);
    // ---- row order
    const siteInfo = c => SITES.get(c) || {};
    const chrN = c => { const ch = String(siteInfo(c).chr || '').replace('chr', ''); return ch === 'X' ? 23 : +ch || 99; };
    const ups = c => bySite.get(c).d.filter(r => r.up);
    const SORT = {
      furthestD: c => ups(c).length ? Math.max(...ups(c).map(dNear)) : null,
      furthestC: c => { const u = bySite.get(c).c.filter(r => r.up); return u.length ? Math.max(...u.map(cNear)) : null; },
      rankGain: c => { const u = ups(c).filter(r => r.rankC); return u.length ? Math.max(...u.map(r => r.rankD - r.rankC)) : null; },
      effect: c => ups(c).length ? Math.max(...ups(c).map(r => r.lfc_enh)) : null,
      responders: c => ups(c).length || null,
      chrom: c => chrN(c) * 1e10 + (siteInfo(c).pos || 0),
    };
    const sk = SORT[o.sortBy2 || 'furthestD'] || SORT.furthestD, desc = o.sortDir2 === 'desc';
    const order = [...bySite.keys()].sort((a, b) => {
      const va = sk(a), vb = sk(b);
      if (va == null && vb == null) return chrN(a) - chrN(b);
      if (va == null) return -1; if (vb == null) return 1;                     // sites without an activated gene go first
      return (desc ? vb - va : va - vb) || chrN(a) - chrN(b);
    });
    // ---- sizes: every text >= 0.75 × the base font (6 pt at an 8 pt base)
    const st0 = P.sty(o, ctx, 'circle'), F0 = st0.F, small0 = Math.max(st0.annot, F0 * 0.75), fam0 = ctx.pal.font;
    const laneH = o.laneH || F0 * 1.6, lfcMax = o.lfcMax || 6;
    const numF = +o.numScale || 1.15;                                            // size of the header numbers, × the base font
    // gene labels: the closest gene of each site on each axis (default), the activated genes, both, or none
    const which = o.labels === false ? 'none' : (['activated', 'both', 'none'].includes(o.labelWhich) ? o.labelWhich : 'closest');
    const labelled = (r, rank) => which === 'both' ? (r.up || rank === 1) : which === 'activated' ? r.up : which === 'closest' ? rank === 1 : false;
    const first = order.length ? bySite.get(order[0]) : null;                    // labels in the first row need a little room above it
    const topPad = first && (first.d.some(r => labelled(r, r.rankD)) || first.c.some(r => labelled(r, r.rankC))) ? small0 * 0.95 : F0 * 0.15;
    // ---- the header: the colour key on one line (title, bar, n.s. / not tested marks). With the summary numbers it sits between them and
    // the band is as tall as the numbers. Without them it goes next to the title when it fits there (nothing is added above the rows),
    // else on a line of its own
    const showMetrics = o.metrics !== false;
    const title = o.showTitle === false ? null : (o.title || LADDER2_TITLE);
    const mT = (o.label ? P.topOf(o, st0) : (title ? st0.title * 1.45 : P.topOf(o, st0))) + F0 * 0.4;          // as frame(): the top of the plot
    const titleEnd = title ? (o.label ? st0.letter * 0.95 + F0 * 0.5 : 2) + P.textW(title, st0.title, fam0) * 1.06 : o.label ? st0.letter * 1.2 : 0;
    const items = o.markKey !== false ? [['ns', 'n.s.']].concat(withUT ? [['ut', 'not tested']] : []) : [];
    const lineKey = o.legend !== false || items.length > 0;
    const kLine = lineKey ? lfcKeyLine(null, o, st0, ctx.pal, fam0, 0, 0, lfcMax, LFC_RAMP, items) : null;
    const keyInTitle = !showMetrics && lineKey && !!(title || o.label) && titleEnd + F0 * 1.2 + kLine.w + F0 * 0.6 <= ctx.width && kLine.h + F0 * 0.3 <= mT;
    const numH = small0 * 1.2 + F0 * Math.max(1.05, numF);
    const cardH = showMetrics ? Math.max(numH, lineKey ? kLine.h + F0 * 0.3 : 0) : lineKey && !keyInTitle ? kLine.h + F0 * 0.5 : 0;
    const axTop = o.axisTop === true;
    const cmpH = (o.compare === true ? small0 * 1.6 : 0) + (o.howto === true ? small0 * 1.25 : 0);
    const axH = F0 * 0.5 + st0.tick * 1.35 + st0.lab * 1.45;
    const H = o.height || Math.round(mT + cardH + cmpH + F0 * 0.35 + topPad + order.length * laneH + axH + F0 * 0.2);
    const { s, st, f, W, pal, m } = frame(o, ctx, H, { title: LADDER2_TITLE });
    const small = Math.max(st.annot, f * 0.75), fam = s.getAttribute('font-family');
    // ---- columns: [left panel][row labels][right panel]
    const lab = c => c, sub = c => (siteInfo(c).chr || '');
    const labW = Math.max(...order.map(c => P.textW(lab(c), st.tick * 0.9, fam) + P.textW(' ' + sub(c), small, fam)), f * 3) + f * 0.9;
    const pad = f * 0.55, mL = f * 0.4, mR = f * 0.4;
    const pw = (W - mL - mR - labW) / 2, xL0 = mL, xL1 = mL + pw, xR0 = xL1 + labW, xR1 = W - mR, xMid = (xL1 + xR0) / 2;
    const w = GW.window(o) / 1e3;
    const xd = P.lin(0, w, xL1 - pad, xL0 + Math.max(pad * 0.3, P.textW(String(w), st.tick * 0.9, fam) / 2 + 2));   // the last tick label stays inside
    const cs = rows.map(r => r[xv]).filter(v => v > 0);
    const lcHi = cs.length ? Math.log10(Math.max(...cs)) + 0.08 : 0, lcLo = cs.length ? Math.log10(Math.min(...cs)) - 0.08 : -3;
    const xc = P.lin(lcHi, lcLo, xR0 + pad, xR1 - pad * 0.3);
    const yCards = m.t;
    if (showMetrics) {
      // one number per axis: in how many sites the closest gene is activated
      const metric = (x, anchor, label, num, unit) => {
        const g = S('g', {}, s);
        T(g, x, yCards + small * 0.95, label, { 'text-anchor': anchor, 'font-size': small, fill: pal.ink2 });
        const t = T(g, x, yCards + small * 1.2 + f * numF * 0.86, '', { 'text-anchor': anchor, fill: pal.ink });
        const a1 = S('tspan', { 'font-size': f * numF, 'font-weight': 700 }, t); a1.textContent = num;
        const a2 = S('tspan', { 'font-size': small * 1.05, fill: pal.ink2 }, t); a2.textContent = ' ' + unit;
      };
      metric(xL0, 'start', o.m1Label || 'Closest linear', `${D.up}/${D.n}`, 'clones');
      metric(xR1, 'end', o.mcLabel || 'Closest in 3D', `${C.up}/${C.n}`, 'clones');
    }
    if (lineKey) {
      // between the numbers, centred in their band; without them: beside the title, right-aligned with the bar level with the title
      // text, or centred on a line of its own
      const bh = o.legend !== false ? f * 0.45 * (+o.lfcKeyScale || 1) : small;
      const yTitle = o.label ? st.letter * 0.94 : st.title;
      const ky = showMetrics ? yCards + Math.max(f * 0.15, (cardH - kLine.h) / 2) : keyInTitle ? Math.max(f * 0.15, yTitle - st.title * 0.35 - bh / 2) : yCards + f * 0.15;
      const kx = keyInTitle ? W - f * 0.4 - kLine.w : xMid - kLine.w / 2;
      lfcKeyLine(s, o, st, pal, fam, kx, ky, lfcMax, LFC_RAMP, items);
    }
    let yTop = yCards + cardH;
    if (o.compare === true) {                                                    // the numbers as a sentence (off by default)
      const t = T(s, xMid, yTop + small * 1.1, '', { 'text-anchor': 'middle', 'font-size': small * 1.05, fill: pal.ink });
      const part = (txt, bold) => { const ts = S('tspan', bold ? { 'font-weight': 700 } : null, t); ts.textContent = txt; };
      part('Closest gene activated: '); part(`${D.up} of ${D.n}`, true); part(' sites by distance, '); part(`${C.up} of ${C.n}`, true); part(' by contact');
      if (noC) part(` · ${noC} gene${noC === 1 ? '' : 's'} without contact data`);
    }
    if (o.howto === true && o.ranks !== false && which !== 'none' && which !== 'closest')   // how to read the labels (off by default)
      T(s, xMid, yTop + (o.compare === true ? small * 1.6 : 0) + small * 1.05, 'Gene 2 = second-closest gene of the site on that axis', { 'text-anchor': 'middle', 'font-size': small, fill: pal.ink2, 'font-style': 'italic' });
    yTop += cmpH;
    yTop += f * 0.35;
    if (axTop) yTop += axH;                                                      // the axes sit between the header and the rows
    yTop += topPad;                                                              // room for the labels of the first row
    const yEnd = yTop + laneH * order.length;
    // ---- grid and rows
    const g = S('g', null, s);
    const dT = P.ticks(0, w, o.xTicks || 4).filter(v => v <= w + 1e-9), cT = []; for (let k = Math.ceil(lcLo); k <= Math.floor(lcHi); k++) cT.push(k);
    if (o.xGrid !== false) {
      dT.forEach(v => S('line', { x1: xd(v), x2: xd(v), y1: yTop, y2: yEnd, stroke: pal.grid, 'stroke-width': 0.5 }, g));
      cT.forEach(v => S('line', { x1: xc(v), x2: xc(v), y1: yTop, y2: yEnd, stroke: pal.grid, 'stroke-width': 0.5 }, g));
    }
    // panel outline: a full box, only the axis line, or nothing (ticks and labels only)
    const frameMode = o.panelFrame || 'box';
    if (frameMode === 'box') [[xL0, xL1], [xR0, xR1]].forEach(([a, b]) => S('rect', { x: a, y: yTop, width: b - a, height: yEnd - yTop, fill: 'none', stroke: pal.axis, 'stroke-width': st.axisW * 0.8 }, g));
    const rad = f * 0.3 * st.ptSize;
    const dot = (gg, r, px, py, rank) => {
      const e = r.up ? P.mark(gg, 'circle', px, py, rad * 1.12, LFC_RAMP(r.lfc_enh / lfcMax), Object.assign({}, st, { ptAlpha: 1, ptStrokeW: 0.4 }))
        : !r.tested ? S('path', { d: `M${px - rad * 0.6},${py - rad * 0.6}l${rad * 1.2},${rad * 1.2}m0,${-rad * 1.2}l${-rad * 1.2},${rad * 1.2}`, stroke: o.untestedColor || '#b0b0b0', 'stroke-width': 0.9, fill: 'none' }, gg)
        : P.mark(gg, 'circle', px, py, rad * 0.85, pal.bg || '#fff', Object.assign({}, st, { ptAlpha: 1, ptStroke: true, ptStrokeCol: '#8c8c8c', ptStrokeW: 0.7 }));
      P.tip(e, `${r.gene} · ${r.clone}`, tipOf(r).rows.concat([['rank by distance', r.rankD], ['rank by contact', r.rankC || 'no contact data'], [`micro-C ${resTxt}`, r[xv] > 0 ? (+r[xv]).toPrecision(2) : 'NA']]));
    };
    // gene labels in a row: one line above the dots, pushed apart where they would overlap (a leader line joins a
    // moved label to its dot); when they do not fit on one line, every second label goes below the dots.
    // The rank follows the name, except with "closest" labels, where it is always 1
    const showRank = o.ranks !== false && which !== 'closest';
    const placeRow = (gg, items, lo, hi, yy) => {
      if (!items.length) return;
      items.forEach(it => { it.lw = P.textW(it.r.gene, small, fam) + (showRank ? P.textW(' ' + it.rank, small * 0.9, fam) : 0); });
      items.sort((p, q) => p.px - q.px);
      const gap = f * 0.35, need = items.reduce((a, it) => a + it.lw + gap, 0);
      const tiers = need > (hi - lo) * 0.95 ? [items.filter((_, i) => i % 2 === 0), items.filter((_, i) => i % 2 === 1)] : [items, []];
      tiers.forEach((L, ti) => {
        if (!L.length) return;
        const pos = L.map(it => Math.max(lo + it.lw / 2 + 1, Math.min(hi - it.lw / 2 - 1, it.px)));
        for (let i = 1; i < L.length; i++) pos[i] = Math.max(pos[i], pos[i - 1] + (L[i - 1].lw + L[i].lw) / 2 + gap);
        for (let i = L.length - 1; i >= 0; i--) { pos[i] = Math.min(pos[i], hi - L[i].lw / 2 - 1); if (i < L.length - 1) pos[i] = Math.min(pos[i], pos[i + 1] - (L[i].lw + L[i + 1].lw) / 2 - gap); }
        L.forEach((it, i) => {
          const above = ti === 0, ly = above ? yy - rad * 1.3 - small * 0.25 : yy + rad * 1.3 + small * 0.85;
          if (Math.abs(pos[i] - it.px) > it.lw * 0.35) S('line', { x1: pos[i], x2: it.px, y1: above ? ly + small * 0.15 : ly - small * 0.8, y2: above ? yy - rad * 1.1 : yy + rad * 1.1,
            stroke: pal.ink2, 'stroke-width': 0.4 }, gg);
          const t = T(gg, pos[i], ly, '', { 'text-anchor': 'middle', 'font-size': small, fill: pal.ink });
          const a1 = S('tspan', { 'font-style': 'italic' }, t); a1.textContent = it.r.gene;
          if (showRank) { const a2 = S('tspan', { fill: pal.ink2, 'font-size': small * 0.9 }, t); a2.textContent = ' ' + it.rank; }
        });
      });
    };
    order.forEach((c, i) => {
      const yy = yTop + laneH * (i + 0.6), b = bySite.get(c);
      if (i % 2 === 0 && o.bands !== false) S('rect', { x: xL0, y: yTop + laneH * i, width: xR1 - xL0, height: laneH, fill: pal.grid, 'fill-opacity': 0.35 }, g);
      if (o.rowLines) [[xL0, xL1], [xR0, xR1]].forEach(([a, bb]) => S('line', { x1: a, x2: bb, y1: yy, y2: yy, stroke: pal.grid, 'stroke-width': 0.7 }, g));
      // row label, centred between the panels
      const lt = T(s, xMid, yy + st.tick * 0.32, '', { 'text-anchor': 'middle', 'font-size': st.tick * 0.9, fill: pal.ink });
      const a1 = S('tspan', { 'font-weight': 600 }, lt); a1.textContent = lab(c);
      const a2 = S('tspan', { fill: pal.ink2, 'font-size': small }, lt); a2.textContent = ' ' + sub(c);
      // dots first (their boxes block labels), then labels
      [[b.d, r => xd(Math.min(w, dNear(r) / 1e3)), 'rankD', xL0, xL1], [b.c, r => xc(Math.log10(r[xv])), 'rankC', xR0, xR1]].forEach(([L, X, rk, lo, hi]) => {
        L.slice().sort((p, q) => p.up - q.up).forEach(r => dot(g, r, X(r), yy, r[rk]));
        placeRow(g, L.filter(r => labelled(r, r[rk])).map(r => ({ r, px: X(r), rank: r[rk] })), lo, hi, yy);
      });
    });
    // ---- axes: one per panel, below the last row (or above the first); the site marker between them
    const dir = axTop ? -1 : 1, yAx = axTop ? yTop - topPad : yEnd;
    const yLab = yAx + dir * (st.tickLen + 1) + (axTop ? -st.tick * 0.25 : st.tick * 0.9);
    const yT = axTop ? yLab - st.tick * 1.05 - st.lab * 0.15 : yAx + st.tickLen + st.tick * 1.25 + st.lab * 1.05;
    if (frameMode === 'axis' || (axTop && frameMode === 'box')) [[xL0, xL1], [xR0, xR1]].forEach(([a0, b0]) => S('line', { x1: a0, x2: b0, y1: yAx, y2: yAx, stroke: pal.axis, 'stroke-width': st.axisW }, s));
    dT.forEach(v => { S('line', { x1: xd(v), x2: xd(v), y1: yAx, y2: yAx + dir * st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      T(s, xd(v), yLab, String(+v.toPrecision(3)), { 'text-anchor': 'middle', 'font-size': st.tick * 0.9, fill: pal.ink2 }); });
    cT.forEach(v => { S('line', { x1: xc(v), x2: xc(v), y1: yAx, y2: yAx + dir * st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      T(s, xc(v), yLab, P.fmtPow(v), { 'text-anchor': 'middle', 'font-size': st.tick * 0.9, fill: pal.ink2 }); });
    const dm = f * 0.35, dy0 = axTop ? yAx - dm * 2.1 : yAx + f * 0.15;
    S('path', { d: `M${xMid},${dy0}l${dm * 0.85},${dm}l${-dm * 0.85},${dm}l${-dm * 0.85},${-dm}Z`, fill: pal.ink }, s);
    T(s, xMid, axTop ? dy0 - small * 0.3 : yLab + f * 0.45, 'site', { 'text-anchor': 'middle', 'font-size': small, fill: pal.ink2 });
    T(s, (xL0 + xL1) / 2, yT, o.xlab || '← distance from the site (kb)', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    T(s, (xR0 + xR1) / 2, yT, o.xlab2 || `micro-C contact with the site, ${resTxt} →`, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    return s;
  };

  // ================================================================== 6. CTCF between site and promoter
  GW.insulation = function (o, ctx) {
    const view = o.view || 'rate', rows = GW.pairs(o).map(r => Object.assign(r, { nc: nCtcf(o, r) })).map(r => Object.assign(r, { cc: ctcfClass(r.nc) }));
    const fitD = logit(rows.map(r => [1, Math.log10(Math.abs(r.dist)), Math.log1p(r.nc)]), rows.map(r => +r.up));
    const rc = rows.filter(r => r.c2k > 0), fitC = logit(rc.map(r => [1, Math.log10(r.c2k), Math.log1p(r.nc)]), rc.map(r => +r.up));
    const pOf = f => f ? p2(f.b[2] / f.se[2]) : NaN;
    const stats = [`CTCF term, with distance: p = ${fmtP(pOf(fitD))}`, `with contact instead: p = ${fmtP(pOf(fitC))}`];
    const title = o.strong ? 'Response by strong CTCF sites crossed' : 'Response by CTCF sites crossed';
    const ser = CTCF_CLS.filter(c => rows.some(r => r.cc === c)).map(c => ({ label: c, color: ctcfCol(o, c) }));
    if (view === 'rate') {
      const bins = [[0, 50e3, '< 50'], [50e3, 100e3, '50–100'], [100e3, 200e3 + 1, '100–200']];
      const data = []; ser.forEach((sr, si) => bins.forEach((b, ci) => { const rr = rows.filter(r => r.cc === sr.label && Math.abs(r.dist) >= b[0] && Math.abs(r.dist) < b[1]); data.push({ ci, si, k: rr.filter(r => r.up).length, n: rr.length }); }));
      return rateDots(o, ctx, { title, cats: bins.map(b => b[2]), xsub: '|TSS − site| (kb)', series: ser, data, stats, legendTitle: 'bound CTCF sites' });
    }
    // 'contact': distance against contact, coloured by CTCF sites crossed, with a log-log trend per class
    const pts = rc.map(r => ({ x: Math.abs(r.dist), y: r.c2k, color: ctcfCol(o, r.cc), hollow: !r.up, r: r.up ? 1.15 : 0.9, alpha: r.up ? 0.95 : 0.85, z: r.up ? 1 : 0,
      label: r.gene, labelSig: r.up && o.labels === 'sig', italic: true, tip: tipOf(r) }));
    const curves = [], bands = [];
    ser.forEach(sr => {
      const rr = rc.filter(r => r.cc === sr.label), fit = ols(rr.map(r => Math.log10(Math.abs(r.dist))), rr.map(r => Math.log10(r.c2k)));
      if (!fit || rr.length < 4) return;
      const xs = rr.map(r => Math.log10(Math.abs(r.dist))), gx = logGrid(Math.min(...xs), Math.max(...xs), 30);
      curves.push({ pts: gx.map(v => [Math.pow(10, v), Math.pow(10, fit.at(v))]), color: sr.color, width: 1.3 });
      if (o.trendBands !== false) bands.push({ pts: gx.map(v => [Math.pow(10, v), Math.pow(10, fit.at(v) - fit.band(v)), Math.pow(10, fit.at(v) + fit.band(v))]), color: sr.color, alpha: 0.12 });
    });
    // at equal distance, how much lower is contact when a bound CTCF site lies in between? log10 contact ~ log10 distance + (any site)
    const mo = olsMulti(rc.map(r => [1, Math.log10(Math.abs(r.dist)), r.nc > 0 ? 1 : 0]), rc.map(r => Math.log10(r.c2k)));
    const cstats = mo ? [`≥ 1 CTCF site in between: contact ×${Math.pow(10, mo.b[2]).toFixed(2)}`, `at equal distance (p = ${fmtP(mo.p[2])})`] : [];
    return P.scatterPanel(Object.assign({ height: 235, legendPos: 'top', statsPos: 'top' }, o), ctx, { title: o.showTitle === false ? null : (o.strong ? 'Contact and strong CTCF sites' : 'Contact and CTCF sites'),
      xlab: '|TSS − site|', xunit: 'bp', ylab: 'micro-C contact, site–TSS (2 kb)', xlog: true, ylog: true, pts, curves, bands, stats: cstats, titleInline: true,
      legend: ser.map(q => ({ label: q.label + ' CTCF', color: q.color })).concat([{ label: 'not activated', color: '#777777', hollow: true }]) });
  };

  // ================================================================== 7. site position relative to the gene
  GW.genepos = function (o, ctx) {
    const all = GW.pairs(o).filter(r => Number.isFinite(r.tes) && Number.isFinite(r.tx_len));
    // flanks by distance (default), or by micro-C contact between the site and the TSS (o.genePosX c1k | c2k | c5k);
    // with contact, pairs without contact data are left out
    const xk = ['c1k', 'c2k', 'c5k'].includes(o.genePosX) ? o.genePosX : null, resTxt = xk ? xk.replace('c', '').replace('k', ' kb') : '';
    const rows = xk ? all.filter(r => r[xk] > 0) : all, noC = all.length - rows.length;
    const yk = o.y || 'shr_enh';
    // metagene coordinate: upstream, gene body 0-100%, past the 3' end. Flanks: kb on a sqrt scale (upstream from the TSS, downstream
    // from the 3' end), or log10 contact with the TSS, highest contact next to the gene
    const segOf = r => r.in_body ? 'body' : r.dist > 0 ? 'up' : 'down';
    // downstream flank measured from the 3′ end (default) or, o.downRef 'tss', from the TSS like the upstream flank, so a site
    // at a given kb is equally far from the promoter on either side whatever the gene's length
    const fromTss = o.downRef === 'tss' && !xk, downName = fromTss ? 'downstream' : 'past the 3′ end';
    const posOf = r => { const sg = segOf(r);
      if (sg === 'up') return Math.abs(r.dist) / 1e3;
      if (sg === 'body') return Math.min(1, Math.abs(r.site - r.tss) / Math.max(1, r.tx_len));
      return fromTss ? Math.abs(r.dist) / 1e3 : Math.abs(r.site - r.tes) / 1e3; };
    const lc = xk ? rows.map(r => Math.log10(r[xk])) : [];
    const lcHi = lc.length ? Math.max(...lc) + 0.05 : 0, lcLo = lc.length ? Math.min(...lc) - 0.05 : -3;
    const H = o.height || 220, { s, st, f, W, pal, m } = frame(o, ctx, H, { title: 'Where the site sits' });
    const gene = st.F * 1.5;                                           // gene schematic under the plot
    m.b += gene;
    const w = GW.window(o) / 1e3, bodyFrac = o.bodyFrac || 0.22;
    const iw = W - m.l - m.r, wSide = iw * (1 - bodyFrac) / 2, xBody0 = m.l + wSide, xBody1 = xBody0 + iw * bodyFrac;
    const sq = v => Math.sqrt(Math.max(0, v) / w);
    const fromC = v => (lcHi - Math.log10(v)) / ((lcHi - lcLo) || 1);                 // 0 next to the gene, 1 at the outer edge
    // v: kb (distance flanks), fraction of the gene (body), or contact (contact flanks)
    const flank = v => (xk ? fromC(v) : sq(v)) * wSide;
    const X = (sg, v) => sg === 'up' ? xBody0 - flank(v) : sg === 'body' ? xBody0 + v * (xBody1 - xBody0) : xBody1 + flank(v);
    const vOf = r => xk && segOf(r) !== 'body' ? r[xk] : posOf(r);
    const ys = rows.map(r => r[yk]).filter(Number.isFinite), lo = Math.min(-0.5, ...ys), hi = Math.max(1, ...ys), pad = (hi - lo) * 0.08;
    const segs = [['up', 'upstream'], ['body', 'gene body'], ['down', downName]];
    const y = P.lin(lo - pad, hi + pad, H - m.b, m.t + st.annot * 2.6);
    const g = S('g', null, s);
    S('rect', { x: xBody0, y: m.t, width: xBody1 - xBody0, height: H - m.b - m.t, fill: pal.grid, 'fill-opacity': 0.45 }, g);
    P.ticks(lo - pad, hi + pad, 4).forEach(v => { if (v >= lo - pad && v <= hi + pad) S('line', { x1: m.l, x2: W - m.r, y1: y(v), y2: y(v), stroke: v === 0 ? pal.axis : pal.grid, 'stroke-width': v === 0 ? 0.7 : 0.5 }, g); });
    const occupied = [], labs = [];
    rows.slice().sort((a, b) => a.up - b.up).forEach(r => {
      const sg = segOf(r), xx = X(sg, vOf(r)), yy = y(r[yk]), rad = f * 0.3 * st.ptSize * (r.up ? 1.15 : 0.9);
      P.tip(P.mark(g, 'circle', xx, yy, rad, r.up ? (o.sigColor || SIG) : (o.nsColor || NS), Object.assign({}, st, { ptAlpha: r.up ? 0.95 : 0.75 })),
        `${r.gene} · ${r.clone}`, tipOf(r).rows.concat([['position', sg === 'body' ? Math.round(posOf(r) * 100) + '% into the gene' : kb(posOf(r) * 1e3) + (sg === 'up' ? ' upstream of the TSS' : fromTss ? ' downstream of the TSS' : ' past the 3′ end')]],
          xk ? [[`micro-C ${resTxt}, site–TSS`, (+r[xk]).toPrecision(2)]] : []));
      occupied.push([xx - rad, yy - rad, xx + rad, yy + rad]);
      if (r.up) labs.push({ x: xx, y: yy, label: r.gene });
    });
    if (o.labels !== false) placeLabels(g, labs.sort((a, b) => a.y - b.y), occupied, [m.l, m.t + st.annot * 2.4, W - m.r, H - m.b], st, pal);
    // per-segment rate
    segs.forEach(([sg, name]) => {
      const rr = rows.filter(r => segOf(r) === sg), k = rr.filter(r => r.up).length, cx = sg === 'up' ? (m.l + xBody0) / 2 : sg === 'body' ? (xBody0 + xBody1) / 2 : (xBody1 + W - m.r) / 2;
      T(s, cx, m.t + st.annot * 0.9, name, { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.ink2 });
      T(s, cx, m.t + st.annot * 2.0, rr.length ? `${k}/${rr.length} · ${pct(k / rr.length)}` : 'none', { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.ink, 'font-weight': 600 });
    });
    // axes: y, then the composite x with the gene drawn under it
    P.axisY(s, y, m.l, pal, st, { n: 4 });
    const ay = H - m.b;
    S('line', { x1: m.l, x2: W - m.r, y1: ay, y2: ay, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    const tick = (xx, label) => { S('line', { x1: xx, x2: xx, y1: ay, y2: ay + st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      T(s, xx, ay + st.tickLen + 1 + st.tick, label, { 'text-anchor': 'middle', 'font-size': st.tick * 0.9, fill: pal.ink2 }); };
    if (xk) {                                                          // powers of ten of contact, highest next to the gene; none on top of "TSS" / "3′"
      const room = st.tick * 1.9;
      for (let k = Math.ceil(lcLo); k <= Math.floor(lcHi); k++) { const v = Math.pow(10, k);
        if (xBody0 - X('up', v) >= room) tick(X('up', v), P.fmtPow(k));
        if (X('down', v) - xBody1 >= room) tick(X('down', v), P.fmtPow(k)); }
    } else {
      const kbT = [w, 100, 50, 10].filter((v, i, a) => a.indexOf(v) === i && v <= w);
      kbT.forEach(v => tick(X('up', v), String(v))); kbT.forEach(v => tick(X('down', v), String(v)));
    }
    tick(xBody0, 'TSS'); tick(xBody1, '3′');
    // gene schematic: thin flanks, a thick body with a bent arrow at the TSS
    const gy = ay + st.tickLen + st.tick * 1.9 + gene * 0.35, col = o.geneColor || pal.gene || '#1f2f8f';
    S('line', { x1: m.l, x2: W - m.r, y1: gy, y2: gy, stroke: pal.ink2, 'stroke-width': 0.7 }, s);
    S('rect', { x: xBody0, y: gy - f * 0.28, width: xBody1 - xBody0, height: f * 0.56, fill: col }, s);
    S('path', { d: `M${xBody0},${gy - f * 0.28}V${gy - f * 0.95}H${xBody0 + f * 1.1}`, fill: 'none', stroke: col, 'stroke-width': 1 }, s);
    S('path', { d: `M${xBody0 + f * 1.1},${gy - f * 1.2}L${xBody0 + f * 1.55},${gy - f * 0.95}L${xBody0 + f * 1.1},${gy - f * 0.7}Z`, fill: col }, s);
    const capL = xk ? 'contact with the TSS' : 'kb upstream', capR = xk ? 'contact with the TSS' : fromTss ? 'kb downstream of the TSS' : 'kb past the 3′ end';
    const cap = (x, t) => T(s, x, H - st.lab * 0.35, t, { 'text-anchor': 'middle', 'font-size': st.lab * 0.92, fill: pal.ink });
    const tipC = e => xk ? P.tip(e, 'Contact axis', [['measure', `micro-C ${resTxt}, balanced, between the site and the TSS`], ['direction', 'highest contact next to the gene'],
      ['left out', noC ? `${noC} pair${noC === 1 ? '' : 's'} without contact data` : 'none']]) : e;
    tipC(cap((m.l + xBody0) / 2, capL)); cap((xBody0 + xBody1) / 2, 'body'); tipC(cap((xBody1 + W - m.r) / 2, capR));
    P.yTitle(s, st.lab * 0.9, (m.t + H - m.b) / 2, o.ylab || (yk === 'shr_enh' ? 'log2FC (shrunken)' : 'log2FC, enhancer allele'), st, pal);
    return s;
  };
})();
