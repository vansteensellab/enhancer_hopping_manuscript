/* Nanog Locus Explorer - Figures 2 and 3, the panels besides the locus (shares the helpers of hop.js):
     strand  plus- against minus-strand integrations, medians in bins across the window (Figure 2B, 3F)
     corr    one screen against another, binned medians (Figure 3C and 3E, right)
     along   the binned medians of two screens along the locus (3C and 3E, left); the rescaled difference
     facs    FACS bar charts: the single-copy inserts (Figure 3A), the CTCF-site constructs (Figure 4)
   The scatter panels are drawn by Plots.scatterPanel from a spec, so they take its legend, statistics-text and axis settings. */
(function () {
  'use strict';
  const HOP = window.HOP, P = window.Plots;
  if (!HOP || !HOP.ok || !P) return;
  const H = HOP.D, { S, T } = P, { SCREENS, ROWS, num, f2, fmtBp, arr } = HOP;
  const r3 = v => String(Math.round(v * 1000) / 1000);                 // R's round(x, 3) as printed
  const eq = (k, b) => `y = ${k.toFixed(3)}x ${b < 0 ? '−' : '+'} ${Math.abs(b).toFixed(3)}`;
  const mb = v => (v / 1e6).toFixed(2);

  // text at the bottom-right corner of the plot area (the "n = " of Figure 2B)
  function cornerText(svg, text, st, pal) {
    const pa = HOP.plotArea(svg); if (!pa || !text) return;
    T(svg, pa.x + pa.w - st.F * 0.5, pa.y + pa.h - st.F * 0.45, text, { 'text-anchor': 'end', 'font-size': st.annot * 1.1, fill: pal.ink });
  }

  // ==================================================================== plus against minus strand
  // Figure 2B: integrations strictly inside the window, 100 bins (right-closed, as cut(include.lowest = TRUE)),
  // the median log2 MFI per bin and strand, bins with both strands; lm(minus ~ plus) with its 95% band over the full range
  function strandData(o) {
    const k = HOP.key(o.screen), a = num(o.from, H.meta.zoom[0]), b = num(o.to, H.meta.zoom[1]), nb = Math.max(2, Math.round(num(o.bins, H.meta.strand_bins)));
    const w = (b - a) / nb, by = { '+': new Map(), '-': new Map() };
    ROWS[k].forEach(r => { if (!(r.x > a && r.x < b) || !Number.isFinite(r.y) || !by[r.strand]) return;
      const q = Math.min(nb, Math.max(1, Math.ceil((r.x - a) / w))); const mm = by[r.strand]; if (!mm.has(q)) mm.set(q, []); mm.get(q).push(r.y); });
    const pts = [];
    by['+'].forEach((v, q) => { const u = by['-'].get(q); if (u) pts.push({ bin: q, from: a + (q - 1) * w, to: a + q * w, x: P.median(v), y: P.median(u), np: v.length, nm: u.length }); });
    pts.sort((p, q) => p.bin - q.bin);
    return { k, pts, w };
  }
  function strand(o, ctx) {
    const st = P.sty(o, ctx, 'circle'), pal = ctx.pal;
    const { k, pts, w } = strandData(o);
    if (pts.length < 3) return P.emptyPanel(ctx.width, 80, pal, st.F, 'Fewer than three bins with integrations on both strands');
    const xs = pts.map(p => p.x), ys = pts.map(p => p.y), lims = P.extent(xs.concat(ys));
    const r = P.pearson(xs, ys), fit = HOP.lmBand(xs, ys, lims[0], lims[1]);
    const spec = {
      xlab: 'log2(FC) [Plus Strand]', ylab: 'log2(FC) [Minus Strand]', identity: true, xDomain: lims, yDomain: lims,
      pts: pts.map(p => ({ x: p.x, y: p.y, color: o.pointColor || '#000000', alpha: num(o.pointAlpha, 0.7),
        tip: { title: `${SCREENS[k].label} · bin ${p.bin}`, rows: [['bin', fmtBp(p.from) + '–' + Math.round(p.to).toLocaleString('en-US')],
          ['plus strand', f2(p.x) + ' (median of ' + p.np + ')'], ['minus strand', f2(p.y) + ' (median of ' + p.nm + ')']] } })),
      curves: fit ? [{ pts: fit.line, color: o.fitColor || '#3366ff', width: 1.5 }] : [],
      bands: fit && o.band !== false ? [{ pts: fit.band, color: '#999999', alpha: 0.4 }] : [],
      stats: [`r = ${r3(r)}`, `slope = ${fit ? r3(fit.slope) : 'NA'}`],
    };
    const svg = HOP.withAspect(Object.assign({ aspect: 1, xTicks: 4, yTicks: 4 }, o, { sameAxes: true }), oo => P.scatterPanel(oo, ctx, spec));
    if (o.nText !== false) cornerText(svg, `n = ${pts.length}`, st, pal);
    svg.__hop = { n: pts.length, r, slope: fit && fit.slope, lims, binBp: w };
    return svg;
  }

  // ==================================================================== one screen against another
  // mode 'bins': the 5-kb bins around the Nanog TSS with R's bootstrap CIs (Figure 3C/E right, corr_plot_2);
  // mode 'plain': medians in bins of o.binBp from the window start (o.binBp = 1: per integration, the Rmd's bin-size-1 chunk)
  // the bin size of mode 'bins' (o.binsKb, in kb; the stored bins are 5 kb)
  const binsBp = o => { const v = +o.binsKb; return v > 0 ? Math.round(v * 1000) : H.meta.bin_bp; };
  function pairRows(o) {
    const xk = HOP.key(o.x || 'HP2396'), yk = HOP.key(o.y || 'HP2715');
    const rows = (o.mode || 'bins') === 'plain' ? HOP.joinPlain(xk, yk, Math.max(1, num(o.binBp, 1)), num(o.from, H.meta.zoom[0]), num(o.to, H.meta.zoom[1]))
      : HOP.joinBins(xk, yk, binsBp(o));
    return { xk, yk, rows };
  }
  function corr(o, ctx) {
    const st = P.sty(o, ctx, 'circle'), pal = ctx.pal;
    const { xk, yk, rows } = pairRows(o);
    if (rows.length < 3) return P.emptyPanel(ctx.width, 80, pal, st.F, 'Fewer than three bins with both screens');
    const tg = HOP.tags(xk, yk), xs = rows.map(r => r.x), ys = rows.map(r => r.y);
    const rp = P.pearson(xs, ys), rs = P.spearman(xs, ys), ex = P.extent(xs), fit = HOP.lmBand(xs, ys, ex[0], ex[1]);
    const ci = !!o.ciBars && (o.mode || 'bins') !== 'plain';
    const spec = {
      xlab: `log2(FC) [${tg.x}]`, ylab: `log2(FC) [${tg.y}]`, identity: true,
      pts: rows.map(r => Object.assign({ x: r.x, y: r.y, color: o.pointColor || '#000000', alpha: num(o.pointAlpha, 1),
        tip: { title: r.end - r.start > 1 ? fmtBp(r.start) + '–' + Math.round(r.end).toLocaleString('en-US') : fmtBp(r.start),
          rows: [[tg.x, f2(r.x) + (Number.isFinite(r.xlo) ? ' [' + f2(r.xlo) + ', ' + f2(r.xhi) + ']' : '') + ', n = ' + r.nx],
                 [tg.y, f2(r.y) + (Number.isFinite(r.ylo) ? ' [' + f2(r.ylo) + ', ' + f2(r.yhi) + ']' : '') + ', n = ' + r.ny]] } },
        ci ? { xlo: r.xlo, xhi: r.xhi, ylo: r.ylo, yhi: r.yhi } : {})),
      curves: fit ? [{ pts: fit.line, color: o.fitColor || '#0000ff', width: 1.5 }] : [],
      bands: fit && o.band !== false ? [{ pts: fit.band, color: '#999999', alpha: 0.4 }] : [],
      stats: [`Pearson r = ${rp.toFixed(3)}`, `Spearman ρ = ${rs.toFixed(3)}`].concat(fit ? [eq(fit.slope, fit.intercept)] : []),
    };
    const svg = HOP.withAspect(Object.assign({ aspect: 1, xTicks: 4, yTicks: 4 }, o, { sameAxes: true, errorBars: ci }), oo => P.scatterPanel(oo, ctx, spec));
    svg.__hop = { n: rows.length, pearson: rp, spearman: rs, slope: fit && fit.slope, intercept: fit && fit.intercept };
    return svg;
  }

  // ==================================================================== the binned medians along the locus
  // view 'both': locus_plot_1, both screens with their bootstrap CIs
  // view 'scaled': locus_plot_2, the x screen mapped onto the y screen through the fit y = k x + b
  // view 'diff': locus_plot_3, y mapped back onto x, (y - b) / k, minus x, coloured by a z test on the CI half-widths
  const DIFF_CATS = [['p < 0.01', '#ff0000'], ['p < 0.05', '#000000'], ['p ≥ 0.05', '#bebebe']];
  function along(o, ctx) {
    const st = P.sty(o, ctx, 'square'), pal = ctx.pal, view = o.view || 'both';
    const { xk, yk, rows } = pairRows(Object.assign({}, o, { mode: 'bins' }));
    if (rows.length < 3) return P.emptyPanel(ctx.width, 80, pal, st.F, 'Fewer than three bins with both screens');
    const tg = HOP.tags(xk, yk), xc = o.xColor || '#ff0000', yc = o.yColor || '#000000';
    const fit = HOP.lmBand(rows.map(r => r.x), rows.map(r => r.y), 0, 1, 1);
    const a = num(o.from, H.meta.zoom[0]), b = num(o.to, H.meta.zoom[1]);
    const tipOf = (r, extra) => ({ title: fmtBp(r.start) + '–' + Math.round(r.end).toLocaleString('en-US') + (r.rel === 'U' ? ' (upstream)' : ' (downstream)'),
      rows: [[tg.x, f2(r.x) + ' [' + f2(r.xlo) + ', ' + f2(r.xhi) + '], n = ' + r.nx], [tg.y, f2(r.y) + ' [' + f2(r.ylo) + ', ' + f2(r.yhi) + '], n = ' + r.ny]].concat(extra || []) });
    const xt = P.ticks(a, b, o.xTicks || 6), edge = xt.length && Math.abs(xt[xt.length - 1] - b) < 1;
    const spec = { xlab: 'genomic coordinate (chr6)', ylab: 'log2(fold-change)', hlines: [0], xDomain: [a, b], xfmt: mb,
                   xticks: Object.assign(xt, { step: 1 }), capX: num(o.capBp, 2000) / 2, pts: [], legend: [], curves: [],
                   padR: edge ? P.textW(mb(b), st.tick) / 2 + 1 : 0 };
    if (view === 'diff' && fit) {
      spec.ylab = 'log2(fold-change) difference';
      rows.forEach(r => {
        const k = fit.slope, b0 = fit.intercept, y2 = (r.y - b0) / k, lo2 = (r.ylo - b0) / k, hi2 = (r.yhi - b0) / k;
        const xse = (r.xhi - r.xlo) / (2 * 1.96), yse = (hi2 - lo2) / (2 * 1.96), d = y2 - r.x, se = Math.sqrt(xse * xse + yse * yse);
        const z = d / se, pv = se > 0 ? 2 * HOP.pnormUpper(Math.abs(z)) : (d === 0 ? 1 : 0);
        const cat = r.nx === 1 || r.ny === 1 ? 2 : pv < 0.01 ? 0 : pv < 0.05 ? 1 : 2;
        spec.pts.push({ x: r.mid, y: d, color: (o.diffColors || [])[cat] || DIFF_CATS[cat][1], shape: 'square', tip: tipOf(r, [['difference (x scale)', f2(d)], ['z', f2(z)], ['p', P.fmtP(pv)]]) });
      });
      spec.legend = DIFF_CATS.map((c, i) => ({ label: c[0], color: (o.diffColors || [])[i] || c[1], shape: 'square' }));
      spec.legendTitle = 'Significance';
    } else {
      const k = view === 'scaled' && fit ? fit.slope : 1, b0 = view === 'scaled' && fit ? fit.intercept : 0;
      rows.forEach(r => {
        spec.pts.push({ x: r.mid, y: k * r.x + b0, ylo: k * r.xlo + b0, yhi: k * r.xhi + b0, color: xc, shape: 'square', tip: tipOf(r) });
        spec.pts.push({ x: r.mid, y: r.y, ylo: r.ylo, yhi: r.yhi, color: yc, shape: 'square', tip: tipOf(r) });
      });
      if (view === 'scaled') [[r => k * r.x + b0, xc], [r => r.y, yc]].forEach(([fy, c]) => spec.curves.push({ pts: rows.map(r => [r.mid, fy(r)]), color: c, width: 1, alpha: 0.1 }));
      spec.legend = [{ label: tg.x + (view === 'scaled' && fit ? ' (scaled)' : ''), color: xc, shape: 'square' }, { label: tg.y, color: yc, shape: 'square' }];
      spec.legendTitle = tg.title;
    }
    const oo = Object.assign({ aspect: 0.4, legendPos: 'topleft' }, o);
    if (oo.xmin == null || oo.xmin === '') oo.xmin = a;
    if (oo.xmax == null || oo.xmax === '') oo.xmax = b;
    const svg = HOP.withAspect(oo, q => P.scatterPanel(q, ctx, spec));
    svg.__hop = { n: rows.length };
    return svg;
  }

  // ==================================================================== FACS bar charts
  // o.dataset 'fig3a' (default: Figure 3A, the single-copy inserts, as typed into mv20260924_Figure3_A-D.Rmd) or 'ctcf' (Figure 4:
  // FACS_comparison_CTCF.xlsx, whose blank rows separate groups of bars). Bars 0.65 of a slot wide, ± SD, a dashed line at 1, the value
  // over the bars. o.groupGap: extra room between groups, in bar slots; o.barColors: a colour per bar (by its label), else o.barColor.
  const BARSETS = { fig3a: 'Figure 3A · single-copy inserts (inert, −5SE, −45SE)', ctcf: 'Figure 4 · CTCF-site constructs (FACS_comparison_CTCF.xlsx)' };
  // Figure 3A comes in versions (o.facsVersion). The default is the calibrated scale of FACS_calibrated_overview.xlsx with pMV001 as the
  // −5SE bar; 'orig' is the values typed into the Rmd, kept so that the old bars can always be brought back.
  const FACS_VERSIONS = { pMV001: 'New: calibrated, −5SE bar = pMV001 (2.6 kb)', clone7: 'Calibrated, −5SE bar = clone #7 (endogenous −5SE)', orig: 'Old: original values (11.20, 4.26)' };
  const facsVersion = o => (o.facsVersion && FACS_VERSIONS[o.facsVersion] && (o.facsVersion === 'orig' || H.facs_cal)) ? o.facsVersion : (H.facs_cal ? 'pMV001' : 'orig');
  const withSd = b => Object.assign(b, { lo: b.v - b.sd, hi: b.v + b.sd });
  // The CTCF-site bars: calibrated by default; 'orig' is FACS_comparison_CTCF.xlsx as first drawn, kept so that the old bars can always be brought back.
  const CTCF_VERSIONS = { cal: 'New: calibrated, all measurement days on one scale, labels corrected', orig: 'Old: as first drawn (the two single-site labels are swapped)' };
  const ctcfVersion = o => o.facsVersion !== 'orig' && H.bars && H.bars.ctcf_cal ? 'cal' : 'orig';
  const minusSign = t => String(t).replace(/(^|[\s(\u0394\u2206])-(?=\d)/g, '$1−');
  // Figure 5B on the calibrated scale (3 Nov 2026). The top bar (key "WT", set to 1 and drawn as the dashed line) is clone #7, the unedited line with the endogenous 2.6-kb -5SE;
  // the bar keyed "Δ-5SE" is the inert 50-bp insert (pME037), not the deletion line. Two settings choose the other bars of the sheet instead (H.bars.ctcf_alt, fig23_export.R,
  // read from FACS_calibrated_overview.xlsx whatever the number of clones):
  //   o.ctcfTop 'pMV001'  the top bar is the 2.6-kb -5SE flipped in by RMCE (pMV001); every bar is divided by it instead of by clone #7
  //   o.ctcfRef 'del73'   the Δ-5SE bar is the deletion line #7-3
  // The defaults (stored as nothing) are the bars as drawn so far: clone #7 and the inert insert, with their names "WT" and "Δ−5SE" unchanged.
  const CTCF_TOPS = { clone7: 'Clone #7: the unedited line, endogenous −5SE (2.6 kb); drawn as “WT”, as so far', pMV001: 'pMV001: the 2.6-kb −5SE flipped in by RMCE; named “−5SE (2.6 kb)”' };
  const CTCF_REFS = { inert: 'Inert 50-bp insert (pME037), as so far; named “Δ−5SE”', del73: 'Deletion line #7-3, the true Δ−5SE (no cassette); named “Δ−5SE”' };
  const ctcfAlt = () => (H.bars && H.bars.ctcf_alt && H.bars.ctcf_alt.rows) || null;
  const ctcfTop = o => (o.ctcfTop === 'pMV001' && ctcfAlt() ? 'pMV001' : 'clone7');
  const ctcfRef = o => (o.ctcfRef === 'del73' && ctcfAlt() ? 'del73' : 'inert');
  const PMV_LAB = '−5SE (2.6 kb)';
  const sdKind = r => (r.sd_kind === 'between readings' ? 'SD, between readings' : 'SD, between clones');
  // the calibrated bars with the chosen top and reference bars: every bar is a level divided by the top bar's level; the other bars of the sheet are rescaled by clone #7 / top
  function ctcfAltBars(o, all) {
    const top = ctcfTop(o), ref = ctcfRef(o);
    if (top === 'clone7' && ref === 'inert') return all;
    const R = ctcfAlt(), T = R[top], f = R.clone7.level / T.level;
    const tip = (r, what, sd) => [[sdKind(r), sd.toFixed(3)], ['clones', String(r.n_clones)], ['readings', String(r.n_readings)], ['bar', what]];
    return all.map(b => {
      if (b.key === 'WT') return top === 'clone7' ? b : withSd({ key: b.key, lab: PMV_LAB, v: 1, sd: T.sd / T.level, grp: b.grp, ref: true, tip: tip(T, 'pMV001, the 2.6-kb −5SE flipped in by RMCE', T.sd / T.level) });
      if (b.key === 'Δ-5SE') { const r = R[ref];
        return withSd({ key: b.key, lab: b.lab, v: r.level / T.level, sd: r.sd / T.level, grp: b.grp, ref: false,
          tip: tip(r, ref === 'del73' ? 'deletion line #7-3 (Δ-5SE, no cassette)' : 'inert 50-bp insert (pME037)', r.sd / T.level) }); }
      return withSd(Object.assign({}, b, { v: b.v * f, sd: b.sd * f }));
    });
  }
  // text overrides are keyed by the drawn text: the pMV001 bar's name takes the look (size, shift) of the edits made on "WT" (composer.js applyTexts), not their typed text
  const barLabelAlias = o => (o.dataset === 'ctcf' && ctcfVersion(o) === 'cal' && ctcfTop(o) === 'pMV001' ? { [PMV_LAB]: 'WT' } : null);
  function barData0(o) {
    if (o.dataset === 'ctcf' && H.bars && H.bars.ctcf) {
      const B = ctcfVersion(o) === 'cal' ? H.bars.ctcf_cal : H.bars.ctcf;
      let all = arr(B.label).map((l, i) => withSd({ key: l, lab: minusSign(l), v: B.v[i], sd: B.sd[i], grp: B.group[i], ref: i === 0, tip: B.n_clones ? [[B.n_clones[i] === 1 ? 'SD, between readings' : 'SD, between clones', B.sd[i].toFixed(3)], ['clones', String(B.n_clones[i])]] : null }));
      if (B === H.bars.ctcf_cal) { all = ctcfAltBars(o, all); all = withPts(all, b => {                 // the clones behind each bar (facs_points.js)
        const P_ = window.FACS_PTS; if (!P_) return null;
        if (b.key === 'WT') return ctcfTop(o) === 'pMV001' ? P_.fig3a.pMV001 : P_.ctcf.WT;
        if (b.key === 'Δ-5SE') return ctcfRef(o) === 'del73' ? P_.fig3a.del73 : P_.ctcf['Δ-5SE'];
        return P_.ctcf[b.key]; }); }
      const ord = arr(o.rowOrder);                                       // the constructs in the order the user put them in
      if (!ord.length) return all;
      const seen = new Set(), out = [];                                  // listed ones only, in this order: dropping one hides it
      ord.forEach(k => { if (seen.has(k)) return; const b = all.find(x => x.key === k); if (b) { seen.add(k); out.push(b); } });
      return out.length ? out : all;
    }
    const order = arr(o.order).length ? arr(o.order) : [0, 1, 2], ver = facsVersion(o);
    if (ver === 'orig') {
      const D = H.facs;
      return order.map(i => withSd({ key: D.insert[i], lab: minusSign(D.insert[i]), v: D.norm[i], sd: D.sd[i], grp: 0, ref: i === 0 }));
    }
    const C = H.facs_cal, ids = ['inert', ver, 'm45'];
    return withPts(order.map(i => {
      const k = arr(C.id).indexOf(ids[i]);
      const b = { key: C.insert[k], lab: minusSign(C.insert[k]), v: C.norm[k], sd: C.sd[k], grp: 0, ref: i === 0 };
      if (o.facsErr === 'ci') { b.lo = C.lo[k]; b.hi = C.hi[k]; } else withSd(b);
      b.tip = [['line', C.line[k]], ['clones', String(C.n_clones[k])], ['95% interval', `${C.lo[k].toFixed(2)}–${C.hi[k].toFixed(2)}`],
        [`SD, ${C.sd_kind[k]}`, C.sd[k].toFixed(3)], ['at a December AF of 2,000', C.norm_af2000[k].toFixed(2)]];
      b.exact = { ci: [C.lo[k], C.hi[k]], af: C.norm_af2000[k] };      // renorm rescales these from the numbers, not from the rounded text
      b.ptsId = ids[i];
      return b;
    }), b => (window.FACS_PTS ? window.FACS_PTS.fig3a[b.ptsId] : null));
  }
  // The individual clones behind a bar (Figures 3A and 5B; 29 Nov 2026). pick(bar) gives {kind, lab[], rel[]} from facs_points.js; rel is relative to the
  // bar's own mean, so the points follow every rescaling of the bar (top bar, "Bars relative to"). Drawn only when o.clonePts is set.
  function withPts(bars, pick) { return bars.map(b => { const p = pick(b); return p ? Object.assign(b, { pts: p }) : b; }); }
  const barPts = (b, o) => (!o || !o.clonePts || !b.pts ? [] : arr(b.pts.rel).map((r, i) => ({ v: r * b.v, lab: arr(b.pts.lab)[i], kind: b.pts.kind })));
  const ptsStyle = o => ({ r: num(o.ptsSize, 1.3), a: num(o.ptsAlpha, 0.45), fill: o.ptsColor || '#000000', spread: num(o.ptsSpread, 0.5) });
  // a fixed, evenly spread offset in (-0.5, 0.5) for the k-th of n points, so that a redraw never moves them
  const ptsOff = (k, n) => (n < 2 ? 0 : (((k * 0.6180339887) % 1) - 0.5));
  // ---- which bar is 1.0 (o.normTo)
  // The exported numbers already come normalised: the CTCF-site bars to WT (or to whichever bar "Top bar" picks), Figure 3A to the inert
  // 50-bp insert. o.normTo names another bar to divide every bar by, so that bar becomes 1.0 and the others are read against it (for
  // instance the CTCF-site constructs against Δ−5SE instead of WT). Values, error bars and the numbers in the tooltips are all divided
  // by the chosen bar's value; the dashed line stays at 1, which is now that bar. The bar marked as the reference (whose value the
  // "all but the first" label mode leaves out) moves with it. Unset, nothing is rescaled.
  const refKeyOf = bars => (bars.find(b => b.ref) || bars[0] || {}).key;
  const normDefaultKey = o => refKeyOf(barData0(o));
  const normKey = o => { const b = barData0(o); return o && o.normTo && b.some(x => x.key === o.normTo) ? o.normTo : refKeyOf(b); };
  // a tooltip row that carries the bar's own scale (an SD, an interval, a level) is rescaled with it; counts and names are left alone.
  // An SD row shows the bar's own sd, and b.exact holds the numbers behind the rounded ones, so nothing is rescaled from rounded text.
  const tipScale = (b, f) => (b.tip || []).map(([lab, val]) => {
    if (/^SD/.test(lab)) return [lab, (b.sd * f).toFixed(3)];
    if (/^at a December AF/.test(lab) && b.exact) return [lab, (b.exact.af * f).toFixed(2)];
    if (/interval/.test(lab) && b.exact) return [lab, b.exact.ci.map(x => (x * f).toFixed(2)).join('\u2013')];
    return [lab, val];
  });
  function renorm(bars, key) {
    const r = bars.find(b => b.key === key);
    if (!r || !(r.v > 0)) return bars;
    const f = 1 / r.v, lab = r.lab;
    return bars.map(b => Object.assign({}, b, { v: b.v * f, sd: b.sd * f, lo: b.lo * f, hi: b.hi * f, ref: b.key === key,
      normLab: lab, tip: b.tip ? tipScale(b, f) : b.tip }));
  }
  function barData(o) {
    const bars = barData0(o);
    const k = o && o.normTo;
    return !k || !bars.some(b => b.key === k) || k === refKeyOf(bars) ? bars : renorm(bars, k);
  }
  const barTip = bb => [[bb.normLab ? 'expression, relative to ' + bb.normLab : 'normalised expression', bb.v.toFixed(3)]].concat(bb.tip || [['SD', bb.sd.toFixed(3)]]);
  // ---- horizontal bars, with each construct drawn beside its own bar (o.orient 'h')
  // The schematic column reads left to right and ends at the promoter line, so a row is "this construct → this much Nanog".
  function facsH(o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx), f = st.F, W = ctx.width, Hh = num(o.height, 230), ctcf = o.dataset === 'ctcf';
    const bars = barData(o), s = P.svgRoot(W, Hh, pal), C = CCOL(o);
    P.panelLabel(s, o.label, st, pal);
    const gp = Math.max(0, num(o.groupGap, ctcf ? 0.5 : 0)), groups = [...new Set(bars.map(b => b.grp))];
    const pos = bars.map((b, i) => 0.6 + i + gp * groups.indexOf(b.grp)), span = pos[pos.length - 1] + 0.6;
    const schem = o.schematic !== false && ctcf;
    const labOn0 = o.axisLabels !== false;
    const x00 = o.label ? st.letter * 1.4 : 0;
    const lw = labOn0 ? Math.max(...bars.map(b => P.textW(b.lab, st.tick))) + f * 0.4 : 0;
    const sw = schem ? Math.max(f * 4, num(o.schemWidth, Math.min((W - x00 - lw) * 0.44, f * 7.6))) : 0;
    const mode = o.valueLabels === false ? 'none' : o.valueLabels === true || o.valueLabels == null ? 'notfirst' : o.valueLabels;
    const labOn = bb => mode === 'all' || (mode === 'notfirst' && !bb.ref), digits = num(o.valueDigits, ctcf ? 2 : 1);
    const vw = Math.max(0, ...bars.filter(labOn).map(bb => P.textW(bb.v.toFixed(digits), st.annot * 1.3)));
    const hi = Math.max(...bars.map(bb => bb.hi)) * 1.04;
    const m = { l: x00 + lw + sw + f * 0.5, r: f * 0.4 + (vw ? vw + f * 0.45 : 0), t: P.topOf(o, st) + (schem ? st.tick * 1.45 : f * 0.3), b: st.tick * 1.6 + st.lab * 1.5 };
    const slot = (Hh - m.t - m.b) / span, yc = i => m.t + slot * pos[i];
    const x = P.lin(0, num(o.xmax, hi), m.l, W - m.r);
    const nAuto = Math.max(2, Math.min(5, Math.round((W - m.l - m.r) / (f * 3.4))));
    const tk = P.ticks(0, num(o.xmax, hi), num(o.xTicks, nAuto));
    if (o.grid) tk.forEach(v => { if (v >= 0) S('line', { x1: x(v), x2: x(v), y1: m.t, y2: Hh - m.b, stroke: pal.grid, 'stroke-width': 0.6 }, s); });
    P.axisX(s, x, Hh - m.b, pal, st, { ticks: tk });
    S('line', { x1: m.l, x2: m.l, y1: m.t, y2: Hh - m.b, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    const rv = num(o.refValue, 1);
    if (o.refLine !== false && rv > 0) S('line', { x1: x(rv), x2: x(rv), y1: m.t, y2: Hh - m.b, stroke: '#bebebe', 'stroke-opacity': 0.5, 'stroke-width': 1, 'stroke-dasharray': '4 3' }, s);
    // the schematic column: a shared promoter line on the right, one cassette per row
    const gh = Math.min(slot * 0.64, f * 1.05), xs0 = x00 + lw, xp = xs0 + sw - f * 1.0, cw = Math.max(10, xp - xs0 - f * 0.85);
    if (schem) {
      S('line', { x1: xp, x2: xp, y1: yc(0) - slot * 0.5, y2: yc(bars.length - 1) + slot * 0.5, stroke: C.prom, 'stroke-width': 0.9 }, s);
      promArrow(s, xp, m.t - st.tick * 0.75, C.prom, 0.85);
      T(s, xp + f * 1.0, m.t - st.tick * 0.42, o.geneName || 'Nanog', { 'font-size': st.tick * 0.9, 'font-style': 'italic', fill: pal.ink });
      if (o.schemHeader) T(s, xs0, m.t - st.tick * 0.42, o.schemHeader, { 'font-size': st.tick * 0.85, fill: '#666666' });
    }
    const bw = slot * num(o.barWidth, 0.65), cwid = slot * 0.3;
    bars.forEach((bb, i) => {
      const cy = yc(i), fill = (o.barColors || {})[bb.key] || o.barColor || '#bebebe';
      if (schem) {
        S('line', { x1: xs0, x2: xp, y1: cy, y2: cy, stroke: C.line, 'stroke-width': 0.7 }, s);
        drawCassette(s, xs0, cw, cy - gh / 2, gh, construct(bb.key), o);
      }
      P.tip(S('rect', { x: m.l, y: cy - bw / 2, width: Math.max(0, x(bb.v) - m.l), height: bw, fill, 'fill-opacity': num(o.barAlpha, 0.4),
        stroke: '#000000', 'stroke-width': 1.07 }, s), bb.lab, barTip(bb));
      const e = { stroke: '#000000', 'stroke-width': 1.3 };
      S('line', Object.assign({ x1: x(Math.max(0, bb.lo)), x2: x(bb.hi), y1: cy, y2: cy }, e), s);
      [Math.max(0, bb.lo), bb.hi].forEach(v => S('line', Object.assign({ x1: x(v), x2: x(v), y1: cy - cwid / 2, y2: cy + cwid / 2 }, e), s));
      if (labOn(bb)) T(s, x(bb.hi) + f * 0.35, cy + st.annot * 0.45, bb.v.toFixed(digits), { 'font-size': st.annot * 1.3, fill: pal.ink });
      S('line', { x1: m.l - st.tickLen, x2: m.l, y1: cy, y2: cy, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (labOn0) T(s, x00 + lw - f * 0.42, cy + st.tick * 0.34, bb.lab, { 'text-anchor': 'end', 'font-size': st.tick, fill: pal.ink });
    });
    T(s, (m.l + W - m.r) / 2, Hh - st.lab * 0.3, o.ylab || 'Normalized expression', { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
    s.__regions = [{ key: 'facs:schem', x0: 0, x1: m.l, y0: m.t, y1: Hh - m.b }, { key: 'facs:bars', x0: m.l, x1: W, y0: m.t, y1: Hh - m.b }];
    return s;
  }
  function facs(o, ctx) {
    if (o.orient === 'h') return (window.GUIDE && o.look !== 'legacy' && o.dataset === 'ctcf')
      ? window.GUIDE.facsH(o, ctx, barData(o)) : facsH(o, ctx);
    const { pal } = ctx, st = P.sty(o, ctx), f = st.F, W = ctx.width, Hh = num(o.height, 200), ctcf = o.dataset === 'ctcf';
    const bars = barData(o), s = P.svgRoot(W, Hh, pal);
    P.panelLabel(s, o.label, st, pal);
    // slot positions: 0.6 of a slot before the first bar and after the last (the discrete scale's expansion), o.groupGap more between groups
    const gap = Math.max(0, num(o.groupGap, ctcf ? 0.5 : 0)), groups = [...new Set(bars.map(b => b.grp))];
    const pos = bars.map((b, i) => 0.6 + i + gap * groups.indexOf(b.grp)), span = pos[pos.length - 1] + 0.6;
    const top = P.topOf(o, st), m = { l: P.ml(st, st.tick * 3.4 + st.lab * 1.6), r: f * 0.6, t: top + f * 0.3 };
    const slot = (W - m.l - m.r) / span;
    const lines = bars.map(bb => { const w = P.textW(bb.lab, st.tick); if (w < slot * 0.95 || !/\s/.test(bb.lab)) return [bb.lab]; const i = bb.lab.indexOf(' '); return [bb.lab.slice(0, i), bb.lab.slice(i + 1)]; });
    // bar labels: level (wrapped at the first space when too wide), or turned by o.labelAngle degrees; empty = turned 45° only when a level label would still not fit
    const la = o.labelAngle != null && o.labelAngle !== '' ? +o.labelAngle : (lines.some(l => l.some(t => P.textW(t, st.tick) > slot * 0.98)) ? 45 : 0);
    const rad = la * Math.PI / 180, widest = Math.max(...bars.map(bb => P.textW(bb.lab, st.tick)));
    const nl = Math.max(...lines.map(l => l.length));
    m.b = la ? widest * Math.sin(rad) + st.tick * Math.cos(rad) + st.tickLen + 4 : st.tick * (0.6 + 1.15 * nl) + st.tickLen + 2;
    const mode = o.valueLabels === false ? 'none' : o.valueLabels === true || o.valueLabels == null ? 'notfirst' : o.valueLabels;
    const labOn = bb => mode === 'all' || (mode === 'notfirst' && !bb.ref), digits = num(o.valueDigits, ctcf ? 2 : 1);
    const top0 = Math.max(...bars.map(bb => bb.hi)), off = num(o.labelOffset, ctcf ? top0 * 0.06 : 0.6);      // Figure 3A: norm + sd + 0.6
    const ptTop = Math.max(0, ...bars.map(bb => Math.max(0, ...barPts(bb, o).map(q => q.v))));       // a clone above the error bar lifts the axis, otherwise nothing moves
    const hiAll = Math.max(ptTop, ...bars.map(bb => bb.hi + (labOn(bb) ? off : 0)));
    const y = P.lin(0, hiAll * 1.05, Hh - m.b, m.t), xc = i => m.l + slot * pos[i];
    const tk = P.axisY(s, y, m.l, pal, st, { n: 5 });
    S('line', { x1: m.l, x2: W - m.r, y1: Hh - m.b, y2: Hh - m.b, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    if (o.grid) P.grid(s, y, m.l, W - m.r, tk, pal);
    const rv = num(o.refValue, 1);
    if (o.refLine !== false) S('line', { x1: m.l, x2: W - m.r, y1: y(rv), y2: y(rv), stroke: '#bebebe', 'stroke-opacity': 0.5, 'stroke-width': 1, 'stroke-dasharray': '4 3' }, s);
    const bw = slot * num(o.barWidth, 0.65), cw = slot * 0.15;
    bars.forEach((bb, i) => {
      const cx = xc(i), fill = (o.barColors || {})[bb.key] || o.barColor || '#bebebe';
      P.tip(S('rect', { x: cx - bw / 2, y: y(bb.v), width: bw, height: y(0) - y(bb.v), fill, 'fill-opacity': num(o.barAlpha, 0.4),
        stroke: '#000000', 'stroke-width': 1.07 }, s), bb.lab, barTip(bb));
      const e = { stroke: '#000000', 'stroke-width': 1.3 };
      S('line', Object.assign({ x1: cx, x2: cx, y1: y(bb.lo), y2: y(bb.hi) }, e), s);
      [bb.lo, bb.hi].forEach(v => S('line', Object.assign({ x1: cx - cw / 2, x2: cx + cw / 2, y1: y(v), y2: y(v) }, e), s));
      const ps = ptsStyle(o), pq = barPts(bb, o);                                    // the individual clones (or readings), small and faint
      pq.forEach((q, k) => P.tip(S('circle', { cx: cx + ptsOff(k, pq.length) * bw * ps.spread * 2, cy: y(q.v), r: ps.r, fill: ps.fill, 'fill-opacity': ps.a, stroke: 'none' }, s),
        bb.lab, [[q.kind === 'readings' ? 'reading' : 'clone', q.lab || ''], ['normalised expression', q.v.toFixed(3)]]));
      if (labOn(bb)) T(s, cx, y(bb.hi + off) + st.annot * 0.4, bb.v.toFixed(digits), { 'text-anchor': 'middle', 'font-size': st.annot * 1.3, fill: pal.ink });
      S('line', { x1: cx, x2: cx, y1: Hh - m.b, y2: Hh - m.b + st.tickLen, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      if (la) { const lx = cx + st.tick * 0.3 * Math.cos(rad), ly = Hh - m.b + st.tickLen + 2 + st.tick * 0.75 * Math.cos(rad);
        T(s, lx, ly, bb.lab, { 'text-anchor': 'end', 'font-size': st.tick, fill: pal.ink, transform: `rotate(${-la} ${lx.toFixed(2)} ${ly.toFixed(2)})` }); }
      else lines[i].forEach((t, j) => T(s, cx, Hh - m.b + st.tickLen + 1 + st.tick * (0.95 + 1.15 * j), t, { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink }));
    });
    P.yTitle(s, st.lab * 0.9, (m.t + Hh - m.b) / 2, o.ylab || 'Normalized expression', st, pal);
    return s;
  }


  // ==================================================================== the −5SE cassette and the RMCE constructs
  // mm10: the 2.5 kb that RMCE swaps out (chr6:122,701,595-122,704,171), the 0.8 kb core inside it (122,702,445-122,703,255)
  // and the Nanog TSS (122,707,568). The constructs restore the full 2.5 kb (stuffer sequence), so every cassette is drawn
  // at the same length and at the same distance from the promoter: only its contents change.
  const CASS = { a: 122701595, b: 122704171, ca: 122702445, cb: 122703255, tss: 122707568 };
  HOP.CASS = CASS;
  const CLEN = CASS.b - CASS.a;
  const CCOL = o => ({ flank: o.flankColor || '#e8c9a0', core: o.coreColor || '#c0392b', ctcf: o.ctcfColor || '#2c7fb8',
    prom: o.promColor || '#2f7a34', line: o.schemLine || '#9a9a9a' });
  // a construct from its bar label: 'WT', 'Δ-5SE', '-5SE', '>>>', '<<<', '-5SE <<<', '<<< -5SE', ...
  // the order of the tokens is the order along the genome, the promoter to the right
  function construct(lab) {
    const s0 = String(lab == null ? '' : lab).replace(/−/g, '-').trim();
    if (/^wt$/i.test(s0)) return { kind: 'wt' };
    if (/^[Δ∆D]\s*-?\s*5SE/i.test(s0)) return { kind: 'empty' };
    const parts = [];
    s0.split(/\s+/).forEach(tk => { if (/^>+$/.test(tk)) parts.push({ t: 'ctcf', d: 1 });
      else if (/^<+$/.test(tk)) parts.push({ t: 'ctcf', d: -1 });
      else if (/5SE/i.test(tk)) parts.push({ t: 'core' }); });
    return parts.length ? { kind: 'parts', parts } : { kind: 'empty' };
  }
  HOP.construct = construct;
  // the CTCF array: one arrow to scale with two dividers for the three sites, or three separate chevrons (wider, not to scale)
  function ctcfGlyph(g, x, y, w, h, dir, col, style) {
    if (style === 'chevrons') {
      const n = 3, cw = w / n;
      for (let i = 0; i < n; i++) { const x0 = x + i * cw, x1 = x0 + cw * 0.9, mid = y + h / 2, tp = Math.min(h * 0.42, cw * 0.5);
        S('path', { d: dir > 0 ? `M${x0},${y}L${x1 - tp},${y}L${x1},${mid}L${x1 - tp},${y + h}L${x0},${y + h}Z`
          : `M${x1},${y}L${x0 + tp},${y}L${x0},${mid}L${x0 + tp},${y + h}L${x1},${y + h}Z`, fill: col, stroke: '#000000', 'stroke-width': 0.4 }, g); }
      return;
    }
    const mid = y + h / 2, tp = Math.min(h * 0.5, w * 0.42);
    S('path', { d: dir > 0 ? `M${x},${y}L${x + w - tp},${y}L${x + w},${mid}L${x + w - tp},${y + h}L${x},${y + h}Z`
      : `M${x + w},${y}L${x + tp},${y}L${x},${mid}L${x + tp},${y + h}L${x + w},${y + h}Z`, fill: col, stroke: '#000000', 'stroke-width': 0.5 }, g);
    for (let i = 1; i < 3; i++) { const xx = dir > 0 ? x + (w - tp) * i / 3 : x + tp + (w - tp) * i / 3;
      S('line', { x1: xx, x2: xx, y1: y + 0.5, y2: y + h - 0.5, stroke: '#ffffff', 'stroke-width': 0.6, 'stroke-opacity': 0.8 }, g); }
  }
  HOP.ctcfGlyph = ctcfGlyph;
  // one cassette slot of width w: the dashed outline is the 2.5 kb, its contents are the construct
  function drawCassette(g, x, w, y, h, con, o) {
    const C = CCOL(o), fr = pz => (pz - CASS.a) / CLEN;
    if (o.schemSlot !== false) S('rect', { x, y: y - 0.9, width: w, height: h + 1.8, fill: 'none', stroke: '#bcbcbc', 'stroke-width': 0.5, 'stroke-dasharray': '2 2' }, g);
    if (con.kind === 'empty') return;
    if (con.kind === 'wt') {
      S('rect', { x, y, width: w, height: h, fill: C.flank, stroke: '#000000', 'stroke-width': 0.5 }, g);
      S('rect', { x: x + fr(CASS.ca) * w, y, width: (fr(CASS.cb) - fr(CASS.ca)) * w, height: h, fill: C.core, stroke: '#000000', 'stroke-width': 0.5 }, g);
      return;
    }
    const tru = o.schemScale === 'true';
    const wCore = tru ? (CASS.cb - CASS.ca) / CLEN * w : w * 0.34;
    const wC = tru ? Math.max(320 / CLEN * w, o.schemCtcf === 'chevrons' ? h * 1.8 : 0) : w * (o.schemCtcf === 'chevrons' ? 0.32 : 0.26);
    const gp = Math.max(1.2, w * 0.03), tot = con.parts.reduce((a, q) => a + (q.t === 'core' ? wCore : wC), 0) + (con.parts.length - 1) * gp;
    let xx = x + (w - tot) / 2;
    con.parts.forEach(q => {
      if (q.t === 'core') { S('rect', { x: xx, y, width: wCore, height: h, fill: C.core, stroke: '#000000', 'stroke-width': 0.5 }, g); xx += wCore + gp; }
      else { ctcfGlyph(g, xx, y, wC, h, q.d, C.ctcf, o.schemCtcf); xx += wC + gp; }
    });
  }
  HOP.drawCassette = drawCassette;
  // a bent arrow for the promoter
  function promArrow(g, x, y, col, sc) {
    const u = sc || 1;
    S('path', { d: `M${x},${y + 6 * u}L${x},${y}L${x + 7 * u},${y}`, fill: 'none', stroke: col, 'stroke-width': 1.2 }, g);
    S('path', { d: `M${x + 6 * u},${y - 2.4 * u}L${x + 10 * u},${y}L${x + 6 * u},${y + 2.4 * u}Z`, fill: col }, g);
  }
  HOP.promArrow = promArrow;

  // ==================================================================== hopcass: the reference map of the locus (panel A)
  function cassPanel(o, ctx) {
    if (window.GUIDE && o.look !== 'legacy') return window.GUIDE.cassPanel(o, ctx);
    const { pal } = ctx, st = P.sty(o, ctx), f = st.F, W = ctx.width, C = CCOL(o);
    const keyOn = o.schemKey !== false, Hh = num(o.height, Math.round(f * (keyOn ? 6.6 : 4.2)));
    const s = P.svgRoot(W, Hh, pal);
    P.panelLabel(s, o.label, st, pal);
    const x0 = num(o.from, 122700500), x1 = num(o.to, 122709400);
    const L = f * 0.4 + (o.label ? st.letter * 1.4 : 0), R = W - f * 0.4, sc = (R - L) / (x1 - x0), X = pz => L + (pz - x0) * sc;
    const h = num(o.mapHeight, Math.max(8, f * 1.05));
    let y = P.topOf(o, st) + f * 1.25;                                   // room above for the core label
    S('line', { x1: L, x2: R, y1: y + h / 2, y2: y + h / 2, stroke: C.line, 'stroke-width': 0.9 }, s);
    const fa = X(CASS.a), fb = X(CASS.b), ca = X(CASS.ca), cb = X(CASS.cb), tx = X(CASS.tss);
    S('rect', { x: fa, y, width: fb - fa, height: h, fill: C.flank, stroke: '#000000', 'stroke-width': 0.6 }, s);
    S('rect', { x: ca, y, width: cb - ca, height: h, fill: C.core, stroke: '#000000', 'stroke-width': 0.6 }, s);
    // the gene and its promoter
    S('rect', { x: tx, y: y + h * 0.18, width: Math.max(2, R - tx), height: h * 0.64, fill: C.prom, 'fill-opacity': 0.22, stroke: C.prom, 'stroke-width': 0.5 }, s);
    promArrow(s, tx, y + h / 2, C.prom, 1);
    T(s, Math.min(R - 2, tx + f * 1.25), y + h * 0.95, o.geneName || 'Nanog', { 'font-size': st.tick * 0.95, 'font-style': 'italic', fill: pal.ink });
    // the core, labelled above with a leader
    if (o.schemSizes !== false) {
      const cm = (ca + cb) / 2;
      S('line', { x1: cm, x2: cm, y1: y - f * 0.25, y2: y - 1, stroke: '#666666', 'stroke-width': 0.5 }, s);
      T(s, cm, y - f * 0.4, o.coreLabel || `core −5SE, ${((CASS.cb - CASS.ca) / 1000).toFixed(1)} kb`, { 'font-size': st.tick * 0.9, 'text-anchor': 'middle', fill: pal.ink });
      // the distance to the promoter
      const dm = (fb + tx) / 2, dy = y + h / 2;
      S('line', { x1: fb + 1.5, x2: tx - 1.5, y1: dy, y2: dy, stroke: '#777777', 'stroke-width': 0.6, 'stroke-dasharray': '2 2' }, s);
      T(s, dm, y - f * 0.4, o.gapLabel || ((CASS.tss - CASS.b) / 1000).toFixed(1) + ' kb', { 'font-size': st.tick * 0.9, 'text-anchor': 'middle', fill: '#555555' });
    }
    // the brace under the cassette
    y += h;
    if (o.schemSizes !== false) {
      S('path', { d: `M${fa},${y + 1}L${fa},${y + 3.4}L${fb},${y + 3.4}L${fb},${y + 1}`, fill: 'none', stroke: '#444444', 'stroke-width': 0.7 }, s);
      T(s, (fa + fb) / 2, y + 3.4 + st.tick * 0.95, o.cassLabel || `RMCE cassette, ${((CASS.b - CASS.a) / 1000).toFixed(1)} kb`, { 'font-size': st.tick * 0.9, 'text-anchor': 'middle', fill: pal.ink });
      y += 3.4 + st.tick * 1.15;
    }
    // the key
    if (keyOn) {
      y += f * 0.5;
      const kh = Math.max(7, f * 0.85), tw = t => P.textW(t, st.tick * 0.9);
      const t1 = o.keyCore || `core −5SE (${((CASS.cb - CASS.ca) / 1000).toFixed(1)} kb)`, t2 = o.keyCtcf || '3× CTCF site (0.32 kb)';
      const w1 = Math.max(f * 1.5, (CASS.cb - CASS.ca) / CLEN * (fb - fa)), w2 = Math.max(f * 1.3, 320 / CLEN * (fb - fa));
      const need = w1 + f * 0.35 + tw(t1) + f * 1.1 + w2 + f * 0.35 + tw(t2);
      const two = need > R - L;
      let kx = L;
      S('rect', { x: kx, y, width: w1, height: kh, fill: C.core, stroke: '#000000', 'stroke-width': 0.5 }, s);
      T(s, kx + w1 + f * 0.35, y + kh * 0.85, t1, { 'font-size': st.tick * 0.9, fill: pal.ink });
      if (two) { y += kh + f * 0.35; kx = L; } else kx += w1 + f * 0.35 + tw(t1) + f * 1.1;
      ctcfGlyph(s, kx, y, w2, kh, 1, C.ctcf, o.schemCtcf);
      T(s, kx + w2 + f * 0.35, y + kh * 0.85, t2, { 'font-size': st.tick * 0.9, fill: pal.ink });
      y += kh + f * 0.3;
      const note = o.schemNote != null ? o.schemNote : 'Arrows point toward the promoter.';
      if (note) { y += f * 0.15; T(s, L, y + st.tick * 0.85, note, { 'font-size': st.tick * 0.85, fill: '#555555' }); y += st.tick * 1.0; }
    }
    const need = Math.ceil(y + f * 0.3);
    if (o.height == null && need !== Hh) { s.setAttribute('height', need); s.setAttribute('viewBox', `0 0 ${W} ${need}`); }
    s.__regions = [{ key: 'cass:map', y0: 0, y1: Math.max(Hh, need) }];
    return s;
  }

  Object.assign(HOP, { strand, strandData, corr, along, facs, barData, barPts, ptsStyle, ptsOff, BARSETS, FACS_VERSIONS, facsVersion, CTCF_VERSIONS, ctcfVersion, minusSign, pairRows, DIFF_CATS, cassPanel, construct, drawCassette, CASS, CTCF_TOPS, CTCF_REFS, ctcfTop, ctcfRef, ctcfAlt, barLabelAlias, barDataRaw: barData0, normKey, normDefaultKey });
})();
