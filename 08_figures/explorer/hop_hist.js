/* Nanog Locus Explorer - Figure 3D: the sorted fluorescence of every integration as histograms, after the last chunk of
   mv20260908_(Figure3D)_integration_histograms.Rmd (GFP_plot + mTurq_plot). x = log2(mean_MFI_b) − log2(autofluorescence);
   three overlaid layers (outside the Nanog locus, inside it, < 5 kb upstream of the TSS); dashed lines at the baseline
   (median outside the locus) and the maximum (median < 5 kb upstream). Bins are ggplot2 4.0's stat_bin(bins = n) over the
   scale limits, and a bar reaching outside the limits is dropped, as the scale's censoring does; hop_data.js carries
   ggplot_build's bars (check.hist) for the headless test. Shares the helpers of hop.js. */
(function () {
  'use strict';
  const HOP = window.HOP, P = window.Plots;
  if (!HOP || !HOP.ok || !P || !HOP.D.hist) return;
  const H = HOP.D, { S, T } = P, { num, arr } = HOP;
  // the Rmd's settings per screen: autofluorescence (a.u.), bins, x limits after subtracting it, colours ("grey", "green", "darkgreen") and alpha
  const HSETS = {
    HP2396_GFP: { label: 'minCMV-GFP', name: 'HP2396 pool 3 · minCMV-GFP', af: 365, bins: 50, lim: [0, 3.2], xlab: 'log2(MFI) [GFP]',
                  col: { O: '#bebebe', I: '#00ff00', U: '#006400' }, alpha: { O: 0.55, I: 0.55, U: 0.55 } },
    HP2396_mT3: { label: 'Nanog-mTurq (rep2)', name: 'HP2396 pool 3 · Nanog-mTurquoise, rep2 (HP2396#3-mT)', af: 50, bins: 100, lim: [1.5, 8.5], xlab: 'log2(MFI) [mTurq]',
                  col: { O: '#bebebe', I: '#1fe4f2', U: '#1faff2' }, alpha: { O: 0.55, I: 0.55, U: 1 } },
    // Re-run data only (hop_data_rerun.js): the same pool 3 on Nanog-mTurquoise from its rep1 pool, as an alternative to HP2396#3-mT (rep2 of pool 3),
    // which the Rmd uses. Never drawn unless chosen under "Screens, in order"; the same settings and colours as the mTurquoise histogram.
    HP2396_p3: { label: 'Nanog-mTurq (rep1)', name: 'HP2396 pool 3 · Nanog-mTurquoise, rep1 (HP2396#3-mT_rep1)', af: 50, bins: 100, lim: [1.5, 8.5], xlab: 'log2(MFI) [mTurq]', rerunOnly: true,
                  col: { O: '#bebebe', I: '#1fe4f2', U: '#1faff2' }, alpha: { O: 0.55, I: 0.55, U: 1 } },
  };
  // The construct cartoon of Figure 3D (mv20261110_Figure3.svg, panel D): its 36 elements as drawn there, in that figure's coordinates (pt), styles inlined
  // (cartoon_port, 16 Nov 2026). box = its extent there; FRAME = the mTurquoise histogram's frame below it in that figure, for the default placement.
  const CARTOON = { box: [70.41, 394.64, 178.88, 425.94], svg: "<line x1=\"70.41\" y1=\"411.48\" x2=\"178.88\" y2=\"411.48\" fill=\"none\" stroke=\"rgb(1, 1, 1)\" stroke-width=\"0.25\" stroke-miterlimit=\"8\" transform=\"matrix(1 0 0 1 0 0)\"></line><polygon points=\"82.53 407.61 76.49 407.61 76.49 407.61 76.49 411.49 76.49 415.38 76.49 415.38 82.53 415.38 82.53 407.61 82.53 407.61\" fill=\"rgb(107, 190, 70)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"85.43 407.61 81.96 407.61 81.96 407.61 81.96 411.49 81.96 415.38 81.96 415.38 85.43 415.38 85.43 407.61 85.43 407.61\" fill=\"rgb(107, 190, 70)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><line x1=\"116.55\" y1=\"403.83\" x2=\"116.55\" y2=\"411.48\" fill=\"none\" stroke=\"rgb(1, 1, 1)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></line><line x1=\"116.46\" y1=\"403.99\" x2=\"120.24\" y2=\"403.99\" fill=\"none\" stroke=\"rgb(1, 1, 1)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></line><polygon points=\"120.17 402.55 121.88 403.99 120.17 405.43 120.17 402.55 120.17 402.55\" fill=\"rgb(35, 31, 32)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><line x1=\"85.62\" y1=\"403.28\" x2=\"85.62\" y2=\"412.73\" fill=\"none\" stroke=\"rgb(1, 1, 1)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></line><line x1=\"85.72\" y1=\"403.45\" x2=\"81.93\" y2=\"403.45\" fill=\"none\" stroke=\"rgb(1, 1, 1)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></line><polygon points=\"82 401.94 80.29 403.45 82 404.97 82 401.94 82 401.94\" fill=\"rgb(35, 31, 32)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"118.57 407.75 119.63 407.75 119.63 415.52 118.57 415.52 118.57 407.75 118.57 407.75\" fill=\"rgb(39, 38, 38)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"158.65 407.6 165.46 407.6 165.46 415.37 158.65 415.37 158.65 407.6 158.65 407.6\" fill=\"rgb(67, 183, 233)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"155.38 407.6 158.12 407.6 158.12 415.37 155.38 415.37 155.38 407.6 155.38 407.6\" fill=\"rgb(35, 31, 32)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"158.12 407.6 158.65 407.6 158.65 415.37 158.12 415.37 158.12 407.6 158.12 407.6\" fill=\"rgb(167, 169, 172)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"151.87 407.6 152.44 407.6 152.44 415.37 151.87 415.37 151.87 407.6 151.87 407.6\" fill=\"rgb(35, 31, 32)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"144.32 407.6 146.17 407.6 146.17 415.37 144.32 415.37 144.32 407.6 144.32 407.6\" fill=\"rgb(35, 31, 32)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"116.46 408.72 119.02 408.72 119.02 414.53 116.46 414.53 116.46 408.72 116.46 408.72\" fill=\"rgb(39, 38, 38)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"165.46 408.73 172.85 408.73 172.85 414.54 165.46 414.54 165.46 408.73 165.46 408.73\" fill=\"rgb(39, 38, 38)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polyline points=\"139.33 412.93 140.42 411.48 139.33 410.04\" fill=\"none\" stroke=\"rgb(35, 31, 32)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></polyline><polyline points=\"153.34 412.93 154.43 411.48 153.34 410.04\" fill=\"none\" stroke=\"rgb(35, 31, 32)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></polyline><polyline points=\"148.02 412.93 149.11 411.48 148.02 410.04\" fill=\"none\" stroke=\"rgb(35, 31, 32)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></polyline><polyline points=\"133.23 412.93 134.32 411.48 133.23 410.04\" fill=\"none\" stroke=\"rgb(35, 31, 32)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></polyline><polyline points=\"121.02 412.93 122.12 411.48 121.02 410.04\" fill=\"none\" stroke=\"rgb(35, 31, 32)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></polyline><polyline points=\"127.13 412.93 128.22 411.48 127.13 410.04\" fill=\"none\" stroke=\"rgb(35, 31, 32)\" stroke-width=\"0.25\" stroke-miterlimit=\"10\" transform=\"matrix(1 0 0 1 0 0)\"></polyline><polygon points=\"85.43 408.59 88.6 408.59 88.6 414.4 85.43 414.4 85.43 408.59 85.43 408.59\" fill=\"rgb(237, 239, 248)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"85.82 408.59 86.22 408.59 86.22 414.4 85.82 414.4 85.82 408.59 85.82 408.59\" fill=\"rgb(167, 169, 172)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"86.62 408.59 87.01 408.59 87.01 414.4 86.62 414.4 86.62 408.59 86.62 408.59\" fill=\"rgb(167, 169, 172)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"87.41 408.59 87.81 408.59 87.81 414.4 87.41 414.4 87.41 408.59 87.41 408.59\" fill=\"rgb(167, 169, 172)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><polygon points=\"88.21 408.59 88.6 408.59 88.6 414.4 88.21 414.4 88.21 408.59 88.21 408.59\" fill=\"rgb(167, 169, 172)\" fill-rule=\"evenodd\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></polygon><text fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"5.67\" transform=\"matrix(1.01 0 0 1 152.44 422.34)\"><tspan x=\"0\" y=\"0\">mTurq2</tspan></text><text fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"5.67\" transform=\"matrix(1 0 0 1 109.38 399.68)\"><tspan x=\"0\" y=\"0\">Nanog</tspan></text><line x1=\"95.57\" y1=\"416.68\" x2=\"108.8\" y2=\"416.68\" fill=\"none\" stroke=\"rgb(1, 1, 1)\" stroke-width=\"0.5\" stroke-miterlimit=\"8\" transform=\"matrix(1 0 0 1 0 0)\"></line><path d=\"M92.55,416.68c1.42,.53,3.18,1.43,4.27,2.38l-.86-2.38,.86-2.38c-1.09,.95-2.85,1.85-4.27,2.38Z\" fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></path><path d=\"M111.82,416.68c-1.42,.53-3.18,1.43-4.27,2.38l.86-2.38-.86-2.38c1.09,.95,2.85,1.85,4.27,2.38Z\" fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" transform=\"matrix(1 0 0 1 0 0)\"></path><text fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"5.67\" transform=\"matrix(1.01 0 0 1 73.05 399.61)\"><tspan x=\"0\" y=\"0\">minCMV</tspan></text><text fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"5.67\" transform=\"matrix(1.01 0 0 1 97.02 424.95)\"><tspan x=\"0\" y=\"0\">3 kb</tspan></text><text fill=\"rgb(1, 1, 1)\" stroke=\"none\" stroke-width=\"1\" font-family=\"Arial, Helvetica, sans-serif\" font-size=\"5.67\" transform=\"matrix(1.01 0 0 1 75.37 422.41)\"><tspan x=\"0\" y=\"0\">GFP</tspan></text>" };
  const CFRAME = { x0: 82.19, x1: 177.92, y0: 441.17 };
  const CATS = [['O', 'Outside Nanog locus'], ['I', 'Inside Nanog locus'], ['U', '<5 kb upstream']];
  const HKEYS = ['HP2396_GFP', 'HP2396_mT3'].filter(k => H.hist[k]);       // the screens drawn when none is chosen

  // ggplot2 4.0: bin_breaks_bins -> bin_breaks_width -> bins(closed = "right")
  const rmod = (a, b) => a - Math.floor(a / b) * b;                       // R's %%
  function ggBreaks(lo, hi, bins) {
    let width, boundary;
    if (!(hi - lo > 0)) { width = 0.1; boundary = width / 2; }
    else if (bins === 1) { width = hi - lo; boundary = lo; }
    else {
      width = (hi - lo) / (bins - 1); boundary = lo - width / 2;
      if ([lo, hi].some(v => rmod(v, width) === rmod(boundary, width))) width = (hi - lo) / bins;
    }
    const origin = boundary + Math.floor((lo - boundary) / width) * width, maxX = hi + (1 - 1e-8) * width;
    const n = Math.floor((maxX - origin) / width + 1e-10), br = [];               // seq(origin, max_x, width): from + (0:n) * by, capped at to
    for (let i = 0; i <= n; i++) br.push(Math.min(origin + i * width, maxX));
    if (br.length === 1) br.push(br[0] + width);
    return br;
  }
  // cut(x, fuzzy breaks, right = TRUE, include.lowest = TRUE): bin i holds (fz[i], fz[i + 1]], the first also fz[0]
  function countIn(xs, br) {
    const d = br.slice(1).map((b, i) => b - br[i]).sort((a, b) => a - b), fuzz = 1e-8 * P.quantile(d, 0.5);
    const fz = br.map((b, i) => b + (i ? fuzz : -fuzz)), c = new Array(br.length - 1).fill(0);
    xs.forEach(x => { if (x < fz[0] || x > fz[fz.length - 1]) return;
      let a = 0, b = fz.length - 1;                                            // binary search: fz[a] < x <= fz[b]
      if (x === fz[0]) { c[0]++; return; }
      while (b - a > 1) { const m = (a + b) >> 1; if (x > fz[m]) a = m; else b = m; }
      c[a]++; });
    return c;
  }
  // the autofluorescence subtracted: the measured value (HSETS.af) or the one typed in the menu (o.sets[k].af)
  const afOf = (k, o) => { const v = +((o.sets || {})[k] || {}).af; return v > 0 ? v : HSETS[k].af; };
  // one screen's histogram: {lo, hi, br, layers: {O|I|U: counts}, keep[i], yMax, base, max, off}
  function histData(k, o) {
    // the GFP set comes with and without chr6:122,704,818 (o.gfpOutlier, hop_ver.js); the integrations in the 5' UTR and exons of Nanog are in both, as in the Rmd
    const d = H.hist[k === 'HP2396_GFP' && HOP.gfpHistKey ? HOP.gfpHistKey(o) : k], m = HSETS[k], sub = o.subtract !== false, set = (o.sets || {})[k] || {};
    const af = afOf(k, o), off = sub ? Math.log2(af) : 0, sh = sub ? 0 : Math.log2(m.af);   // af: the value subtracted (the measured one unless changed in the menu)
    const lo = num(set.xmin, m.lim[0] + sh), hi = num(set.xmax, m.lim[1] + sh), bins = Math.max(1, Math.round(num(set.bins, m.bins)));
    const br = ggBreaks(lo, hi, bins), layers = {};
    CATS.forEach(([c]) => { layers[c] = countIn(d.x.map(v => v - off).filter((v, i) => d.cat[i] === c && v >= lo && v <= hi), br); });
    const keep = br.slice(0, -1).map((b, i) => b >= lo && br[i + 1] <= hi);     // the x scale censors bars that reach outside its limits
    const yMax = Math.max(1, ...CATS.map(([c]) => Math.max(...layers[c])));      // the y scale is trained before the censored bars go
    return { k, m, af, lo, hi, br, layers, keep, yMax, base: d.baseline - off, max: d.max - off, off, n: d.n, bins };
  }

  function hist(o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx), f = st.F, W = ctx.width;
    let keys = arr(o.datasets).filter(k => HSETS[k] && H.hist[k]); if (!keys.length) keys = HKEYS.slice();
    const side = o.arrange === 'side', n = keys.length;
    const marks = o.marks !== false, markLab = marks && o.markLabels !== false;
    const tLab = markLab ? st.annot * 1.5 + 2 : f * 0.4, bAx = st.tick * 1.6 + st.lab * 1.5, yMode = o.yTitle || (side ? 'first' : 'all');
    const wts = side ? keys.map((_, i) => Math.max(0.1, +(arr(o.widths)[i]) || (i === 0 ? 1 : 2))) : null, wSum = side ? wts.reduce((a, b) => a + b, 0) : 1;
    const full = P.ml(st, st.tick * 3.2 + st.lab * 1.6);
    // the construct cartoon above the histograms (o.cartoon, default on): scaled as a whole, never stretched. o.cartoonSize 'frame' (default) = as wide, relative to
    // the first histogram's frame, as in the old Figure 3D, and placed as there (left edge 11.8 pt before the frame, bottom 15.2 pt above it); 'exact' = the size it had
    // in that figure (1 pt = 1 pt). o.cartoonScale multiplies either; o.cartoonDx/Dy move it (drag). The panel grows by the room it takes, so the histograms keep their size.
    const cart = o.cartoon !== false, cb = CARTOON.box, cw0 = cb[2] - cb[0], ch0 = cb[3] - cb[1];
    let ck = 0, cExtra = 0, fx0 = 0;
    if (cart) {
      const lw0 = side ? (yMode === 'all' || yMode === 'first' ? full : P.textW('100', st.tick) + st.tickLen + 4 + f * 0.3) : full;
      fx0 = lw0; const fx1 = side ? W * wts[0] / wSum - f * 0.6 : W - f * 0.6;
      ck = (o.cartoonSize === 'exact' ? 96 / 72 : Math.max(1, fx1 - fx0) / (CFRAME.x1 - CFRAME.x0)) * (+o.cartoonScale > 0 ? +o.cartoonScale : 1);
      cExtra = Math.max(0, ch0 * ck + (CFRAME.y0 - cb[3]) * ck - tLab);
    }
    const Ht = num(o.height, side ? 150 : 220) + cExtra, s = P.svgRoot(W, Ht, pal);
    P.panelLabel(s, o.label, st, pal);
    const topL = P.topOf(o, st), top0 = topL + cExtra;
    if (cart) {
      const tx = fx0 + (cb[0] - CFRAME.x0) * ck + (+o.cartoonDx || 0), ty = topL + (+o.cartoonDy || 0);
      const g = S('g', { transform: `translate(${tx.toFixed(3)},${ty.toFixed(3)}) scale(${ck.toFixed(5)}) translate(${-cb[0]},${-cb[1]})`, 'data-drag': 'cartoon', 'data-el': 'cartoon' }, s);
      g.innerHTML = CARTOON.svg;
      P.tip(g, 'Construct', [['from', 'Figure 3D, old version (mv20261110)'], ['size', (cw0 * ck / (96 / 72)).toFixed(1) + ' × ' + (ch0 * ck / (96 / 72)).toFixed(1) + ' pt (was ' + cw0.toFixed(1) + ' × ' + ch0.toFixed(1) + ')']]);
    }
    let xCur = 0;
    keys.forEach((k, i) => {
      const D = histData(k, o), m = D.m, cols = Object.assign({}, m.col, (o.colors || {})[k] || {});
      const titled = yMode === 'all' || (yMode === 'first' && i === 0);
      const tickW = P.textW(String(Math.round(D.yMax * 1.1)), st.tick) + st.tickLen + 4;
      const cx0 = side ? xCur : 0, cw = side ? W * wts[i] / wSum : W; xCur += cw;
      const cy0 = side ? top0 : top0 + i * (Ht - top0) / n, ch = side ? Ht - top0 : (Ht - top0) / n;
      // stacked: one left edge for all, so the frames line up; side by side: a y-title only where it is shown
      const left = !side ? full : i === 0 ? (titled ? full : tickW + f * 0.3) : (titled ? st.lab * 1.6 + tickW : tickW + f * 0.3);
      const bx0 = cx0 + left, bx1 = cx0 + cw - f * 0.6;
      const by0 = cy0 + tLab, by1 = cy0 + ch - bAx;
      if (!(bx1 - bx0 > 10 && by1 - by0 > 10)) return;
      const x = P.lin(D.lo, D.hi, bx0, bx1), y = P.lin(-0.01 * D.yMax, 1.1 * D.yMax, by1, by0);
      const id = 'hh' + Math.random().toString(36).slice(2, 9);
      S('rect', { x: bx0, y: by0, width: bx1 - bx0, height: by1 - by0 }, S('clipPath', { id }, S('defs', null, s)));
      const g = S('g', { 'clip-path': `url(#${id})` }, s);
      CATS.forEach(([c, name]) => D.layers[c].forEach((cnt, j) => {
        if (!cnt || !D.keep[j]) return;
        P.tip(S('rect', { x: x(D.br[j]), y: y(cnt), width: Math.max(0.3, x(D.br[j + 1]) - x(D.br[j])), height: Math.max(0, y(0) - y(cnt)),
          fill: cols[c], 'fill-opacity': num((o.alphas || {})[c], m.alpha[c]) }, g), m.label + ' · ' + name,
          [['bin', D.br[j].toFixed(2) + ' – ' + D.br[j + 1].toFixed(2)], ['insertions', String(cnt)]]);
      }));
      if (marks) [[D.base, '#000000', 'Baseline', 'median outside the Nanog locus'], [D.max, '#ff0000', 'Max.', 'median < 5 kb upstream of the TSS']].forEach(([v, c, lab, what]) => {
        if (!(v >= D.lo && v <= D.hi)) return;                                  // a line outside the scale limits is censored too
        P.tip(S('line', { x1: x(v), x2: x(v), y1: by0, y2: by1, stroke: c, 'stroke-width': 0.8 * st.lineW, 'stroke-dasharray': '4 3' }, s), lab,
          [['what', what], ['log2 MFI' + (D.off ? ' − log2(' + D.af + ')' : ''), v.toFixed(3)]]);
        if (markLab) T(s, x(v), by0 - 2.5, lab, { 'text-anchor': 'middle', 'font-size': st.annot * 1.15, fill: c });
      });
      S('rect', { x: bx0, y: by0, width: bx1 - bx0, height: by1 - by0, fill: 'none', stroke: pal.ink, 'stroke-width': Math.max(0.3, st.frameW) * 1.3 }, s);
      P.axisY(s, y, bx0, pal, st, { n: o.yTicks || 3, line: false });
      P.axisX(s, x, by1, pal, st, { n: o.xTicks || Math.max(3, Math.min(6, Math.floor((bx1 - bx0) / (st.tick * 2.6)))), line: false });
      T(s, (bx0 + bx1) / 2, by1 + st.tick * 1.6 + st.lab * 1.15, ((o.xlabs || {})[k]) || m.xlab, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
      if (titled) P.yTitle(s, (i === 0 || !side ? 0 : cx0) + st.lab * 0.9, (by0 + by1) / 2, o.ylab || 'insertions', st, pal);
      if (o.key) {
        const lg = P.legendBlock(s, CATS.map(([c, name]) => ({ label: name, color: cols[c], rect: true, alpha: num((o.alphas || {})[c], m.alpha[c]) })), st, pal,
          { x0: bx0 + f * 0.3, x1: bx1 - f * 0.3, y: by0 + f * 0.3 }, { dir: 'v', align: 'end' },
          { legendDx: o['key' + i + 'Dx'], legendDy: o['key' + i + 'Dy'], legendScale: o.legendScale });
        if (lg.g) lg.g.setAttribute('data-drag', 'key' + i);
      }
      if (i === 0) s.__hop = [];
      s.__hop.push({ k, lo: D.lo, hi: D.hi, bins: D.bins, yMax: D.yMax, layers: CATS.map(([c]) => ({ xmin: D.br.slice(0, -1).filter((_, j) => D.keep[j]), count: D.layers[c].filter((_, j) => D.keep[j]) })) });
    });
    return s;
  }

  Object.assign(HOP, { hist, histData, afOf, ggBreaks, HSETS, HKEYS, HCATS: CATS });
})();

// autofluorescence override per screen: o.sets[k].af (afOf)
