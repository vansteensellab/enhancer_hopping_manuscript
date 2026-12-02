/* Shapes lifted 1:1 out of the paper's style guide (style_guide.pdf): every path below is the guide's own
   geometry, normalised so that 1 unit = the guide's box height (11.607 pt), y pointing down. GUIDE draws
   panel A (hopcass) and the schematic column of the horizontal FACS panel (hopfacs) in that style. */
(function () {
  'use strict';
  const P = window.Plots; if (!P) return;
  const { S, T } = P;
  const GLYPH = {"itrArrowL":{"w":1.6622,"h":0.9991,"parts":[{"d":"M0.0000,0.4995L0.8313,0.9991L0.8313,0.0000Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M1.6622,0.7551L0.5847,0.7551L0.5847,0.2217L1.6622,0.2217Z","fill":"#070809","stroke":null,"lw":0.25}]},"itrArrowR":{"w":1.6622,"h":0.9991,"parts":[{"d":"M1.6622,0.4995L0.8309,0.9991L0.8309,0.0000Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M0.0000,0.7551L1.0775,0.7551L1.0775,0.2217L0.0000,0.2217Z","fill":"#070809","stroke":null,"lw":0.25}]},"nestArrowR":{"w":0.5327,"h":0.9982,"parts":[{"d":"M0.0000,0.4991L0.3961,0.9982L0.3961,0.0000Z","fill":"#ffffff","stroke":null,"lw":0.25},{"d":"M0.1059,0.4991L0.3881,0.8546L0.3881,0.1436Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M0.5327,0.6209L0.3826,0.6209L0.3826,0.3561L0.5327,0.3561Z","fill":"#070809","stroke":null,"lw":0.25}]},"nestArrowL":{"w":0.5654,"h":0.9982,"parts":[{"d":"M0.5654,0.4991L0.1693,0.9982L0.1693,0.0000Z","fill":"#ffffff","stroke":null,"lw":0.25},{"d":"M0.4288,0.5005L0.1360,0.8693L0.1360,0.1317Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M0.0000,0.6208L0.1502,0.6208L0.1502,0.3560L0.0000,0.3560Z","fill":"#070809","stroke":null,"lw":0.25}]},"redSite":{"w":0.4329,"h":0.531,"parts":[{"d":"M0.0000,0.0000L0.4329,0.0000L0.4329,0.5310L0.0000,0.5310Z","fill":"#c10016","stroke":null,"lw":0.25}]},"whiteBox":{"w":4.4677,"h":0.8034,"parts":[{"d":"M0.0000,0.0000L4.4677,0.0000L4.4677,0.8034L0.0000,0.8034Z","fill":"#ffffff","stroke":"#141618","lw":0.25}]},"exonTall":{"w":0.1991,"h":1.0,"parts":[{"d":"M0.0000,0.0000L0.1991,0.0000L0.1991,1.0000L0.0000,1.0000Z","fill":"#171c1d","stroke":null,"lw":0.25}]},"exonShort":{"w":0.4795,"h":0.7478,"parts":[{"d":"M0.0000,0.0000L0.4795,0.0000L0.4795,0.7478L0.0000,0.7478Z","fill":"#171c1d","stroke":null,"lw":0.25}]},"mTurq":{"w":1.2751,"h":1.0,"parts":[{"d":"M0.0000,0.0000L1.2751,0.0000L1.2751,1.0000L0.0000,1.0000Z","fill":"#5ee8ff","stroke":null,"lw":0.25}]},"intron":{"w":0.1935,"h":0.3723,"parts":[{"d":"M0.0000,0.3723L0.1935,0.1862L0.0000,0.0000","fill":null,"stroke":"#141618","lw":0.25}]},"tss":{"w":1.0154,"h":1.1501,"parts":[{"d":"M0.0177,0.1642L0.0177,1.1501","fill":null,"stroke":"#070809","lw":0.25},{"d":"M0.0000,0.1851L0.7093,0.1851","fill":null,"stroke":"#070809","lw":0.25},{"d":"M0.6958,0.0000L1.0154,0.1851L0.6958,0.3701Z","fill":"#141618","stroke":null,"lw":0.25}]},"gfp":{"w":1.1307,"h":1.0,"parts":[{"d":"M1.1307,0.0000L0.0000,0.0000L0.0000,0.5000L0.0000,1.0000L1.1307,1.0000Z","fill":"#61ff02","stroke":null,"lw":0.25}]},"row":{"w":25.20031015766348,"h":2.6,"parts":[{"d":"M0.0030,1.2003L25.2007,1.2003","fill":null,"stroke":"#070809","lw":0.25},{"d":"M2.0757,0.7017L0.9450,0.7017L0.9450,1.2016L0.9450,1.7017L2.0757,1.7017Z","fill":"#61c333","stroke":null,"lw":0.25},{"d":"M7.7010,0.7017L7.0521,0.7017L7.0521,1.2016L7.0521,1.7017L7.7010,1.7017Z","fill":"#61c333","stroke":null,"lw":0.25},{"d":"M13.5295,0.2145L13.5295,1.2003","fill":null,"stroke":"#070809","lw":0.25},{"d":"M13.5118,0.2353L14.2212,0.2353","fill":null,"stroke":"#070809","lw":0.25},{"d":"M14.2076,0.0502L14.5272,0.2353L14.2076,0.4203Z","fill":"#141618","stroke":null,"lw":0.25},{"d":"M7.7384,0.2068L7.7384,1.3608","fill":null,"stroke":"#070809","lw":0.25},{"d":"M7.7561,0.2276L7.0468,0.2276","fill":null,"stroke":"#070809","lw":0.25},{"d":"M7.0603,0.0425L6.7402,0.2276L7.0603,0.4126Z","fill":"#141618","stroke":null,"lw":0.25},{"d":"M13.9080,0.7198L14.1071,0.7198L14.1071,1.7198L13.9080,1.7198Z","fill":"#171c1d","stroke":null,"lw":0.25},{"d":"M21.4125,0.7003L22.6876,0.7003L22.6876,1.7003L21.4125,1.7003Z","fill":"#60bcec","stroke":null,"lw":0.25},{"d":"M20.8006,0.7003L21.3129,0.7003L21.3129,1.7003L20.8006,1.7003Z","fill":"#141618","stroke":null,"lw":0.25},{"d":"M21.3129,0.7003L21.4125,0.7003L21.4125,1.7003L21.3129,1.7003Z","fill":"#a4a6a8","stroke":null,"lw":0.25},{"d":"M20.1431,0.7003L20.2507,0.7003L20.2507,1.7003L20.1431,1.7003Z","fill":"#141618","stroke":null,"lw":0.25},{"d":"M18.7301,0.7003L19.0756,0.7003L19.0756,1.7003L18.7301,1.7003Z","fill":"#141618","stroke":null,"lw":0.25},{"d":"M13.5118,0.8449L13.9913,0.8449L13.9913,1.5927L13.5118,1.5927Z","fill":"#171c1d","stroke":null,"lw":0.25},{"d":"M22.6876,0.8458L24.0716,0.8458L24.0716,1.5936L22.6876,1.5936Z","fill":"#171c1d","stroke":null,"lw":0.25},{"d":"M17.9474,1.3864L18.1409,1.2003L17.9474,1.0142","fill":null,"stroke":"#141618","lw":0.25},{"d":"M20.4289,1.3864L20.6224,1.2003L20.4289,1.0142","fill":null,"stroke":"#141618","lw":0.25},{"d":"M19.4875,1.3864L19.6810,1.2003L19.4875,1.0142","fill":null,"stroke":"#141618","lw":0.25},{"d":"M16.8664,1.3864L17.0599,1.2003L16.8664,1.0142","fill":null,"stroke":"#141618","lw":0.25},{"d":"M14.7044,1.3864L14.8979,1.2003L14.7044,1.0142","fill":null,"stroke":"#141618","lw":0.25},{"d":"M15.7854,1.3864L15.9789,1.2003L15.7854,1.0142","fill":null,"stroke":"#141618","lw":0.25},{"d":"M7.7010,0.8277L8.2963,0.8277L8.2963,1.5755L7.7010,1.5755Z","fill":"#ffffff","stroke":null,"lw":0.25},{"d":"M7.7755,1.5755L7.8498,1.5755L7.8498,0.8277L7.7755,0.8277Z","fill":"#a4a6a8","stroke":null,"lw":0.25},{"d":"M7.9243,1.5755L7.9986,1.5755L7.9986,0.8277L7.9243,0.8277Z","fill":"#a4a6a8","stroke":null,"lw":0.25},{"d":"M8.0731,1.5755L8.1475,1.5755L8.1475,0.8277L8.0731,0.8277Z","fill":"#a4a6a8","stroke":null,"lw":0.25},{"d":"M8.2218,1.5755L8.2963,1.5755L8.2963,0.8277L8.2218,0.8277Z","fill":"#a4a6a8","stroke":null,"lw":0.25},{"d":"M7.2077,0.4404L7.6153,0.0147","fill":null,"stroke":"#ed1c24","lw":0.5},{"d":"M7.6153,0.4404L7.2078,0.0147","fill":null,"stroke":"#ed1c24","lw":0.5},{"d":"M1.7194,1.2017L2.1156,1.7007L2.1156,0.7026Z","fill":"#ffffff","stroke":null,"lw":0.25},{"d":"M2.2522,1.3235L2.1020,1.3235L2.1020,1.0586L2.2522,1.0586Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M1.8254,1.2016L2.1075,1.5571L2.1075,0.8462Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M7.4452,1.2003L7.0491,1.6994L7.0491,0.7012Z","fill":"#ffffff","stroke":null,"lw":0.25},{"d":"M6.8798,1.3220L7.0300,1.3220L7.0300,1.0572L6.8798,1.0572Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M7.3086,1.2017L7.0158,1.5705L7.0158,0.8328Z","fill":"#070809","stroke":null,"lw":0.25},{"d":"M2.2486,1.4565L2.3303,1.4565L2.3303,0.9256L2.2486,0.9256Z","fill":"#be1c2d","stroke":null,"lw":0.25},{"d":"M6.7981,1.4565L6.8798,1.4565L6.8798,0.9256L6.7981,0.9256Z","fill":"#be1c2d","stroke":null,"lw":0.25},{"d":"M2.3303,0.7893L6.7981,0.7893L6.7981,1.5927L2.3303,1.5927Z","fill":"#ffffff","stroke":"#141618","lw":0.25}]},"rmce":{"w":4.6367019901783415,"h":1.6194451624020032,"parts":[{"d":"M4.3689,0.0000C4.6367,1.0257,4.4652,1.2746,4.3260,1.4331","fill":null,"stroke":"#141618","lw":0.5},{"d":"M4.1451,1.6194C4.1955,1.4991,4.2427,1.3354,4.2470,1.2106L4.3460,1.4047L4.5463,1.4905C4.4220,1.5031,4.2618,1.5611,4.1451,1.6194","fill":"#141618","stroke":null,"lw":0.5},{"d":"M0.2678,1.6194C0.0000,0.5938,0.1715,0.3449,0.3107,0.1863","fill":null,"stroke":"#141618","lw":0.5},{"d":"M0.4916,0.0000C0.4412,0.1204,0.3940,0.2841,0.3897,0.4088L0.2907,0.2148L0.0904,0.1290C0.2147,0.1163,0.3749,0.0583,0.4916,0.0000","fill":"#141618","stroke":null,"lw":0.5}]}};
  const num = (v, d) => (v == null || v === '' || isNaN(+v) ? d : +v);
  const PXPT = 96 / 72;
  const COL = { ink: '#110f0d', box: '#141618', red: '#be1c2d', green: '#61c333', blue: '#60bcec', grey: '#a4a6a8', white: '#ffffff' };
  const SPAN_DROP = 0.48, CORE_FILL = '#e8e8e8', LGREY = '#a4a6a8';
  const CASS = { a: 122701595, b: 122704171, ca: 122702445, cb: 122703255, tss: 122707568 };
  const KB = { full: (CASS.b - CASS.a) / 1000, core: (CASS.cb - CASS.ca) / 1000, ctcf: 0.32, inert: 0.05,
               gap: (CASS.tss - CASS.b) / 1000, coreOff: (CASS.ca - CASS.a) / 1000 };
  // the metrics of one panel, from the figure's base font size
  function M(F, o) {
    o = o || {};
    const pt = (v, d) => (v == null || v === '' || isNaN(+v) ? d : +v) * PXPT;
    return { F, LAB: F * 0.91, SMALL: F * 0.61, TA: F * 0.61 * 1.25, TS: F * 0.61 * 1.12,
             thin: pt(o.thinWpt, 0.25), line: pt(o.lineWpt, 0.5), axis: pt(o.axisWpt, 1.0), box: F * 0.98,
             lineK: (o.lineWpt == null || o.lineWpt === '' ? 1 : +o.lineWpt / 0.5) };
  }
  function glyph(g, name, x, y, H, o) {
    o = o || {}; const G0 = GLYPH[name]; if (!G0) return 0;
    const gg = S('g', { transform: `translate(${x.toFixed(2)},${y.toFixed(2)}) scale(${H.toFixed(4)},${H.toFixed(4)})` }, g);
    G0.parts.forEach(p => S('path', { d: p.d, fill: o.fill || p.fill || 'none', stroke: o.stroke || p.stroke || null,
      'stroke-width': (p.stroke || o.stroke) ? (p.lw * PXPT * (o.lineK || 1)) / H : null }, gg));
    return G0.w * H;
  }
  const gw = (name, H) => (GLYPH[name] ? GLYPH[name].w * H : 0);
  const line = (g, x0, x1, y, m, o) => S('line', Object.assign({ x1: x0, x2: x1, y1: y, y2: y, stroke: COL.ink, 'stroke-width': m.thin }, o || {}), g);
  const vline = (g, x, y0, y1, m, o) => S('line', Object.assign({ x1: x, x2: x, y1: y0, y2: y1, stroke: COL.ink, 'stroke-width': m.thin }, o || {}), g);
  const box = (g, x, y, w, h, m, fill) => S('rect', { x, y, width: Math.max(0.3, w), height: h, fill: fill || COL.white, stroke: COL.box, 'stroke-width': m.line }, g);
  const solid = (g, x, y, w, h, fill) => S('rect', { x, y, width: Math.max(0.3, w), height: h, fill, stroke: 'none' }, g);
  const mid = (g, x, cy, t, fs, o) => T(g, x, cy + fs * 0.355, t, Object.assign({ 'font-size': fs, 'text-anchor': 'middle', fill: COL.ink }, o || {}));
  function site(g, x, y, H, where, w) { const h = GLYPH.redSite.h * H; solid(g, where === 'r' ? x : x - w, y + (H - h) / 2, w, h, COL.red); }
  // the three CTCF sites: open chevrons, which stay legible a few pixels wide
  function ctcf(g, x, y, w, h, dir, m, boxed) {
    if (boxed) { box(g, x, y, w, h, m, COL.white); const p = Math.max(1, w * 0.1); x += p; w -= p * 2; }
    const n = 3, cw = w / n;
    for (let i = 0; i < n; i++) { const x0 = x + i * cw, x1 = x0 + cw * 0.9, my = y + h / 2;
      S('path', { d: dir > 0 ? `M${x0},${y}L${x1},${my}L${x0},${y + h}` : `M${x1},${y}L${x0},${my}L${x1},${y + h}`,
        fill: 'none', stroke: COL.ink, 'stroke-width': m.line, 'stroke-linejoin': 'miter' }, g); }
  }
  // the line is cut and two slashes stand in the gap: the stretch to the promoter is not to scale
  function brk(g, x0, x1, cy, H, m) {
    const bx = (x0 + x1) / 2, h = H * 0.38, d = H * 0.12, gp = Math.max(2.2, H * 0.32);
    line(g, x0, bx - gp, cy, m); line(g, bx + gp, x1, cy, m);
    [-1.5, 1.5].forEach(o => S('path', { d: `M${bx + o - d},${cy + h}L${bx + o + d},${cy - h}`, fill: 'none', stroke: COL.ink, 'stroke-width': m.line }, g));
  }
  // the construct from its bar label; the tokens are in genomic order, the promoter to the right
  function parts(lab) {
    const s0 = String(lab == null ? '' : lab).replace(/−/g, '-').trim();
    if (/^wt$/i.test(s0)) return { kind: 'wt', kb: KB.full };
    if (/^[Δ∆D]\s*-?\s*5SE/i.test(s0)) return { kind: 'inert', kb: KB.inert };
    const out = [];
    s0.split(/\s+/).forEach(t => { if (/^>+$/.test(t)) out.push({ t: 'ctcf', d: 1, kb: KB.ctcf });
      else if (/^<+$/.test(t)) out.push({ t: 'ctcf', d: -1, kb: KB.ctcf });
      else if (/5SE/i.test(t)) out.push({ t: 'core', kb: KB.core }); });
    return out.length ? { kind: 'parts', parts: out, kb: out.reduce((a, q) => a + q.kb, 0) } : { kind: 'inert', kb: KB.inert };
  }
  // one row of the schematic column: the cassette, the break, the promoter arrow
  function row(g, o, m, geo, y, con) {
    const H = geo.H, bh = GLYPH.whiteBox.h * H, by = y + (H - bh) / 2, cy = y + H / 2;
    const { cassL, cassW, cassR, trackR, sc, sitW, gapC } = geo;
    const nGap = con.kind === 'parts' ? con.parts.length - 1 : 0;
    const wide = con.kind === 'parts' ? con.parts.reduce((a, q) => a + q.kb * sc * (q.t === 'ctcf' ? geo.ctcfK : 1), 0) : 0;
    const insW = con.kind === 'wt' ? cassW - 2 * sitW : con.kind === 'inert' ? Math.max(con.kb * sc, 1.6) : wide + nGap * gapC;
    const i0 = cassL + sitW + (cassW - 2 * sitW - insW) / 2, i1 = i0 + insW;
    if (i0 - sitW > cassL) line(g, cassL, i0 - sitW, cy, m, { 'stroke-dasharray': '1.6 1.3' });
    if (cassR > i1 + sitW) line(g, i1 + sitW, cassR, cy, m, { 'stroke-dasharray': '1.6 1.3' });
    site(g, i0, y, H, 'l', sitW); site(g, i1, y, H, 'r', sitW);
    if (con.kind === 'wt') { box(g, i0, by, insW, bh, m); solid(g, cassL + KB.coreOff * sc, by + m.line / 2, KB.core * sc, bh - m.line, o.coreFill || CORE_FILL); }
    else if (con.kind === 'inert') box(g, i0, by, insW, bh, m, COL.white);
    else { let xx = i0; con.parts.forEach(q => { const w2 = q.kb * sc * (q.t === 'ctcf' ? geo.ctcfK : 1);
      if (q.t === 'core') box(g, xx, by, w2, bh, m, o.coreFill || CORE_FILL); else ctcf(g, xx, by, w2, bh, q.d, m, o.ctcfBox === true);
      xx += w2 + gapC; }); }
    brk(g, cassR, trackR, cy, H, m);
    glyph(g, 'tss', trackR, cy - GLYPH.tss.h * H + H * 0.04, H, { lineK: m.lineK });
    return { i0, i1, by, cy, bh };
  }
  // ======================================================= panel A: the locus, the cassette, and what RMCE puts in it
  function cassPanel(o, ctx) {
    const { pal } = ctx, st = P.sty(o, ctx), W = ctx.width, m = M(st.F, o), F = st.F, TA = m.TA, TS = m.TS;
    const s = P.svgRoot(W, 10, pal);
    P.panelLabel(s, o.label, st, pal);
    const tw = (t, fs) => P.textW(t, fs);
    const showRow = o.showRow !== false;
    const x0 = 1.5, H = (W - 3) / GLYPH.row.w;
    let cy = P.topOf(o, st) + (showRow ? 1.25 * H + F * 0.2 : 0);
    let rl = P.topOf(o, st);
    if (showRow) {
      glyph(s, 'row', x0, cy - 1.2 * H, H, { lineK: m.lineK });
      const gx = pt => x0 + ((pt - 239.1) / 11.607) * H, gyUp = pt => cy - ((pt - 614.75) / 11.607) * H;
      T(s, gx(292.1), cy + TS * 0.34, 'RMCE', { 'font-size': TS, 'text-anchor': 'middle', fill: COL.ink });
      T(s, gx(495.0), gyUp(620.6) - 1.8, o.reporterName || 'mTurq2', { 'font-size': TS, 'text-anchor': 'middle', fill: COL.ink });
      rl = gyUp(603.3); line(s, gx(399.39), gx(512.79), rl, m);
      T(s, (gx(399.39) + gx(512.79)) / 2, rl + TS * 1.15, (o.geneName || 'Nanog') + ' gene', { 'font-size': TS, 'text-anchor': 'middle', fill: COL.ink });
      rl += TS * 1.15;
      s.__gx = gx;
    }
    const HB = m.box, sc = (num(o.cassFrac, 0.38)) * W / KB.full, bh = GLYPH.whiteBox.h * HB;
    const fullW = KB.full * sc, sitW = Math.max(1.2, 0.048 * sc);
    // the enlargement sits under the launch pad it is taken from, not in the middle of the panel
    const padC = (showRow && o.cassPos !== 'center') ? s.__gx((266.15 + 318.0) / 2) : W / 2;
    const cx = Math.min(Math.max(padC, 1.5 + sitW + fullW / 2 + F * 0.8), W - 1.5 - sitW - fullW / 2 - F * 0.8);
    const zL = cx - fullW / 2, zR = cx + fullW / 2;
    const yOut = rl + F * 1.5, cOut = yOut + bh / 2;
    if (showRow) [[s.__gx(265.2), zL - sitW], [s.__gx(318.95), zR + sitW]].forEach(([a2, b2]) =>
      S('path', { d: `M${a2},${cy + 0.42 * H}L${b2},${yOut - 0.5}`, fill: 'none', stroke: LGREY, 'stroke-width': m.thin }, s));
    line(s, zL - sitW - F * 0.8, zR + sitW + F * 0.8, cOut, m);
    box(s, zL, yOut, fullW, bh, m, COL.white);
    solid(s, zL + KB.coreOff * sc, yOut + m.line / 2, KB.core * sc, bh - m.line, o.coreFill || CORE_FILL);
    site(s, zL, yOut, HB, 'l', sitW); site(s, zR, yOut, HB, 'r', sitW);
    const ySite = yOut + bh + TS * 1.0;
    mid(s, zL - sitW / 2, ySite - TS * 0.355, 'FRT', TS, { fill: COL.red });
    mid(s, zR + sitW / 2, ySite - TS * 0.355, 'F3', TS, { fill: COL.red });
    let yr = ySite + TS * 0.55;
    line(s, zL - sitW, zR + sitW, yr, m);
    mid(s, cx, yr + TA * 0.7, o.fullLabel || 'full −5SE', TA);
    mid(s, cx, yr + TA * 0.7 + TS * 1.25, KB.full.toFixed(1) + ' kb', TS, { fill: LGREY });
    const exW = tw('RMCE', TA) + F * 2.0, exSc = exW / GLYPH.rmce.w, exH = GLYPH.rmce.h * exSc;
    const yEx = yr + TA * 0.7 + TS * 1.25 + num(o.gapRmce, F * 0.85);      // the air between the cassette and the RMCE arrows
    glyph(s, 'rmce', cx - exW / 2, yEx, exSc, { lineK: m.lineK });
    T(s, cx, yEx + exH * 0.66, 'RMCE', { 'font-size': TA, 'text-anchor': 'middle', fill: COL.ink });
    s.__cx = cx;
    // the pieces RMCE puts in: the CTCF sites in both orientations, then the enhancer
    const boxed = o.ctcfBox !== false;
    const coreW = KB.core * sc, ctcfW = KB.ctcf * sc, orW = tw('or', TA), plusW = tw('+', TA);
    const blockW = boxed ? ctcfW + F * 0.45 : ctcfW, gIn = F * 0.45;
    const tFwd = 'Forward', tRev = 'Reverse', wFwd = tw(tFwd, TS), wRev = tw(tRev, TS);
    const glyphW2 = blockW * 2 + orW + gIn * 2;                        // the two orientations with "or" between them
    const tCore = o.coreLabel || '−5SE', tCoreS = 'Core ' + KB.core.toFixed(1) + ' kb';
    const tCbs = o.ctcfLabel || 'CTCF-binding sites (CBS)', tCbsS = '3×, ' + KB.ctcf.toFixed(2) + ' kb';
    const gCbs = Math.max(wFwd + F * 0.3 + glyphW2 + F * 0.3 + wRev, tw(tCbs, TA), tw(tCbsS, TS));
    const gCore = Math.max(coreW, tw(tCore, TA), tw(tCoreS, TS));
    const pad = F * 0.7, total = gCbs + pad + plusW + pad + gCore, gx0 = Math.max(1, (W - total) / 2);
    const cbsC = gx0 + gCbs / 2, plusC = gx0 + gCbs + pad + plusW / 2, coreC = gx0 + gCbs + pad + plusW + pad + gCore / 2;
    const above = o.inLabelPos === 'above';                            // where the name of each piece goes
    const yIn = yEx + exH + num(o.gapIn, F * 0.9) + (above ? TA * 1.25 : 0), cIn = yIn + bh / 2;
    if (o.inBand) {                                                    // a band behind the pieces, drawn first so it sits under them
      const y0 = yIn - (above ? TA * 1.4 : 0) - F * 0.45 - num(o.bandTop, 0);
      const y1 = yIn + bh + SPAN_DROP * HB + TA * 0.7 + TS * 1.25 + F * 0.25 + num(o.bandBottom, 0);
      const bx0 = 0.5 + num(o.bandSide, 0), bx1 = W - 0.5 - num(o.bandSide, 0), bcy = (y0 + y1) / 2;
      S('rect', { x: bx0, y: y0, width: Math.max(1, bx1 - bx0), height: y1 - y0, rx: num(o.bandRound, F * 0.5),
        fill: o.bandFill || '#f1f1f1', stroke: 'none' }, s);
      if (o.bandSites) {                                               // the FRT and F3 sites, drawn outside the band as on the cassette
        const sh = Math.max(3, num(o.bandSiteH, (y1 - y0) * 0.5)), sw2 = Math.max(1.2, sitW);
        solid(s, bx0 - sw2, bcy - sh / 2, sw2, sh, COL.red);
        solid(s, bx1, bcy - sh / 2, sw2, sh, COL.red);
      }
    }
    const fwdX = cbsC - glyphW2 / 2, revX = cbsC + glyphW2 / 2 - blockW;
    if (above) { mid(s, cbsC, yIn - TA * 1.4 + TA * 0.355, tCbs, TA); mid(s, coreC, yIn - TA * 1.4 + TA * 0.355, tCore, TA); }
    ctcf(s, fwdX, yIn, blockW, bh, 1, m, boxed); ctcf(s, revX, yIn, blockW, bh, -1, m, boxed);
    mid(s, cbsC, cIn, 'or', TA);
    T(s, fwdX - F * 0.3, cIn + TS * 0.355, tFwd, { 'font-size': TS, 'text-anchor': 'end', 'font-style': 'italic', fill: LGREY });
    T(s, revX + blockW + F * 0.3, cIn + TS * 0.355, tRev, { 'font-size': TS, 'font-style': 'italic', fill: LGREY });
    mid(s, plusC, cIn, '+', TA);
    box(s, coreC - coreW / 2, yIn, coreW, bh, m, o.coreFill || CORE_FILL);
    const yr2 = yIn + bh + SPAN_DROP * HB;
    line(s, fwdX, revX + blockW, yr2, m); line(s, coreC - coreW / 2, coreC + coreW / 2, yr2, m);
    if (!above) { mid(s, cbsC, yr2 + TA * 0.7, tCbs, TA); mid(s, coreC, yr2 + TA * 0.7, tCore, TA); }
    const ySz = yr2 + (above ? TA * 0.1 : TA * 0.7 + TS * 1.25);
    mid(s, cbsC, ySz + (above ? TS * 1.05 : 0), tCbsS, TS, { fill: LGREY });
    mid(s, coreC, ySz + (above ? TS * 1.05 : 0), tCoreS, TS, { fill: LGREY });
    const need = Math.ceil(ySz + (above ? TS * 1.05 : 0) + TS * 0.9 + (o.inBand ? F * 0.4 + num(o.bandBottom, 0) : 0));
    const Hh = num(o.height, need);
    s.setAttribute('height', Hh); s.setAttribute('viewBox', `0 0 ${W} ${Hh}`);
    s.__regions = [{ key: 'cass:map', y0: 0, y1: Hh }];
    return s;
  }

  // ======================================================= panel B: one construct per row, beside its own bar
  function facsH(o, ctx, bars) {
    const { pal } = ctx, st = P.sty(o, ctx), W = ctx.width, m = M(st.F, o), F = st.F;
    const s = P.svgRoot(W, 10, pal);
    P.panelLabel(s, o.label, st, pal);
    const tw = (t, fs) => P.textW(t, fs);
    const H = m.box, bh = GLYPH.whiteBox.h * H;
    const left = o.labelPos === 'left';
    const tickFs = m.LAB * 0.9, valFs = m.LAB * 0.9, labFs = left ? m.LAB * 0.82 : m.SMALL * 1.2;
    const digits = num(o.valueDigits, 2);
    const vw = tw((1).toFixed(digits), valFs) + F * 0.25;
    const labW = left ? Math.max(...bars.map(b => tw(b.lab, labFs))) + F * 0.35 : 0;
    const cassL = 1 + labW, cassW = num(o.cassFrac, left ? 0.27 : 0.38) * W, cassR = cassL + cassW, trackR = cassR + F * 1.05;
    const sc = cassW / KB.full, sitW = Math.max(1.2, 0.048 * sc), gapC = Math.max(1.0, F * 0.12);
    const ctcfK = Math.max(1, num(o.ctcfWide, 1));            // the CTCF blocks drawn wider than scale, so three sites stay legible
    const geo = { H, cassL, cassW, cassR, trackR, sc, sitW, gapC, ctcfK };
    const ml = trackR + gw('tss', H) + F * 0.3, mr = vw + F * 0.1;
    const HB = window.HOP && window.HOP.barPts ? window.HOP : null, ptsOf = b => (HB ? HB.barPts(b, o) : []);
    const ptTop = Math.max(0, ...bars.map(b => Math.max(0, ...ptsOf(b).map(q => q.v))));          // a clone beyond the error bar lifts the axis, otherwise nothing moves
    const hi = Math.max(ptTop, ...bars.map(b => b.v + b.sd)) * 1.04, xmax = num(o.xmax, hi);
    const x = v => ml + (W - ml - mr) * v / xmax;
    const groups = [...new Set(bars.map(b => b.grp))];
    const nBound = bars.filter((b, i) => i && b.grp !== bars[i - 1].grp).length;
    const top = P.topOf(o, st) + (left ? F * 0.3 : labFs * 1.25);
    const bottom = tickFs * 1.9 + m.LAB * 1.5;
    let rowGap = o.rowGap != null && o.rowGap !== '' ? +o.rowGap : null;
    let groupGap = o.grpGapPx != null && o.grpGapPx !== '' ? +o.grpGapPx : F * 0.45;
    const gapMin = left ? F * 0.2 : labFs * 1.05;          // the names sit above the inserts: never let a row touch the one above
    if (rowGap == null) rowGap = o.height != null
      ? Math.max(gapMin, (num(o.height, 0) - top - bottom - bars.length * H - nBound * groupGap) / Math.max(1, bars.length - 1))
      : F * 0.95;
    let y = top;
    const yFirst = y;
    bars.forEach((b, i) => {
      if (i && b.grp !== bars[i - 1].grp) y += groupGap;
      const con = parts(b.key != null ? b.key : b.lab), r = row(s, o, m, geo, y, con);
      if (left) T(s, cassL - F * 0.35, r.cy + labFs * 0.35, b.lab, { 'font-size': labFs, 'text-anchor': 'end', fill: COL.ink });
      else T(s, (r.i0 + r.i1) / 2, r.by - 2.0, b.lab, { 'font-size': labFs, 'text-anchor': 'middle', fill: COL.ink });
      P.tip(S('rect', { x: ml, y: r.by, width: Math.max(0.3, x(b.v) - ml), height: bh, fill: o.barFill || '#d9d9d9', stroke: COL.box, 'stroke-width': m.line }, s),
        b.lab, [['normalised expression', b.v.toFixed(3)], ['SD', b.sd.toFixed(3)]]);
      line(s, x(Math.max(0, b.v - b.sd)), x(b.v + b.sd), r.cy, m, { 'stroke-width': m.line });
      [Math.max(0, b.v - b.sd), b.v + b.sd].forEach(v => vline(s, x(v), r.cy - bh * 0.3, r.cy + bh * 0.3, m, { 'stroke-width': m.line }));
      if (HB) { const ps = HB.ptsStyle(o), pq = ptsOf(b);                                        // the individual clones (or readings), small and faint
        pq.forEach((q, k) => P.tip(S('circle', { cx: x(q.v), cy: r.cy + HB.ptsOff(k, pq.length) * bh * ps.spread * 2, r: ps.r, fill: ps.fill, 'fill-opacity': ps.a, stroke: 'none' }, s),
          b.lab, [[q.kind === 'readings' ? 'reading' : 'clone', q.lab || ''], ['normalised expression', q.v.toFixed(3)]])); }
      if (o.valueLabels !== false) T(s, Math.max(x(b.v + b.sd), ...ptsOf(b).map(q => x(q.v))) + F * 0.25, r.cy + valFs * 0.35, b.v.toFixed(digits), { 'font-size': valFs, fill: COL.ink });
      y += H + rowGap;
    });
    const yb = y - rowGap + 3;
    const rv = num(o.refValue, 1);
    if (o.refLine !== false && rv > 0 && rv <= xmax) vline(s, x(rv), yFirst - 2, yb, m, { stroke: COL.grey, 'stroke-width': m.line, 'stroke-dasharray': '2.4 1.8' });
    vline(s, ml, yFirst - 2, yb, m, { 'stroke-width': m.axis });
    line(s, ml, x(xmax), yb, m, { 'stroke-width': m.axis });
    const tk = P.ticks(0, xmax, num(o.xTicks, 2)), fmt = P.tickFmt(tk.step);
    tk.forEach(v => { if (v > 0 && v <= xmax) vline(s, x(v), yb, yb + 2.4, m, { 'stroke-width': m.line }); });
    const tyb = yb + 2.4 + tickFs;
    tk.forEach(v => { if (v >= 0 && v <= xmax) T(s, x(v), tyb, fmt(v), { 'font-size': tickFs, 'text-anchor': 'middle', fill: COL.ink }); });
    const title = o.ylab || 'Normalized expression', tW = tw(title, m.LAB), axC = (ml + W - mr) / 2;
    T(s, Math.min(Math.max(axC, tW / 2 + 1), W - tW / 2 - 1), tyb + m.LAB * 1.2, title, { 'font-size': m.LAB, 'text-anchor': 'middle', fill: COL.ink });
    const need = Math.ceil(tyb + m.LAB * 1.6);
    const Hh = o.height != null ? Math.max(num(o.height, need), need) : need;
    s.setAttribute('height', Hh); s.setAttribute('viewBox', `0 0 ${W} ${Hh}`);
    s.__regions = [{ key: 'facs:schem', x0: 0, x1: ml, y0: yFirst, y1: yb }, { key: 'facs:bars', x0: ml, x1: W, y0: yFirst, y1: yb }];
    return s;
  }

  window.GUIDE = { GLYPH, COL, KB, CASS, cassPanel, facsH, parts };
})();
