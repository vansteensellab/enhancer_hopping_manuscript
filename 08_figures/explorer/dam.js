/* Nanog Locus Explorer - pA-DamID locus panel (data: window.PAD from pADamID_panels.Rmd).
   One panel = one region: micro-C triangle, RefSeq genes, domainogram, pA-DamID tracks, CBS, ChIP,
   axis and RNA-seq bars for the genes closest to the site. Tracks can be switched and reordered.
   Domainogram colours follow plot_domainograms_martijn2.R: quantile of (control − experimental)
   >= 1 − t in the control palette (Reds), <= t in the experimental palette (Greys). */
(function () {
  'use strict';
  const PAD = window.PAD, P = window.Plots;
  const DAM = { ok: !!PAD };
  window.DAM = DAM;
  if (!PAD) return;
  const arr = x => Array.isArray(x) ? x : (x == null ? [] : [x]);
  const S = P.S, T = P.T;

  // ---------------- colours
  const BREWER = {
    Reds: ['#fee5d9', '#fcbba1', '#fc9272', '#fb6a4a', '#ef3b2c', '#cb181d', '#99000d'],
    Greys: ['#f7f7f7', '#d9d9d9', '#bdbdbd', '#969696', '#737373', '#525252', '#252525'],
    Blues: ['#eff3ff', '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#084594'],
    Purples: ['#f2f0f7', '#dadaeb', '#bcbddc', '#9e9ac8', '#807dba', '#6a51a3', '#4a1486'],
    Greens: ['#edf8e9', '#c7e9c0', '#a1d99b', '#74c476', '#41ab5d', '#238b45', '#005a32'],
    Oranges: ['#feedde', '#fdd0a2', '#fdae6b', '#fd8d3c', '#f16913', '#d94801', '#8c2d04'],
    PuRd: ['#f1eef6', '#d4b9da', '#c994c7', '#df65b0', '#e7298a', '#ce1256', '#91003f'],
    RdPu: ['#feebe2', '#fcc5c0', '#fa9fb5', '#f768a1', '#dd3497', '#ae017e', '#7a0177'],
    BuGn: ['#edf8fb', '#ccece6', '#99d8c9', '#66c2a4', '#41ae76', '#238b45', '#005824'],
    YlOrBr: ['#ffffd4', '#fee391', '#fec44f', '#fe9929', '#ec7014', '#cc4c02', '#8c2d04'],
    Teals: ['#f0f9f8', '#c7e9e5', '#93d2c9', '#55b3a8', '#2a8c83', '#1a6b64', '#0b4741'],
  };
  // a palette from one picked colour: lighter tints, the colour itself (lines), darker shades
  const mixHex = (a, b, t) => '#' + [0, 2, 4].map(i => { const u = parseInt(a.slice(1 + i, 3 + i), 16), v = parseInt(b.slice(1 + i, 3 + i), 16);
    return Math.round(u + (v - u) * t).toString(16).padStart(2, '0'); }).join('');
  const rampOf = c => { c = /^#[0-9a-f]{6}$/i.test(c || '') ? c : '#cb181d';
    return [mixHex('#ffffff', c, 0.12), mixHex('#ffffff', c, 0.3), mixHex('#ffffff', c, 0.5), mixHex('#ffffff', c, 0.75), c, mixHex(c, '#000000', 0.25), mixHex(c, '#000000', 0.5)]; };
  // the control / experimental palette: a named one, or o.ctrlPal / o.expPal 'custom' with o.ctrlColor / o.expColor
  const palArr = (d, which) => { const nm = which === 'ctrl' ? (d.ctrlPal || 'Reds') : (d.expPal || 'Greys');
    return nm === 'custom' ? rampOf(which === 'ctrl' ? d.ctrlColor : d.expColor) : (BREWER[nm] || BREWER[which === 'ctrl' ? 'Reds' : 'Greys']); };
  const MICROC = {
    fall: ['#ffffff', '#fff3d6', '#fdd49e', '#fc8d59', '#d7301f', '#7f0000', '#1f0000'],
    reds: ['#ffffff'].concat(BREWER.Reds.slice(1)),
    greys: ['#ffffff'].concat(BREWER.Greys.slice(1)),
    blues: ['#ffffff'].concat(BREWER.Blues.slice(1)),
  };
  const hex = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
  function toLab(rgb) {
    const f = c => { c /= 255; return c <= 0.04045 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4); };
    const [r, g, b] = rgb.map(f);
    const x = (r * 0.4124 + g * 0.3576 + b * 0.1805) / 0.95047, y = r * 0.2126 + g * 0.7152 + b * 0.0722, z = (r * 0.0193 + g * 0.1192 + b * 0.9505) / 1.08883;
    const t = v => v > 0.008856 ? Math.cbrt(v) : 7.787 * v + 16 / 116;
    return [116 * t(y) - 16, 500 * (t(x) - t(y)), 200 * (t(y) - t(z))];
  }
  function fromLab(L) {
    const fy = (L[0] + 16) / 116, fx = fy + L[1] / 500, fz = fy - L[2] / 200;
    const inv = t => t * t * t > 0.008856 ? t * t * t : (t - 16 / 116) / 7.787;
    const x = inv(fx) * 0.95047, y = inv(fy), z = inv(fz) * 1.08883;
    const g = c => { c = c <= 0.0031308 ? 12.92 * c : 1.055 * Math.pow(c, 1 / 2.4) - 0.055; return Math.max(0, Math.min(255, Math.round(c * 255))); };
    return [g(x * 3.2406 - y * 1.5372 - z * 0.4986), g(-x * 0.9689 + y * 1.8758 + z * 0.0415), g(x * 0.0557 - y * 0.2040 + z * 1.0570)];
  }
  function ramp(stops) {                          // Lab interpolation, as ggplot's gradient_n_pal(space = "Lab")
    const labs = stops.map(s => toLab(hex(s)));
    return t => { t = Math.max(0, Math.min(1, t)); const x = t * (labs.length - 1), i = Math.min(labs.length - 2, Math.floor(x)), f = x - i;
      return fromLab(labs[i].map((v, k) => v + (labs[i + 1][k] - v) * f)); };
  }
  const rgbStr = c => `rgb(${c[0]},${c[1]},${c[2]})`;
  DAM.BREWER = BREWER; DAM.MICROC = MICROC;

  // ---------------- data
  // window.PAD: what all marks share (regions, genes, motifs, ChIP, micro-C, RNA-seq, QC).
  // window.PAD_MARKS[mark]: that mark's domainogram runs and every clone's own track (padamid_<mark>.js).
  // Encodings (pADamID_panels.Rmd): log2 ratios as int16 x 1000 (-32768 = NA); domainogram quantiles as one byte on a
  // logit scale, byte = (clamp(logit q, -7, 7) + 7) / 14 * 254 (255 = NA).
  const MARKS = window.PAD_MARKS || {};
  DAM.marks = arr(PAD.meta.marks).filter(mk => MARKS[mk]);
  DAM.markClones = mk => arr((PAD.meta.mark_clones || {})[mk]);
  const RUNS = [];
  DAM.marks.forEach(mk => Object.values(MARKS[mk].runs || {}).forEach(r => RUNS.push(Object.assign(r, { mark: mk }))));
  DAM.regions = Object.keys(PAD.regions);
  function b64bytes(s) { const bin = atob(s), u = new Uint8Array(bin.length); for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i); return u; }
  function i16(b64) {
    const u = b64bytes(b64), v = new Int16Array(u.buffer, 0, u.byteLength >> 1), out = new Float32Array(v.length);
    for (let i = 0; i < v.length; i++) out[i] = v[i] === -32768 ? NaN : v[i] / 1000;
    return out;
  }
  const Q8 = Array.from({ length: 256 }, (_, b) => b === 255 ? NaN : 1 / (1 + Math.exp(-(b / 254 * 14 - 7))));
  const cacheDG = new Map(), cacheMC = new Map(), cacheRun = new Map(), cacheOwn = new Map();
  const runKey = run => run.mark + '|' + run.name;
  function dgOf(run) { const k = runKey(run); if (!cacheDG.has(k)) cacheDG.set(k, b64bytes(run.dg)); return cacheDG.get(k); }
  // positions and tracks of a run; a run exported without its own positions uses the region's fragments
  function runData(run) {
    const k = runKey(run);
    if (!cacheRun.has(k)) cacheRun.set(k, { xs: run.start ? arr(run.start) : arr(PAD.regions[run.region].frag), exp: i16(run.exp_lr), ctl: i16(run.ctl_lr) });
    return cacheRun.get(k);
  }
  // every clone's own smoothed track for a mark and region: {allele: {clone: Float32Array}}
  function ownOf(mk, rg) {
    const k = mk + '|' + rg;
    if (!cacheOwn.has(k)) {
      const src = MARKS[mk] && MARKS[mk].own && MARKS[mk].own[rg], out = {};
      if (src) Object.keys(src).forEach(al => { out[al] = {}; Object.keys(src[al]).forEach(cl => { out[al][cl] = i16(src[al][cl]); }); });
      cacheOwn.set(k, out);
    }
    return cacheOwn.get(k);
  }
  function mcOf(rg, res) {
    const k = rg + '|' + res;
    if (!cacheMC.has(k)) { const m = PAD.regions[rg].microc && PAD.regions[rg].microc.res[res]; cacheMC.set(k, m ? Object.assign({}, m, { bytes: b64bytes(m.q) }) : null); }
    return cacheMC.get(k);
  }
  DAM.runFor = function (region, design, allele, mark) {
    const mk = mark || PAD.meta.mark || 'H3K27me3';
    if (region === 'Nanog') return RUNS.find(r => r.mark === mk && r.region === 'Nanog' && r.allele === (allele || '129S1'));
    return RUNS.find(r => r.mark === mk && r.region === region && r.name === region + (design === 'others' ? '_vs_others' : '_vs_cl110'));
  };
  DAM.runs = RUNS;
  // one rounded window width for all panels: the mean over every comparison, to the nearest 5 kb
  DAM.COMMON_KB = (() => { const v = RUNS.map(r => +arr(r.scale_kb)[0]).filter(Number.isFinite); return v.length ? Math.round(v.reduce((a, b) => a + b, 0) / v.length / 5) * 5 : 30; })();
  const RNA = (() => { const o = PAD.rna; if (!o) return []; const k = Object.keys(o); return arr(o[k[0]]).map((_, i) => Object.fromEntries(k.map(kk => [kk, arr(o[kk])[i]]))); })();
  DAM.rna = RNA;

  // ---------------- canvas images
  let SKIP = false;
  // Bitmaps (micro-C, domainogram) are cached by what they show: moving a panel or changing an unrelated setting re-uses the
  // image instead of redrawing tens of thousands of cells and re-encoding a PNG on every render.
  const IMG = new Map(), IMG_MAX = 40;
  function canvasImage(g, x, y, w, h, scale, draw, key) {
    if (SKIP) return;
    const k = key ? key + '|' + w.toFixed(2) + '|' + h.toFixed(2) + '|' + scale : null;
    let url = k ? IMG.get(k) : null;
    if (!url) {
      const c = document.createElement('canvas'); c.width = Math.max(1, Math.round(w * scale)); c.height = Math.max(1, Math.round(h * scale));
      const ctx = c.getContext('2d'); ctx.scale(scale, scale); draw(ctx);
      url = c.toDataURL('image/png');
      if (k) { IMG.set(k, url); if (IMG.size > IMG_MAX) IMG.delete(IMG.keys().next().value); }
    }
    S('image', { x, y, width: w, height: h, href: url, preserveAspectRatio: 'none' }, g);
  }

  // ---------------- the panel
  // o: region, mark, design ('cl110'|'others'), allele (Nanog), tracks [...order], chip [...], heights {...},
  //    viewMode ('centre'|'coords'), viewKb, viewShift (kb), viewFrom / viewTo (Mb), mcRes, mcMax (bp), mcPal, mcShape ('rect'|'triangle'),
  //    threshold, envelope, siteLine, geneRows (max), rnaN, rnaSort, rnaGenes, rnaCols, sigColor, nsColor, refColor, title
  const TRACKS = ['title', 'microc', 'genes', 'domainogram', 'damid', 'diff', 'cbs', 'chip', 'axis', 'rna'];
  const DEFAULT_TRACKS = TRACKS.filter(t => t !== 'diff');            // the difference track is off unless added
  DAM.TRACKS = TRACKS; DAM.DEFAULT_TRACKS = DEFAULT_TRACKS;
  DAM.TRACK_NAMES = { title: 'Title', microc: 'Micro-C contacts', genes: 'RefSeq genes', domainogram: 'Domainogram', damid: 'pA-DamID tracks',
    diff: 'pA-DamID difference (test − control)', cbs: 'CTCF motifs (CBS)', chip: 'ChIP-seq', axis: 'Coordinates', rna: 'RNA-seq, closest genes' };
  DAM.defaults = () => ({ region: 'cl326', mark: PAD.meta.mark || 'H3K27me3', design: 'cl110', allele: '129S1', tracks: DEFAULT_TRACKS.slice(), chip: ['CTCF', 'RAD21', 'H3K27me3'],
    heights: { microc: 120, geneRow: 20, domainogram: 60, damid: 90, diff: 40, cbs: 14, chip: 26, rna: 92 }, viewMode: 'centre', viewKb: 1000, viewShift: 0,
    mcRes: '5000', mcMax: 300000, mcPal: 'fall', mcShape: 'rect', threshold: 0.05, envelope: false, siteLine: true, geneRows: 3,
    rnaN: 6, rnaSort: 'distance', rnaCols: 6, ctrlPal: 'Reds', expPal: 'Greys', sigColor: '#b2182b', nsColor: '#e7a1a1', refColor: '#8c8c8c' });
  // settings that belong to one region; "apply to all" leaves them alone
  DAM.REGION_KEYS = ['region', 'allele', 'title', 'rnaGenes', 'viewFrom', 'viewTo'];

  // viewing window, kept inside the exported data (the region's from-to):
  //   'centre': viewKb wide, centred on the site shifted by viewShift kb
  //   'coords': exactly viewFrom-viewTo (Mb); falls back to 'centre' when those are missing
  DAM.view = function (d, R) {
    if (d.viewMode === 'coords' && Number.isFinite(+d.viewFrom) && Number.isFinite(+d.viewTo) && +d.viewTo > +d.viewFrom) {
      const a = Math.max(R.from, Math.round(+d.viewFrom * 1e6)), b = Math.min(R.to, Math.round(+d.viewTo * 1e6));
      if (b - a >= 10e3) return { from: a, to: b };
    }
    const span = R.to - R.from, w = Math.max(20e3, Math.min(span, (+d.viewKb || span / 1e3) * 1e3));
    const a = Math.max(R.from, Math.min(R.to - w, R.centre + (+d.viewShift || 0) * 1e3 - w / 2));
    return { from: Math.round(a), to: Math.round(a + w) };
  };
  // RNA-seq genes: all exported ones for a site, closest TSS first; then the chosen number, order or custom list
  DAM.rnaGenesAll = region => {
    const seen = new Map();
    RNA.filter(r => r.site === region).sort((a, b) => a.order - b.order).forEach(r => { if (!seen.has(r.gene)) seen.set(r.gene, r); });
    return [...seen.values()];
  };
  DAM.rnaGenes = d => {
    const all = DAM.rnaGenesAll(d.region);
    if (d.rnaSort === 'custom' && Array.isArray(d.rnaGenes)) return d.rnaGenes.filter(g => all.some(r => r.gene === g));   // an empty selection stays empty
    const pick = all.slice(0, Math.max(1, Math.min(all.length, +d.rnaN || 6)));
    if (d.rnaSort === 'position') pick.sort((a, b) => a.tss - b.tss);
    return pick.map(r => r.gene);
  };

  // every RefSeq gene overlapping the viewing window, in chromosome order, flagged when RNA-seq bars were exported for it
  DAM.windowGenes = d => {
    const R0 = PAD.regions[d.region]; if (!R0) return [];
    const V = DAM.view(d, R0), rna = new Map(DAM.rnaGenesAll(d.region).map(r => [r.gene, r])), seen = new Map();
    arr(R0.genes).filter(gn => gn.end > V.from && gn.start < V.to).forEach(gn => {
      const tss = gn.strand === '-' ? gn.end : gn.start;
      if (!seen.has(gn.gene)) seen.set(gn.gene, { gene: gn.gene, tss, dist: tss - R0.centre, has: rna.has(gn.gene) });
    });
    rna.forEach((r, g) => { if (!seen.has(g) && r.tss > V.from && r.tss < V.to) seen.set(g, { gene: g, tss: r.tss, dist: r.tss - R0.centre, has: true }); });
    return [...seen.values()].sort((a, b) => a.tss - b.tss);
  };
  // checkbox menu of the genes in the window; on(list) gets the new selection (kept in the order it was chosen)
  (function css() {
    if (document.getElementById('dam-gp-css')) return;
    const st = document.createElement('style'); st.id = 'dam-gp-css';
    st.textContent = `.dam-gp{display:flex;flex-direction:column;gap:6px}
.dam-gp .gp-list{max-height:240px;overflow-y:auto;border:1px solid var(--line);border-radius:6px;padding:4px 6px;background:var(--surface)}
.dam-gp .gp-row{display:flex;align-items:center;gap:6px;font-size:12px;padding:1px 0}
.dam-gp .gp-row i{font-style:italic}
.dam-gp .gp-row .gp-d{margin-left:auto;font-family:var(--mono);font-size:11px;color:var(--muted)}
.dam-gp .gp-row.off{color:var(--muted)}
.dam-gp .gp-bar{display:flex;flex-wrap:wrap;gap:4px;align-items:center}
details.dam-genes{position:relative}
details.dam-genes>summary{cursor:pointer;list-style:none;font-size:12px;border:1px solid var(--line);border-radius:6px;padding:4px 8px;background:var(--surface);color:var(--ink-2)}
details.dam-genes>summary::-webkit-details-marker{display:none}
details.dam-genes[open]>.dam-gp{position:absolute;z-index:20;top:calc(100% + 4px);left:0;width:300px;padding:8px;background:var(--surface);border:1px solid var(--line);border-radius:8px;box-shadow:var(--shadow)}`;
    document.head.appendChild(st);
  })();
  DAM.genePicker = function (d, chosen, on) {
    const mk = (t, c, x) => { const e = document.createElement(t); if (c) e.className = c; if (x != null) e.textContent = x; return e; };
    const wrap = mk('div', 'dam-gp'), list = mk('div', 'gp-list'), genes = DAM.windowGenes(d);
    chosen = arr(chosen).slice();
    const nHas = genes.filter(g => g.has).length;
    const V = DAM.view(d, PAD.regions[d.region]);
    wrap.appendChild(mk('span', 'hint', `${genes.length} genes in the ${Math.round((V.to - V.from) / 1e3)}-kb window; ${nHas} with RNA-seq reads`));
    const bar = mk('div', 'gp-bar'), btn = (t, fn) => { const b = mk('button', 'btn small', t); b.type = 'button'; b.addEventListener('click', fn); bar.appendChild(b); };
    btn('All with data', () => on(chosen.concat(genes.filter(g => g.has && !chosen.includes(g.gene)).map(g => g.gene))));
    btn('None', () => on([]));
    wrap.appendChild(bar);
    if (!genes.length) list.appendChild(mk('span', 'hint', 'No genes in this window'));
    genes.forEach(g => {
      const r = mk('label', 'gp-row' + (g.has ? '' : ' off')), c = document.createElement('input');
      c.type = 'checkbox'; c.checked = chosen.includes(g.gene); c.disabled = !g.has && !c.checked;
      c.addEventListener('change', () => on(c.checked ? chosen.concat([g.gene]) : chosen.filter(x => x !== g.gene)));
      r.title = g.has ? '' : 'No RNA-seq bars exported for this gene (the Rmd exports the closest protein-coding genes)';
      r.append(c, mk('i', null, g.gene), mk('span', 'gp-d', (g.dist >= 0 ? '+' : '−') + (Math.abs(g.dist) / 1e3).toFixed(0) + ' kb' + (g.has ? '' : ' · no data')));
      list.appendChild(r);
    });
    const outside = chosen.filter(g => !genes.some(q => q.gene === g));
    outside.forEach(gname => {
      const r = mk('label', 'gp-row'), c = document.createElement('input'); c.type = 'checkbox'; c.checked = true;
      c.addEventListener('change', () => on(chosen.filter(x => x !== gname)));
      r.append(c, mk('i', null, gname), mk('span', 'gp-d', 'outside window')); list.appendChild(r);
    });
    wrap.appendChild(list);
    return wrap;
  };

  DAM.panel = function (o, ctx) {
    const pal = ctx.pal, st = P.sty(o, ctx), f = st.F, W = ctx.width;
    const dd = DAM.defaults(), d = Object.assign(dd, o, { heights: Object.assign(dd.heights, o.heights || {}) });
    const R0 = PAD.regions[d.region];
    if (!R0) return P.emptyPanel(W, 80, pal, f, 'Unknown region');
    const R = Object.assign({}, R0, DAM.view(d, R0));                    // R.from / R.to = the viewing window
    const run = DAM.runFor(d.region, d.design, d.allele, d.mark);
    const tracks = arr(d.tracks).filter(t => TRACKS.includes(t));
    // which chromatin mark this is (d.markLabel, any of: 'badge' in the track, 'subtitle' above the tracks, 'ytitle' a bold line by the y-titles,
    // 'legend' the title of the tracks' legend, 'strip' a labelled strip on the right of the tracks); d.markText replaces the mark's name (17 Nov 2026)
    const MK = new Set(arr(d.markLabel)), markTxt = d.markText != null && String(d.markText).trim() !== '' ? String(d.markText) : d.mark;
    const DAMT = ['domainogram', 'damid', 'diff'], damTr = arr(d.tracks).filter(t => DAMT.includes(t));
    d.__markTxt = markTxt; d.__markLegend = MK.has('legend'); d.__ytOff = MK.has('ytitle') && damTr.length ? st.lab * 1.05 : 0;
    const m = { l: P.ml(st, st.tick * 3.2 + st.lab * 1.4 + d.__ytOff), r: f * 0.6 };      // the "fit" margin measures the titles, so the extra line is counted
    const stripW = MK.has('strip') && damTr.length ? st.tick * 1.75 : 0;
    if (stripW) m.r += stripW + f * 0.35;
    const subH = MK.has('subtitle') && damTr.length ? st.tick * 1.55 : 0;
    SKIP = !!ctx.__measure;                                              // first pass of a fitted margin: only the labels matter
    const x = P.lin(R.from, R.to, m.l, W - m.r), iw = W - m.l - m.r;
    const H0 = o.label ? st.letter * 1.3 : 0;
    const titleTxt = d.title || (d.region === 'Nanog' ? `Nanog locus · ${d.mark} · ${run ? run.allele : d.allele}: cl110 vs Δ-5SE clones` :
      `${d.region} · ${d.mark} · ${R.allele} · vs ${d.design === 'others' ? 'the other clones' : 'cl110'}`);
    const chips = arr(d.chip).filter(k => R.chip && R.chip[k]);
    const gl = tracks.includes('genes') ? geneLayout(R, x, st, d) : null;
    const rnaList = DAM.rnaGenes(d);
    const hOf = t => t === 'title' ? st.title * 1.5 : t === 'axis' ? st.tick * 1.4 + st.lab * 1.4 : t === 'chip' ? chips.length * d.heights.chip :
      t === 'genes' ? gl.rows * d.heights.geneRow + 2 : t === 'rna' ? rnaHeight(d, st, rnaList.length) : (d.heights[t] || 30);
    const H = H0 + tracks.reduce((s, t) => s + hOf(t) + 3, 0) + 2 + (tracks.some(t => DAMT.includes(t)) ? subH : 0);
    const s = P.S('svg', { xmlns: 'http://www.w3.org/2000/svg', viewBox: `0 0 ${W} ${H}`, width: W, height: H, 'font-family': pal.font });
    if (o.label) T(s, 2, st.letter * 0.94, o.label, { 'font-size': st.letter, 'font-weight': 700, fill: pal.ink });
    const clip = 'c' + Math.random().toString(36).slice(2, 8);
    S('rect', { x: m.l, y: 0, width: iw, height: H }, S('clipPath', { id: clip }, S('defs', null, s)));
    const siteX = x(R.centre), siteIn = R.centre >= R.from && R.centre <= R.to;
    let y = H0;
    const lineSpans = [], regions = [], damSpan = [];
    const firstDam = tracks.find(t => DAMT.includes(t));
    tracks.forEach(t => {
      if (t === firstDam && subH) {                                   // the mark as a subtitle over the first pA-DamID track
        const al = d.markSubAlign || 'left';
        T(s, al === 'centre' ? (m.l + x.range[1]) / 2 : al === 'right' ? x.range[1] : m.l, y + st.tick * 1.1, markTxt,
          { 'text-anchor': al === 'centre' ? 'middle' : al === 'right' ? 'end' : 'start', 'font-size': st.tick * 1.05, 'font-weight': 700, fill: d.markColor || pal.ink, 'data-el': 'dam:mark' });
        regions.push({ key: 'dam:mark', y0: y, y1: y + subH }); y += subH;
      }
      regions.push({ key: t === 'axis' ? 'axes' : 'dam:' + t, y0: y, y1: y + hOf(t) + 3 });     // for a right-click in the composer
      const h = hOf(t), g = S('g', { 'clip-path': t === 'title' || t === 'rna' || t === 'axis' ? null : `url(#${clip})` }, s);
      switch (t) {
        case 'title': T(s, (m.l + W - m.r) / 2, y + st.title * 1.05, titleTxt, { 'text-anchor': 'middle', 'font-size': st.title, fill: pal.ink }); break;
        case 'microc': drawMicroC(g, d, R, x, y, h, iw, m, pal, st); if (d.siteLineMc) lineSpans.push([y, y + h]); break;      // siteLineMc (29 Nov 2026): the dashed site line also through the micro-C map
        case 'genes': drawGenes(g, gl, x, y, d.heights.geneRow, pal, st, d); break;
        case 'domainogram': if (run) { drawDomainogram(s, g, d, run, x, y, h, m, pal, st); lineSpans.push([y, y + h]); } break;
        case 'damid': if (run) { drawDamid(s, g, d, R, run, x, y, h, m, pal, st); lineSpans.push([y, y + h]); } break;
        case 'diff': if (run) { drawDiff(s, g, d, R, run, x, y, h, m, pal, st); lineSpans.push([y, y + h]); } break;
        case 'cbs': drawCBS(g, s, R, x, y, h, m, pal, st, d); break;
        case 'chip': chips.forEach((k, i) => drawChip(s, g, R, k, x, y + i * d.heights.chip, d.heights.chip, m, W, pal, st, d)); break;
        case 'axis': drawAxis(s, R, x, y, W, m, pal, st); break;
        case 'rna': drawRna(s, d, rnaList, y, W, m, pal, st, ctx); break;
      }
      if (DAMT.includes(t) && run) {
        damSpan.push([y, y + h]);
        if (MK.has('badge') && (d.markBadgeOn === 'each' || t === firstDam)) {   // the mark written inside the track, with a white halo
          const bp = d.markBadgePos || 'bl', bx = bp[1] === 'l' ? m.l + f * 0.4 : x.range[1] - f * 0.4, by = bp[0] === 't' ? y + st.tick * 1.05 + 1 : y + h - f * 0.35;
          T(s, bx, by, markTxt, { 'text-anchor': bp[1] === 'l' ? 'start' : 'end', 'font-size': st.tick * 1.0, 'font-weight': 700, fill: d.markColor || pal.ink,
            stroke: '#ffffff', 'stroke-width': 2.4, 'stroke-linejoin': 'round', 'paint-order': 'stroke', 'data-el': 'dam:mark' });
        }
      }
      y += h + 3;
    });
    if (d.__ytOff && damSpan.length) {                              // the mark once, outside the y-titles, centred on the pA-DamID tracks
      const cy = (damSpan[0][0] + damSpan[damSpan.length - 1][1]) / 2, tx = st.lab * 0.8;
      T(s, tx, cy, markTxt, { 'font-size': st.lab * 0.95, 'font-weight': 700, fill: d.markColor || pal.ink, 'text-anchor': 'middle', transform: `rotate(-90 ${tx} ${cy.toFixed(2)})`, 'data-el': 'dam:mark' });
    }
    if (stripW && damSpan.length) {                                   // a strip on the right over the pA-DamID tracks, as a facet label
      const y0 = damSpan[0][0], y1 = damSpan[damSpan.length - 1][1], sx = x.range[1] + f * 0.35, cy = (y0 + y1) / 2, tx = sx + stripW / 2 - st.tick * 0.35;
      S('rect', { x: sx, y: y0, width: stripW, height: y1 - y0, fill: d.markStripFill || '#e4e4e4', stroke: d.markStripLine ? pal.ink : 'none', 'stroke-width': st.frameW * 0.8, 'data-el': 'dam:mark' }, s);
      T(s, tx, cy, markTxt, { 'text-anchor': 'middle', 'font-size': st.tick, 'font-weight': 700, fill: d.markColor || pal.ink, transform: `rotate(90 ${tx.toFixed(2)} ${cy.toFixed(2)})`, 'data-el': 'dam:mark' });
    }
    if (d.siteLine && siteIn && lineSpans.length) lineSpans.forEach(([a, b]) => S('line', { x1: siteX, x2: siteX, y1: a, y2: b, stroke: pal.ink, 'stroke-width': 0.8, 'stroke-dasharray': '4 3' }, s));
    s.__regions = regions;
    if (SKIP) { ctx.__skipped = true; SKIP = false; }
    if (!run) T(s, W / 2, H0 + 20, `No ${d.mark} comparison here: ${d.mark} libraries exist for ${DAM.markClones(d.mark).join(', ') || 'no clone'}`, { 'text-anchor': 'middle', 'font-size': f, fill: pal.muted });
    return s;
  };

  // Micro-C as a triangle strip: bin pair (i, j) is a diamond centred between the two bins, at height ~ distance.
  // The export covers more than the pA-DamID data (a diagonal band of dmax bins over +-1.25 Mb), so pairs whose
  // bins lie outside the viewing window can still be drawn: 'rect' fills the strip edge to edge (a rectangle),
  // 'triangle' keeps only pairs with both bins inside the window (the classic pyramid).
  function drawMicroC(g, d, R, x, y, h, iw, m, pal, st) {
    const M = mcOf(d.region, d.mcRes); if (!M) return;
    const n = M.n, res = +d.mcRes, start = M.start_mm10, rampF = ramp(MICROC[d.mcPal] || MICROC.fall);
    const band = M.layout === 'band', dmax = band ? M.dmax : n - 1;
    const maxD = Math.max(1, Math.min(Math.round((d.mcMax || 3e5) / res), dmax));   // bins of distance shown
    const pxPerBp = iw / (R.to - R.from), hScale = h / (maxD * res / 2 * pxPerBp), w2 = res * pxPerBp / 2;
    const tri = d.mcShape === 'triangle';
    const lut = Array.from({ length: 255 }, (_, i) => rgbStr(rampF(i / 254)));
    const cell = (c, i, j, v) => {
      const b0 = start + i * res, b1 = start + (j + 1) * res;
      if (tri && (b0 < R.from || b1 > R.to)) return;
      const a = (b0 - R.from) * pxPerBp, b = (b1 - R.from) * pxPerBp;
      if (b < -w2 || a > iw + w2) return;                                 // wholly outside the window
      const cx = (a + b) / 2, top = h - (b - a) / 2 * hScale;
      if (top > h) return;
      c.fillStyle = v === 255 ? (d.mcNA || '#d9d9d9') : lut[v];            // grey, so missing data does not read as "no contacts"
      c.beginPath(); c.moveTo(cx, top); c.lineTo(cx + w2, top + w2 * hScale); c.lineTo(cx, top + 2 * w2 * hScale); c.lineTo(cx - w2, top + w2 * hScale); c.closePath(); c.fill();
    };
    const mcKeyStr = ['mc', d.region, res, R.from, R.to, maxD, d.mcPal, d.mcShape, d.mcNA].join('|');
    canvasImage(g, m.l, y, iw, h, 2, c => {
      let k = 0;
      if (band) { for (let dd = 0; dd <= maxD; dd++) for (let i = 0; i < n - dd; i++, k++) cell(c, i, i + dd, M.bytes[k]); }   // stored diagonal by diagonal
      else for (let i = 0; i < n; i++) for (let j = i; j < n; j++, k++) if (j - i <= maxD) cell(c, i, j, M.bytes[k]);
    }, mcKeyStr);
    const lab = `micro-C, ${res / 1000} kb${tri ? '' : ' · up to ' + Math.round(maxD * res / 1e3) + ' kb apart'}`;
    const root = g.ownerSVGElement || g;
    T(root, m.l + 3, y + st.tick * 0.95, lab, { 'font-size': st.tick * 0.8, fill: pal.ink2 });
    if (d.mcKey !== false && Number.isFinite(M.lo) && Number.isFinite(M.hi)) mcKey(root, M, d, m.l + iw, y, iw, pal, st, lut);
  }
  // colour key of the micro-C map, top right: the export stores log10 balanced contacts between lo and hi as 0-254 (lower and higher values are clamped)
  function mcKey(s, M, d, xRight, yTop, iw, pal, st, lut) {
    // width of the colour bar: mcKeyWidth in px when set, otherwise about six characters' worth; the title may be wider than the bar
    const f = st.F, sc = +d.mcKeyScale || 1, fs = st.tick * 0.72 * sc, bw = +d.mcKeyWidth > 0 ? +d.mcKeyWidth : Math.min(iw * 0.2, f * 6) * sc, bh = f * 0.45 * sc, pad = f * 0.35;
    const title = d.mcKeyTitle != null ? d.mcKeyTitle : 'contacts (balanced)';
    const tw = title ? P.textW(title, fs, s.getAttribute('font-family')) : 0, bw2 = Math.max(bw, tw), off = (bw2 - bw) / 2;
    const H = (title ? fs * 1.2 : 0) + bh + fs * 1.35, x0 = xRight - bw2 - pad * 1.6 + off, y0 = yTop + pad;
    const g = S('g', { 'data-legend': '1', 'data-drag': 'mcKey', transform: `translate(${(x0 + (+d.mcKeyDx || 0)).toFixed(2)},${(y0 + (+d.mcKeyDy || 0)).toFixed(2)})` }, s);
    S('rect', { class: 'lg-bg', x: -pad - off, y: -pad * 0.7, width: bw2 + 2 * pad, height: H + pad * 1.2, fill: d.mcKeyBg === false ? 'none' : '#ffffff', 'fill-opacity': 0.85, stroke: 'none', rx: 1 }, g);
    let yy = 0;
    if (title) { T(g, bw / 2, fs * 0.9, title, { 'text-anchor': 'middle', 'font-size': fs, fill: pal.ink }); yy = fs * 1.2; }
    const n = 40; for (let i = 0; i < n; i++) S('rect', { x: bw * i / n, y: yy, width: bw / n + 0.3, height: bh, fill: lut[Math.round(i / (n - 1) * 254)] }, g);
    S('rect', { x: 0, y: yy, width: bw, height: bh, fill: 'none', stroke: pal.axis || '#999', 'stroke-width': 0.4 }, g);
    const sup = v => String(v).replace('-', '⁻').replace(/\d/g, c => '⁰¹²³⁴⁵⁶⁷⁸⁹'[c]);
    const at = v => (v - M.lo) / (M.hi - M.lo) * bw;
    const tk = []; for (let k = Math.ceil(M.lo); k <= Math.floor(M.hi); k++) tk.push(k);
    const every = Math.max(1, Math.ceil(fs * 2 / Math.max(1e-6, bw / (M.hi - M.lo))));          // a narrow bar labels fewer powers
    tk.forEach((k, i) => { const xx = at(k); S('line', { x1: xx, x2: xx, y1: yy + bh, y2: yy + bh + 2, stroke: pal.ink2, 'stroke-width': 0.5 }, g);
      if (i % every === 0 || (i === tk.length - 1 && every <= tk.length - 1 && (tk.length - 1) % every >= every / 2))
        T(g, xx, yy + bh + fs * 1.1, '10' + sup(k), { 'text-anchor': 'middle', 'font-size': fs * 0.95, fill: pal.ink2 }); });
    if (!tk.length) [[0, M.lo], [bw, M.hi]].forEach(([xx, v]) => T(g, xx, yy + bh + fs * 1.1, (+Math.pow(10, v).toPrecision(2)).toString(), { 'text-anchor': 'middle', 'font-size': fs * 0.95, fill: pal.ink2 }));
    P.tip(g.children[1] || g, 'micro-C colour scale', [['lowest colour', '≤ ' + Math.pow(10, M.lo).toPrecision(2)], ['highest colour', '≥ ' + Math.pow(10, M.hi).toPrecision(2)], ['scale', 'log10, balanced contacts']]);
  }
  // RefSeq: as few rows as the labels allow (one when they fit); the RNA-seq genes get their labels first
  function geneLayout(R, x, st, d) {
    const genes = arr(R.genes).filter(gn => gn.end > R.from && gn.start < R.to).sort((a, b) => a.start - b.start);
    const want = new Set(DAM.rnaGenes(d));
    const lab = gn => gn.strand === '+' ? gn.gene + ' →' : '← ' + gn.gene, w = gn => lab(gn).length * st.annot * 0.6;
    const pack = P.packRows(genes.map(gn => ({ a: x(Math.max(gn.start, R.from)), b: x(Math.min(gn.end, R.to)), w: w(gn),
      c: (x(Math.max(gn.start, R.from)) + x(Math.min(gn.end, R.to))) / 2, pri: want.has(gn.gene) ? 1 : 0 })),
      Math.max(1, Math.min(6, d.geneRows || 3)), st.annot * 0.4, [x(R.from) + 1, x(R.to) - 1]);
    return { genes, pack, rows: pack.rows, lab, want };
  }
  function drawGenes(g, gl, x, y, rh, pal, st, d) {
    const col = d.geneColor || pal.gene;
    gl.genes.forEach((gn, i) => {
      const pl = gl.pack.place[i], yy = y + rh * pl.row + rh * 0.68, e = arr(gn.exons);
      const ln = S('line', { x1: x(gn.start), x2: x(gn.end), y1: yy, y2: yy, stroke: col, 'stroke-width': 0.6 }, g);
      (Array.isArray(e[0]) ? e : [e]).forEach(ex => { if (!ex || ex.length < 2) return;
        const cs = Math.max(ex[0], gn.cds[0]), ce = Math.min(ex[1], gn.cds[1]);
        S('rect', { x: x(ex[0]), y: yy - st.F * 0.18, width: Math.max(0.6, x(ex[1]) - x(ex[0])), height: st.F * 0.36, fill: col }, g);
        if (ce > cs) S('rect', { x: x(cs), y: yy - st.F * 0.3, width: Math.max(0.6, x(ce) - x(cs)), height: st.F * 0.6, fill: col }, g); });
      if (pl.label) T(g, pl.lc, yy - st.F * 0.45, gl.lab(gn), { 'text-anchor': 'middle', 'font-size': st.annot, fill: pal.ink, 'font-style': 'italic', 'font-weight': gl.want.has(gn.gene) ? 600 : 400 });
      else P.tip(ln, gn.gene, [['strand', gn.strand], ['label', 'hidden: no room']]);
    });
  }
  // the y-title of a pA-DamID track; with the mark in the y-title (d.markLabel 'ytitle') the mark is a second, bold line outside it (17 Nov 2026)
  function damYTitle(s, d, st, pal, my, txt) {
    const off = d.__ytOff || 0, x1 = st.lab * 0.8 + off;
    T(s, x1, my, txt, { 'font-size': st.lab * 0.85, fill: pal.ink, 'text-anchor': 'middle', transform: `rotate(-90 ${x1} ${my})` });
  }
  function drawDomainogram(s, g, d, run, x, y, h, m, pal, st) {
    const q = dgOf(run), n = run.n, nw = arr(run.windows).length, starts = runData(run).xs, t = d.threshold || 0.05;
    const rc = ramp(palArr(d, 'ctrl')), re = ramp(palArr(d, 'exp').slice().reverse());
    const rh = h / nw, cw = x.range[1] - m.l;
    canvasImage(g, m.l, y, cw, h, 2, c => {
      for (let w = 0; w < nw; w++) {
        const ry = h - (w + 1) * rh;
        for (let i = 0; i < n; i++) {
          const v = q[w * n + i]; if (v === 255) continue;
          const xa = x(starts[i]) - m.l, xb = (i + 1 < n ? x(starts[i + 1]) : x(starts[i]) + 1) - m.l;
          if (xb < 0 || xa > cw) continue;
          const qq = Q8[v];
          let col = null;
          if (qq >= 1 - t) col = rc((qq - (1 - t)) / t);
          else if (qq <= t) col = re(qq / t);
          if (!col) continue;
          c.fillStyle = rgbStr(col); c.fillRect(xa, ry, Math.max(0.6, xb - xa), rh + 0.5);
        }
      }
    }, ['dg', run.name, run.mark, run.allele, run.exp, run.ctrl, t, d.ctrlPal, d.expPal, d.ctrlColor, d.expColor, x.domain.join(','), x.range.join(','), m.l].join('|'));
    S('rect', { x: m.l, y, width: cw, height: h, fill: 'none', stroke: pal.ink, 'stroke-width': st.frameW * 0.8 }, s);
    if (d.dgKey) {                                                  // colour key (29 Nov 2026): what the two colours of the domainogram say, drawn in its lower left corner
      const fs = st.tick * 0.9, rows = [[rc, d.dgKeyUp || 'control > clone'], [re, d.dgKeyDown || 'clone > control']], sw = fs * 2.4, sh = fs * 0.8, tw = Math.max(...rows.map(r => P.textW(r[1], fs)));
      const kx = m.l + fs * 0.5, ky = y + h - fs * 0.5 - rows.length * fs * 1.5;
      S('rect', { x: kx - fs * 0.3, y: ky - fs * 0.3, width: sw + tw + fs * 1.4, height: rows.length * fs * 1.5 + fs * 0.4, fill: '#ffffff', 'fill-opacity': 0.88, stroke: 'none', 'data-el': 'dam:dgkey' }, s);
      rows.forEach(([rf, lab], k) => { const yy = ky + k * fs * 1.5;
        for (let i = 0; i < 8; i++) S('rect', { x: kx + i * sw / 8, y: yy, width: sw / 8 + 0.3, height: sh, fill: rgbStr(rf(i / 7)), stroke: 'none', 'data-el': 'dam:dgkey' }, s);
        T(s, kx + sw + fs * 0.4, yy + sh * 0.95, lab, { 'font-size': fs, fill: pal.ink, 'data-el': 'dam:dgkey' }); });
    }
    // y labels: log10(scale in bp) at rows whose value is a multiple of 0.5, as in the R plot
    const sc = arr(run.scale_kb), seen = new Set();
    sc.forEach((kb, w) => { const lv = Math.round(Math.log10(kb * 1000) * 10) / 10;
      if (Math.abs(lv * 2 - Math.round(lv * 2)) < 1e-9 && !seen.has(lv)) { seen.add(lv);
        const yy = y + h - (w + 0.5) * rh; S('line', { x1: m.l - 3, x2: m.l, y1: yy, y2: yy, stroke: pal.axis, 'stroke-width': st.axisW }, s);
        T(s, m.l - 5, yy + st.tick * 0.33, lv.toString(), { 'text-anchor': 'end', 'font-size': st.tick * 0.9, fill: pal.ink2 }); } });
    damYTitle(s, d, st, pal, y + h / 2, 'log10 scale (bp)');
  }
  const trackCols = d => ({
    cCol: d.ctrlLine || palArr(d, 'ctrl')[4], eCol: d.expLine || palArr(d, 'exp')[4],
    cFill: d.ctrlFill || palArr(d, 'ctrl')[1], eFill: d.expFill || palArr(d, 'exp')[1] });
  function drawDamid(s, g, d, R, run, x, y, h, m, pal, st) {
    // d.damScale 'linear': plot 2^(log2 ratio), i.e. the Dam-fusion / Dam ratio itself, with the neutral line at 1
    const lin = d.damScale === 'linear', tf = lin ? (v => Math.pow(2, v)) : (v => v), base = lin ? 1 : 0;
    const R0 = runData(run), xs = R0.xs, ex = lin ? Array.from(R0.exp, tf) : R0.exp, ct = lin ? Array.from(R0.ctl, tf) : R0.ctl;
    const vis = xv => xv >= R.from && xv <= R.to, OWN = ownOf(run.mark, d.region);
    // d.damShow: 'both' (default), 'ctrl' or 'exp' - which lines are drawn (the fill between them needs both)
    const show = d.damShow === 'ctrl' || d.damShow === 'exp' ? d.damShow : 'both', sC = show !== 'exp', sE = show !== 'ctrl';
    let lo = Math.min(tf(run.q005), tf(run.q095)), hi = Math.max(tf(run.q005), tf(run.q095));
    xs.forEach((xv, i) => { if (!vis(xv)) return; [sE ? ex[i] : NaN, sC ? ct[i] : NaN].forEach(v => { if (Number.isFinite(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }); });
    let env = null;
    if (d.envelope && OWN[run.allele]) {
      const own = OWN[run.allele], others = Object.keys(own).filter(c => c !== run.exp);
      env = arr(R.frag).map((pos, i) => { const v = others.map(c => own[c][i]).filter(Number.isFinite); return v.length ? [pos, tf(Math.min(...v)), tf(Math.max(...v))] : null; }).filter(Boolean);
      env.forEach(e => { if (vis(e[0])) { lo = Math.min(lo, e[1]); hi = Math.max(hi, e[2]); } });
    }
    const { cCol, eCol, cFill, eFill } = trackCols(d);
    // legend and window bar sit above the data
    const lgItems = [].concat(sC ? [[cCol, 'control: ' + run.ctrl]] : [], sE ? [[eCol, 'experimental: ' + run.exp]] : [], env ? [[d.envColor || '#c9d3dd', 'range of the other clones']] : [])
      .map(([c, l]) => ({ label: l, color: c, rect: true }));
    // the mark as the legend's title goes on its own line above the entries (one row of them), so the legend gets no wider
    const lgO = d.__markLegend && !(+d.legendCols > 0) ? Object.assign({}, d, { legendCols: lgItems.length }) : d;
    const lg = d.legend !== false ? P.legendBlock(s, lgItems, st, pal, { x0: m.l + st.F * 0.3, x1: x.range[1] - st.F * 0.3, y: y + st.tick * 0.15 },
      { dir: 'h', align: 'end', fs: st.tick * 0.8, kw: st.F * 0.9, kh: st.tick * 0.5, title: d.__markLegend ? d.__markTxt : null }, lgO) : null;
    const head = Math.max(d.scaleBar !== false ? st.tick * 1.2 : 0, lg && lg.h ? lg.h + st.tick * 0.2 : 0);
    // y-range: automatic, or d.damYmin / d.damYmax (the lines are cut at the frame of the track)
    const fixLo = d.damYmin != null && d.damYmin !== '' && Number.isFinite(+d.damYmin), fixHi = d.damYmax != null && d.damYmax !== '' && Number.isFinite(+d.damYmax);
    const pad = (hi - lo) * 0.04, y0v = fixLo ? +d.damYmin : lo - pad, y1v = fixHi ? +d.damYmax : hi + pad;
    const yy = P.lin(y0v, y1v > y0v ? y1v : y0v + 1, y + h, y + head);
    if (fixLo) lo = +d.damYmin; if (fixHi) hi = +d.damYmax;
    { const cid = 'dy' + Math.random().toString(36).slice(2, 8), df = s.querySelector('defs') || S('defs', null, s);
      S('rect', { x: m.l, y: y + head - 1, width: Math.max(0, x.range[1] - m.l), height: Math.max(0, h - head + 1) }, S('clipPath', { id: cid }, df));
      g = S('g', { 'clip-path': `url(#${cid})` }, g); }
    if (d.baseFill !== false) {                                            // light fill under the line(s), as in the R plot
      let p = ''; xs.forEach((xv, i) => { const v = Math.min(sE ? ex[i] : Infinity, sC ? ct[i] : Infinity); if (Number.isFinite(v)) p += (p ? 'L' : 'M') + x(xv).toFixed(2) + ',' + yy(v).toFixed(2); });
      if (p) S('path', { d: p + `L${x(xs[xs.length - 1]).toFixed(2)},${y + h}L${x(xs[0]).toFixed(2)},${y + h}Z`, fill: d.baseFillColor || '#f2f2f2', stroke: 'none' }, g);
    }
    if (env && env.length) {
      const up = env.map(e => x(e[0]).toFixed(2) + ',' + yy(e[2]).toFixed(2)).join('L'), dn = env.slice().reverse().map(e => x(e[0]).toFixed(2) + ',' + yy(e[1]).toFixed(2)).join('L');
      S('path', { d: 'M' + up + 'L' + dn + 'Z', fill: d.envColor || '#c9d3dd', 'fill-opacity': 0.55, stroke: 'none' }, g);
    }
    if (d.braid !== false && show === 'both') {                           // fill between the lines, coloured by which is higher
      let seg = [], sign = 0;
      const flush = () => { if (seg.length > 1) { const top = seg.map(q => q[0] + ',' + q[1]).join('L'), bot = seg.slice().reverse().map(q => q[0] + ',' + q[2]).join('L');
        S('path', { d: 'M' + top + 'L' + bot + 'Z', fill: sign > 0 ? cFill : eFill, 'fill-opacity': 0.85, stroke: 'none' }, g); } seg = []; };
      xs.forEach((xv, i) => { if (!Number.isFinite(ex[i]) || !Number.isFinite(ct[i])) { flush(); return; }
        const sg = ct[i] > ex[i] ? 1 : -1; if (sg !== sign && seg.length) { seg.push([x(xv).toFixed(2), yy(ct[i]).toFixed(2), yy(ex[i]).toFixed(2)]); flush(); }
        sign = sg; seg.push([x(xv).toFixed(2), yy(ct[i]).toFixed(2), yy(ex[i]).toFixed(2)]); });
      flush();
    }
    const line = (v, col) => { let p = '', pen = false; xs.forEach((xv, i) => { if (Number.isFinite(v[i])) { p += (pen ? 'L' : 'M') + x(xv).toFixed(2) + ',' + yy(v[i]).toFixed(2); pen = true; } else pen = false; });
      S('path', { d: p, fill: 'none', stroke: col, 'stroke-width': 0.8 * st.lineW, 'stroke-linejoin': 'round' }, g); };
    if (sC) line(ct, cCol); if (sE) line(ex, eCol);
    if (lo < base && hi > base) S('line', { x1: m.l, x2: x.range[1], y1: yy(base), y2: yy(base), stroke: '#9a9a9a', 'stroke-width': 0.5, 'stroke-dasharray': '1 2' }, g);
    const tk = P.ticks(lo, hi, 3).filter(v => v >= lo && v <= hi);
    tk.forEach(v => { S('line', { x1: m.l - 3, x2: m.l, y1: yy(v), y2: yy(v), stroke: pal.axis, 'stroke-width': st.axisW }, s);
      T(s, m.l - 5, yy(v) + st.tick * 0.33, (+v.toFixed(2)).toString(), { 'text-anchor': 'end', 'font-size': st.tick * 0.9, fill: pal.ink2 }); });
    S('line', { x1: m.l, x2: m.l, y1: y, y2: y + h, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    damYTitle(s, d, st, pal, y + h / 2, lin ? 'DamID ratio' : 'log2 DamID ratio');

    if (d.scaleBar !== false) {
      // The smoothing window is a fixed number of GATC fragments (PAD.meta.smooth), so its width in kb follows the fragment density of
      // the region (27-32 kb here). 'exact' shows this region's width; 'fragments' says so; 'common' draws one rounded width for every panel;
      // 'fixed' is a plain genomic scale bar of the chosen length.
      const kb0 = arr(run.scale_kb)[0], nf = PAD.meta.smooth || 75, mode = d.scaleMode || 'exact';
      const kb = mode === 'common' ? DAM.COMMON_KB : mode === 'fixed' ? (+d.scaleKb || 50) : kb0;
      const lab = mode === 'fragments' ? `${nf}-fragment window (${kb0} kb here)` : mode === 'common' ? `≈ ${kb} kb window (${nf} GATC fragments)` : mode === 'fixed' ? `${kb} kb` : `${kb0} kb window`;
      const bx = m.l + 6, by = y + st.tick * 0.6, bl = x(R.from + kb * 1000) - x(R.from);
      S('line', { x1: bx, x2: bx + bl, y1: by, y2: by, stroke: pal.ink, 'stroke-width': 2.5 }, s);
      T(s, bx + bl + 4, by + st.tick * 0.3, lab, { 'font-size': st.tick * 0.75, fill: pal.ink2 });
    }
  }
  // test − control of the loess-corrected tracks (the quantity the domainogram ranks, with the sign flipped):
  // above zero = more mark in the test clone (experimental colour), below = more in the control (control colour)
  function drawDiff(s, g, d, R, run, x, y, h, m, pal, st) {
    const { xs, exp: ex, ctl: ct } = runData(run);
    const df = xs.map((_, i) => Number.isFinite(ex[i]) && Number.isFinite(ct[i]) ? ex[i] - ct[i] : NaN);
    let a = 0; xs.forEach((xv, i) => { if (xv >= R.from && xv <= R.to && Number.isFinite(df[i])) a = Math.max(a, Math.abs(df[i])); });
    a = +d.diffMax > 0 ? +d.diffMax : (a > 0 ? a * 1.08 : 1);
    const yy = P.lin(-a, a, y + h, y), y0 = yy(0).toFixed(2);
    const { cCol, eCol } = trackCols(d);
    let seg = [], sign = 0;
    const flush = () => { if (seg.length > 1) S('path', { d: 'M' + seg.map(p => p[0] + ',' + p[1]).join('L') + `L${seg[seg.length - 1][0]},${y0}L${seg[0][0]},${y0}Z`,
      fill: sign > 0 ? eCol : cCol, 'fill-opacity': 0.8, stroke: 'none' }, g); seg = []; };
    xs.forEach((xv, i) => { const v = df[i]; if (!Number.isFinite(v)) { flush(); sign = 0; return; }
      const sg = v >= 0 ? 1 : -1; if (sign && sg !== sign) flush(); sign = sg; seg.push([x(xv).toFixed(2), yy(Math.max(-a, Math.min(a, v))).toFixed(2)]); });
    flush();
    S('line', { x1: m.l, x2: x.range[1], y1: yy(0), y2: yy(0), stroke: pal.axis, 'stroke-width': 0.5 }, g);
    const tk = P.ticks(-a, a, 3).filter(v => v >= -a && v <= a);
    tk.forEach(v => { S('line', { x1: m.l - 3, x2: m.l, y1: yy(v), y2: yy(v), stroke: pal.axis, 'stroke-width': st.axisW }, s);
      T(s, m.l - 5, yy(v) + st.tick * 0.33, (+v.toFixed(2)).toString(), { 'text-anchor': 'end', 'font-size': st.tick * 0.9, fill: pal.ink2 }); });
    S('line', { x1: m.l, x2: m.l, y1: y, y2: y + h, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    damYTitle(s, d, st, pal, y + h / 2, 'Δ log2');
    T(s, m.l + 4, y + st.tick * 0.85, `${run.exp} − ${run.ctrl.length > 12 ? 'control' : run.ctrl}`, { 'font-size': st.tick * 0.75, fill: pal.ink2 });
  }
  function drawCBS(g, s, R, x, y, h, m, pal, st, d) {
    const mo = R.motifs || {}, pos = arr(mo.pos), sd = arr(mo.strand), cy = y + h / 2, len = st.F * 0.62 * (d.cbsSize || 1), half = len * 0.52;
    for (let i = 0; i < pos.length; i++) { if (pos[i] < R.from || pos[i] > R.to) continue;
      const dir = sd[i] === '+' ? 1 : -1, px = x(pos[i]);
      S('path', { d: `M${px - dir * len / 2},${cy - half}L${px - dir * len / 2},${cy + half}L${px + dir * len / 2},${cy}Z`, fill: dir > 0 ? (d.cbsColorFw || pal.ink2) : (d.cbsColorRv || pal.ink2) }, g); }
    T(s, m.l - 5, cy + st.tick * 0.33, 'CBS', { 'text-anchor': 'end', 'font-size': st.tick * 0.85, fill: pal.ink });
  }
  const CHIP_COL = { CTCF: '#1f2f8f', RAD21: '#d7261e', H3K27me3: '#8B3A62' };
  DAM.CHIP_COL = CHIP_COL;
  DAM.chipColor = (d, k) => (d.chipColors && d.chipColors[k]) || CHIP_COL[k] || '#555555';
  // same layout as the ChIP tracks of the locus panels (Figure 6D): name and swatch inside the track,
  // max and 0 on a short y-axis at the left
  function drawChip(s, g, R, k, x, y, h, m, W, pal, st, d) {
    const c = R.chip[k], bins = arr(c.bin), v = arr(c.v), f = st.F, yt = y + 1, yb = y + h - 1, col = DAM.chipColor(d, k);
    let vmax = 0; bins.forEach((b, i) => { if (b + 500 >= R.from && b <= R.to && v[i] > vmax) vmax = v[i]; });
    const yy = P.lin(0, vmax || 1, yb, yt + f * 0.2);
    let p = ''; bins.forEach((b, i) => { if (v[i] > 0 && b + 500 >= R.from && b <= R.to) p += `M${x(b + 250).toFixed(2)},${yb}V${yy(Math.min(v[i], vmax)).toFixed(2)}`; });
    S('path', { d: p, stroke: col, 'stroke-width': Math.max(0.5, x(R.from + 500) - x(R.from)), fill: 'none' }, g);
    S('line', { x1: m.l, x2: m.l, y1: yt, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    S('line', { x1: m.l, x2: x.range[1], y1: yb, y2: yb, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    T(s, m.l - 3, yt + st.tick * 0.7, Math.round(vmax).toString(), { 'text-anchor': 'end', 'font-size': st.tick * 0.75, fill: pal.ink2 });
    T(s, m.l - 3, yb, '0', { 'text-anchor': 'end', 'font-size': st.tick * 0.75, fill: pal.ink2 });
    S('rect', { x: m.l + f * 0.4, y: yt + f * 0.1, width: f * 0.6, height: f * 0.6, fill: col }, s);
    T(s, m.l + f * 1.2, yt + f * 0.68, k === 'H3K27me3' ? 'H3K27me3 (ChIP)' : k, { 'font-size': st.tick * 0.8, fill: pal.ink });
  }
  function drawAxis(s, R, x, y, W, m, pal, st) {
    const tk = P.ticks(R.from / 1e6, R.to / 1e6, 5);
    S('line', { x1: m.l, x2: x.range[1], y1: y, y2: y, stroke: pal.axis, 'stroke-width': st.axisW }, s);
    tk.forEach(v => { const px = x(v * 1e6); if (px < m.l - 1 || px > x.range[1] + 1) return;
      S('line', { x1: px, x2: px, y1: y, y2: y + 3, stroke: pal.axis, 'stroke-width': st.axisW }, s);
      T(s, px, y + 4 + st.tick, v.toFixed(tk.step < 0.1 ? 2 : 1), { 'text-anchor': 'middle', 'font-size': st.tick, fill: pal.ink2 }); });
    T(s, (m.l + x.range[1]) / 2, y + st.tick * 1.4 + st.lab * 1.1, `${R.chr} (Mb)`, { 'text-anchor': 'middle', 'font-size': st.lab, fill: pal.ink });
  }

  // ---------------- RNA-seq bars for the genes closest to the site: Δ-5SE reference on the left, the site clone on the right
  const rnaColsOf = d => Math.max(1, Math.min(12, d.rnaCols || 6));
  function rnaHeight(d, st, n) { const rows = Math.ceil(Math.max(1, n) / rnaColsOf(d)); return rows * d.heights.rna + (rows - 1) * st.F * 0.6; }
  // y-scale of one gene's bars: shared by the drawing and by the room its tick labels need
  function rnaScale(gr) {
    const vals = gr.map(r => r.tpm_allele).filter(Number.isFinite);
    const vmax = (vals.some(v => v > 0) ? Math.max(...vals) : 1) * 1.25;       // nothing detected: an honest 0-1 scale
    return { vmax, tk: P.ticks(0, vmax, 3).filter(v => v <= vmax) };
  }
  // The first column's y-axis sits on the y-axis of the tracks above (x = m.l) and the last column ends where they end,
  // so the bars line up with the plot; each column keeps just enough room on its left for its own tick labels.
  function drawRna(s, d, genes, y0, W, m, pal, st, ctx) {
    const site = d.region, rows = RNA.filter(r => r.site === site);
    if (!rows.length || !genes.length) { T(s, W / 2, y0 + 20, site === 'Nanog' ? 'RNA-seq bars are drawn for the integration sites' : rows.length ? 'No genes selected' : 'No RNA-seq rows for this site', { 'text-anchor': 'middle', 'font-size': st.F, fill: pal.muted }); return; }
    const cols = rnaColsOf(d), ch = d.heights.rna, gap = st.F * 0.6, alpha = ctx.alpha || 0.05;
    const fam = s.getAttribute('font-family');
    let lw = 0; genes.forEach(gname => rnaScale(rows.filter(r => r.gene === gname)).tk.forEach(v => { lw = Math.max(lw, P.textW((+v.toPrecision(2)).toString(), st.tick * 0.75, fam)); }));
    const ml = Math.ceil(lw + 3 + st.F * 0.35), x0 = m.l - ml, cw = (W - m.r - x0 + gap) / cols;
    const sigCol = d.sigColor || d.siteColor || '#b2182b', nsCol = d.nsColor || '#e7a1a1', refCol = d.refColor || '#8c8c8c';
    // statistics: where (below the bars, above them under the gene name, or on a bracket over the two bars) and how many lines
    const pos = d.statPos || 'below', SDEF = { sigMode: 'both', lfcMode: 'always' };
    // the test result: the site × gene pair of the E–P rules export, with its padj from the one family (every pair within ±1 Mb)
    const EPX = window.EP && window.EP.ok ? window.EP : null;
    const statOf = gname => {
      const me = rows.find(r => r.gene === gname && r.role === 'site'), pr = EPX ? EPX.pairOf(site, gname) : null;
      // d.rnaShrunk (17 Nov 2026): the apeglm-shrunken log2FC of the enhancer allele (pr.shr_enh) instead of the DESeq2 estimate; padj is the same Wald test either way
      const shr = d.rnaShrunk && pr && Number.isFinite(pr.shr_enh) ? pr.shr_enh : null;
      const lf = shr != null ? shr : pr && Number.isFinite(pr.lfc_enh) ? pr.lfc_enh : (me && Number.isFinite(me.lfc) ? me.lfc : null);
      const q = pr ? EPX.q(pr, 'ase') : (me ? me.padj : null);
      const fam = EPX ? EPX.FAMILY_BP : 2e5, dd = pr ? Math.abs(pr.dist) : (me ? Math.abs(me.dist) : Infinity);
      const why = dd > fam ? `(beyond ±${fam >= 1e6 ? fam / 1e6 + ' Mb' : fam / 1e3 + ' kb'})` : !pr ? '(not in the E–P export)'
        : lf == null ? '(too few allelic reads)' : '(not tested)';
      return { lf: lf != null && q != null ? lf : null, q: lf != null ? q : null, why, mle: pr && Number.isFinite(pr.lfc_enh) ? pr.lfc_enh : null, shr: pr && Number.isFinite(pr.shr_enh) ? pr.shr_enh : null };
    };
    const nl = Math.max(pos === 'below' ? 1 : 0, ...genes.map(gname => { const t = statOf(gname);
      return t.lf != null ? P.statLines(t.q, t.lf, d, alpha, SDEF).lines.length : (pos === 'below' ? 2 : 1); }));
    const lh = st.annot * 1.05;
    genes.forEach((gname, gi) => {
      const rowI = Math.floor(gi / cols), inRow = Math.min(cols, genes.length - rowI * cols);
      const shift = (cols - inRow) * cw / 2, gx = x0 + (gi % cols) * cw + shift, gy = y0 + rowI * (ch + gap);   // a short last row is centred
      const gr = rows.filter(r => r.gene === gname), me = gr.find(r => r.role === 'site'), ref = gr.filter(r => r.role === 'reference');
      const { vmax, tk } = rnaScale(gr);
      const top = st.annot * 2.4 + (pos === 'below' ? 0 : nl * lh + (pos === 'bracket' ? st.annot * 0.5 : 0)),
        bot = st.tick * 1.3 + (pos === 'below' ? nl * lh + st.annot * 0.1 : st.annot * 0.2);
      const yy = P.lin(0, vmax, gy + ch - bot, gy + top);
      const dist = me ? me.dist : gr[0].dist;
      const so = statOf(gname), lf = so.lf, q = so.q;
      const sig = q != null && q < alpha, star = P.stars(q, alpha), testCol = sig ? sigCol : nsCol;
      T(s, gx + cw / 2, gy + st.annot * 1.05, gname, { 'text-anchor': 'middle', 'font-size': st.annot * 1.1, 'font-style': 'italic', 'font-weight': 600, fill: pal.ink });
      T(s, gx + cw / 2, gy + st.annot * 2.15, (dist >= 0 ? '+' : '−') + (Math.abs(dist) / 1e3).toFixed(1) + ' kb', { 'text-anchor': 'middle', 'font-size': st.annot * 0.9, fill: pal.ink2 });
      tk.forEach(v => { S('line', { x1: gx + ml - 2, x2: gx + ml, y1: yy(v), y2: yy(v), stroke: pal.axis, 'stroke-width': st.axisW }, s);
        T(s, gx + ml - 3, yy(v) + st.tick * 0.3, (+v.toPrecision(2)).toString(), { 'text-anchor': 'end', 'font-size': st.tick * 0.75, fill: pal.ink2 }); });
      S('line', { x1: gx + ml, x2: gx + ml, y1: yy(0), y2: yy(vmax), stroke: pal.axis, 'stroke-width': st.axisW }, s);
      S('line', { x1: gx + ml, x2: gx + cw - gap, y1: yy(0), y2: yy(0), stroke: pal.axis, 'stroke-width': st.axisW }, s);
      const bw = (cw - ml - gap) / 2, barW = bw * 0.55, bRef = gx + ml + bw * 0.5, bTest = gx + ml + bw * 1.5;
      // reference: mean bar, clones as jitter
      const rv = ref.map(r => r.tpm_allele).filter(Number.isFinite), mu = P.mean(rv);
      if (Number.isFinite(mu)) S('rect', { x: bRef - barW / 2, y: yy(mu), width: barW, height: Math.max(0, yy(0) - yy(mu)), fill: refCol, 'fill-opacity': 0.35, stroke: refCol, 'stroke-width': 0.5 }, s);
      ref.forEach(r => { if (!Number.isFinite(r.tpm_allele)) return;
        const jx = bRef + barW * 0.8 * (P.hash01(r.clone + gname) - 0.5);
        P.tip(P.mark(s, 'circle', jx, yy(r.tpm_allele), st.F * 0.2 * st.ptSize, refCol, Object.assign({}, st, { ptStrokeW: 0.2 })), r.clone,
          [['allele-specific TPM', (+r.tpm_allele).toPrecision(3)], ['allele reads', r.allele_reads + ' / ' + r.snp_reads]]); });
      const nnd = ref.filter(r => r.nd).length;
      if (nnd) T(s, bRef, Math.min(yy(0) - st.F * 0.5, yy(Math.max(0, ...rv))) - st.annot * 0.45, `${nnd}/${ref.length} n.d.`, { 'text-anchor': 'middle', 'font-size': st.annot * 0.8, 'font-style': 'italic', fill: pal.ink2 });
      // test clone, coloured by significance
      if (me) {
        const v = me.tpm_allele;
        if (Number.isFinite(v) && v > 0) P.tip(S('rect', { x: bTest - barW / 2, y: yy(v), width: barW, height: yy(0) - yy(v), fill: testCol, 'fill-opacity': 0.9 }, s),
          `${site} · ${gname}`, [['allele-specific TPM', v.toPrecision(3)], ['allele reads', me.allele_reads + ' / ' + me.snp_reads], ['total TPM', (+me.tpm_total).toPrecision(3)],
            ['padj', q != null ? P.fmtP(q) : 'not tested']].concat(so.mle != null ? [['log2FC (DESeq2)', P.f2 ? P.f2(so.mle) : so.mle.toFixed(2)]] : [], so.shr != null ? [['log2FC (apeglm)', P.f2 ? P.f2(so.shr) : so.shr.toFixed(2)]] : []));
        if (me.nd) T(s, bTest, yy(0) - st.annot * 0.4, 'n.d.', { 'text-anchor': 'middle', 'font-size': st.annot * 0.9, 'font-style': 'italic', fill: pal.ink2 });
        else if (!Number.isFinite(v)) T(s, bTest, yy(0) - st.annot * 0.4, 'no SNPs', { 'text-anchor': 'middle', 'font-size': st.annot * 0.75, fill: pal.muted });
      }
      T(s, bRef, yy(0) + st.tick * 1.05, 'Δ-5SE', { 'text-anchor': 'middle', 'font-size': st.tick * 0.8, fill: pal.ink });
      T(s, bTest, yy(0) + st.tick * 1.05, site, { 'text-anchor': 'middle', 'font-size': st.tick * 0.8, fill: pal.ink });
      const sAt = { 'text-anchor': 'middle', 'font-size': st.annot * 0.85, fill: sig && d.sigTextColor !== false ? sigCol : pal.ink2, 'font-weight': sig && d.sigBold !== false ? 700 : 400 },
        sx = gx + ml + (cw - ml - gap) / 2;
      const why = so.why;
      const sl = lf == null ? { lines: pos === 'below' ? [[{ t: 'not tested' }], [{ t: why }]] : [[{ t: 'n.t.' }]] } : P.statLines(q, lf, d, alpha, SDEF);
      if (pos === 'below') P.statBlock(s, sx, gy + ch - st.annot * 0.15, sl.lines, sAt, d, pal, lh, -1);
      else if (pos === 'above') P.statBlock(s, sx, gy + st.annot * 2.4 + lh * 0.85, sl.lines, sAt, d, pal, lh, 1);
      else {                                                               // bracket over the two bars, the text above it
        const by = yy(vmax) - st.annot * 0.3;
        if (lf != null) S('path', { d: `M${bRef},${by + 3}V${by}H${bTest}V${by + 3}`, stroke: pal.ink, 'stroke-width': st.axisW, fill: 'none' }, s);
        P.statBlock(s, sx, by - st.annot * 0.35, sl.lines, sAt, d, pal, lh, -1);
      }
      if (gi % cols === 0) { const my = gy + (top + ch - bot) / 2, tx = shift + st.lab * 0.8; T(s, tx, my, 'TPM, enh. allele', { 'font-size': st.tick * 0.7, fill: pal.ink2, 'text-anchor': 'middle', transform: `rotate(-90 ${tx} ${my})` }); }
    });
  }
})();
