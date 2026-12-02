/* Nanog Locus Explorer - figure composer: several figures, a tree layout (panels side by side inside a
   column), per-panel styles, editable text, SVG/PNG export. The inspector lives in inspector.js. */
(function () {
  'use strict';
  const N = window.NLE, P = window.Plots, L = window.Layout, EP = window.EP || {};
  if (!N || !N.D) return;
  const { D, $, $$, arr } = N;
  const MM = 96 / 25.4, PT = 96 / 72;
  const STORE = 'nanog-explorer-v3-figs';

  // ------------------------------------------------------------------ colour themes
  const THEMES = {
    original: { name: 'Original (ggplot hue)', wt: '#87ceeb', del: '#fa8072', list: null },
    okabe: { name: 'Okabe–Ito (colour-blind safe)', wt: '#56B4E9', del: '#D55E00', list: ['#E69F00', '#56B4E9', '#009E73', '#0072B2', '#D55E00', '#CC79A7', '#000000', '#F0E442', '#999999'] },
    tableau: { name: 'Tableau 10', wt: '#4E79A7', del: '#F28E2B', list: ['#4E79A7', '#F28E2B', '#E15759', '#76B7B2', '#59A14F', '#EDC948', '#B07AA1', '#FF9DA7', '#9C755F', '#BAB0AC'] },
    muted: { name: 'Muted (Paul Tol)', wt: '#88CCEE', del: '#CC6677', list: ['#CC6677', '#332288', '#DDCC77', '#117733', '#88CCEE', '#882255', '#44AA99', '#999933', '#AA4499'] },
    viridis: { name: 'Viridis, by position', wt: '#21908C', del: '#E6C10F', list: ['#440154', '#472D7B', '#3B528B', '#2C728E', '#21908C', '#27AD81', '#5DC863', '#AADC32', '#E6C10F'] },
    grey: { name: 'Greyscale', wt: '#c8c8c8', del: '#555555', list: ['#111111', '#333333', '#555555', '#777777', '#999999', '#bbbbbb', '#444444', '#666666', '#888888'] },
  };
  const THEME_GENES = ['Apobec1', 'Gdf3', 'Dppa3', 'Nanog', 'GFP', 'Slc2a3', 'Foxj2', 'C3ar1', 'Necap1'];
  function applyColourTheme(b, key) {
    const t = THEMES[key]; if (!t) return;
    b.theme = key; b.wtColor = t.wt; b.delColor = t.del;
    b.geneColors = Object.assign({}, D.meta.gene_cols);
    if (t.list) THEME_GENES.forEach((g, i) => { b.geneColors[g] = t.list[i % t.list.length]; });
  }

  // ------------------------------------------------------------------ panels and boards
  const mk = (id, type, label, opts) => ({ id, type, label: label || '', opts: opts || {}, style: {}, texts: {} });
  const DEFAULT_OPTS = {
    B: { gene: 'Nanog', height: 210, err: 'sd', points: true, showP: true, withBox: true, split: 0.7 },
    blank: { heightMM: 40 },
    art: { src: 'fig1', part: 'A' },
    box: { genes: ['Nanog'], ncol: 3, cellHeight: 110, sharedY: true, showStats: true },
    locus: { genes: ['Nanog'], trackHeight: 70, minRange: [-1, 2], geneTrack: true, cbs: false, chip: [], stars: true, boxes: true, lines: true },
    f_pos: { xgene: 'Nanog', ygene: 'GFP', height: 120 }, f_scatter: { xgene: 'Nanog', ygene: 'GFP', height: 210, fit: true },
    heatmap: { limit: 3, stars: true }, distance: { mode: 'abs', height: 220 },
    protein: { dataset: 'HP2396', height: 210, identity: true, lsFit: true },
    afit: { view: 'curve', height: 230, statsPos: 'top', legendPos: 'top' },
    dose: { readout: 'Nanog', x: 'rcmc', intragenic: 'off', height: 230, fitStats: false },
    sortseq: { datasets: ['HP2396'], x: 'rcmc', intragenic: 'off', height: 230, fitStats: false },
    pairs: { x: 'dist', y: 'shr_enh', kinds: ['ectopic', 'locus'], window: 200000, height: 260, labels: true, maxLabels: 25 },
    baseline: { y: 'shr_enh', kinds: ['ectopic', 'locus'], window: 200000, height: 230, labels: true, maxLabels: 10 },
    addmult: { view: 'add', height: 230, labels: true },
    damlocus: window.DAM && window.DAM.ok ? window.DAM.defaults() : { region: 'cl326' },
    competence: { view: 'prob', kinds: ['ectopic'], x: 'c2k', classBy: 'marks', height: 235 },
    responsiveness: { view: 'scatter', kinds: ['ectopic'], x: 'c2k', classBy: 'marks', height: 235 },
    ladder: { view: 'lanes', kinds: ['ectopic'], sortBy: 'chrom' },
    ladder2: { kinds: ['ectopic', 'locus'], contactRes: 'c2k', sortBy2: 'furthestD' },
    insulation: { view: 'rate', kinds: ['ectopic'], height: 215 },
    genepos: { kinds: ['ectopic'], height: 215 },
    nonlinearity: { screens: ['HP2396'], x: 'microc', ribbon: true, lit: true, mass: true, inset: 'calib', height: 255 },
    ssstrength: { view: 'collapse', x: 'microc', height: 245 },
    promoters: { view: 'scatter', height: 240 },
    ssmap: { screens: ['HP2396'], x: 'microc', insul: true, ctcf: true },
    sschrom: { view: 'forest', mark: 'H3K36me3', x: 'microc', height: 235 },
    ssorient: { x: 'microc', height: 215 },
    hoplocus: { screen: 'HP2396' }, hopstrand: { screen: 'HP2396' }, hopitr: { screen: 'HP2396' }, hopcorr: { x: 'HP2396', y: 'HP2715' }, hopalong: { x: 'HP2396', y: 'HP2715' },
    hopfacs: { height: 190 }, hopcass: {}, hophist: { datasets: ['HP2396_GFP', 'HP2396_mT3'], height: 220 },
    facs: { sample: 'hp3', layout: 'block', height: 260 },
    hopratio: { a: 'HP2396', b: 'HP2715', height: 200, statsPos: 'top', legendPos: 'top' },
    rnagene: { samples: ['WT'], genes: ['Nanog', 'Gdf3', 'Dppa3', 'Slc2a3'], expr: 'allele', cols: 4, cellHeight: 130 },
    rcmctracks: {}, rcmcderiv: { start: 122550000, end: 122850000 }, rcmcdose: { screens: ['HP2396'], x: 'c:DMSO', height: 240, statsPos: 'top', legendPos: 'bottomright' }, rcmccmp: { screen: 'HP2396', entries: ['DMSO', 'IAA', 'DMSO>IAA'] }, rcmc3d: { screens: ['HP2396'], height: 320 },
    rcmcac: { height: 230, statsPos: 'top', legendPos: 'topleft' },
    readcov: {},                                                     // 16 Nov 2026: RNA-seq read coverage at a gene (Supplementary Figure S5): readcov.js, prdm16_data.js
    locusmap: {}, intmap: {}, gatehist: {},                          // Figure 1 rework (11 Nov 2026): fig1_locus.js, gate_hist.js; their defaults live there
    gfprange: {},                                                    // dynamic range of the GFP reporter (12 Nov 2026): gfp_range.js
  };
  const opts = t => JSON.parse(JSON.stringify(DEFAULT_OPTS[t] || {}));
  function baseBoard(name) {
    const b = { name, widthMM: 180, font: 8, fontFamily: 'Arial, Helvetica, sans-serif', scope: D.meta.padj_scope || 'locus',
                gapH: 4, gapV: 3, panels: {}, hidden: [], root: { k: 'col', c: [] }, padjAll: true };
    applyColourTheme(b, 'original');
    return b;
  }
  const figId = () => 'f' + Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
  const add = (b, p) => { b.panels[p.id] = p; return L.leaf(p.id); };
  const row = (...c) => ({ k: 'row', c, w: 1 }), col = (...c) => ({ k: 'col', c, w: 1 });
  // Figures 2 and 3: the enhancer-hopping screens, after mv20260924_Figure2A-B.Rmd and mv20260924_Figure3_A-D.Rmd (hop.js).
  // Panel options reproduce each ggplot: its y-ranges, colours, and whether a range is a scale limit (drops rows) or a coord limit (clips).
  const HOP_DOTS = { ptShape: 'square', ptAlpha: 0.7, ptStroke: false };
  const HOP_PTS = { ptStroke: false };
  const HOP_CHIP = { CTCF: '#00008b', RAD21: '#ff0000' };             // "darkblue" and "red" in the Rmds
  const hopBoard = (name, build) => {
    const b = baseBoard(name); b.chipColors = Object.assign({}, HOP_CHIP);
    const pn = (id, type, label, w, extra, style) => { const l = add(b, mk(id, type, label, Object.assign(opts(type), extra || {}))); b.panels[id].style = Object.assign({}, style || {}); l.w = w; return l; };
    build(b, pn); return b;
  };
  const FIG3_DOTS = { colorBy: 'single', legend: false, errAlpha: 0.1, dotsMin: -1.35, dotsMax: 3.35, dotsDrop: true };   // scale_y_continuous(limits = c(-1.35, 3.35))
  const LIMS = { xmin: -0.5, xmax: 3.8, ymin: -0.5, ymax: 3.8 };                                                          // coord_equal(xlim = , ylim = , expand = FALSE)

  // Figures 2 and 3 as the user laid them out (NEW_FILES/Figure_2.template.json and Figure_3.template.json, embedded in
  // templates_builtin.js); without that file, the layouts in the code below.
  // A template saved before the padj switch reached every panel (27 Sep 2026) has no padjAll flag: it goes through the same one-time
  // migration as a stored figure (Figure 7's "genome", which did not reach its panels then, becomes local, so it looks as saved).
  const builtin = (key, name) => { const t = window.NLE_BUILTIN && window.NLE_BUILTIN[key];
    if (!(t && t.root && t.panels)) return null;
    const f = Object.assign(baseBoard(name), JSON.parse(JSON.stringify(t)), { name });
    if (!('padjAll' in t)) delete f.padjAll;
    return padjAll(f); };

  const TEMPLATES = {
    fig1: () => builtin('fig1', 'Figure 1'),
    fig2: () => builtin('fig2', 'Figure 2') || hopBoard('Figure 2', (b, pn) => {
      // A: −5SE integrations coloured by strand, interpolation, CTCF, ChIP (y: coord_cartesian(ylim = c(-1, 1.1 × max))); B: plus vs minus strand
      b.root = col(row(pn('A', 'hoplocus', 'A', 2.2, { screen: 'HP2396', colorBy: 'strand', errAlpha: 0.5, dotsHeight: 140, interpHeight: 140 }, HOP_DOTS),
                       pn('B', 'hopstrand', 'B', 0.8, { screen: 'HP2396' }, Object.assign({ ptSize: 1.2 }, HOP_PTS))));
    }),
    fig3: () => fillFig3D(builtin('fig3', 'Figure 3') || hopBoard('Figure 3', (b, pn) => {
      const tcol = [{ screen: 'HP2396', color: '#ff0000', dash: true, alpha: 0.33, label: 'Nanog-mTurq' }, { screen: 'HP2396_GFP', color: '#000000', ribbon: true, label: 'minCMV-GFP' }];
      b.root = col(
        row(pn('A', 'hopfacs', 'A', 0.75, { height: 190 }),
            pn('B', 'hoplocus', 'B', 2.25, Object.assign({ screen: 'HP2715', dotsHeight: 106, interpHeight: 78, chipHeight: 22, interpMin: -0.5, interpMax: 2.8 }, FIG3_DOTS), HOP_DOTS)),
        row(pn('C1', 'hopalong', 'C', 2.25, { x: 'HP2396', y: 'HP2715', aspect: 0.3 }), pn('C2', 'hopcorr', '', 0.75, Object.assign({ x: 'HP2396', y: 'HP2715' }, LIMS), Object.assign({ ptSize: 1.2 }, HOP_PTS))),
        row(pn('D', 'hoplocus', 'D', 2.25, Object.assign({ screen: 'HP2396_GFP', dotsHeight: 92, interpHeight: 92, chipHeight: 22, interpMin: -0.5, interpMax: 3.9, series: tcol }, FIG3_DOTS), HOP_DOTS),
            pn('D2', 'blank', '', 0.75, { heightMM: 30 })),
        row(pn('E1', 'hopalong', 'E', 1.5, { x: 'HP2396', y: 'HP2396_GFP' }), pn('E2', 'hopcorr', '', 0.75, Object.assign({ x: 'HP2396', y: 'HP2396_GFP' }, LIMS), Object.assign({ ptSize: 1.2 }, HOP_PTS)),
            pn('F', 'hopstrand', 'F', 0.75, { screen: 'HP2715' }, Object.assign({ ptSize: 1.2 }, HOP_PTS))));
      // alternatives from the same Rmd, hidden: B with the −5SE interpolation over the −45SE one (fig3B v2), the per-integration
      // GFP vs mTurquoise comparison in pool 3 (bin size 1), and the rescaled difference along the locus (locus_plot_3)
      const hide = (id, type, extra, style) => { b.panels[id] = Object.assign(mk(id, type, '', Object.assign(opts(type), extra)), { style: Object.assign({}, style || {}) }); b.hidden.push(id); };
      hide('B_v2', 'hoplocus', Object.assign({ screen: 'HP2715', dotsHeight: 106, interpHeight: 92, chipHeight: 22, interpMin: -0.5, interpMax: 3.9,
        series: [{ screen: 'HP2396', color: '#ff0000', dash: true, alpha: 0.33, label: 'Nanog-mTurq (−5SE)' }, { screen: 'HP2715', color: '#000000', ribbon: true, label: 'Nanog-mTurq (−45SE)' }] }, FIG3_DOTS), HOP_DOTS);
      hide('E_int', 'hopcorr', { x: 'HP2396_p3', y: 'HP2396_GFP', mode: 'plain', binBp: 1 }, HOP_PTS);
      hide('C_diff', 'hopalong', { x: 'HP2396', y: 'HP2715', view: 'diff' });
    })),
    // Figure 4: A, HP2712 along the locus split by strand (make_HP_plots() of mv202600903_data_analysis_v8.Rmd: dots per strand in
    // two sub-panels, the interpolation per strand in one, ggplot's default hue for "+" and "-"), styled as the user's Figures 2 and 3;
    // B, FACS of the CTCF-site constructs (FACS_comparison_CTCF.xlsx), all bars grey
    fig4: () => builtin('fig4', 'Figure 4') || hopBoard('Figure 4', (b, pn) => {
      b.root = col(
        pn('A', 'hoplocus', 'A', 1, { screen: 'HP2712_sl', splitStrand: true, colorBy: 'strand', plusColor: '#f8766d', minusColor: '#00bfc4', errAlpha: 0.5,
          dotsDrop: true, zeroLine: true, interpZero: true, dotsHeight: 200, interpHeight: 130, bgCtcf: false, bgGeneAlpha: 0.05, cbsSize: 0.7,
          elements: ['models', 'dots', 'interp', 'chip:CTCF', 'cbs', 'chip:RAD21', 'axis'] }, HOP_DOTS),
        row(pn('B', 'hopfacs', 'B', 1.8, { dataset: 'ctcf', height: 200 }), pn('B2', 'blank', '', 1.2, { heightMM: 50 })));
    }),
    // CTCF-site constructs with their schematic (22 Oct 2026): A, the map of the −5SE cassette and the pieces RMCE flips into it;
    // B, the FACS of each construct as horizontal bars with that construct drawn beside its own bar; C, the hopping screen along the locus
    ctcf: () => builtin('ctcf', 'Figure 5') || hopBoard('Figure 5', (b, pn) => {
      b.root = col(row(
        col(pn('A', 'hopcass', 'A', 1, {}),
            pn('B', 'hopfacs', 'B', 1, { dataset: 'ctcf', orient: 'h', valueDigits: 2, height: 265 })),
        pn('C', 'hoplocus', 'C', 2.8, { screen: 'HP2396', dotsHeight: 150, interpHeight: 120, chipHeight: 22 }, HOP_DOTS)));
      b.root.c[0].c[0].w = 1;
    }),
    // Supplementary Figure S8 (4 Nov 2026): the gating of the FACS sorts, laid out as Draft_S8_gating (s8_figure.R). facs.js redraws every plot from
    // the sorter's events; each panel has its own sample menu. A, selection of hopped cells (tube "2396 old 2", with the negative and GFP+
    // controls); B, the mTurq2 sort-seq gating of −5SE pool 3, then gates P1-P8 of every sorted pool; C, the GFP sort of −5SE pool 3
    figS8: () => {
      const b = baseBoard('Supplementary Figure S8'); b.font = 7;
      const pn = (id, label, o) => add(b, mk(id, 'facs', label, o));
      b.root = col(
        pn('A', 'A', { sample: 'sel_old2', compare: ['sel_neg', 'sel_pos'], height: 135 }),
        pn('B', 'B', { sample: 'hp3', layout: 'block', height: 240 }),
        pn('B2', '', { mode: 'grid', step: 'pgates', samples: ['hp1', 'hp2', 'hp3', 'hp2r2', 'hp3r2', 'h2715_1', 'h2715_2', 'h2715_3', 'h2712'], cols: 5, cellHeight: 120 }),
        pn('C', 'C', { sample: 'gfp', steps: ['reporter', 'ghist', 'gscat'], widths: { reporter: 1, ghist: 2.6, gscat: 1.15 }, height: 140 }));
      return b;
    },
    // Enhancer ratio (4-5 Oct 2026): is the −5SE a constant multiple of the −45SE along the locus? A, both screens' lines (95% CI of the
    // line); B, their ratio (FC − 1) against distance from the TSS; C, the ratio per bin along the locus (aligned under A), coloured by which
    // enhancer is relatively stronger than the common ratio; D, the same bins as A's effect against B's (the common ratio is the slope)
    ratio: () => hopBoard('Enhancer ratio', (b, pn) => {
      b.root = col(
        row(pn('A', 'hoplocus', 'A', 2.2, { screen: 'HP2396', elements: ['models', 'interp', 'axis'], interpHeight: 130, interpBand: 'ci', interpZero: true, bgCtcf: false,
          series: [{ screen: 'HP2396', ribbon: true, label: 'Nanog-mTurq (−5SE)' }, { screen: 'HP2715', color: '#0072b2', ribbon: true, label: 'Nanog-mTurq (−45SE)' }] }),
          pn('B', 'hopratio', 'B', 1, { view: 'dist', height: 230, legendPos: 'top', statsPos: 'top' })),
        row(pn('C', 'hopratio', 'C', 2.2, { view: 'ratio', height: 215, legendPos: 'top' }),
          pn('D', 'hopratio', 'D', 1, { view: 'scatter', height: 215, legendPos: 'topleft' })));
    }),
    // Figure 6 in the user's alternative layout (5 Nov 2026; Figure_6_alternativestyle_.template.json, reworked by make_fig6new.R): C as rows, D in two columns
    fig6new: () => builtin('fig6new', 'Figure 6 (new layout)'),
    // Figure 1 rework (11 Nov 2026): the ported drawing with A, E and F redrawn from data (A: Micro-C of Jusuf et al. with gene and ChIP-seq tracks;
    // E: integrations against a virtual 4C; F: gate histograms of single integrations); B-D stay the drawing. The zoom connector A -> B now starts at
    // the genomic range B shows (A's zoom box) and has visible edges, so it reaches B.
    // Supplementary Figure S5 (draft, 16 Nov 2026): RNA-seq read mapping at Prdm16 in clone cl210 (-5SE in intron 1) against the ancestral WT line: A the locus, B the promoter and intron 1 at 50 bp,
    // C the spliced-read evidence (readcov.js; data prdm16_data.js from prdm16_export.R). Colours: WT gray, cl210 the Δ-5SE orange.
    s5: () => {
      const b = baseBoard('Supplementary Figure S5 (draft)'); b.wtColor = '#7f7f7f'; b.delColor = '#d95926';
      b.root = col(add(b, mk('A', 'readcov', 'A', { view: 'overview' })), add(b, mk('B', 'readcov', 'B', { view: 'zoom' })), add(b, mk('C', 'readcov', 'C', { view: 'evidence' })));
      return b;
    },
    fig1new: () => {
      const f = builtin('fig1', 'Figure 1 (new)'); if (!f) return null;
      const keep = id => ({ label: f.panels[id].label, style: f.panels[id].style || {}, texts: {} });
      // 15 Nov 2026: A and E both show chr6:122.3-122.9 Mb, the Nanog TAD as the author now defines it (the TAD bracket of A ends there too); before, A ran 122.24-122.96 Mb and E 122.475-122.9 Mb
      f.panels.A = Object.assign(mk('A', 'locusmap', 'A', { start: 122300000, end: 122900000, tadEnd: 122900000 }), keep('A'));
      f.panels.E = Object.assign(mk('E', 'intmap', 'E', { start: 122300000, end: 122900000 }), keep('E'));
      f.panels.F = Object.assign(mk('F', 'gatehist', 'F', { cellHeight: 120 }), keep('F'));
      f.connectors = [{ id: 'zoom', on: true, from: { panel: 'A', gx: true, bp0: 122700000, bp1: 122716000, y: 'bottom' },
        to: { panel: 'B', x0: 234.12, x1: 525.46, y: 222.2, art: true }, color: '#231f20', a0: 0.10, a1: 0.04, edges: true }];
      return f;
    },
    // Figure 6 (called Figure 3 until 27 Sep 2026): the user's layout, saved from the composer
    // (templates_builtin.js). Without that file: the original layout below.
    fig6: () => {
      const t = window.NLE_BUILTIN && window.NLE_BUILTIN.fig6;
      if (t && t.root && t.panels) return padjAll(Object.assign(baseBoard('Figure 6'), JSON.parse(JSON.stringify(t)), { name: 'Figure 6' }));
      const b = baseBoard('Figure 6');
      const left = col(add(b, mk('B', 'B', 'B', opts('B'))),
        add(b, mk('C', 'box', 'C', Object.assign(opts('box'), { genes: D.meta.genes_C.slice(), ncol: 5, cellHeight: 105 }))),
        add(b, mk('E1', 'f_pos', 'E', opts('f_pos'))), add(b, mk('E2', 'f_scatter', '', opts('f_scatter'))),
        row(add(b, mk('F1', 'protein', 'F', opts('protein'))), add(b, mk('F2', 'protein', '', Object.assign(opts('protein'), { dataset: 'HP2396_GFP' })))));
      const right = col(add(b, mk('D', 'locus', 'D', Object.assign(opts('locus'), { genes: D.meta.genes_D.slice(), cbs: true, chip: arr(D.locus.chip_show || ['CTCF']), trackHeight: 64 }))),
        add(b, mk('G', 'locus', '', Object.assign(opts('locus'), { genes: ['GFP'], geneTrack: false, trackHeight: 80 }))));
      right.w = 1.1; b.root = col(row(left, right)); return b;
    },
    ep: () => {
      const b = baseBoard('Distance and contact');
      b.root = col(
        row(add(b, mk('a1', 'dose', 'A', Object.assign(opts('dose'), { x: 'dist' }))), add(b, mk('a2', 'dose', '', opts('dose')))),
        row(add(b, mk('b1', 'sortseq', 'B', Object.assign(opts('sortseq'), { x: 'dist' }))), add(b, mk('b2', 'sortseq', '', opts('sortseq')))));
      return b;
    },
    gw: () => {
      const b = baseBoard('Genome-wide');
      b.root = col(
        row(add(b, mk('p1', 'pairs', 'A', opts('pairs'))), add(b, mk('p2', 'pairs', 'B', Object.assign(opts('pairs'), { x: 'c2k' })))),
        row(add(b, mk('p3', 'baseline', 'C', opts('baseline'))), add(b, mk('p4', 'addmult', 'D', opts('addmult'))),
            add(b, mk('p5', 'addmult', '', Object.assign(opts('addmult'), { view: 'mult' })))));
      return b;
    },
    dam: () => {
      const b = baseBoard('pA-DamID at the integration sites');
      const dp = (id, region, label) => add(b, mk(id, 'damlocus', label, Object.assign(opts('damlocus'), { region })));
      b.root = col(row(dp('d1', 'cl326', 'A'), dp('d2', 'cl117', 'B')), row(dp('d3', 'cl158', 'C'), dp('d4', 'cl210', 'D')));
      return b;
    },
    // pA-DamID at four ectopic sites, as laid out by the user: NEW_FILES/Figure7.template.json (Figure7_v2), embedded in templates_builtin.js.
    // Without that file: the same layout written out below.
    fig7: () => builtin('fig7', 'Figure 7') || (() => {
      const b = baseBoard('Figure 7');
      b.chipColors = {};                             // the saved file had scope 'genome', which did not reach these panels then: local keeps its look
      const shared = { design: 'others', tracks: ['title', 'genes', 'microc', 'domainogram', 'damid', 'axis', 'cbs', 'chip', 'rna'], chip: ['CTCF', 'RAD21', 'H3K27me3'],
        heights: { microc: 50, genes: 40, domainogram: 30, damid: 70, cbs: 8, chip: 16, rna: 88, geneRow: 14 },
        mcRes: '2000', mcMax: 300000, mcPal: 'fall', threshold: 0.05, envelope: false, siteLine: true, rnaCols: 5, ctrlPal: 'Reds', expPal: 'Greys',
        geneRows: 2, rnaSort: 'custom', nsColor: '#ffc7c7', viewKb: 750, rnaN: 4, refColor: '#c2c2c2',
        mcKeyBg: false, mcKeyWidth: 46, mcKeyScale: 0.9, mcKeyTitle: 'contacts (ICE)',
        sigMode: 'stars', lfcShort: true, statLayout: 'line', lfcMode: 'sig', statPos: 'above', cbsSize: 0.7, allele: '129S1' };
      // text edits are keyed by the drawn text, so they name each site's own title, fold-changes and n.d. counts
      const texts = (title, tpmDx, chr, chrSize, lfcs, nd) => {
        const t = { 'TPM, enh. allele#1': { t: 'TPM', size: 1.464, dx: tpmDx, dy: 0 }, [title + '#1']: { hide: true }, 'micro-C, 5 kb#1': { size: 1.21 },
                    [chr + ' (Mb)#1']: { size: chrSize }, 'H3K27me3 (ChIP)#1': { t: 'H3K27me3' } };
        lfcs.forEach(k => { t[k + '#1'] = { size: 1.1 }; });
        nd.forEach(k => { t[k + ' n.d.#1'] = { hide: true }; });
        return t;
      };
      const dp = (id, label, region, genes, tx) => {
        const p = add(b, mk(id, 'damlocus', label, Object.assign(JSON.parse(JSON.stringify(shared)), { region, rnaGenes: genes })));
        Object.assign(b.panels[id], { style: { frameW: 0.5, ptStroke: false, ptSize: 0.5, tickPt: 6 }, texts: tx });
        return p;
      };
      b.root = col(
        row(dp('d1', 'A', 'cl158', ['Csgalnact2', 'Ret', 'Bms1', 'Zfp248', 'Zfp9', 'Ankrd26', 'Dhx9', 'Npl', 'Rgs8', 'Rgs16', 'Rnasel'],
               texts('cl158 · H3K27me3 · CAS · vs the other four clones', 3, 'chr1', 1, ['+2.33 *', '+8.37 ***'], ['1/12', '3/12', '9/12'])),
            dp('d2', 'B', 'cl210', ['Arhgef16', 'Prdm16', 'Ttc34', 'Mmel1'],
               texts('cl210 · H3K27me3 · CAS · vs the other four clones', 2, 'chr4', 1, ['+3.00 **'], ['3/12']))),
        row(dp('d3', 'C', 'cl117', ['Fbln2', 'Wnt7a', 'Chchd4', 'Tmem43', 'Slc6a6'],
               texts('cl117 · H3K27me3 · 129S1 · vs the other four clones', 3, 'chr6', 0.909, ['+1.01 *', '+10.73 ***'], ['6/12', '1/12'])),
            dp('d4', 'D', 'cl326', ['Bms1', 'Ret', 'Zfp248', 'Zfp9', 'Csgalnact2'],
               texts('cl326 · H3K27me3 · 129S1 · vs the other four clones', 4, 'chr6', 1, ['+5.54 **'], ['1/13', '7/13']))));
      return b;
    })(),
    // Figure 8: the genome-wide rules as laid out by the user (NEW_FILES/Figure_8.template.json, from the "Genome-wide" figure)
    fig8: () => builtin('fig8', 'Figure 8') || baseBoard('Figure 8'),
    rules: () => {                                   // genome-wide promoter rules, ectopic sites; 180 mm, three rows
      const b = baseBoard('Promoter rules (ectopic sites)');
      const pn = (id, type, label, w, extra) => Object.assign(add(b, mk(id, type, label, Object.assign(opts(type), extra || {}))), { w });
      b.root = col(
        row(pn('r1', 'competence', 'A', 1.05), pn('r2', 'responsiveness', 'B', 1.05), pn('r3', 'responsiveness', 'C', 0.8, { view: 'rank' })),
        row(pn('r4', 'ladder', 'D', 1.75), pn('r5', 'ladder', 'E', 0.85, { view: 'rank', height: 300 })),
        row(pn('r6', 'insulation', 'F', 1), pn('r7', 'insulation', 'G', 1.05, { view: 'contact' }), pn('r8', 'genepos', 'H', 1.25)));
      return b;
    },
    sortseq: () => {                                 // the integration screens: shape, strength, promoter, position
      const b = baseBoard('Sort-seq integrations');
      const pn = (id, type, label, w, extra) => Object.assign(add(b, mk(id, type, label, Object.assign(opts(type), extra || {}))), { w });
      b.root = col(
        row(pn('s1', 'nonlinearity', 'A', 1.15), pn('s2', 'nonlinearity', 'B', 1, { screens: ['HP2715'], inset: 'none' }),
            pn('s3', 'ssstrength', 'C', 1)),
        row(pn('s4', 'promoters', 'D', 1), pn('s5', 'promoters', 'E', 1, { view: 'ratio' }), pn('s6', 'ssorient', 'F', 1)),
        row(pn('s7', 'ssmap', 'G', 1.6), pn('s8', 'sschrom', 'H', 1)));
      return b;
    },
    // RCMC virtual 4C from the Nanog promoter (RCMC Virtual 4C Viewer v2 exports, 19 Oct 2026; rcmc.js): the DMSO and IAA tracks, the
    // response against DMSO contacts, IAA contacts and the differential 4C, the comparison of the sets, and the 3D view
    rcmc: () => {
      const b = baseBoard('RCMC virtual 4C');
      const pn = (id, type, label, w, extra) => Object.assign(add(b, mk(id, type, label, Object.assign(opts(type), extra || {}))), { w });
      b.root = col(
        row(pn('r1', 'rcmctracks', 'A', 1, { profMax: 6.24, dmodMax: 31.7, profHeight: 90, oeHeight: 80, diffHeight: 80, dmodHeight: 100 })),
        row(pn('r2', 'rcmcdose', 'B', 1, { x: 'c:DMSO' }), pn('r3', 'rcmcdose', 'C', 1, { x: 'c:IAA' }), pn('r4', 'rcmcdose', 'D', 1, { x: 'd4:DMSO:IAA' })),
        row(pn('r5', 'rcmccmp', 'E', 1.55), pn('r6', 'rcmc3d', 'F', 1, { height: 300 })));
      return b;
    },
    blank: () => baseBoard('New figure'),
  };

  // Figure 3's panel D (id D2) was left blank in the saved layout: it takes the integration histograms of
  // mv20260908_(Figure3D)_integration_histograms.Rmd, stacked, in the blank's height. Returns the figure.
  function fillFig3D(f) {
    const p = f && f.panels && f.panels.D2;
    if (p && p.type === 'blank' && window.HOP && window.HOP.hist)
      f.panels.D2 = Object.assign(mk('D2', 'hophist', p.label || 'D', Object.assign(opts('hophist'), { height: Math.round((+(p.opts || {}).heightMM || 54) * MM) })), { style: {} });
    return f;
  }

  // v2 board (columns) -> Figure 6 (then called Figure 3) in the new layout, keeping the user's panel settings
  function migrateV2(old) {
    const b = baseBoard('Figure 6');
    ['widthMM', 'font', 'scope', 'wtColor', 'delColor'].forEach(k => { if (old[k] != null) b[k] = old[k]; });
    if (old.geneColors) b.geneColors = Object.assign({}, b.geneColors, old.geneColors);
    old.panels.forEach(p => { b.panels[p.id] = { id: p.id, type: p.type, label: p.label || '', opts: Object.assign({}, p.opts), style: {}, texts: {} }; });
    b.root = L.fromColumns(old.panels, old.cols || 2, old.widths);
    b.hidden = old.panels.filter(p => p.hidden).map(p => p.id);
    ['F1', 'F2'].forEach((id, i) => { if (!b.panels[id]) { b.panels[id] = mk(id, 'protein', i ? '' : 'F', Object.assign(opts('protein'), i ? { dataset: 'HP2396_GFP' } : {})); b.hidden.push(id); } });
    Object.values(b.panels).forEach(p => { if (p.type === 'B' && p.opts.split == null) p.opts.split = 0.7; if (p.type === 'B' && p.opts.title === 'Nanog expression') delete p.opts.title; });
    return b;
  }

  // From 27 Sep 2026 the padj switch (board.scope) applies to every panel. Before, only the panels of Figure 6 (then Figure 3: B, C and D) read it, so
  // a figure without them could carry 'genome' with no visible effect. Once per figure: such a figure goes to 'locus', so it looks
  // as it did; a figure with those panels keeps its setting.
  const SCOPE_BEFORE = ['B', 'box', 'locus'];
  function padjAll(f) {
    if (!f || f.padjAll) return f;
    if (f.scope === 'genome' && !Object.values(f.panels || {}).some(p => SCOPE_BEFORE.includes(p.type))) f.scope = 'locus';
    f.padjAll = true;
    return f;
  }
  function loadState() {
    try {
      const s = JSON.parse(localStorage.getItem(STORE) || 'null');
      if (s && s.figs && s.figs.length) {
        if (!s.damAdded && window.DAM && window.DAM.ok) { const f = TEMPLATES.dam(); f.id = figId(); s.figs.push(f); s.damAdded = true; }
        if (!s.ssAdded && window.SSP && window.SSP.ok) { const f = TEMPLATES.sortseq(); f.id = figId(); s.figs.push(f); s.ssAdded = true; }
        if (!s.fig1 && window.NLE_BUILTIN && window.NLE_BUILTIN.fig1) {   // once (10 Nov 2026): Figure 1 (the ported drawing) goes in first, and opens
          const f1 = TEMPLATES.fig1(); f1.id = figId(); s.figs.unshift(f1); s.cur = f1.id; s.fig1 = true;
        }
        if (!s.fig1new && window.FIG1 && window.FIG1.ok && window.GATEHIST && window.NLE_BUILTIN && window.NLE_BUILTIN.fig1) {   // once (11 Nov 2026): "Figure 1 (new)" goes in after Figure 1, and opens; Figure 1 stays as it is
          const f = TEMPLATES.fig1new(); f.id = figId();
          const i1 = s.figs.findIndex(x => x.name === 'Figure 1'); s.figs.splice(i1 >= 0 ? i1 + 1 : 0, 0, f);
          s.cur = f.id; s.fig1new = true;
        }
        if (!s.fig6) {                     // once: "Figure 3" is Figure 6 from 27 Sep 2026 (Figures 2 and 3 are to come)
          s.figs.forEach(f => { if (f.name === 'Figure 3') f.name = 'Figure 6'; });
          s.fig6 = true;
        }
        if (!s.fig23 && window.HOP && window.HOP.ok) {   // once: Figures 2 and 3 (the hopping screens, 27 Sep 2026) go in before Figure 6, and open
          const add23 = ['fig2', 'fig3'].map(t => { const f = TEMPLATES[t](); f.id = figId(); return f; });
          const at = s.figs.findIndex(f => f.name === 'Figure 6');
          s.figs.splice(at < 0 ? 0 : at, 0, ...add23);
          s.cur = add23[0].id; s.fig23 = true;
        }
        if (!s.fig8 && window.NLE_BUILTIN && window.NLE_BUILTIN.fig8) {   // once: Figure 8 (27 Sep 2026) goes in after Figure 7, and opens
          const f8 = TEMPLATES.fig8(); f8.id = figId();
          const i7 = s.figs.findIndex(f => f.name === 'Figure 7'); s.figs.splice(i7 >= 0 ? i7 + 1 : s.figs.length, 0, f8);
          s.cur = f8.id; s.fig8 = true;
        }
        if (!s.fig4 && window.HOP && window.HOP.ok && window.HOP.D.bars) {   // once: Figure 4 (HP2712 by strand, CTCF FACS; 27 Sep 2026) goes in after Figure 3, and opens
          const f4 = TEMPLATES.fig4(); f4.id = figId();
          const i3 = s.figs.findIndex(f => f.name === 'Figure 3'), i6 = s.figs.findIndex(f => f.name === 'Figure 6');
          s.figs.splice(i3 >= 0 ? i3 + 1 : (i6 >= 0 ? i6 : 0), 0, f4);
          s.cur = f4.id; s.fig4 = true;
        }
        if (!s.ratioFig && window.HOP && window.HOP.ok && window.HOP.RATIO) {   // once: the enhancer-ratio figure (4 Oct 2026) goes in at the end, and opens
          const fr = TEMPLATES.ratio(); fr.id = figId(); s.figs.push(fr); s.cur = fr.id; s.ratioFig = true; s.ratioFig2 = true;
        }
        if (!s.ratioFig2 && window.HOP && window.HOP.ok && window.HOP.RATIO) {  // once: the reworked enhancer-ratio figure (5 Oct 2026) replaces the first one, and opens
          const i = s.figs.findIndex(f => f.name === 'Enhancer ratio'), fr = TEMPLATES.ratio();
          if (i >= 0) { fr.id = s.figs[i].id; s.figs[i] = fr; } else { fr.id = figId(); s.figs.push(fr); }
          s.cur = fr.id; s.ratioFig2 = true;
        }
        if (!s.rcmcFig && window.RCMC && window.RCMC.ok) {   // once: the RCMC virtual 4C figure (19 Oct 2026) goes in at the end, and opens
          const fr = TEMPLATES.rcmc(); fr.id = figId(); s.figs.push(fr); s.cur = fr.id; s.rcmcFig = true;
        }
        if (!s.wtLabel) {   // once (5 Nov 2026): a "WT" retyped in panels B and C (e.g. "near-WT") becomes the figure's name for the group, which those panels make room for
          s.figs.forEach(f => {
            const ps = Object.values(f.panels || {}).filter(p => (p.type === 'B' || p.type === 'box') && p.texts);
            const isWT = ([k, v]) => /^WT#\d+$/.test(k) && v && typeof v.t === 'string' && v.t.trim() && v.t.trim() !== 'WT';
            const tv = [].concat(...ps.map(p => Object.entries(p.texts).filter(isWT).map(([, v]) => v.t.trim())));
            if (!tv.length || (f.groupLabels && f.groupLabels.WT) || !tv.every(t => t === tv[0])) return;
            f.groupLabels = Object.assign({}, f.groupLabels || {}, { WT: tv[0] });
            ps.forEach(p => Object.entries(p.texts).filter(isWT).forEach(([k]) => delete p.texts[k]));
          });
          s.wtLabel = true;
        }
        if (!s.fig6new && window.NLE_BUILTIN && window.NLE_BUILTIN.fig6new) {   // once (5 Nov 2026): "Figure 6 (new layout)" goes in after Figure 6, and opens; Figure 6 stays as it is
          const f = TEMPLATES.fig6new(); f.id = figId();
          const i6 = s.figs.findIndex(x => x.name === 'Figure 6'); s.figs.splice(i6 >= 0 ? i6 + 1 : s.figs.length, 0, f);
          s.cur = f.id; s.fig6new = true;
        }
        if (!s.figS8 && window.FACS && window.FACS.ok) {   // once: Supplementary Figure S8 (gating of the FACS sorts, 4 Nov 2026) goes in at the end, and opens
          const f = TEMPLATES.figS8(); f.id = figId(); s.figs.push(f); s.cur = f.id; s.figS8 = true;
        }
        if (!s.fig3d && window.HOP && window.HOP.hist) {  // once: a stored Figure 3 whose panel D is still blank gets the histograms (27 Sep 2026)
          s.figs.forEach(f => { if (f.name === 'Figure 3') fillFig3D(f); });
          s.fig3d = true;
        }
        if (!s.v4) {                       // once: drop the old default 3B title (a title the user typed stays)
          s.figs.forEach(f => Object.values(f.panels || {}).forEach(p => { if (p.type === 'B' && p.opts && p.opts.title === 'Nanog expression') delete p.opts.title; }));
          s.v4 = true;
        }
        s.figs.forEach(padjAll);
        return s;
      }
    } catch (e) { /* ignore */ }
    const figs = [];
    try { const v2 = JSON.parse(localStorage.getItem('nanog-explorer-v2') || 'null'); if (v2 && v2.board && Array.isArray(v2.board.panels)) figs.push(migrateV2(v2.board)); } catch (e) { /* ignore */ }
    if (!figs.length) figs.push(TEMPLATES.fig6());
    if (window.NLE_BUILTIN && window.NLE_BUILTIN.fig6new) figs.push(TEMPLATES.fig6new());
    if (window.HOP && window.HOP.ok) figs.unshift(TEMPLATES.fig2(), TEMPLATES.fig3(), TEMPLATES.fig4());
    if (window.NLE_BUILTIN && window.NLE_BUILTIN.fig1) { const f1n = window.FIG1 && window.FIG1.ok && window.GATEHIST ? TEMPLATES.fig1new() : null; if (f1n) figs.unshift(f1n); figs.unshift(TEMPLATES.fig1()); }
    figs.push(TEMPLATES.ep(), TEMPLATES.gw(), TEMPLATES.dam(), TEMPLATES.fig7(), TEMPLATES.fig8(), TEMPLATES.sortseq());
    if (window.HOP && window.HOP.ok && window.HOP.RATIO) figs.push(TEMPLATES.ratio());
    if (window.RCMC && window.RCMC.ok) figs.push(TEMPLATES.rcmc());
    if (window.FACS && window.FACS.ok) figs.push(TEMPLATES.figS8());
    figs.forEach((f, i) => f.id = 'f' + i);
    return { figs, cur: 'f0', fig1: !!(window.NLE_BUILTIN && window.NLE_BUILTIN.fig1), fig1new: true, figS8: !!(window.FACS && window.FACS.ok), wtLabel: true, fig6new: !!(window.NLE_BUILTIN && window.NLE_BUILTIN.fig6new), damAdded: true, ssAdded: true, v4: true, fig6: true, fig23: !!(window.HOP && window.HOP.ok), fig3d: !!(window.HOP && window.HOP.hist), fig4: !!(window.HOP && window.HOP.ok), fig8: true, ratioFig: !!(window.HOP && window.HOP.RATIO), rcmcFig: !!(window.RCMC && window.RCMC.ok), ratioFig2: !!(window.HOP && window.HOP.RATIO) };
  }
  const CATS = new Map();                                            // legend labels of each scatter panel, for the trend-line switches
  let ST = loadState(), SELECTED = null, DRAG = null, EDIT = null, MOVED_AT = 0;
  let OVERRIDE = null;                                   // a board composed off to the side (saved.js), instead of the open figure
  const board = () => OVERRIDE || ST.figs.find(f => f.id === ST.cur) || ST.figs[0];
  function withBoard(b, fn) { const prev = OVERRIDE; OVERRIDE = b; try { return fn(); } finally { OVERRIDE = prev; } }
  const saveState = () => { try { localStorage.setItem(STORE, JSON.stringify(ST)); } catch (e) { /* storage unavailable */ } };
  function commit() { saveState(); renderBoard(); }
  N.board = board;

  // ------------------------------------------------------------------ panel types
  const dsColour = k => ({ HP2396: '#2b6cb0', HP2396_GFP: '#1b9e77', HP2715: '#b7791f' })[k] || board().geneColors[k] || '#222222';
  const needEP = (W, pal, f) => P.emptyPanel(W, 80, pal, f, 'ep_data.js not loaded: knit EP_rules_DESeq2.Rmd');
  const gwOk = () => !!(window.GW && window.GW.ok);
  const needGW = ctx => P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'ep_data.js has no promoter features: knit EP_rules_DESeq2.Rmd');
  const ssOk = () => !!(window.SSP && window.SSP.ok);
  const needSS = ctx => P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'ss_data.js not loaded: run sortseq_panels.R');
  const hopOk = () => !!(window.HOP && window.HOP.ok && window.HOP.strand);
  const needHOP = ctx => P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'hop_data.js not loaded: run fig23_export.R');
  const TYPES = {
    B: { name: 'Nanog expression (TPM + allele-specific)', render: (o, ctx) => {
      if (!o.withBox) return P.tpmBars(o, ctx);
      const W = ctx.width, wl = W * Math.min(0.9, Math.max(0.3, o.split || 0.7)), wr = W - wl;
      const left = P.tpmBars(o, Object.assign({}, ctx, { width: wl }));
      const stat = {}; ['sigMode', 'nsText', 'lfcMode', 'lfcShort', 'statLayout', 'boxStatPos', 'starColor', 'starAlpha', 'starSize', 'starHalo', 'sigBold', 'xLabelRot'].forEach(k => { if (o[k] != null) stat[k] = o[k]; });
      if (stat.boxStatPos) { stat.statPos = stat.boxStatPos; delete stat.boxStatPos; }
      // the box: its plot area lines up with the bars' axis (top to baseline), or is o.boxHeight px high above that baseline ("free": the old layout, from the panel top);
      // o.boxOpts = a look copied from another box panel (Settings > "Copy the look of a box panel")
      const pl = left.__plot, lh = +left.getAttribute('height'), bh = +o.boxHeight > 0 ? +o.boxHeight : null, aligned = o.boxAlign !== 'free' && pl;
      const geo = aligned ? { alignTop: pl.bottom - (bh || (pl.bottom - pl.top)), alignBottom: pl.bottom, totalHeight: lh } : { cellHeight: bh || lh - ctx.font * 4.3 };
      const right = P.aseBoxes(Object.assign({ genes: [o.gene || 'Nanog'], ncol: 1, label: '', showStats: true, alwaysLfc: true, style: o.style }, geo, o.boxOpts || {}, stat),
        Object.assign({}, ctx, { width: wr }));
      const H = Math.max(+left.getAttribute('height'), +right.getAttribute('height'));
      const root = P.S('svg', { xmlns: 'http://www.w3.org/2000/svg', viewBox: `0 0 ${W} ${H}`, width: W, height: H, 'font-family': ctx.pal.font });
      left.setAttribute('x', 0); right.setAttribute('x', wl); root.append(left, right); return root;
    } },
    blank: { name: 'Empty space (placeholder)', render: (o, ctx) => P.blankPanel(o, ctx) },
    art: { name: 'Artwork (imported drawing, shown as it is)', render: (o, ctx) => window.ART ? window.ART.panel(o, ctx) : P.emptyPanel(ctx.width, 60, ctx.pal, ctx.font, 'art.js not loaded') },
    box: { name: 'Allele-specific boxplots', render: (o, ctx) => P.aseBoxes(o, ctx) },
    locus: { name: 'Locus tracks', render: (o, ctx) => P.locusTracks(o, ctx) },
    f_pos: { name: 'Two readouts along the locus', render: (o, ctx) => P.pairAlong(o, ctx) },
    f_scatter: { name: 'Correlation of two readouts', render: (o, ctx) => P.pairScatter(o, ctx) },
    heatmap: { name: 'Locus heatmap', render: (o, ctx) => P.heatmap(o, ctx) },
    distance: { name: 'Effect vs distance (locus genes)', render: (o, ctx) => P.distance(o, ctx) },
    protein: { name: 'Protein vs mRNA (sort-seq), or mRNA vs mRNA', render: (o, ctx) => EP.proteinSpec ? P.scatterPanel(o, ctx, EP.proteinSpec(o, ctx)) : needEP(ctx.width, ctx.pal, ctx.font) },
    afit: { name: 'Autofluorescence of the GFP sort-seq, fitted to the RNA-seq', render: (o, ctx) => window.AFIT && window.AFIT.ok ? P.scatterPanel(o, ctx, window.AFIT.spec(o, ctx)) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'af_fit.js not loaded') },
    dose: { name: 'Response vs distance/contact (RNA-seq)', render: (o, ctx) => EP.ok ? P.scatterPanel(o, ctx, EP.doseSpec(Object.assign({}, o, { source: 'rna' }), ctx.pal, dsColour)) : needEP(ctx.width, ctx.pal, ctx.font) },
    sortseq: { name: 'Response vs distance/contact (sort-seq)', render: (o, ctx) => EP.ok ? P.scatterPanel(o, ctx, EP.doseSpec(Object.assign({}, o, { source: 'sortseq' }), ctx.pal, dsColour)) : needEP(ctx.width, ctx.pal, ctx.font) },
    pairs: { name: 'Genes near every site (genome-wide)', render: (o, ctx) => EP.ok ? P.scatterPanel(o, ctx, EP.pairsSpec(o, ctx.pal)) : needEP(ctx.width, ctx.pal, ctx.font) },
    baseline: { name: 'Baseline expression vs effect', render: (o, ctx) => EP.ok ? P.scatterPanel(o, ctx, EP.baselineSpec(o, ctx.pal)) : needEP(ctx.width, ctx.pal, ctx.font) },
    addmult: { name: 'Second −5SE: additive or multiplicative', render: (o, ctx) => EP.ok ? P.scatterPanel(o, ctx, EP.addMultSpec(o, ctx.pal)) : needEP(ctx.width, ctx.pal, ctx.font) },
    damlocus: { name: 'pA-DamID locus (micro-C, domainogram, tracks, RNA-seq)', render: (o, ctx) => window.DAM && window.DAM.ok ? window.DAM.panel(o, ctx) :
      P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'padamid_data.js not loaded: knit padamid/pADamID_panels.Rmd') },
    competence: { name: 'Promoter class and response (genome-wide)', render: (o, ctx) => gwOk() ? window.GW.competence(o, ctx) : needGW(ctx) },
    responsiveness: { name: 'TPM added vs contact, relative to Nanog (genome-wide)', render: (o, ctx) => gwOk() ? window.GW.responsiveness(o, ctx) : needGW(ctx) },
    ladder2: { name: 'Distance vs 3D contact of responding genes, per site (genome-wide)', render: (o, ctx) => gwOk() ? window.GW.ladder2(o, ctx) : needGW(ctx) },
    ladder: { name: 'Responses by distance rank, per site (genome-wide)', render: (o, ctx) => gwOk() ? window.GW.ladder(o, ctx) : needGW(ctx) },
    insulation: { name: 'CTCF sites between site and promoter (genome-wide)', render: (o, ctx) => gwOk() ? window.GW.insulation(o, ctx) : needGW(ctx) },
    genepos: { name: 'Site position relative to the gene (genome-wide)', render: (o, ctx) => gwOk() ? window.GW.genepos(o, ctx) : needGW(ctx) },
    nonlinearity: { name: 'Hill exponent against the published one (sort-seq)', render: (o, ctx) => ssOk() ? window.SSP.nonlinearity(o, ctx) : needSS(ctx) },
    ssstrength: { name: 'Strong and weak enhancer, rescaled (sort-seq)', render: (o, ctx) => ssOk() ? window.SSP.strength(o, ctx) : needSS(ctx) },
    promoters: { name: 'One enhancer, two promoters (sort-seq)', render: (o, ctx) => ssOk() ? window.SSP.promoters(o, ctx) : needSS(ctx) },
    ssmap: { name: 'Residual along the locus, insulation and CTCF (sort-seq)', render: (o, ctx) => ssOk() ? window.SSP.map(o, ctx) : needSS(ctx) },
    sschrom: { name: 'Landing-site chromatin at matched contact (sort-seq)', render: (o, ctx) => ssOk() ? window.SSP.chromatin(o, ctx) : needSS(ctx) },
    ssorient: { name: 'Enhancer orientation (sort-seq)', render: (o, ctx) => ssOk() ? window.SSP.orientation(o, ctx) : needSS(ctx) },
    hoplocus: { name: 'Hopping screen along the locus (integrations, interpolation, CTCF, ChIP)', render: (o, ctx) => hopOk() ? window.HOP.locus(o, ctx) : needHOP(ctx) },
    hopstrand: { name: 'Hopping screen: plus- against minus-strand integrations', render: (o, ctx) => hopOk() ? window.HOP.strand(o, ctx) : needHOP(ctx) },
    hopitr: { name: 'Hopping screen: score from the 5′ ITR against the 3′ ITR (library reproducibility)', render: (o, ctx) => hopOk() && window.HOP.itr ? window.HOP.itr(o, ctx) : needHOP(ctx) },
    hopcorr: { name: 'Hopping screens: one against another (binned medians)', render: (o, ctx) => hopOk() ? window.HOP.corr(o, ctx) : needHOP(ctx) },
    hopalong: { name: 'Hopping screens: binned medians along the locus', render: (o, ctx) => hopOk() ? window.HOP.along(o, ctx) : needHOP(ctx) },
    hopfacs: { name: 'FACS bar chart (Figure 3A inserts, Figure 4 CTCF-site constructs)', render: (o, ctx) => hopOk() ? window.HOP.facs(o, ctx) : needHOP(ctx) },
    hopcass: { name: 'The −5SE cassette: map of the locus and the RMCE building blocks', render: (o, ctx) => hopOk() ? window.HOP.cassPanel(o, ctx) : needHOP(ctx) },
    hopratio: { name: 'Enhancer ratio along the locus: is A a constant multiple of B? (hopping screens)', render: (o, ctx) => hopOk() && window.HOP.RATIO ? window.HOP.RATIO.panel(o, ctx) : needHOP(ctx) },
    rnagene: { name: 'Any gene: control clones against the clone(s) of interest (RNA-seq bars)', render: (o, ctx) => window.RNAG ? window.RNAG.panel(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'rna_gene.js not loaded') },
    hophist: { name: 'Sorted fluorescence per integration: histograms (Figure 3D)', render: (o, ctx) => hopOk() && window.HOP.hist ? window.HOP.hist(o, ctx) : needHOP(ctx) },
    facs: { name: 'FACS gating of the sorts (Supplementary Figure S8)', render: (o, ctx) => window.FACS && window.FACS.ok ? window.FACS.panel(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'facs_data.js is not loaded: run facs_export.R') },
    rcmctracks: { name: 'RCMC virtual 4C from the Nanog promoter: DMSO and IAA profiles, O/E, log2 ratio, differential 4C', render: (o, ctx) => rcmcOk() ? window.RCMC.tracksPanel(o, ctx) : needRCMC(ctx) },
    rcmcderiv: { name: 'How the differential 4C is made: control contacts ÷ RAD21-depleted O/E', render: (o, ctx) => rcmcOk() ? window.RCMC.derivPanel(o, ctx) : needRCMC(ctx) },
    rcmcdose: { name: 'Response vs virtual 4C: RCMC and Micro-C (sort-seq integrations or bins)', render: (o, ctx) => { if (!rcmcOk()) return needRCMC(ctx); const sp = window.RCMC.doseSpec(o, ctx.pal); return window.RCMC.colorbar(P.scatterPanel(o, ctx, sp), o, ctx, sp); } },
    rcmcac: { name: 'ChIP-seq against the virtual 4C, bin by bin (what acetylation explains, and what it does not)', render: (o, ctx) => rcmcOk() ? window.RCMC.acPanel(o, ctx) : needRCMC(ctx) },
    rcmccmp: { name: 'Which RCMC set explains the response best? (DMSO vs IAA and others, block bootstrap)', render: (o, ctx) => rcmcOk() ? window.RCMC.cmpPanel(o, ctx) : needRCMC(ctx) },
    rcmc3d: { name: 'Response against two RCMC quantities, in 3D', render: (o, ctx) => rcmcOk() ? window.RCMC.panel3d(o, ctx) : needRCMC(ctx) },
    locusmap: { name: 'The Nanog TAD: Micro-C or RCMC contact map, genes and ChIP-seq tracks (Figure 1A)', render: (o, ctx) => window.FIG1 && window.FIG1.ok ? window.FIG1.locusmap(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'fig1_data.js is not loaded: run tools/fig1_export.py') },
    readcov: { name: 'RNA-seq read coverage at a gene: locus, promoter zoom, spliced-read evidence (Supplementary Figure S5, Prdm16 in cl210)', render: (o, ctx) => window.RCOV && window.RCOV.ok ? window.RCOV.panel(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'prdm16_data.js is not loaded: run prdm16_export.R') },
    intmap: { name: 'Where the integrations landed, against a virtual 4C (Figure 1E)', render: (o, ctx) => window.FIG1 && window.FIG1.ok ? window.FIG1.intmap(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'fig1_data.js is not loaded: run tools/fig1_export.py') },
    gatehist: { name: 'Sorting gates of single integrations: histograms (Figure 1F)', render: (o, ctx) => window.GATEHIST ? window.GATEHIST.panel(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'gate_data.js is not loaded: run gate_shares_export.R') },
    gfprange: { name: 'Dynamic range of the GFP reporter: RNA-seq and sort-seq at each floor', render: (o, ctx) => window.GFPR && window.GFPR.ok ? window.GFPR.panel(o, ctx) : P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'gfp_range.js is not loaded') },
  };
  function rcmcOk() { return !!(window.RCMC && window.RCMC.ok); }
  function needRCMC(ctx) { return P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'rcmc_data.js is not loaded'); }

  const paperPal = () => Object.assign({}, N.PAPER, { font: board().fontFamily || N.PAPER.font });
  function renderPanel(p, interactive, W) {
    const b = board(), pal = paperPal();
    // where the panel's contents start (the letter stays put): > 0 moves them right; < 0 (17 Nov 2026) lets them start left of the panel's box, by at most
    // 0.4 of its width or 120 px, into the gap or page margin beside it (the panel draws wider and is shifted left; the letter keeps its place)
    const padL = Math.max(-Math.min(W * 0.4, 120), Math.min(W * 0.4, +((p.style || {}).padLeft) || 0));
    // padTop > 0 pushes the contents down; < 0 pulls them up into the row the panel letter sits in (at most that row's height, so nothing is cut off)
    const letterRow = ((p.style || {}).letterPt ? (p.style || {}).letterPt * PT : b.font * PT * 1.55) * 1.42;
    const padT = p.label ? Math.max(-letterRow, Math.min(200, +((p.style || {}).padTop) || 0)) : Math.max(0, Math.min(200, +((p.style || {}).padTop) || 0));
    W -= padL;                                                        // a negative padL makes the contents wider
    const ctx = N.makeCtx({ width: W, pal, font: b.font * PT,
      onClone: interactive ? (cl => { N.setHighlight(N.getHighlight() === cl ? null : cl); renderBoard(); }) : null });
    ctx.compactY = (b.yMargin || 'fit') === 'fit'; ctx.interactive = !!interactive;
    ctx.chipColor = k => (b.chipColors && b.chipColors[k]) || ({ CTCF: '#1f2f8f', RAD21: '#d7261e' })[k] || '#555555';
    const o = Object.assign({ label: p.label, style: p.style }, p.opts);
    const T = TYPES[p.type];
    let svg;
    try { svg = T ? P.compact(T.render, o, ctx) : P.emptyPanel(W, 60, pal, ctx.font, 'Unknown panel type'); }
    catch (err) { console.error(err); svg = P.emptyPanel(W, 60, pal, ctx.font, 'Could not draw this panel: ' + err.message); }
    if (padL > 0 || padT) { inset(svg, Math.max(0, padL), padT, W + Math.max(0, padL)); svg.__padX = Math.max(0, padL); svg.__padY = padT; }
    if (padL < 0) {                                                   // the letter moves right by as much as the panel reaches out on the left
      const out = -padL; svg.__outL = out; svg.__padX = (svg.__padX || 0) - out;
      Array.from(svg.childNodes).filter(n => n.nodeType === 1 && n.__label).forEach(n => { const g = P.S('g', { transform: `translate(${out.toFixed(2)},0)` }); svg.insertBefore(g, n); g.appendChild(n); g.__label = true; });
    }
    applyTexts(svg, p, interactive);
    supify(svg);
    if (svg.__cats) CATS.set(p.id, svg.__cats);
    return svg;
  }
  // Everything the panel drew moves right by padX and down by padY, except its letter; the panel keeps its full
  // width and grows by padY, so nothing is pushed off the edge.
  function inset(svg, padX, padY, full) {
    const kids = Array.from(svg.childNodes).filter(n => n.nodeType === 1 && !n.__label);
    if (!kids.length) return svg;
    const g = P.S('g', { transform: `translate(${padX.toFixed(2)},${padY.toFixed(2)})` });
    kids.forEach(k => g.appendChild(k));
    svg.appendChild(g);
    const h = (+svg.getAttribute('height') || 0) + padY;
    svg.setAttribute('width', full); svg.setAttribute('height', h); svg.setAttribute('viewBox', `0 0 ${full} ${h}`);
    if (svg.__regions) svg.__regions = svg.__regions.map(r => Object.assign({}, r,
      { y0: (r.y0 || 0) + padY, y1: (r.y1 == null ? h : r.y1 + padY) },
      r.x0 == null && r.x1 == null ? {} : { x0: (r.x0 || 0) + padX, x1: (r.x1 == null ? full - padX : r.x1) + padX }));
    return svg;
  }
  // Unicode superscripts (10⁻³) → ordinary digits in a raised, smaller run. The superscript minus is missing from Arial and
  // Helvetica, so the browser borrowed it from another font while Illustrator could not; drawn this way both use the figure font
  // and look the same. The shift is a dy (Illustrator ignores baseline-shift) and the next run shifts back.
  const SUP = { '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9', '⁻': '−', '⁺': '+' };
  const SUP_RE = /[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]/;
  function supify(svg) {
    $$('text, tspan', svg).forEach(t => {
      if (t.children.length || !SUP_RE.test(t.textContent)) return;
      const fs = drawnSize(t, 10), str = t.textContent, runs = [];
      for (const ch of str) { const sup = ch in SUP, last = runs[runs.length - 1];
        if (last && last.sup === sup) last.t += sup ? SUP[ch] : ch; else runs.push({ sup, t: sup ? SUP[ch] : ch }); }
      t.textContent = '';
      const up = +(0.38 * fs).toFixed(3); let raised = false;
      runs.forEach(r => {
        const dy = r.sup && !raised ? -up : !r.sup && raised ? up : 0;
        P.S('tspan', { dy: dy || null, 'font-size': r.sup ? +(fs * 0.7).toFixed(3) : null }, t).textContent = r.t;
        raised = r.sup;
      });
    });
  }

  // ------------------------------------------------------------------ editable text
  // Each <text> is keyed by its original content and occurrence within the panel; overrides survive re-rendering.
  // An override can hold: t (new wording: "\n" starts a line, <i> <b> <sup> <sub> style part of it), size (× the drawn
  // size), bold, italic, color, anchor (start | middle | end), rot (degrees, on top of any rotation it has), lh (line
  // spacing, × the size), lines (where extra lines go: below | above | centre), dx / dy (px), hide.
  function drawnSize(t, fallback) {                                  // font-size before any override: its own, else inherited
    for (let a = t; a && a.getAttribute; a = a.parentNode) { const v = parseFloat(a.getAttribute('font-size')); if (v > 0) return v; }
    return fallback;
  }
  const r3 = v => Math.round(v * 1000) / 1000;
  const MARK = /<(\/?)(i|b|sup|sub)>/g;
  // Flat <tspan>s, one run per style: the first run of a line gets x and the line's dy, so every line is anchored on its own.
  // Sub- and superscripts shift by dy (Illustrator ignores baseline-shift) and the next run shifts back.
  function richText(t, str, fs, ov) {
    const lines = String(str).split('\n'), lh = (ov.lh || 1.2) * fs, x = t.getAttribute('x') || 0;
    MARK.lastIndex = 0;
    if (lines.length === 1 && !MARK.test(str)) { t.textContent = str; return; }        // plain text stays plain
    const first = ov.lines === 'above' ? -(lines.length - 1) * lh : ov.lines === 'centre' ? -(lines.length - 1) * lh / 2 : 0;
    t.textContent = '';
    let off = 0;                                                     // baseline offset of the previous run
    lines.forEach((line, i) => {
      const runs = [], on = { i: 0, b: 0, sup: 0, sub: 0 };
      let last = 0, m;
      MARK.lastIndex = 0;
      while ((m = MARK.exec(line))) {
        if (m.index > last) runs.push(Object.assign({ s: line.slice(last, m.index) }, on));
        on[m[2]] = Math.max(0, on[m[2]] + (m[1] ? -1 : 1)); last = MARK.lastIndex;
      }
      if (line.length > last) runs.push(Object.assign({ s: line.slice(last) }, on));
      if (!runs.length) runs.push({ s: ' ' });                   // an empty line still takes its room
      runs.forEach((q, j) => {
        const want = q.sup ? -0.38 * fs : q.sub ? 0.22 * fs : 0, dy = (j ? 0 : (i ? lh : first)) + want - off;
        off = want;
        P.S('tspan', { x: j ? null : x, dy: dy ? r3(dy) : null, 'font-size': q.sup || q.sub ? r3(fs * 0.7) : null,
          'font-style': q.i ? 'italic' : null, 'font-weight': q.b ? 700 : null }, t).textContent = q.s;
      });
    });
  }
  // Text edits are keyed by the drawn text, so a number that changes in a label orphans the edit. These labels of the saved figures were typed on the
  // first sort-seq data; on the re-run data the same edit follows the new numbers. Only keys listed here carry over: dead edits elsewhere must stay dead.
  // The Old data still match their keys exactly, and an edit made on the new text wins over this.
  const CARRY_TEXTS = ['+ (41 integrations in Nanog locus)#1', '− (38 integrations in Nanog locus)#1', 'Pearson r = 0.91#1', 'Spearman ρ = 0.83#1',
    'ρ = 0.81, ρ | distance = -0.05, n = 416#1', 'ρ = 0.82, ρ | distance = 0.29, n = 416#1', 'ρ = 0.87, ρ | distance = 0.55, n = 416#1'];
  const NUM_RE = /-?\d+(?:\.\d+)?/g, numSkeleton = s => String(s).replace(NUM_RE, '#');
  function carriedText(p, orig, n) {
    for (const k of CARRY_TEXTS) {
      const src = (p.texts || {})[k], i = k.lastIndexOf('#');
      if (!src || +k.slice(i + 1) !== n || numSkeleton(k.slice(0, i)) !== numSkeleton(orig)) continue;
      const from = k.slice(0, i).match(NUM_RE) || [], to = String(orig).match(NUM_RE) || [], map = {};
      from.forEach((v, j) => { map[v] = to[j]; });
      const out = Object.assign({}, src);
      if (out.t != null) out.t = String(out.t).replace(NUM_RE, v => (v in map ? map[v] : v));
      return out;
    }
    return null;
  }
  function applyTexts(svg, p, interactive) {
    const seen = {}, fb = board().font * PT;
    $$('text', svg).forEach(t => {
      const orig = t.textContent, n = seen[orig] = (seen[orig] || 0) + 1, key = orig + '#' + n;
      t.__key = key; t.__orig = orig; t.__fs0 = drawnSize(t, fb);
      t.__anchor0 = t.getAttribute('text-anchor') || 'start';
      t.__bold0 = parseFloat(t.getAttribute('font-weight')) >= 600 || t.getAttribute('font-weight') === 'bold';
      t.__italic0 = t.getAttribute('font-style') === 'italic';
      let ov = (p.texts || {})[key];
      if (!ov) {
        ov = carriedText(p, orig, n);
        if (ov && interactive) p.texts[key] = ov;   // in the open figure it becomes a normal edit, so that dragging and the text editor work on it
      }
      if (!ov && p.type === 'hopfacs' && window.HOP && window.HOP.barLabelAlias) {      // Figure 5B with the pMV001 bar on top: its name is new text, so it takes the look (size, shift) of the edits on "WT", not their typed text
        const al = window.HOP.barLabelAlias(p.opts || {}), src = al && al[orig] && (p.texts || {})[al[orig] + '#' + n];
        if (src) { ov = Object.assign({}, src); delete ov.t; }
      }
      if (ov) {
        const k = ov.size > 0 ? ov.size : 1, fs = t.__fs0 * k;
        if (k !== 1) {
          t.setAttribute('font-size', r3(fs));
          $$('tspan[font-size]', t).forEach(s => s.setAttribute('font-size', r3(parseFloat(s.getAttribute('font-size')) * k)));   // stars keep their share of the line
        }
        if (ov.bold != null) t.setAttribute('font-weight', ov.bold ? 700 : 400);
        if (ov.italic != null) t.setAttribute('font-style', ov.italic ? 'italic' : 'normal');
        if (ov.color) t.setAttribute('fill', ov.color);
        if (ov.anchor) t.setAttribute('text-anchor', ov.anchor);
        if (ov.t != null) richText(t, ov.t, fs, ov);
        const x = parseFloat(t.getAttribute('x')) || 0, y = parseFloat(t.getAttribute('y')) || 0;
        const tr = [ov.dx || ov.dy ? `translate(${ov.dx || 0} ${ov.dy || 0})` : '', t.getAttribute('transform') || '', ov.rot ? `rotate(${ov.rot} ${x} ${y})` : ''].filter(Boolean).join(' ');
        if (tr) t.setAttribute('transform', tr);
        if (ov.hide) { if (interactive) t.setAttribute('opacity', 0.25); else t.remove(); }
      }
      if (interactive) { t.classList.add('edit-text'); t.__editPanel = p.id; }
    });
  }
  // printed pt per unit of font-size on this text: 1 figure px = 0.75 pt, times any scaling between the text and its
  // panel's outer <svg> (whose units are figure px). Measured against that svg, so the zoom and screen rounding cancel.
  function ptPerUnit(t) {
    let r = t && t.isConnected ? t.ownerSVGElement : null;
    while (r && r.ownerSVGElement) r = r.ownerSVGElement;
    const mr = r && r.getScreenCTM(), mt = mr && t.getScreenCTM();
    if (!mt) return 1 / PT;
    const m = mr.inverse().multiply(mt);
    return Math.sqrt(Math.abs(m.a * m.d - m.b * m.c)) / PT;
  }
  const findText = (pid, key) => $$('#board text.edit-text').find(x => x.__editPanel === pid && x.__key === key);
  const SYMBOLS = [['Δ', 'Delta'], ['−', 'Minus sign'], ['±', 'Plus-minus'], ['×', 'Times'], ['µ', 'Micro'], ['°', 'Degree'], ['ρ', 'rho'], ['≤', 'Less or equal'], ['≥', 'Greater or equal'], ['→', 'Arrow'], ['′', 'Prime (5′, 3′)']];
  function openTextEditor(panelId, key, anchor) {
    const b = board(), p = b.panels[panelId]; if (!p) return;
    let box = $('#text-editor');
    if (!box) { box = document.createElement('div'); box.id = 'text-editor'; box.className = 'text-editor card'; document.body.appendChild(box); }
    EDIT = { panelId, key };
    p.texts = p.texts || {};
    const cur = () => p.texts[key] || {}, ov = () => (p.texts[key] = p.texts[key] || {});
    const orig = key.replace(/#\d+$/, '');
    let fs0 = (anchor && anchor.__fs0) || b.font * PT, unit = ptPerUnit(anchor);          // printed pt at size 1 = fs0 × unit
    const a0 = (anchor && anchor.__anchor0) || 'start', bold0 = !!(anchor && anchor.__bold0), italic0 = !!(anchor && anchor.__italic0);
    const close = () => { box.remove(); EDIT = null; };
    const mkEl = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.textContent = text; return e; };
    const btn = (label, title, fn, cls) => { const x = mkEl('button', 'btn small' + (cls ? ' ' + cls : ''), label); x.type = 'button'; x.title = title; x.setAttribute('aria-label', title);
      x.addEventListener('click', e => { fn(e); commit(); }); return x; };
    const numIn = (value, o, on) => { const x = mkEl('input'); x.type = 'number'; Object.assign(x, o); x.value = value;
      x.addEventListener('change', () => { if (x.value !== '' && Number.isFinite(+x.value)) { on(+x.value); commit(); } }); return x; };
    const lbl = t => mkEl('span', 'lbl', t);
    const row = (...c) => { const r = mkEl('div', 'row'); r.append(...c); return r; };
    box.replaceChildren();

    const head = row(mkEl('b', null, 'Edit text'), btn('Done', 'Close (Esc)', close));
    head.style.justifyContent = 'space-between';
    // wording: several lines, and styles on part of it
    const input = mkEl('textarea');
    input.value = cur().t != null ? cur().t : orig; input.rows = Math.min(6, Math.max(2, input.value.split('\n').length));
    input.spellcheck = false; input.setAttribute('aria-label', 'Text');
    input.addEventListener('input', () => { ov().t = input.value; commitSoon(); });
    input.addEventListener('keydown', e => { if (e.key === 'Escape' || (e.key === 'Enter' && (e.ctrlKey || e.metaKey))) { e.preventDefault(); clearTimeout(pending); commit(); close(); } });
    const put = (a, z) => {                                          // wrap the selection in a … z, or type a over it
      const s = input.selectionStart, e = input.selectionEnd, v = input.value;
      input.value = v.slice(0, s) + a + (z != null ? v.slice(s, e) + z : '') + v.slice(e);
      input.focus(); if (z != null) input.setSelectionRange(s + a.length, e + a.length); else input.setSelectionRange(s + a.length, s + a.length);
      ov().t = input.value;
    };
    const part = row(lbl('Selected part'), btn('I', 'Italic: selected part (<i>…</i>)', () => put('<i>', '</i>')), btn('B', 'Bold: selected part (<b>…</b>)', () => put('<b>', '</b>')),
      btn('x²', 'Superscript: selected part (<sup>…</sup>)', () => put('<sup>', '</sup>')), btn('x₂', 'Subscript: selected part (<sub>…</sub>)', () => put('<sub>', '</sub>')),
      btn('↵', 'Line break at the cursor', () => put('\n')));
    const syms = row(...SYMBOLS.map(([s, t]) => btn(s, 'Insert ' + t, () => put(s), 'sym')));
    // size, shown in printed pt
    const ptNow = () => fs0 * (cur().size || 1) * unit;
    const size = numIn('', { min: 2, max: 72, step: 0.5, title: 'Printed size of this text (pt)' }, v => setPt(v));
    size.setAttribute('aria-label', 'Font size in pt');
    const showSize = () => { size.value = (Math.round(ptNow() * 10) / 10).toString(); };
    const setPt = v => { if (!(v > 0)) return; const k = v / (fs0 * unit); if (Math.abs(k - 1) < 1e-3) delete ov().size; else ov().size = +k.toFixed(4); showSize(); };
    showSize();
    const toggle = (label, title, get0, prop) => { const x = btn(label, title, () => { ov()[prop] = !(cur()[prop] != null ? cur()[prop] : get0); x.setAttribute('aria-pressed', !!ov()[prop]); });
      x.setAttribute('aria-pressed', !!(cur()[prop] != null ? cur()[prop] : get0)); return x; };
    const colr = mkEl('input'); colr.type = 'color'; colr.value = cur().color || '#111111'; colr.title = 'Text colour'; colr.setAttribute('aria-label', 'Text colour');
    colr.addEventListener('input', () => { ov().color = colr.value; commitSoon(); });
    const sizeRow = row(lbl('Size'), size, lbl('pt'), btn('A−', 'Half a point smaller', () => setPt(Math.max(2, Math.floor((ptNow() - 0.001) * 2) / 2))),
      btn('A+', 'Half a point larger', () => setPt(Math.ceil((ptNow() + 0.001) * 2) / 2)),
      lbl('All'), toggle('B', 'Bold: the whole text', bold0, 'bold'), toggle('I', 'Italic: the whole text', italic0, 'italic'), colr);
    // alignment and rotation
    const alignSeg = mkEl('div', 'seg');
    const aNow = () => cur().anchor || a0;
    [['start', 'Left'], ['middle', 'Centre'], ['end', 'Right']].forEach(([v, l]) => {
      const x = mkEl('button', null, l); x.type = 'button'; x.title = 'Align ' + l.toLowerCase() + ' on the text\'s anchor point'; x.setAttribute('aria-pressed', aNow() === v);
      x.addEventListener('click', () => { if (v === a0) delete ov().anchor; else ov().anchor = v; $$('button', alignSeg).forEach(y => y.setAttribute('aria-pressed', y === x)); commit(); });
      alignSeg.appendChild(x);
    });
    const rot = numIn(cur().rot || 0, { min: -180, max: 180, step: 15, title: 'Rotation in degrees, counter-clockwise negative; added to any rotation the text already has' }, v => { if (v) ov().rot = v; else delete ov().rot; });
    rot.setAttribute('aria-label', 'Rotation in degrees');
    const alignRow = row(lbl('Align'), alignSeg, lbl('Rotate'), rot, lbl('°'));
    // lines
    const lh = numIn(cur().lh || 1.2, { min: 0.6, max: 3, step: 0.1, title: 'Distance between lines, as a multiple of the size' }, v => { if (Math.abs(v - 1.2) < 1e-6) delete ov().lh; else ov().lh = v; });
    lh.setAttribute('aria-label', 'Line spacing');
    const grow = mkEl('select'); grow.title = 'Where extra lines go: the first line stays put (below), the last line stays put (above), or the block is centred';
    [['below', 'lines go below'], ['above', 'lines go above'], ['centre', 'centred']].forEach(([v, l]) => { const o = mkEl('option', null, l); o.value = v; grow.appendChild(o); });
    grow.value = cur().lines || 'below'; grow.setAttribute('aria-label', 'Where extra lines go');
    grow.addEventListener('change', () => { if (grow.value === 'below') delete ov().lines; else ov().lines = grow.value; commit(); });
    const linesRow = row(lbl('Line spacing'), lh, grow);
    // position, visibility
    const step = e => (e && e.shiftKey ? 5 : 1);
    const moveRow = row(...[['←', 'Move left', -1, 0], ['→', 'Move right', 1, 0], ['↑', 'Move up', 0, -1], ['↓', 'Move down', 0, 1]].map(([l, t, dx, dy]) =>
      btn(l, t + ' (Shift: 5 px)', e => { ov().dx = (ov().dx || 0) + dx * step(e); ov().dy = (ov().dy || 0) + dy * step(e); })));
    const hide = btn(cur().hide ? 'Show' : 'Hide', 'Hide this text in the export', () => { ov().hide = !ov().hide; hide.textContent = ov().hide ? 'Show' : 'Hide'; });
    const reset = btn('Reset', 'Back to the original', () => { delete p.texts[key]; });
    reset.addEventListener('click', () => openTextEditor(panelId, key, findText(panelId, key)));   // after the commit: fresh controls
    moveRow.append(hide, reset);
    // the same text in the other panels of this figure (e.g. an axis title in each of four panels)
    const others = () => [...new Set($$('#board text.edit-text').filter(x => x.__key === key && x.__editPanel && x.__editPanel !== panelId).map(x => x.__editPanel))];
    const nOther = others().length;
    const copyRow = row();
    if (nOther) copyRow.append(btn(`Copy these edits to ${nOther} other panel${nOther > 1 ? 's' : ''}`, 'Give the same text in the other panels of this figure the same wording, size, style, position and visibility', () => {
      const src = p.texts[key], ids = others();
      ids.forEach(id => { const q = b.panels[id]; if (!q) return; q.texts = q.texts || {}; if (src) q.texts[key] = JSON.parse(JSON.stringify(src)); else delete q.texts[key]; });
      N.toast(`Copied to ${ids.length} panel${ids.length > 1 ? 's' : ''}`);
    }));
    const hint = mkEl('p', 'hint', `Original: “${orig}”. Enter starts a new line; Esc or Ctrl+Enter closes. Select part of the text to make it italic, bold, super- or subscript. ` +
      `Figure font: ${b.font} pt. Edits stick to this piece of text and survive setting changes, unless the original text itself changes.`);
    hint.style.margin = '0';
    box.append(head, input, part, syms, sizeRow, alignRow, linesRow, moveRow);
    if (nOther) box.append(copyRow);
    box.append(hint);
    EDIT.sync = t => { fs0 = t.__fs0 || fs0; unit = ptPerUnit(t); if (document.activeElement !== size) showSize(); };
    const rc = anchor && anchor.isConnected ? anchor.getBoundingClientRect() : { left: 200, top: 200, bottom: 200 };
    const bw = box.offsetWidth, bh = box.offsetHeight;
    box.style.left = Math.max(8, Math.min(window.innerWidth - bw - 8, rc.left)) + 'px';
    box.style.top = (rc.bottom + 8 + bh <= window.innerHeight ? rc.bottom + 8 : Math.max(8, rc.top - bh - 8)) + 'px';
    input.focus(); if (cur().t == null) input.select();
  }
  let pending = null;
  function commitSoon() { clearTimeout(pending); pending = setTimeout(commit, 250); }

  // ------------------------------------------------------------------ board
  function sideOf(e, div) {
    const r = div.getBoundingClientRect(), fx = (e.clientX - r.left) / r.width, fy = (e.clientY - r.top) / r.height;
    const d = { left: fx, right: 1 - fx, above: fy, below: 1 - fy };
    return Object.keys(d).reduce((a, k) => d[k] < d[a] ? k : a, 'left');
  }
  function mkPanel(p, svg) {
    const b = board();
    const div = document.createElement('div'); div.className = 'panel' + (SELECTED === p.id ? ' sel' : ''); div.dataset.id = p.id;
    div.appendChild(svg);
    const ph = document.createElement('div'); ph.className = 'ph';
    const btn = (txt, title, fn, cls) => { const x = document.createElement('button'); x.type = 'button'; x.textContent = txt; x.title = title; x.setAttribute('aria-label', title);
      if (cls) x.className = cls; x.addEventListener('click', e => { e.stopPropagation(); fn(); }); ph.appendChild(x); return x; };
    const h = btn('⠿', 'Drag onto another panel: drop on its left/right edge to sit beside it, on its top/bottom edge to stack. Hold Shift to drop on the whole row or column that panel is in (Alt: one level further out)', () => {}, 'handle');
    h.draggable = true;
    // Drag feedback touches as little of the page as possible: large panels hold tens of thousands of SVG nodes, and a class change
    // that makes the browser restyle them on every dragover (60 per second) can freeze it (Safari, `:has()`).
    const paperEl = () => document.querySelector('.paper');
    h.addEventListener('dragstart', e => { DRAG = p.id; dragOn(); e.dataTransfer.setData('text/plain', p.id); e.dataTransfer.effectAllowed = 'move';
      requestAnimationFrame(() => { div.classList.add('dragging'); const pe = paperEl(); if (pe) pe.classList.add('is-dragging');
        const ov = document.querySelector('.board-overlay'); if (ov) ov.classList.add('pass'); }); });     // legends are click-through while a panel moves
    h.addEventListener('dragend', () => { DRAG = null; if (DRAGGING) dragOff(); div.classList.remove('dragging');
      const ov = document.querySelector('.board-overlay'); if (ov) ov.classList.remove('pass'); const pe = paperEl(); if (pe) pe.classList.remove('is-dragging');
      const hl = $('#board'); if (hl && hl.__lvl) { hl.__lvl.remove(); hl.__lvl = null; }
      $$('#board .panel').forEach(d => { if (d.__ind) { d.__ind.remove(); d.__ind = null; d.__side = null; } }); });
    btn('←', 'Move left', () => { if (L.step(b.root, p.id, 'left')) commit(); });
    btn('→', 'Move right', () => { if (L.step(b.root, p.id, 'right')) commit(); });
    btn('↑', 'Move up', () => { if (L.step(b.root, p.id, 'up')) commit(); });
    btn('↓', 'Move down', () => { if (L.step(b.root, p.id, 'down')) commit(); });
    btn('⧉', 'Duplicate', () => duplicate(p.id));
    btn('×', 'Hide panel', () => hidePanel(p.id));
    div.appendChild(ph);
    div.addEventListener('click', e => {
      if (Date.now() - MOVED_AT < 350) return;                          // the end of a drag, not a click
      const t = e.target.closest && e.target.closest('text.edit-text');
      SELECTED = p.id;
      $$('#board .panel').forEach(x => x.classList.toggle('sel', x.dataset.id === p.id));
      if (t) openTextEditor(p.id, t.__key, t);
      if (window.Inspector) { if (window.Inspector.clearFocus) window.Inspector.clearFocus(); window.Inspector.render(); }   // a left-click shows all settings
    });
    // Shift while dragging: drop on the whole row or column the panel sits in; Alt: one level further out (Shift + Alt: three)
    const levelOf = e => (e.shiftKey ? 1 : 0) + (e.altKey ? 2 : 0);
    const target = e => {
      const chain = L.chain(b.root, p.id), lv = Math.min(levelOf(e), chain.length - 1), node = chain[lv] || chain[0];
      return { lv, ids: L.panels(node), node };
    };
    const rectOf = ids => { const host = $('#board'), hr = host.getBoundingClientRect(); let l = 1e9, t = 1e9, r = -1e9, bt = -1e9;
      ids.forEach(id => { const d = host.querySelector('.panel[data-id="' + id + '"]'); if (!d) return; const q = d.getBoundingClientRect(); l = Math.min(l, q.left); t = Math.min(t, q.top); r = Math.max(r, q.right); bt = Math.max(bt, q.bottom); });
      return { left: l - hr.left, top: t - hr.top, width: r - l, height: bt - t, abs: { left: l, top: t, width: r - l, height: bt - t } }; };
    const clearLvl = () => { const host = $('#board'); if (host && host.__lvl) { host.__lvl.remove(); host.__lvl = null; } };
    div.addEventListener('dragover', e => {
      if (!DRAG || DRAG === p.id) return; e.preventDefault();
      const tg = target(e);
      if (tg.lv > 0 && !tg.ids.includes(DRAG)) {
        if (div.__ind) { div.__ind.remove(); div.__ind = null; div.__side = null; }
        const rc = rectOf(tg.ids), fx = (e.clientX - rc.abs.left) / rc.abs.width, fy = (e.clientY - rc.abs.top) / rc.abs.height;
        const dd = { left: fx, right: 1 - fx, above: fy, below: 1 - fy }, side = Object.keys(dd).reduce((a, k) => dd[k] < dd[a] ? k : a, 'left'), host = $('#board');
        if (!host.__lvl) { host.__lvl = document.createElement('div'); host.__lvl.style.cssText = 'position:absolute;pointer-events:none;z-index:6'; host.appendChild(host.__lvl); }
        const f = side === 'left' || side === 'right' ? { w: 0.22, h: 1 } : { w: 1, h: 0.28 };
        const L0 = rc.left + (side === 'right' ? rc.width * (1 - f.w) : 0), T0 = rc.top + (side === 'below' ? rc.height * (1 - f.h) : 0);
        host.__lvl.className = 'drop-ind'; host.__lvl.style.left = L0 + 'px'; host.__lvl.style.top = T0 + 'px'; host.__lvl.style.width = rc.width * f.w + 'px'; host.__lvl.style.height = rc.height * f.h + 'px';
        host.__lvl.title = 'the whole group'; return;
      }
      clearLvl();
      const side = sideOf(e, div);
      if (div.__ind && div.__side === side) return;                    // nothing changed: leave the DOM alone
      if (!div.__ind) { div.__ind = document.createElement('div'); div.appendChild(div.__ind); }
      div.__side = side; div.__ind.className = 'drop-ind ' + side;
    });
    div.addEventListener('dragleave', e => { if (!div.contains(e.relatedTarget)) { clearLvl(); if (div.__ind) { div.__ind.remove(); div.__ind = null; div.__side = null; } } });
    div.addEventListener('drop', e => {
      e.preventDefault(); const id = DRAG || e.dataTransfer.getData('text/plain'); if (!id || id === p.id) return;
      const tg = target(e);
      let side;
      if (tg.lv > 0) { const rc = rectOf(tg.ids), fx = (e.clientX - rc.abs.left) / rc.abs.width, fy = (e.clientY - rc.abs.top) / rc.abs.height, dd = { left: fx, right: 1 - fx, above: fy, below: 1 - fy };
        side = Object.keys(dd).reduce((a, k) => dd[k] < dd[a] ? k : a, 'left'); } else side = sideOf(e, div);
      clearLvl(); DRAG = null; DRAGGING = 0; DEFERRED = false;
      b.hidden = b.hidden.filter(x => x !== id);
      if (tg.lv > 0 && !tg.ids.includes(id)) L.placeAt(b.root, id, tg.ids, side); else L.place(b.root, id, p.id, side);
      commit();
    });
    return div;
  }
  // A redraw replaces every panel. One that arrives while a panel or a legend is being dragged (background work finishing, e.g. the
  // hopping plots' bootstrap) would tear the dragged element out of the page mid-drag; it waits until the drag ends instead.
  let DRAGGING = 0, DEFERRED = false;
  const dragOn = () => { DRAGGING++; };
  const dragOff = () => { DRAGGING = Math.max(0, DRAGGING - 1); if (!DRAGGING && DEFERRED) { DEFERRED = false; setTimeout(renderBoard, 0); } };
  // Redrawing empties the board and the inspector for an instant. A shorter page clamps the window's scroll
  // position, so without this the view jumps to the top whenever a setting changes.
  function keepScroll(fn) {
    const se = document.scrollingElement || document.documentElement;
    const y = se.scrollTop, x = se.scrollLeft, min = document.body.style.minHeight;
    document.body.style.minHeight = se.scrollHeight + 'px';
    try { return fn(); } finally {
      document.body.style.minHeight = min;
      if (se.scrollTop !== y) se.scrollTop = y;
      if (se.scrollLeft !== x) se.scrollLeft = x;
    }
  }
  function renderBoard() { return keepScroll(renderBoard_); }
  // ------------------------------------------------------------------ connectors: a shape from a piece of one panel to a piece of another
  // (zoom-in outlines, e.g. Figure 1: the feature in A widens to the drawing in B). board.connectors = [{ id, on, from: { panel, x0, x1, y, art }, to: { ... },
  // color, a0, a1 }]. For an artwork panel the numbers are in the drawing's own units (art: true); otherwise x0 / x1 are fractions of the panel's width and y is
  // pixels from its top. The fill fades from opacity a0 at the source to a1 at the target. Drawn under the panels.
  // 11 Nov 2026: an end can also be a genomic range of a locus panel (gx: true, bp0 / bp1 in mm10; y 'bottom' or px), for panels that set svg.__gmap
  // (fig1_locus.js), and c.edges draws the two sides of the shape as lines so it visibly reaches both panels.
  function connectorPoint(e, bx, svg) {
    const gm = svg && svg.__gmap;
    if (e.gx && gm) {
      const pad = svg.__padX || 0, py = svg.__padY || 0;
      return { x0: bx.x + pad + gm.x(+e.bp0), x1: bx.x + pad + gm.x(+e.bp1), y: bx.y + (e.y === 'bottom' || e.y == null || e.y === '' ? +svg.getAttribute('height') || gm.bottom + py : py + (+e.y || 0)) };
    }
    const a = svg && svg.__art;
    if (a && e.art !== false) return { x0: bx.x + (e.x0 - a.x0) * a.k, x1: bx.x + (e.x1 - a.x0) * a.k, y: bx.y + (e.y - a.y0) * a.k };
    return { x0: bx.x + (+e.x0 || 0) * bx.w, x1: bx.x + (+e.x1 || 0) * bx.w, y: bx.y + (+e.y || 0) };
  }
  function connectorLayer(b, geom, svgs, target) {
    const list = (b.connectors || []).filter(c => c && c.on !== false), at = id => geom.boxes.find(x => x.id === id);
    if (!list.length) return null;
    const g = P.S('g', { 'data-connectors': '1' });
    list.forEach((c, i) => {
      const fb = c.from && at(c.from.panel), tb = c.to && at(c.to.panel); if (!fb || !tb) return;
      const f = connectorPoint(c.from, fb, svgs[fb.id]), t = connectorPoint(c.to, tb, svgs[tb.id]), gid = 'cn-grad-' + (c.id || i);
      const defs = P.S('defs', null, g), lg = P.S('linearGradient', { id: gid, gradientUnits: 'userSpaceOnUse', x1: 0, x2: 0, y1: f.y.toFixed(2), y2: t.y.toFixed(2) }, defs);
      P.S('stop', { offset: 0, 'stop-color': c.color || '#231f20', 'stop-opacity': c.a0 != null ? c.a0 : 0.15 }, lg);
      P.S('stop', { offset: 1, 'stop-color': c.color || '#231f20', 'stop-opacity': c.a1 != null ? c.a1 : 0 }, lg);
      P.S('polygon', { points: [[t.x1, t.y], [t.x0, t.y], [f.x0, f.y], [f.x1, f.y]].map(q => q[0].toFixed(2) + ' ' + q[1].toFixed(2)).join(' '), fill: `url(#${gid})`, stroke: 'none' }, g);
      if (c.edges) [[f.x0, t.x0], [f.x1, t.x1]].forEach(([xa, xb]) => P.S('line', { x1: xa.toFixed(2), y1: f.y.toFixed(2), x2: xb.toFixed(2), y2: t.y.toFixed(2),
        stroke: c.edgeColor || c.color || '#231f20', 'stroke-width': c.edgeW != null ? c.edgeW : 0.6, 'stroke-opacity': c.edgeAlpha != null ? c.edgeAlpha : 0.55, 'stroke-dasharray': c.edgeDash ? '3 2' : null }, g));
    });
    if (target) target.appendChild(g);
    return g;
  }
  function renderBoard_() {
    if (DRAGGING) { DEFERRED = true; return; }
    const host = $('#board'); if (!host) return;
    const b = board(), W = b.widthMM * MM, svgs = {};
    b.root = b.root && b.root.k ? b.root : { k: 'col', c: [] };
    const geom = L.geometry(b.root, W, (id, w) => {
      const p = b.panels[id]; if (!p) return 0;
      const s = renderPanel(p, true, w); svgs[id] = s; return +s.getAttribute('height');
    }, (b.gapH != null ? b.gapH : 4) * MM, (b.gapV != null ? b.gapV : 3) * MM, MM);
    host.replaceChildren(); host.__lvl = null;
    { const under = P.S('svg', { class: 'board-under', viewBox: `0 0 ${W} ${Math.max(geom.H, 40)}`, preserveAspectRatio: 'none' }); if (connectorLayer(b, geom, svgs, under)) host.appendChild(under); }
    host.style.height = '0'; host.style.position = 'relative'; host.__ratio = Math.max(geom.H, 40) / W;   // height follows the width (see applyZoom)
    geom.boxes.forEach(bx => {
      const p = b.panels[bx.id]; if (!p) return;
      const div = mkPanel(p, svgs[bx.id]);
      Object.assign(div.style, { position: 'absolute', left: (bx.x / W * 100) + '%', top: (bx.y / Math.max(geom.H, 1) * 100) + '%', width: (bx.w / W * 100) + '%' });
      const outL = svgs[bx.id].__outL || 0;                           // a panel reaching out on the left: its drawing sticks out of the box by outL
      if (outL) Object.assign(svgs[bx.id].style, { marginLeft: (-outL / bx.w * 100) + '%', width: ((bx.w + outL) / bx.w * 100) + '%' });
      host.appendChild(div);
    });
    // legends and moved text go into an overlay over the whole board, so they can sit anywhere, also over other panels
    const ov = P.S('svg', { class: 'board-overlay', viewBox: `0 0 ${W} ${Math.max(geom.H, 40)}`, preserveAspectRatio: 'none', 'font-family': paperPal().font });
    geom.boxes.forEach(bx => { if (b.panels[bx.id]) liftFree(svgs[bx.id], bx, ov, b.panels[bx.id]); });
    host.appendChild(ov); wireFreeDrag(); wireContext(); wireHover();
    if (DRAG) ov.classList.add('pass');
    keepOnBoard(ov, W, b);
    if (!geom.boxes.length) { const e = document.createElement('p'); e.className = 'hint'; e.style.padding = '12px'; e.textContent = 'This figure is empty: add a panel on the right.'; host.appendChild(e); host.style.paddingBottom = '0'; host.style.height = 'auto'; }
    // drop zone: bottom, full width
    const dz = $('#board-drop');
    if (dz && !dz.__wired) {
      dz.__wired = true;
      dz.addEventListener('dragover', e => { if (DRAG) { e.preventDefault(); dz.classList.add('over'); } });
      dz.addEventListener('dragleave', () => dz.classList.remove('over'));
      dz.addEventListener('drop', e => { e.preventDefault(); dz.classList.remove('over'); const id = DRAG; DRAG = null; DRAGGING = 0; DEFERRED = false; if (!id) return;
        const bb = board(); L.remove(bb.root, id); bb.hidden = bb.hidden.filter(x => x !== id); bb.root.c.push(L.leaf(id)); commit(); });
    }
    renderHidden(); syncToolbar(); applyZoom();
    if (window.LegendText && window.LegendText.render) window.LegendText.render();          // the figure legend under the board (legend.js)
    if (window.Inspector) window.Inspector.render();
    if (EDIT) { const t = findText(EDIT.panelId, EDIT.key), box = $('#text-editor');
      if (box && t) { const rc = t.getBoundingClientRect(); box.style.left = Math.max(8, Math.min(window.innerWidth - box.offsetWidth - 8, rc.left)) + 'px'; if (EDIT.sync) EDIT.sync(t); } }
  }
  // ------------------------------------------------------------------ free elements: legends and moved text
  // Lifted out of their panel's <svg> (which clips) into a layer over the whole figure, at the same place.
  function liftFree(svg, bx, target, p) {
    if (!svg || !p) return;
    const els = $$('[data-legend],[data-stats]', svg);
    $$('text', svg).forEach(t => { const o = (p.texts || {})[t.__key]; if (o && (o.dx || o.dy) && !o.hide && !t.closest('[data-legend],[data-stats]')) els.push(t); });
    els.forEach(el => {
      let ox = bx.x - (svg.__outL || 0), oy = bx.y;
      for (let a = el.parentNode; a && a !== svg; a = a.parentNode) {
        if (a.tagName === 'svg') { ox += +a.getAttribute('x') || 0; oy += +a.getAttribute('y') || 0; }
        else { const m = /translate\(\s*([-\d.e]+)[ ,]+([-\d.e]+)\s*\)/.exec(a.getAttribute('transform') || ''); if (m) { ox += +m[1]; oy += +m[2]; } }
      }
      const w = P.S('g', { transform: `translate(${ox.toFixed(2)},${oy.toFixed(2)})`, 'font-family': svg.getAttribute('font-family') });
      w.__panel = p.id; w.appendChild(el); target.appendChild(w);
    });
  }
  // right-click on any part of a panel: select it and show only the settings of that element (inspector.js focus). The element is found
  // from tags in the drawing (a legend, the statistics text, a draggable key, [data-el]) or from the regions a panel declares
  // (svg.__regions: { key, y0, y1, x0?, x1? } in its own coordinates, e.g. one per track). Shift + right-click: the browser's own menu.
  const DRAG_KEYS = { mcKey: 'dam:microc', interpLegend: 'hop:interp', lfcKey: 'legend', chipKey: 'legend' };
  function elementKey(t, e, pdiv) {
    const dr = t.closest('[data-drag]'); if (dr && DRAG_KEYS[dr.getAttribute('data-drag')]) return DRAG_KEYS[dr.getAttribute('data-drag')];
    if (t.closest('[data-legend]')) return 'legend';
    if (t.closest('[data-stats]')) return 'statsText';
    const de = t.closest('[data-el]'); if (de) return de.getAttribute('data-el');
    if (t.tagName === 'text' && /rotate\(-90/.test(t.getAttribute('transform') || '')) return 'axes';
    const svg = pdiv && pdiv.querySelector(':scope > svg');
    if (svg && svg.__regions && svg.getScreenCTM) {
      const m = svg.getScreenCTM(); if (m) { const pt = svg.createSVGPoint(); pt.x = e.clientX; pt.y = e.clientY; const q = pt.matrixTransform(m.inverse());
        const hit = svg.__regions.filter(r => q.y >= r.y0 && q.y <= r.y1 && (r.x0 == null || (q.x >= r.x0 && q.x <= r.x1))).pop(); if (hit) return hit.key; }
    }
    return 'content';
  }
  function ctxTag(x, y, titles) {
    let tg = document.getElementById('ctx-tag'); if (!tg) { tg = document.createElement('div'); tg.id = 'ctx-tag'; document.body.appendChild(tg); }
    tg.textContent = titles.length ? 'Settings: ' + titles.join(', ') : 'Settings';
    Object.assign(tg.style, { left: (x + 12) + 'px', top: (y + 8) + 'px' }); tg.classList.add('on');
    clearTimeout(tg.__t); tg.__t = setTimeout(() => tg.classList.remove('on'), 1600);
  }
  function wireContext() {
    const host = $('#board'); if (!host || host.__ctx) return; host.__ctx = true;
    host.addEventListener('contextmenu', e => {
      if (e.shiftKey || !e.target || !e.target.closest) return;
      const t = e.target; let w = t; while (w && w !== host && !w.__panel) w = w.parentNode;
      const pdiv = t.closest('.panel'), pid = (w && w.__panel) || (pdiv && pdiv.dataset.id) || t.__editPanel;
      const p = board().panels[pid]; if (!p || !window.Inspector || !window.Inspector.focus) return;
      e.preventDefault();
      const key = elementKey(t, e, pdiv || $(`#board .panel[data-id="${pid}"]`));
      SELECTED = p.id; $$('#board .panel').forEach(x => x.classList.toggle('sel', x.dataset.id === p.id));
      window.Inspector.focus(p.id, key);
      ctxTag(e.clientX, e.clientY, window.Inspector.sectionTitlesFor(p.id, key));
    });
  }
  // Which panel shows its menu (.hov): the one under the pointer by position, decided at most once a frame and changed only when it
  // changes. CSS :hover did this before, but a legend lifted over a panel takes the pointer from it: the menu vanished on the way to
  // it, and every crossing of the legend's text and gaps switched the panel's hover state on and off, each time restyling the panel's
  // whole drawing (thousands of SVG nodes) - enough to lock some browsers up.
  function wireHover() {
    const host = $('#board'), paper = host && host.closest('.paper'); if (!paper || paper.__hov) return; paper.__hov = true;
    let HOV = null, raf = 0, px = 0, py = 0, onMenu = null;
    const setHov = d => { if (d === HOV && (!d || d.isConnected)) return; if (HOV) HOV.classList.remove('hov'); HOV = d; if (d) d.classList.add('hov'); };
    const pick = () => {
      raf = 0; if (DRAG) return;
      if (onMenu && onMenu.isConnected) { setHov(onMenu); return; }
      let hit = null, zone = null;
      for (const d of $$('#board .panel')) { const r = d.getBoundingClientRect(); if (px < r.left || px > r.right) continue;
        if (py >= r.top && py <= r.bottom) { hit = d; break; } if (py >= r.top - 28 && py < r.top) zone = d; }      // 28 px: the menu above a panel
      setHov(hit || zone);
    };
    paper.addEventListener('pointermove', e => { px = e.clientX; py = e.clientY; const m = e.target.closest && e.target.closest('.ph'); onMenu = m ? m.parentNode : null;
      if (!raf) raf = requestAnimationFrame(pick); });
    paper.addEventListener('pointerleave', () => { onMenu = null; setHov(null); });
  }
  // Legends, statistics text and moved text stay on the board: one dragged (or saved) beyond its edges is put back at the edge, and the
  // offset that is kept is corrected too, so the export matches. Without this a legend could end up out of reach, over the toolbar or
  // the drop zone below the board.
  // A legend's or statistics block's background box (.lg-bg) is drawn by its panel to the size of the text as first written. After the
  // text is edited (shortened, broken over lines, resized) that box would keep the old size - and the board would still clamp and drag
  // the block as if it had it. Refit every box to what is drawn now. Needs the elements in the document (getBBox).
  function fitBoxes(root) {
    $$('[data-stats],[data-legend]', root).forEach(g => {
      const bg = [...g.children].find(c => c.classList && c.classList.contains('lg-bg')); if (!bg) return;
      const pad = Math.max(0, -(+bg.getAttribute('x') || 0)), disp = bg.style.display;
      bg.style.display = 'none';
      let bb = null; try { bb = g.getBBox(); } catch (e) { bb = null; }
      bg.style.display = disp;
      if (!bb || !(bb.width > 0) || !(bb.height > 0)) return;
      bg.setAttribute('x', (bb.x - pad).toFixed(2)); bg.setAttribute('y', (bb.y - pad).toFixed(2));
      bg.setAttribute('width', (bb.width + 2 * pad).toFixed(2)); bg.setAttribute('height', (bb.height + 2 * pad).toFixed(2));
    });
  }
  function keepOnBoard(ov, W, b) {
    fitBoxes(ov);
    const orc = ov.getBoundingClientRect(); if (!orc.width) return;
    const sc = orc.width / W, pad = 2;
    [...ov.children].forEach(w => {
      const el = w.firstChild, p = b.panels[w.__panel]; if (!el || !p) return;
      const r = el.getBoundingClientRect(); if (!r.width || r.width > orc.width) return;
      let cx = 0, cy = 0;
      if (r.left < orc.left - pad) cx = orc.left - pad - r.left; else if (r.right > orc.right + pad) cx = orc.right + pad - r.right;
      if (r.height <= orc.height) { if (r.top < orc.top - pad) cy = orc.top - pad - r.top; else if (r.bottom > orc.bottom + pad) cy = orc.bottom + pad - r.bottom; }
      if (!cx && !cy) return;
      const dx = Math.round(cx / sc * 10) / 10, dy = Math.round(cy / sc * 10) / 10;
      const m = /translate\(\s*([-\d.e]+)[ ,]+([-\d.e]+)\s*\)/.exec(w.getAttribute('transform') || '');
      if (m) w.setAttribute('transform', `translate(${(+m[1] + dx).toFixed(2)},${(+m[2] + dy).toFixed(2)})`);
      if (el.matches && el.matches('[data-drag],[data-legend],[data-stats]')) {
        const key = el.getAttribute('data-drag') || (el.hasAttribute('data-stats') ? 'stats' : 'legend');
        p.opts[key + 'Dx'] = Math.round(((+p.opts[key + 'Dx'] || 0) + dx) * 10) / 10; p.opts[key + 'Dy'] = Math.round(((+p.opts[key + 'Dy'] || 0) + dy) * 10) / 10;
      } else if (el.__key && p.texts && p.texts[el.__key]) { const o = p.texts[el.__key]; o.dx = Math.round(((o.dx || 0) + dx) * 10) / 10; o.dy = Math.round(((o.dy || 0) + dy) * 10) / 10; }
    });
  }
  // drag a legend or any text: pointer down, move more than 3 px, release. A press without a move stays a click.
  function wireFreeDrag() {
    const host = $('#board'); if (!host || host.__freeDrag) return; host.__freeDrag = true;
    host.addEventListener('pointerdown', e => {
      if (e.button !== 0 || !e.target.closest) return;
      const lg = e.target.closest('[data-drag],[data-legend],[data-stats]'), txt = e.target.closest('text.edit-text');
      const key = lg ? (lg.getAttribute('data-drag') || (lg.hasAttribute('data-stats') ? 'stats' : 'legend')) : null;   // opts[key + 'Dx'/'Dy']
      if (!lg && !txt) return;
      let w = e.target; while (w && w !== host && !w.__panel) w = w.parentNode;
      const pid = (w && w.__panel) || (txt && txt.__editPanel);
      const b = board(), p = b.panels[pid]; if (!p) return;
      const el = lg || txt, base = el.getAttribute('transform') || '', sc = host.getBoundingClientRect().width / (b.widthMM * MM);
      const x0 = e.clientX, y0 = e.clientY; let moved = false;
      const d = ev => [(ev.clientX - x0) / sc, (ev.clientY - y0) / sc];
      const move = ev => {
        if (!moved && Math.hypot(ev.clientX - x0, ev.clientY - y0) < 3) return;
        if (!moved) dragOn();
        moved = true; const [dx, dy] = d(ev); el.setAttribute('transform', `translate(${dx} ${dy}) ${base}`.trim());
      };
      const up = ev => {
        window.removeEventListener('pointermove', move); window.removeEventListener('pointerup', up);
        if (moved) { DRAGGING = Math.max(0, DRAGGING - 1); DEFERRED = false; }          // the commit below redraws anyway
        if (!moved) {
          if (w && w.__panel) {                                     // a click on a lifted element: select its panel, edit the text
            SELECTED = pid; $$('#board .panel').forEach(x => x.classList.toggle('sel', x.dataset.id === pid));
            if (txt) openTextEditor(pid, txt.__key, txt);
            if (window.Inspector) window.Inspector.render();
          }
          return;
        }
        MOVED_AT = Date.now();
        const [dx, dy] = d(ev), r = v => Math.round(v * 10) / 10;
        if (lg) { p.opts[key + 'Dx'] = r((+p.opts[key + 'Dx'] || 0) + dx); p.opts[key + 'Dy'] = r((+p.opts[key + 'Dy'] || 0) + dy); }
        else { p.texts = p.texts || {}; const o = p.texts[txt.__key] = p.texts[txt.__key] || {}; o.dx = r((o.dx || 0) + dx); o.dy = r((o.dy || 0) + dy); }
        SELECTED = pid; commit();
      };
      window.addEventListener('pointermove', move); window.addEventListener('pointerup', up);
      e.preventDefault();
    });
    if (!document.getElementById('free-css')) {
      const st = document.createElement('style'); st.id = 'free-css';
      st.textContent = `.board-under{position:absolute;left:0;top:0;width:100%;height:100%;overflow:visible;pointer-events:none;z-index:0}
.board-overlay{position:absolute;left:0;top:0;width:100%;height:100%;overflow:visible;pointer-events:none;z-index:1}
.board-overlay [data-legend],.board-overlay [data-stats],.board-overlay text{pointer-events:all;cursor:move;touch-action:none}
.board-overlay.pass,.board-overlay.pass *{pointer-events:none!important}
.board-overlay .lg-bg{pointer-events:all}
.board-overlay [data-legend]:hover .lg-bg,.board-overlay [data-stats]:hover .lg-bg{stroke:#1b5c9e;stroke-dasharray:3 2}
.board-overlay text.edit-text:hover{fill:#1b5c9e}
#board .panel text.edit-text{touch-action:none}`;
      document.head.appendChild(st);
    }
  }
  // hidden panels: show again, or delete for good (a second click confirms, so one slip deletes nothing)
  function renderHidden() {
    const note = $('#board-hidden-note'); if (!note) return; note.replaceChildren();
    const b = board(); if (!b.hidden.length) return;
    note.append('Hidden panels: ');
    const confirmBtn = (btn, label, act) => { let armed = false, t = null;
      btn.addEventListener('click', () => { if (armed) { clearTimeout(t); act(); return; }
        armed = true; btn.textContent = label; btn.style.color = '#b2182b'; btn.style.borderColor = '#b2182b';
        t = setTimeout(() => { armed = false; btn.textContent = btn.dataset.idle; btn.style.color = ''; btn.style.borderColor = ''; }, 3000); }); };
    b.hidden.forEach(id => { const p = b.panels[id]; if (!p) return;
      const grp = document.createElement('span'); grp.style.cssText = 'display:inline-flex;gap:0;margin:0 6px 4px 0';
      const x = document.createElement('button'); x.className = 'btn small'; x.type = 'button'; x.textContent = 'Show ' + (p.label || '') + ' ' + (TYPES[p.type] ? TYPES[p.type].name : p.type);
      x.style.borderRadius = '6px 0 0 6px';
      x.addEventListener('click', () => { b.hidden = b.hidden.filter(q => q !== id); b.root.c.push(L.leaf(id)); commit(); });
      const del = document.createElement('button'); del.className = 'btn small'; del.type = 'button'; del.textContent = del.dataset.idle = '×';
      del.title = 'Delete this panel for good (click twice)'; del.setAttribute('aria-label', 'Delete hidden panel ' + (p.label || '') + ' ' + p.type);
      del.style.cssText = 'border-radius:0 6px 6px 0;border-left:0';
      confirmBtn(del, 'delete?', () => deletePanel(id));
      grp.append(x, del); note.append(grp); });
    if (b.hidden.length > 1) { const all = document.createElement('button'); all.className = 'btn small'; all.type = 'button'; all.textContent = all.dataset.idle = 'Delete all hidden';
      all.title = 'Delete every hidden panel of this figure (click twice)';
      confirmBtn(all, 'click again to delete ' + b.hidden.length + ' panels', () => { b.hidden.slice().forEach(id => { delete b.panels[id]; }); b.hidden = []; SELECTED = null; commit(); });
      note.append(all); }
  }
  function hidePanel(id) { const b = board(); L.remove(b.root, id); if (!b.hidden.includes(id)) b.hidden.push(id); if (SELECTED === id) SELECTED = null; commit(); }
  function deletePanel(id) { const b = board(); L.remove(b.root, id); b.hidden = b.hidden.filter(x => x !== id); delete b.panels[id]; if (SELECTED === id) SELECTED = null; commit(); }
  function newId(t) { return t + '_' + Date.now().toString(36).slice(-5) + Math.random().toString(36).slice(2, 5); }
  function duplicate(id) {
    const b = board(), c = JSON.parse(JSON.stringify(b.panels[id])); c.id = newId(c.type); c.label = ''; b.panels[c.id] = c;
    const f = L.find(b.root, id); if (f && f.parent) f.parent.c.splice(f.index + 1, 0, L.leaf(c.id)); else b.root.c.push(L.leaf(c.id));
    SELECTED = c.id; commit();
  }
  // a panel type drawn with its default settings, for the previews in "Add a panel" (not added to the figure)
  function previewPanel(type, W) {
    const p = mk('__preview_' + type, type, '', opts(type)); p.style = p.style || {}; p.texts = {};
    const svg = renderPanel(p, false, W || 560); CATS.delete(p.id); return svg;
  }
  function addPanel(type) {
    const b = board(), p = mk(newId(type), type, '', opts(type)); b.panels[p.id] = p; b.root.c.push(L.leaf(p.id)); SELECTED = p.id; commit();
  }

  // ------------------------------------------------------------------ figures
  function newFigure(tpl) { const f = (TEMPLATES[tpl] || TEMPLATES.blank)(); f.id = figId(); ST.figs.push(f); ST.cur = f.id; SELECTED = null; commit(); }
  function duplicateFigure() { const f = JSON.parse(JSON.stringify(board())); f.id = figId(); f.name += ' (copy)'; ST.figs.push(f); ST.cur = f.id; commit(); }
  function deleteFigure() { if (ST.figs.length < 2) { N.toast('Keep at least one figure'); return; }
    ST.figs = ST.figs.filter(f => f.id !== ST.cur); ST.cur = ST.figs[0].id; SELECTED = null; commit(); }
  function resetFigure(tpl) {
    let f;
    if (String(tpl).startsWith('saved:')) { const t = TPL.list.find(x => x.id === String(tpl).slice(6)); if (!t || !validBoard(t.board)) { N.toast('Template not found'); return; } f = padjAll(JSON.parse(JSON.stringify(t.board))); }
    else { f = (TEMPLATES[tpl] || TEMPLATES.fig6)(); }
    f.id = ST.cur; f.name = board().name; ST.figs[ST.figs.findIndex(x => x.id === ST.cur)] = f; SELECTED = null; commit();
  }

  // ------------------------------------------------------------------ toolbar
  function syncToolbar() {
    const b = board(), s = $('#fig-select');
    if (s) { s.replaceChildren(); ST.figs.forEach(f => { const o = document.createElement('option'); o.value = f.id; o.textContent = f.name; s.appendChild(o); }); s.value = ST.cur; }
    if ($('#fig-width')) $('#fig-width').value = b.widthMM;
    if ($('#fig-font')) $('#fig-font').value = b.font;
    if ($('#fig-scope')) $('#fig-scope').value = b.scope;
    const t = $('#fig-title'); if (t) t.textContent = b.name;
  }
  // ------------------------------------------------------------------ zoom (view only: the export is unaffected)
  // 'fit' fills the page column; a number is a fraction of the printed size, taking 96 CSS px per inch
  const ZOOMS = [0.25, 0.33, 0.5, 0.67, 0.75, 1, 1.25, 1.5, 2, 3];
  let ZOOM = 'fit';
  try { const z = localStorage.getItem('nle-zoom'); if (z) ZOOM = z === 'fit' ? 'fit' : +z; } catch (e) { /* storage unavailable */ }
  function setZoom(z) { ZOOM = z; try { localStorage.setItem('nle-zoom', String(z)); } catch (e) { /* ignore */ } applyZoom(); }
  function applyZoom() {
    const host = $('#board'), dz = $('#board-drop'), paper = host && host.closest('.paper'), sel = $('#fig-zoom');
    if (!host) return;
    const fit = ZOOM === 'fit' || !Number.isFinite(+ZOOM);
    const wpx = board().widthMM * MM * +ZOOM, w = fit ? '' : Math.round(wpx) + 'px';
    [host, dz].forEach(e => { if (e) { e.style.width = w; e.style.marginInline = fit ? '' : 'auto'; } });
    if (host.__ratio && host.style.height !== 'auto') {                    // padding-% is relative to the paper, so a fixed zoom needs a height in px
      host.style.height = fit ? '0' : Math.round(wpx * host.__ratio) + 'px';
      host.style.paddingBottom = fit ? (host.__ratio * 100) + '%' : '0';
    }
    if (paper) paper.style.overflowX = fit ? '' : 'auto';
    if (sel) {
      if (!fit && !ZOOMS.includes(+ZOOM)) ZOOM = ZOOMS.reduce((a, z) => Math.abs(z - ZOOM) < Math.abs(a - ZOOM) ? z : a, 1);
      sel.value = fit ? 'fit' : String(ZOOM);
    }
  }
  function stepZoom(dir) {
    const host = $('#board'), cur = ZOOM === 'fit' ? (host ? host.getBoundingClientRect().width / (board().widthMM * MM) : 1) : +ZOOM;
    const next = dir > 0 ? ZOOMS.find(z => z > cur + 1e-3) : ZOOMS.slice().reverse().find(z => z < cur - 1e-3);
    if (next) setZoom(next);
  }
  function wireToolbar() {
    const on = (id, ev, fn) => { const e = $(id); if (e) e.addEventListener(ev, fn); };
    on('#fig-zoom', 'change', e => setZoom(e.target.value === 'fit' ? 'fit' : +e.target.value));
    on('#fig-zoom-in', 'click', () => stepZoom(1));
    on('#fig-zoom-out', 'click', () => stepZoom(-1));
    on('#fig-select', 'change', e => { ST.cur = e.target.value; SELECTED = null; commit(); });
    on('#fig-width', 'change', e => { board().widthMM = Math.max(60, Math.min(400, +e.target.value || 180)); commit(); });
    on('#fig-font', 'change', e => { board().font = Math.max(4, Math.min(16, +e.target.value || 8)); commit(); });
    on('#fig-scope', 'change', e => { board().scope = e.target.value; commit(); });
    // a figure opened from the "Saved figures (updated)" tab (savedIdU) is written back there; everything else goes to "Saved figures"
    on('#fig-save', 'click', () => { if (board().savedIdU && window.SavedFigsU) window.SavedFigsU.saveCurrent(false); else if (window.SavedFigs) window.SavedFigs.saveCurrent(false); });
    on('#fig-save-u', 'click', () => { if (window.SavedFigsU) window.SavedFigsU.saveCurrent(false); });
    on('#fig-copy', 'click', () => navigator.clipboard.writeText(svgText()).then(() => N.toast('SVG copied: paste into Illustrator or a text file'), () => N.toast('Copy was blocked by the browser; use Download SVG')));
    on('#fig-svg', 'click', () => download(fileBase() + '.svg', new Blob([svgText()], { type: 'image/svg+xml' })));
    on('#fig-ai-copy', 'click', () => { let t; try { t = illustratorSvg(); } catch (e) { console.error(e); N.toast('Could not build the Illustrator SVG: ' + e.message); return; }
      navigator.clipboard.writeText(t).then(() => N.toast('Illustrator SVG copied: paste it into Illustrator'), () => N.toast('Copy was blocked by the browser; use Download for Illustrator')); });
    on('#fig-ai-svg', 'click', () => { try { download(fileBase() + '_illustrator.svg', new Blob([illustratorSvg()], { type: 'image/svg+xml' })); } catch (e) { console.error(e); N.toast('Could not build the Illustrator SVG: ' + e.message); } });
    on('#fig-png', 'click', exportPng);
  }

  // ------------------------------------------------------------------ export
  function composeSvg() {
    const b = board(), W = b.widthMM * MM, svgs = {};
    const geom = L.geometry(b.root, W, (id, w) => { const s = renderPanel(b.panels[id], false, w); svgs[id] = s; return +s.getAttribute('height'); },
      (b.gapH != null ? b.gapH : 4) * MM, (b.gapV != null ? b.gapV : 3) * MM, MM);
    const H = Math.ceil(geom.H);
    const root = P.S('svg', { xmlns: 'http://www.w3.org/2000/svg', 'font-family': paperPal().font, viewBox: `0 0 ${W} ${H}`, width: (W / MM).toFixed(1) + 'mm', height: (H / MM).toFixed(1) + 'mm' });
    root.appendChild(P.S('rect', { x: 0, y: 0, width: W, height: H, fill: '#ffffff' }));
    connectorLayer(b, geom, svgs, root);
    geom.boxes.forEach(bx => { const s = svgs[bx.id]; s.setAttribute('x', bx.x - (s.__outL || 0)); s.setAttribute('y', bx.y); root.appendChild(s); });
    geom.boxes.forEach(bx => liftFree(svgs[bx.id], bx, root, b.panels[bx.id]));      // unclipped, above every panel
    const tmp = document.createElement('div'); tmp.style.cssText = 'position:absolute;left:-99999px;top:0;width:10px;height:10px;overflow:hidden;visibility:hidden';
    document.body.appendChild(tmp); tmp.appendChild(root);
    try { fitBoxes(root); } finally { tmp.remove(); }                                  // the boxes as the edited text is drawn
    return { svg: root, W, H };
  }
  const fileBase = () => board().name.replace(/[^A-Za-z0-9_-]+/g, '_');
  function svgText() { return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(composeSvg().svg); }

  // ------------------------------------------------------------------ SVG for Adobe Illustrator
  // Illustrator reads SVG 1.1 and drops or misreads several things the browser draws: the SVG 2 `href` of <image> (the micro-C
  // and domainogram bitmaps vanished), nested <svg> viewports (their clipping), `paint-order` (text halos), 'transparent', rgb()
  // colours, inherited fonts and numeric font weights. This rewrites the composed figure into plain SVG 1.1 that draws the same:
  // panels become translated groups clipped to their box, every transform becomes one matrix, every text carries its own font,
  // size and weight (≥ 600 → bold, as the browser picks Arial Bold), halos become a stroked copy under the text.
  const XLINK = 'http://www.w3.org/1999/xlink', SVGNS = 'http://www.w3.org/2000/svg';
  function illustratorSvg() {
    const { svg, W, H } = composeSvg();
    const host = document.createElement('div');
    Object.assign(host.style, { position: 'absolute', left: '-99999px', top: '0', width: W + 'px', height: H + 'px', visibility: 'hidden' });
    svg.setAttribute('width', W); svg.setAttribute('height', H);
    host.appendChild(svg); document.body.appendChild(host);
    try {
      const defs = P.S('defs', null); svg.insertBefore(defs, svg.firstChild);
      let nClip = 0;
      // 1. nested <svg> → <g transform clip-path>, innermost first
      const nested = $$('svg', svg).filter(e => e !== svg).reverse();
      nested.forEach(n => {
        const x = +n.getAttribute('x') || 0, y = +n.getAttribute('y') || 0, w = +n.getAttribute('width') || 0, h = +n.getAttribute('height') || 0;
        const vb = (n.getAttribute('viewBox') || `0 0 ${w} ${h}`).split(/[\s,]+/).map(Number), sx = vb[2] ? w / vb[2] : 1, sy = vb[3] ? h / vb[3] : 1;
        const id = 'ai-clip-' + (++nClip), cp = P.S('clipPath', { id }, defs);
        P.S('rect', { x: vb[0], y: vb[1], width: vb[2] || w, height: vb[3] || h }, cp);
        const g = P.S('g', { transform: `matrix(${sx} 0 0 ${sy} ${x - vb[0] * sx} ${y - vb[1] * sy})`, 'clip-path': `url(#${id})` });
        ['font-family', 'font-size', 'fill'].forEach(a => { if (n.hasAttribute(a)) g.setAttribute(a, n.getAttribute(a)); });
        while (n.firstChild) g.appendChild(n.firstChild);
        n.parentNode.replaceChild(g, n);
      });
      // 2. non-scaling strokes: Illustrator does not know vector-effect, so it would scale them with the group they
      // sit in. Each one is rewritten to the width that draws the same once its own transform is applied.
      $$('[vector-effect]', svg).forEach(e => {
        if (e.getAttribute('vector-effect') === 'non-scaling-stroke' && e.getCTM) {
          const mx = e.getCTM(), s = mx ? Math.sqrt(Math.abs(mx.a * mx.d - mx.b * mx.c)) : 1;
          const w = e.getAttribute('stroke-width'); const sw = w == null || w === '' ? 1 : +w;
          if (s > 0 && Number.isFinite(sw)) e.setAttribute('stroke-width', +(sw / s).toFixed(4));
        }
        e.removeAttribute('vector-effect');
      });
      // 3. per element
      const firstFamily = f => String(f || 'Arial').split(',')[0].trim().replace(/^["']|["']$/g, '');
      const hex = c => { const m = /^rgba?\(\s*([\d.]+)[,\s]+([\d.]+)[,\s]+([\d.]+)(?:[,\s/]+([\d.]+%?))?\s*\)$/i.exec(String(c).trim()); if (!m) return null;
        const h = [m[1], m[2], m[3]].map(v => Math.max(0, Math.min(255, Math.round(+v))).toString(16).padStart(2, '0')).join('');
        let a = m[4] != null ? (String(m[4]).endsWith('%') ? parseFloat(m[4]) / 100 : +m[4]) : 1; return { c: '#' + h, a }; };
      $$('*', svg).forEach(e => {
        // transforms: one matrix
        if (e.hasAttribute('transform') && e.transform && e.transform.baseVal) {
          const t = e.transform.baseVal.consolidate();
          if (t) { const m = t.matrix; e.setAttribute('transform', `matrix(${[m.a, m.b, m.c, m.d, m.e, m.f].map(v => +v.toFixed(5)).join(' ')})`); } else e.removeAttribute('transform');
        }
        // colours
        ['fill', 'stroke'].forEach(a => { const v = e.getAttribute(a); if (!v) return;
          if (v === 'transparent') { e.setAttribute(a, 'none'); return; }
          const h = hex(v); if (h) { e.setAttribute(a, h.c); if (h.a < 1) e.setAttribute(a + '-opacity', +(h.a * (+e.getAttribute(a + '-opacity') || 1)).toFixed(4)); } });
        // images: SVG 1.1 xlink:href
        if (e.tagName === 'image') { const href = e.getAttribute('href') || e.getAttributeNS(XLINK, 'href'); if (href) { e.removeAttribute('href'); e.setAttributeNS(XLINK, 'xlink:href', href); } }
        // housekeeping: attributes Illustrator does not know
        [...e.attributes].forEach(a => { if (a.name.startsWith('data-') || a.name === 'class' || a.name === 'style' || a.name === 'pointer-events') e.removeAttribute(a.name); });
      });
      // 4. text: explicit font, size and weight on every <text>; halos (paint-order: stroke) split into two texts
      $$('text', svg).forEach(t => {
        const cs = getComputedStyle(t);
        t.setAttribute('font-family', firstFamily(cs.fontFamily));
        if (!t.hasAttribute('font-size')) t.setAttribute('font-size', parseFloat(cs.fontSize));
        const fw = parseInt(cs.fontWeight, 10) || 400; t.setAttribute('font-weight', fw >= 600 ? 'bold' : 'normal');
        if (cs.fontStyle === 'italic' && !t.hasAttribute('font-style')) t.setAttribute('font-style', 'italic');
        if (!t.hasAttribute('fill')) t.setAttribute('fill', hex(cs.fill) ? hex(cs.fill).c : '#000000');
        $$('tspan', t).forEach(ts => { const w = ts.getAttribute('font-weight'); if (w && /^\d+$/.test(w)) ts.setAttribute('font-weight', +w >= 600 ? 'bold' : 'normal'); });
        if (t.getAttribute('paint-order') === 'stroke' && t.getAttribute('stroke') && t.getAttribute('stroke') !== 'none') {
          const under = t.cloneNode(true); under.setAttribute('fill', t.getAttribute('stroke')); under.removeAttribute('paint-order');
          $$('tspan', under).forEach(ts => { if (ts.getAttribute('fill')) ts.setAttribute('fill', t.getAttribute('stroke')); });
          t.parentNode.insertBefore(under, t);
          ['stroke', 'stroke-width', 'paint-order', 'stroke-linejoin'].forEach(a => t.removeAttribute(a));
        } else t.removeAttribute('paint-order');
      });
      $$('tspan', svg).forEach(ts => { if (ts.getAttribute('paint-order')) ts.removeAttribute('paint-order'); });
      svg.setAttribute('xmlns', SVGNS); svg.setAttribute('xmlns:xlink', XLINK); svg.setAttribute('version', '1.1');
      svg.setAttribute('width', (W / MM).toFixed(1) + 'mm'); svg.setAttribute('height', (H / MM).toFixed(1) + 'mm');
      svg.setAttribute('font-family', firstFamily(svg.getAttribute('font-family')));
      return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg);
    } finally { host.remove(); }
  }
  // As a published artifact the page may not download by itself: the viewer confirms each file through the
  // `downloads` capability. Opened from disk there is no window.claude, and a plain link does the job.
  const DL = (window.claude && window.claude.use) ? window.claude.use('downloads').catch(() => null) : Promise.resolve(null);
  async function download(name, blob) {
    const dl = await DL;
    if (dl) {
      try { await dl.save({ filename: name, data: blob }); }
      catch (e) { if (e && e.code !== 'declined') N.toast(e.code === 'rate_limited' ? 'A save is already waiting for your answer' : 'Could not save the file here (' + (e.code || 'error') + ')'); }
      return;
    }
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
  }
  function exportPng() {
    const { svg, W, H } = composeSvg(); svg.setAttribute('width', W); svg.setAttribute('height', H);
    const img = new Image(), k = 300 / 96;
    img.onload = () => { const c = document.createElement('canvas'); c.width = Math.round(W * k); c.height = Math.round(H * k); const g = c.getContext('2d');
      g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height); g.drawImage(img, 0, 0, c.width, c.height); c.toBlob(bl => download(fileBase() + '_300dpi.png', bl)); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(new XMLSerializer().serializeToString(svg));
  }

  // ------------------------------------------------------------------ saved templates
  // A template is a whole figure (layout, panels, their settings, edited text, colours) under a name.
  // Published as an artifact, templates live in the viewer's private part of the artifact's database, so they
  // survive other browsers and cleared site data. Opened from disk (no window.claude) they stay in this browser.
  // Either way a template can be written to a .json file and read back in.
  const TPL_KEY = 'nanog-explorer-templates', TPL_KIND = 'nanog-explorer-template';
  const TPL = { list: [], where: 'browser' };
  let tplCol = null;
  const tplLocal = () => { try { const v = JSON.parse(localStorage.getItem(TPL_KEY) || '[]'); return Array.isArray(v) ? v : []; } catch (e) { return []; } };
  const tplLocalSave = list => { try { localStorage.setItem(TPL_KEY, JSON.stringify(list)); return true; } catch (e) { return false; } };
  const tplSort = list => list.slice().sort((a, b) => String(a.name).localeCompare(String(b.name)));
  const tplId = () => 't' + Date.now().toString(36) + Math.random().toString(36).slice(2, 6);
  const refreshInspector = () => { if (window.Inspector && !SELECTED) window.Inspector.render(); };
  TPL.list = tplSort(tplLocal());
  const cleanBoard = b => { const c = JSON.parse(JSON.stringify(b)); delete c.id; return c; };
  const validBoard = b => b && typeof b === 'object' && b.root && typeof b.root === 'object' && b.panels && typeof b.panels === 'object';
  (async () => {
    if (!window.claude || !window.claude.use) return;
    const [db, user] = await Promise.all([window.claude.use('db'), window.claude.use('user')]);
    const uid = user ? await user.id() : null;
    if (!db || !uid) return;                                       // no private store in this view: keep the browser copy
    const col = db.doc('data/users/' + uid + '/templates').collection('items');
    let first = true;
    col.onSnapshot(async snap => {
      tplCol = col; TPL.where = 'account';
      TPL.list = tplSort(snap.docs.map(d => Object.assign({ id: d.id }, d.data())));
      refreshInspector();
      if (first) {                                                 // once: move templates saved in this browser into the account
        first = false;
        const local = tplLocal().filter(t => validBoard(t.board) && !TPL.list.some(x => x.id === t.id));
        let moved = 0;
        for (const t of local) { try { await col.doc(t.id).set({ name: t.name, savedAt: t.savedAt, board: t.board }); moved++; } catch (e) { break; } }
        if (moved === local.length) tplLocalSave([]);
        if (moved) N.toast(`${moved} template${moved > 1 ? 's' : ''} from this browser moved to your account`);
      }
    }, () => { tplCol = null; TPL.where = 'browser'; TPL.list = tplSort(tplLocal()); refreshInspector(); });
  })();
  async function tplStore(t) {
    if (tplCol) {
      try { await tplCol.doc(t.id).set({ name: t.name, savedAt: t.savedAt, board: t.board }); N.toast(`Template “${t.name}” saved to your account`); return true; }
      catch (e) { N.toast(e && e.code === 'quota_exceeded' ? 'The template store is full: delete a template first' : 'Could not save to your account (' + ((e && e.code) || 'error') + '); kept in this browser'); }
    }
    const list = tplLocal().filter(x => x.id !== t.id).concat([t]);
    if (!tplLocalSave(list)) { N.toast('This browser refused to store the template; use “Save as file”'); return false; }
    if (!tplCol) { TPL.list = tplSort(list); refreshInspector(); }
    N.toast(`Template “${t.name}” saved in this browser`); return true;
  }
  function saveTemplate(name) {
    const b = cleanBoard(board()), nm = (name || b.name || 'Template').trim();
    const same = TPL.list.find(t => t.name === nm);                  // same name: replace it
    return tplStore({ id: same ? same.id : tplId(), name: nm, savedAt: new Date().toISOString(), board: b });
  }
  function figureFromTemplate(tid) {
    const t = TPL.list.find(x => x.id === tid); if (!t || !validBoard(t.board)) { N.toast('Template not found'); return; }
    const f = padjAll(JSON.parse(JSON.stringify(t.board))); f.id = figId(); f.name = t.name;
    f.panels = f.panels || {}; f.hidden = f.hidden || [];
    ST.figs.push(f); ST.cur = f.id; SELECTED = null; commit();
  }
  async function deleteTemplate(tid) {
    const t = TPL.list.find(x => x.id === tid); if (!t) return;
    if (tplCol) { try { await tplCol.doc(tid).delete(); } catch (e) { N.toast('Could not delete (' + ((e && e.code) || 'error') + ')'); } return; }
    const list = tplLocal().filter(x => x.id !== tid); tplLocalSave(list); TPL.list = tplSort(list); refreshInspector();
  }
  function templateFile(tid) {                                     // a saved template, or the current figure when tid is empty
    const t = tid ? TPL.list.find(x => x.id === tid) : { name: board().name, board: cleanBoard(board()) };
    if (!t) return;
    const body = JSON.stringify({ kind: TPL_KIND, version: 1, name: t.name, savedAt: new Date().toISOString(), board: t.board }, null, 1);
    download(String(t.name).replace(/[^A-Za-z0-9_-]+/g, '_') + '.template.json', new Blob([body], { type: 'application/json' }));
  }
  function importTemplate(file) {
    const r = new FileReader();
    r.onload = () => {
      let o = null; try { o = JSON.parse(r.result); } catch (e) { /* not JSON */ }
      if (!o || o.kind !== TPL_KIND || !validBoard(o.board)) { N.toast('Not a figure template file from this explorer'); return; }
      const t = { id: tplId(), name: String(o.name || o.board.name || 'Imported template').slice(0, 120), savedAt: new Date().toISOString(), board: cleanBoard(o.board) };
      tplStore(t).then(ok => { if (ok) { TPL.list = tplSort(TPL.list.filter(x => x.id !== t.id).concat([t])); figureFromTemplate(t.id); } });
    };
    r.readAsText(file);
  }

  // ------------------------------------------------------------------ public
  window.Composer = {
    TYPES, THEMES, DEFAULT_OPTS, TEMPLATES, board, state: () => ST, selected: () => SELECTED,
    select: id => { SELECTED = id; renderBoard(); }, catsOf: id => CATS.get(id) || [], commit, commitSoon, applyColourTheme, addPanel, previewPanel, deletePanel, hidePanel, duplicate,
    newFigure, duplicateFigure, deleteFigure, resetFigure, composeSvg, illustratorSvg, svgText, MM, PT,
    templates: () => ({ list: TPL.list, where: TPL.where }), saveTemplate, figureFromTemplate, deleteTemplate, templateFile, importTemplate,
    // for the saved-figures tab: compose any stored board without disturbing the open figure
    keepScroll, cleanBoard, validBoard, withBoard, download,
    boardSvg: b => withBoard(b, composeSvg),
    boardIllustratorSvg: b => withBoard(b, illustratorSvg),
    boardSvgText: b => withBoard(b, svgText),
    openBoard(b, name, savedId) {
      const f = padjAll(JSON.parse(JSON.stringify(b))); f.id = figId(); f.name = name || f.name || 'Figure';
      f.panels = f.panels || {}; f.hidden = f.hidden || []; if (savedId) f.savedId = savedId;
      ST.figs.push(f); ST.cur = f.id; SELECTED = null; commit(); return f.id;
    },
  };
  N.renderBoard = renderBoard;
  wireToolbar();
  N.boot();
})();
