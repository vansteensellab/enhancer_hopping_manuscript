/* Nanog Locus Explorer - specs for the enhancer-promoter panels.
   Data: window.EPR (ep_data.js, from EP_rules_DESeq2.Rmd) and window.FIG3 (sort-seq, for protein vs mRNA).
   Each builder returns a spec for Plots.scatterPanel(o, ctx, spec). */
(function () {
  'use strict';
  const E = window.EPR, D = window.FIG3, P = window.Plots, F = window.Fitting;
  const arr = x => Array.isArray(x) ? x : (x == null ? [] : [x]);
  const rowsOf = obj => { if (!obj) return []; const k = Object.keys(obj); const n = arr(obj[k[0]]).length;
    return Array.from({ length: n }, (_, i) => Object.fromEntries(k.map(kk => [kk, arr(obj[kk])[i]]))); };
  const f2 = v => Number.isFinite(v) ? v.toFixed(2) : 'NA';
  const kb = v => (v / 1e3).toFixed(1) + ' kb';

  const EP = { ok: !!E };
  window.EP = EP;
  if (!E) return;
  const ALPHA = (E.meta && E.meta.alpha) || 0.05;
  const SITES = rowsOf(E.sites), PAIRS = rowsOf(E.pairs), DOSE = rowsOf(E.dose), SS = rowsOf(E.sortseq);
  const SECOND = rowsOf(E.second), RFITS = rowsOf(E.fits);
  const SITE = new Map(SITES.map(s => [s.clone, s]));
  EP.sites = SITES; EP.pairs = PAIRS; EP.alpha = ALPHA;

  // ---- the apeglm prior of the shrunken log2FC (24 Nov 2026) --------------------------------------------------------------------
  // ase_shr / shr_enh are apeglm estimates with ONE prior scale for all sites, estimated on the paper's testing family (EP_rules_DESeq2.Rmd,
  // chunk shrinkage; E.meta.shrink). From 25 Sep to 24 Nov 2026 every site had its own scale, from its genes within ±250 kb; at 5 of 39 sites that
  // scale sat on apeglm's lower bound and set every moderate effect to 0 (Npl at cl158, padj 0.03). Those values are exported as ase_shr_site /
  // shr_enh_site; a figure draws them with board.shrinkPrior = 'site' (Figure settings, "Shrinkage prior (apeglm)"). Every panel reads r.ase_shr /
  // r.shr_enh, which follow that setting (getters installed by EP.applyShrinkPrior, also on the rows of gw.js).
  EP.SHRINK = (E.meta && E.meta.shrink) || null;
  EP.hasSiteShrink = PAIRS.some(r => r.ase_shr_site != null);
  EP.shrinkMode = () => { const N = window.NLE, b = N && N.board ? N.board() : null; return b && b.shrinkPrior === 'site' && EP.hasSiteShrink ? 'site' : 'one'; };
  EP.shrinkScaleTxt = () => EP.SHRINK && Number.isFinite(+EP.SHRINK.prior_scale_log2) ? (+EP.SHRINK.prior_scale_log2).toFixed(2) : null;
  EP.applyShrinkPrior = rows => {
    if (!EP.hasSiteShrink) return rows;
    rows.forEach(r => {
      const a = r.ase_shr, e = r.shr_enh;
      Object.defineProperty(r, 'ase_shr', { get: () => EP.shrinkMode() === 'site' ? r.ase_shr_site : a, enumerable: true, configurable: true });
      Object.defineProperty(r, 'shr_enh', { get: () => EP.shrinkMode() === 'site' ? r.shr_enh_site : e, enumerable: true, configurable: true });
    });
    return rows;
  };
  EP.applyShrinkPrior(PAIRS);

  // ---- the Nanog TAD: which site is a 'locus' site and which an 'ectopic' one (15 Nov 2026) -----------------------------------
  // The export (ep_data.js, EP_rules_DESeq2.Rmd: EP_LOCUS_RNG) classed a chr6 site as 'locus' inside chr6:122.3–123.0 Mb. The Nanog TAD is now defined as chr6:122.3–122.9 Mb, which
  // makes cl148 (chr6:122,996,567) an ectopic site. EP.TAD is that range. A figure can keep the earlier one: board.tadEnd = 123000000 (Figure settings, "Nanog TAD"); unset = EP.TAD.end.
  // A site's class is worked out here from its chromosome and position, for the two exported classes 'locus' and 'ectopic' only (WT and second copy stay as exported); every panel
  // that splits sites into Nanog-TAD and ectopic (pairs, baseline, ladder, E-P rules, legends) asks EP.kindOf, never the exported kind.
  EP.TAD = { start: 122300000, end: 122900000, endOld: 123000000 };
  EP.tadEnd = () => { const N = window.NLE, b = N && N.board ? N.board() : null, v = b ? +b.tadEnd : NaN; return Number.isFinite(v) && v > EP.TAD.start ? v : EP.TAD.end; };
  EP.tadRange = () => [EP.TAD.start, EP.tadEnd()];
  EP.kindOfClone = (clone, raw) => {
    if (raw !== 'locus' && raw !== 'ectopic') return raw;
    const s = SITE.get(clone); if (!s || s.chr !== 'chr6' || !Number.isFinite(+s.pos)) return raw;
    return +s.pos > EP.TAD.start && +s.pos < EP.tadEnd() ? 'locus' : 'ectopic';
  };
  EP.kindOf = r => EP.kindOfClone(r.clone, r.kind);
  // ---- clones left out of the paper (16 Nov 2026) --------------------------------------------------------------------------------
  // cl65 (ectopic, chr9:100,089,931) is not used in the paper: the RNA-seq analysis was evaluated without it. The exported data (ep_data.js, explorer_data.js) still hold it, and its DESeq2
  // values were computed with it in the models (the effect of leaving it out is at most ~1e-3 log2 and changes no significance class). EP.LEFT_OUT is that list; every panel that draws sites, pairs
  // or lanes (pairs, baseline, ladder, E-P rules, the E-P tab, the legends) skips these clones unless the figure keeps them: board.keepLeftOut = true (Figure settings, "Clones left out of the paper").
  // The data tabs (Samples, QC, Gene) are inventories of the exported data and still list them. The double-enhancer (MVS) lines are not on this list; their handling is unchanged.
  EP.LEFT_OUT = ['cl65'];
  EP.leftOutOn = () => { const N = window.NLE, b = N && N.board ? N.board() : null; return !(b && b.keepLeftOut === true); };
  EP.isLeftOut = clone => EP.LEFT_OUT.includes(clone) && EP.leftOutOn();
  EP.keepClone = clone => !EP.isLeftOut(clone);
  EP.sitesNow = () => SITES.filter(s => EP.keepClone(s.clone));
  EP.kindCount = k => EP.sitesNow().filter(s => EP.kindOfClone(s.clone, s.kind) === k).length;

  // ---- multiple testing of site × gene pairs ----------------------------------------
  // The p-values are fixed (one DESeq2 model per site, dispersions from all expressed genes); the figure's padj switch (toolbar)
  // chooses the Benjamini–Hochberg family, as exported by EP_rules_DESeq2.Rmd:
  //   local (board.scope 'locus', the default): every site × gene pair within ±family_window (1 Mb), all sites and all gene
  //     types together (in_family: ase_q, tot_q)
  //   genome-wide ('genome'): per site, every gene that site's model tested (ase_qg, tot_qg; exports from 27 Sep 2026 on)
  // Which pairs a panel draws (distance from the site, gene types) is a display choice and never changes a padj.
  const META = E.meta || {};
  EP.WINDOW_BP = META.window || 200000;                                // the Rmd's analysis window: default distance of the panels
  EP.FAMILY_BP = META.family_window || META.window || 200000;          // the BH family; nothing is drawn beyond it
  EP.EXPORT_BP = META.export_window || 250000;
  const kbTxt = bp => bp >= 1e6 ? bp / 1e6 + ' Mb' : bp / 1e3 + ' kb';
  EP.hasGenome = PAIRS.some(r => r.ase_qg != null || r.tot_qg != null);
  EP.scopeNow = () => { const N = window.NLE, b = N && N.board ? N.board() : null; return b && b.scope === 'genome' && EP.hasGenome ? 'genome' : 'local'; };
  EP.familyLabel = () => EP.scopeNow() === 'genome' ? 'per site, every gene its model tested (BH, genome-wide)'
    : `all site × gene pairs within ±${kbTxt(EP.FAMILY_BP)}, all sites and gene types (BH, local)`;
  EP.familyShort = () => EP.scopeNow() === 'genome' ? 'genome-wide, per site' : `local: all pairs within ±${kbTxt(EP.FAMILY_BP)}`;
  Object.defineProperty(EP, 'FAMILY_LABEL', { get: EP.familyLabel });
  Object.defineProperty(EP, 'FAMILY_SHORT', { get: EP.familyShort });
  // padj of a pair in the current family; null = not tested (too few allelic reads, or outside the family)
  EP.q = (r, which) => {
    if (!r) return null;
    const v = EP.scopeNow() === 'genome' ? (which === 'tot' ? r.tot_qg : r.ase_qg) : (r.in_family ? (which === 'tot' ? r.tot_q : r.ase_q) : null);
    return v == null ? null : v;
  };
  EP.inFamily = r => !!r.in_family;
  EP.window = () => EP.WINDOW_BP;
  EP.maxWindow = () => EP.FAMILY_BP;
  EP.typeOk = (r, types) => types !== 'coding' || r.type === 'protein_coding' || r.gene === 'GFP';
  // the per-site / pooled switch is gone; these keep saved figures and older callers working
  EP.scope = 'family'; EP.SCOPES = { family: EP.FAMILY_LABEL };
  EP.setScope = () => {}; EP.parseFamily = () => {}; EP.familyValue = () => 'family';
  EP.familyOptions = () => [['family', EP.FAMILY_LABEL, false]];
  EP.pairOf = (clone, gene) => PAIRS.find(r => r.clone === clone && r.gene === gene);

  // ---- predictors ------------------------------------------------------------------
  EP.X = {
    dist: { label: 'Distance to the TSS', unit: 'bp', xin: v => 1 / Math.max(v, 100) },
    rcmc: { label: 'RCMC contact (per 1000)', xin: v => v },
    rcmc_decay: { label: 'RCMC distance decay (per 1000)', xin: v => v },
    rcmc_iaa: { label: 'RCMC contact, RAD21 depleted (per 1000)', xin: v => v },
    microc: { label: 'micro-C contact, 2 kb (balanced)', xin: v => v },
  };
  EP.PAIR_X = {
    dist: { label: '|TSS − site| (kb)', get: r => Math.abs(r.dist) / 1e3, log: false },
    distlog: { label: '|TSS − site|', get: r => Math.max(Math.abs(r.dist), 100), log: true, unit: 'bp' },
    c1k: { label: 'micro-C contact, site–TSS (1 kb)', get: r => r.c1k, log: true },
    c2k: { label: 'micro-C contact, site–TSS (2 kb)', get: r => r.c2k, log: true },
    c5k: { label: 'micro-C contact, site–TSS (5 kb)', get: r => r.c5k, log: true },
    oe2k: { label: 'micro-C observed/expected (2 kb)', get: r => r.oe2k, log: true },
  };
  EP.PAIR_Y = {
    shr_enh: { label: 'log2FC, enhancer allele (shrunken)', get: r => r.shr_enh, q: r => EP.q(r, 'ase') },
    lfc_enh: { label: 'log2FC, enhancer allele', get: r => r.lfc_enh, se: r => r.ase_se, q: r => EP.q(r, 'ase') },
    tot_lfc: { label: 'log2FC, total counts', get: r => r.tot_lfc, se: r => r.tot_se, q: r => EP.q(r, 'tot') },
  };

  function curveFor(fit, xVar, xLo, xHi, k) {           // display-space curve for a fit in model space
    const pts = [], lo = Math.log10(xLo), hi = Math.log10(xHi);
    for (let i = 0; i <= (k || 120); i++) { const xv = Math.pow(10, lo + (hi - lo) * i / (k || 120)); pts.push([xv, fit.f(EP.X[xVar] ? EP.X[xVar].xin(xv) : xv)]); }
    return pts;
  }
  function rRef(set, x) { return RFITS.find(r => r.set === set && r.x === x); }

  // ---- dose-response: RNA-seq clones or sort-seq integrations in the Nanog locus ----------------
  // o: source 'rna'|'sortseq', readout 'Nanog'|'GFP', datasets [..], x, intragenic 'off' (default: not marked, fitted)|'exclude'|'include'|'hide', fit, labels
  //    colorBy 'screen' (default) | 'side': points coloured by the side of the readout's TSS they sit on (upColor, downColor);
  //    sideRef 'gene' (default: upstream = 5' of the readout gene, Nanog on +, the GFP reporter on -) | 'coord' (upstream = a lower chr6
  //    coordinate than the TSS, as rel_nanog in the Figure 3 Rmd). With sides, several screens are told apart by shape and the fits are grey.
  const TSS = (E.meta && E.meta.tss) || { Nanog: 122707568, GFP: 122702618 }, TSS_STRAND = { Nanog: '+', GFP: '-' };
  EP.SIDE_COL = { up: '#d6604d', down: '#4393c3' };
  EP.sideOf = (pos, readout, ref) => {
    const t = TSS[readout] != null ? TSS[readout] : TSS.Nanog, left = +pos < t;
    return (ref === 'coord' || (TSS_STRAND[readout] || '+') === '+') ? (left ? 'up' : 'down') : (left ? 'down' : 'up');
  };
  const SET_SHAPES = ['circle', 'triangle', 'square', 'diamond'];
  EP.doseSpec = function (o, pal, colorOf) {
    const xv = o.x || 'rcmc', X = EP.X[xv], mode = o.intragenic || 'off', mark = mode !== 'off';
    const sets = o.source === 'sortseq' ? (o.datasets && o.datasets.length ? o.datasets : ['HP2396']) : [o.readout || 'Nanog'];
    const pts = [], curves = [], stats = [], legend = [];
    const bySide = o.colorBy === 'side', sideCol = sd => (sd === 'up' ? o.upColor || EP.SIDE_COL.up : o.downColor || EP.SIDE_COL.down);
    const readoutOf = set => (o.source === 'sortseq' ? (set === 'HP2396_GFP' ? 'GFP' : 'Nanog') : set);
    const setCol = s => (o.colors && o.colors[s]) || colorOf(s);
    sets.forEach((set, si) => {
      const rows = o.source === 'sortseq' ? SS.filter(r => r.set === set) : DOSE.filter(r => r.readout === set);
      const col = bySide ? (o.fitColor || '#333333') : setCol(set), setShape = bySide && sets.length > 1 ? SET_SHAPES[si % SET_SHAPES.length] : null;
      const use = rows.filter(r => Number.isFinite(r[xv]) && r[xv] > 0 && (mode !== 'exclude' || !r.intragenic));
      rows.forEach(r => {
        if (!Number.isFinite(r[xv]) || r[xv] <= 0 || (mode === 'hide' && r.intragenic)) return;
        const y = o.source === 'sortseq' ? r.y : r.lfc;
        const se = o.source === 'sortseq' ? null : r.se;
        const side = r.pos != null ? EP.sideOf(r.pos, readoutOf(set), o.sideRef) : null;
        pts.push({ x: r[xv], y, ylo: o.source === 'sortseq' ? (o.ciBars ? r.lo : null) : y - se, yhi: o.source === 'sortseq' ? (o.ciBars ? r.hi : null) : y + se,
          color: bySide && side ? sideCol(side) : col, side, shape: mark && r.intragenic ? 'diamond' : setShape, alpha: mark && r.intragenic ? 0.45 : (o.source === 'sortseq' ? 0.6 : 0.9),
          r: o.source === 'sortseq' ? 0.8 : 1, id: r.clone, label: r.clone, labelSig: !!o.labels,
          tip: { title: o.source === 'sortseq' ? `${set} · chr6:${(+r.pos).toLocaleString('en-US')} (${r.strand})` : `${r.clone} · ${set}`,
                 rows: [[o.source === 'sortseq' ? 'log2 MFI' : 'log2FC vs Δ-5SE', f2(y) + (se ? ' ± ' + f2(se) : '')],
                        ['distance to TSS', kb(r.dist)], ['RCMC contact', f2(r.rcmc)], ['micro-C (2 kb)', r.microc != null ? (+r.microc).toPrecision(2) : 'NA']]
                        .concat(side ? [['side of the ' + readoutOf(set) + ' TSS', side === 'up' ? 'upstream' : 'downstream']] : [])
                        .concat(r.intragenic ? [['inside gene body', r.body]] : []) } });
      });
      if (o.fit !== false && use.length >= 5) {
        const fit = F.fitHill(use.map(r => X.xin(r[xv])), use.map(r => o.source === 'sortseq' ? r.y : r.lfc), 'log2');
        if (fit) {
          const xs = use.map(r => r[xv]);
          curves.push({ pts: curveFor(fit, xv, Math.min(...xs), Math.max(...xs)), color: col, width: 1.3, dash: bySide && sets.length > 1 ? [null, '5 3', '2 2', '6 2 1.5 2'][si % 4] : null });
          const rho = P.spearman(use.map(r => r[xv]), use.map(r => o.source === 'sortseq' ? r.y : r.lfc));
          const half = xv === 'dist' ? 1 / fit.K : fit.K;
          const ref = mode === 'exclude' ? rRef(set, xv) : null;
          stats.push({ text: `${sets.length > 1 ? set + ': ' : ''}ρ = ${(xv === 'dist' ? -rho : rho).toFixed(2)}${ref ? ` [${(+ref.rho_lo).toFixed(2)}, ${(+ref.rho_hi).toFixed(2)}]` : ''}, n = ${use.length}`, color: sets.length > 1 ? col : null });
          if (o.fitStats) stats.push({ text: `half-max ${xv === 'dist' ? kb(half) : half.toPrecision(2)}, Hill n = ${fit.n.toFixed(2)}`, color: sets.length > 1 ? col : null });
        }
      }
      if (bySide) { if (sets.length > 1) legend.push({ label: set, color: '#777777', shape: setShape }); }
      else if (sets.length > 1 || o.legendAlways) legend.push({ label: set, color: col });
    });
    if (bySide) {                                                     // the two sides lead the legend (fixed labels: per-side trend lines are keyed by them); their counts go in the stats
      const n = sd => pts.filter(p => p.side === sd).length;
      legend.unshift({ label: 'upstream of the TSS', color: sideCol('up') }, { label: 'downstream of the TSS', color: sideCol('down') });
      stats.push({ text: `upstream n = ${n('up')}, downstream n = ${n('down')}` + (o.sideRef === 'coord' ? ' (by chr6 coordinate)' : '') });
    }
    if (mark && mode !== 'hide' && pts.some(p => p.shape === 'diamond')) legend.push({ label: 'intragenic' + (mode === 'exclude' ? ' (not fitted)' : ''), color: pal.muted, shape: 'diamond' });
    return { xlab: X.label, ylab: o.source === 'sortseq' ? 'log2 MFI (vs integrations outside the locus)' : `log2FC ${sets.join('/')} vs Δ-5SE`,
             xlog: true, xunit: X.unit, pts, curves, hlines: [0], stats, legend };
  };

  // ---- genes near every re-integration site -------------------------------------------------------
  // o: x (PAIR_X key), y (PAIR_Y key), kinds [...], window (bp), gfp (bool), sigOnly labels
  EP.pairsFiltered = function (o) {
    const kinds = o.kinds && o.kinds.length ? o.kinds : ['ectopic', 'locus'], w = Math.min(o.window || EP.window(), EP.maxWindow());
    return PAIRS.filter(r => EP.keepClone(r.clone) && kinds.includes(EP.kindOf(r)) && Math.abs(r.dist) <= w && EP.inFamily(r) && EP.typeOk(r, o.types) && (o.gfp || r.gene !== 'GFP'));
  };
  // per site type: the colour of its significant points and its point shape (o.kindStyle[kind] = { sig, shape });
  // by default every type takes o.sigColor and the shape it always had
  const KIND_SHAPE = { ectopic: 'circle', locus: 'triangle', 'second copy': 'square', WT: 'diamond' };
  EP.KIND_NAME = { ectopic: 'ectopic site', locus: 'Nanog-locus site', 'second copy': 'second −5SE site', WT: 'WT clone' };
  EP.KIND_SHAPE = KIND_SHAPE;
  const kindSig = (o, k) => ((o.kindStyle || {})[k] || {}).sig || o.sigColor || '#b2182b';
  const kindShape = (o, k) => ((o.kindStyle || {})[k] || {}).shape || KIND_SHAPE[k] || 'circle';
  EP.kindSig = kindSig; EP.kindShape = kindShape;
  // correlation lines for the statistics text: o.corr 'pearson' | 'spearman' | 'both' (none when unset, unless def), over the point
  // sets in o.corrSets ('all', 'sig', 'ns', 'kind:<kind>', 'sigkind:<kind>'); Pearson on the plotted scale (log10 on a log axis)
  EP.corrSetName = (k, kinds) => k === 'all' ? 'all pairs' : k === 'sig' ? `padj < ${ALPHA}` : k === 'ns' ? 'not significant'
    : k.startsWith('sigkind:') ? `padj < ${ALPHA}, ${EP.KIND_NAME[k.slice(8)] || k.slice(8)}s` : (EP.KIND_NAME[k.slice(5)] || k.slice(5)) + 's';
  function corrLines(o, pts, xlog, def, note) {
    const kind = o.corr || def; if (!kind || kind === 'none') return [];
    const sets = Array.isArray(o.corrSets) && o.corrSets.length ? o.corrSets : ['all'];
    const pick = k => k === 'all' ? pts : k === 'sig' ? pts.filter(p => p.sig) : k === 'ns' ? pts.filter(p => !p.sig)
      : k.startsWith('sigkind:') ? pts.filter(p => p.sig && p.kind === k.slice(8)) : pts.filter(p => p.kind === k.slice(5));
    const one = (k, xs, ys) => { const c = P.corTest(xs, ys, k); return c && Number.isFinite(c.r) ? `${k === 'spearman' ? 'Spearman ρ' : 'Pearson r'} = ${c.r.toFixed(2)} (p = ${P.fmtP(c.p)})` : null; };
    return sets.map(set => {
      const q = pick(set).filter(p => Number.isFinite(xlog ? Math.log10(p.x) : p.x) && Number.isFinite(p.y));
      const lab = sets.length > 1 || set !== 'all' ? EP.corrSetName(set) + ': ' : '';
      if (q.length < 3) return `${lab}too few points for a correlation (n = ${q.length})`;
      const xs = q.map(p => xlog ? Math.log10(p.x) : p.x), ys = q.map(p => p.y);
      const txt = (kind === 'both' ? [one('pearson', xs, ys), one('spearman', xs, ys)] : [one(kind, xs, ys)]).filter(Boolean).join(', ');
      return `${lab}${txt}, n = ${q.length}` + (kind !== 'spearman' && note ? ' · ' + note : '');
    });
  }
  EP.corrLines = corrLines;
  function pairPoint(r, x, Y, o) {
    const kd = EP.kindOf(r), nsCol = o.nsColor || '#9a9a9a', sigCol = kindSig(o, kd);
    const q = Y.q(r), sig = q != null && q < ALPHA, se = Y.se ? Y.se(r) : null;
    return { x, y: Y.get(r), ylo: o.errorBars && se ? Y.get(r) - se : null, yhi: o.errorBars && se ? Y.get(r) + se : null,
        color: sig ? sigCol : nsCol, alpha: sig ? 0.95 : 0.5, r: sig ? 1.15 : 0.85, z: sig ? 1 : 0,
        shape: kindShape(o, kd), kind: kd, sig,
        label: r.gene, labelSig: sig, italic: true, labelColor: sig ? sigCol : null,
        tip: { title: `${r.gene} · ${r.clone} (${kd})`, rows: [['log2FC, enhancer allele', f2(r.lfc_enh) + (r.ase_se != null ? ' ± ' + f2(r.ase_se) : '')],
          ['padj allele-specific', P.fmtP(EP.q(r, 'ase'))], ['log2FC total', f2(r.tot_lfc)], ['padj total', P.fmtP(EP.q(r, 'tot'))], ['padj family', EP.FAMILY_SHORT],
          ['TSS − site', kb(r.dist)], ['micro-C (2 kb)', r.c2k != null ? (+r.c2k).toPrecision(2) : 'NA'], ['TPM in reference, both alleles', r.tpm_ref != null ? (+r.tpm_ref).toPrecision(3) : 'NA'], ['TPM in reference, enhancer allele', EP.baseOf(r, 'allele') != null ? (+EP.baseOf(r, 'allele')).toPrecision(3) : 'NA'],
          ['enhancer allele', (SITE.get(r.clone) || {}).allele_use || 'unknown'], ['allele', r.allele_status]].concat(r.local_flag ? [['local copy-number shift', 'corrected']] : []) },
        click: o.onGene ? (() => o.onGene(r.gene)) : null };
  }
  EP.pairsSpec = function (o, pal, noCorr) {
    const X = EP.PAIR_X[o.x || 'dist'], Y = EP.PAIR_Y[o.y || 'shr_enh'];
    const sigCol = o.sigColor || '#b2182b', nsCol = o.nsColor || '#9a9a9a';
    const pts = EP.pairsFiltered(o).filter(r => Number.isFinite(Y.get(r)) && Number.isFinite(X.get(r))).map(r => pairPoint(r, X.get(r), Y, o));
    const nsig = pts.filter(p => p.labelSig).length;
    const shown = ['ectopic', 'locus', 'second copy', 'WT'].filter(k => pts.some(p => p.kind === k));
    // one significant colour for all site types (the default): one 'padj <' entry; otherwise one per type, in its colour and shape
    const perKind = new Set(shown.map(k => kindSig(o, k))).size > 1;
    const legend = (perKind ? shown.map(k => ({ label: `padj < ${ALPHA}, ${EP.KIND_NAME[k] || k}`, color: kindSig(o, k), shape: kindShape(o, k), match: p => p.sig && p.kind === k }))
        : [{ label: `padj < ${ALPHA}`, color: sigCol, match: p => p.sig }])
      .concat([{ label: 'not significant', color: nsCol, match: p => !p.sig }],
        shown.length > 1 ? shown.map(k => ({ label: EP.KIND_NAME[k] || k, color: pal.ink2, shape: kindShape(o, k), match: p => p.kind === k })) : []);
    return { xlab: X.label, ylab: Y.label, xlog: X.log, xunit: X.unit, pts, hlines: [0],
             stats: [`${pts.length} site × gene pairs, ${nsig} with padj < ${ALPHA}`].concat(noCorr ? [] : corrLines(o, pts, X.log, null, X.log ? 'Pearson on log10 x' : null)),
             legend };
  };
  // Baseline = the promoter's expression without the −5SE nearby. For an allele-specific fold-change that is the
  // enhancer allele in the reference (Δ-5SE) clones: for Nanog ~45 TPM on 129/Sv, not the ~840 TPM of both alleles,
  // which is mostly the CAST/EiJ allele driven by its own −5SE. The GFP reporter exists only on 129/Sv.
  const baseAllele = r => r.gene === 'GFP' ? r.tpm_ref : r.tpm_enh_ref;
  EP.baseOf = (r, mode) => mode === 'total' ? r.tpm_ref : baseAllele(r);
  EP.baselineSpec = function (o, pal) {
    const spec = EP.pairsSpec(o, pal, true), Y = EP.PAIR_Y[o.y || 'shr_enh'];
    const mode = o.base || ((o.y || 'shr_enh') === 'tot_lfc' ? 'total' : 'allele');
    // x: TPM on a log axis (TPM > 0 only), or log10(TPM + 1) on a linear axis, which keeps the genes with no reads
    const l1p = o.baseLog === 'log1p';
    spec.pts = EP.pairsFiltered(o).filter(r => Number.isFinite(Y.get(r)) && (l1p ? EP.baseOf(r, mode) >= 0 : EP.baseOf(r, mode) > 0))
      .map(r => pairPoint(r, l1p ? Math.log10(EP.baseOf(r, mode) + 1) : EP.baseOf(r, mode), Y, o));
    // correlation on the plotted scale: log10(TPM) or log10(TPM + 1) against the fold-change
    const what = mode === 'total' ? 'Expression in the Δ-5SE reference clones, both alleles' : 'Expression of the enhancer allele in the Δ-5SE reference clones';
    return Object.assign(spec, { xlab: what + (l1p ? ', log10(TPM + 1)' : ' (TPM)'), xlog: !l1p, xunit: null,
      stats: corrLines(o, spec.pts, !l1p, 'pearson', l1p ? 'on log10(TPM + 1)' : 'on log10(TPM)') });
  };

  // ---- a second -5SE on the CAST allele: additive or multiplicative? --------------------------------
  EP.addMultSpec = function (o, pal) {
    const view = o.view || 'mult', b1 = E.meta.base_tpm.single_129;
    const single = DOSE.filter(r => r.readout === 'Nanog' && Number.isFinite(r.rcmc) && r.rcmc > 0 && (o.intragenic !== 'exclude' || !r.intragenic));
    const yS = r => view === 'mult' ? r.lfc : b1 * (Math.pow(2, r.lfc) - 1);
    const eS = r => view === 'mult' ? r.se : b1 * Math.LN2 * Math.pow(2, r.lfc) * r.se;
    const cSingle = o.singleColor || pal.ink2, cWT = o.wtColor || '#2166ac', cSecond = o.secondColor || '#b2182b';
    const pts = single.map(r => ({ x: r.rcmc, y: yS(r), ylo: yS(r) - eS(r), yhi: yS(r) + eS(r), color: r.group === 'WT' ? cWT : cSingle, id: r.clone, label: r.clone,
      tip: { title: r.clone + (r.group === 'WT' ? ' (WT)' : ' (single copy, 129/Sv)'), rows: [['log2FC vs Δ-5SE', f2(r.lfc) + ' ± ' + f2(r.se)], ['TPM added', Math.round(b1 * (Math.pow(2, r.lfc) - 1)).toString()], ['RCMC contact', f2(r.rcmc)]] } }));
    SECOND.forEach(r => {
      const y = view === 'mult' ? r.lfc : r.add, e = view === 'mult' ? r.se : r.add_se;
      pts.push({ x: r.x, y, ylo: y - e, yhi: y + e, color: cSecond, shape: 'square', r: 1.2, z: 2, id: r.clone, label: r.clone, labelSig: true, labelColor: cSecond,
        tip: { title: r.clone + ' (second −5SE, CAST/EiJ)', rows: [['log2FC vs WT (CAST allele)', f2(r.lfc) + ' ± ' + f2(r.se)], ['TPM added', Math.round(r.add) + ' ± ' + Math.round(r.add_se)],
          ['single copy at this contact', view === 'mult' ? `${f2(r.pred_lfc)} [${f2(r.pred_lfc_lo)}, ${f2(r.pred_lfc_hi)}]` : `${Math.round(r.pred_add)} [${Math.round(r.pred_add_lo)}, ${Math.round(r.pred_add_hi)}]`],
          ['RCMC contact', f2(r.x)]] } });
    });
    const fit = F.fitHill(single.map(r => r.rcmc), single.map(yS), view === 'mult' ? 'log2' : 'lin');
    const xs = pts.map(p => p.x);
    const curves = fit ? [{ pts: curveFor(fit, 'rcmc', Math.min(...xs), Math.max(...xs)), color: cSingle, width: 1.2 }] : [];
    return { xlab: 'RCMC contact with the Nanog promoter', ylab: view === 'mult' ? 'log2FC, enhancer allele' : 'TPM added to the enhancer allele',
             xlog: true, pts, curves, hlines: [0], title: o.showTitle === false ? null : (view === 'mult' ? 'Multiplicative' : 'Additive'),
             legend: [{ label: 'single copy (129/Sv) vs Δ-5SE', color: cSingle }, { label: 'WT', color: cWT }, { label: 'second copy (CAST/EiJ) vs WT', color: cSecond, shape: 'square' }] };
  };

  // ---- protein (sort-seq, near each clone's site) against mRNA (DESeq2) --------------------------
  // The same panel with the sort-seq on the y axis swapped for the mRNA of another gene (o.yMode 'mrna', 13 Nov 2026): log2FC of o.ygene (default GFP) against that of
  // o.xgene (default Nanog), one point per clone, error bars the SEs of the two DESeq2 estimates; the trend lines, bands, statistics and reference lines are those of the protein view.
  EP.mrnaPairSpec = function (o, ctx) {
    const gx = o.xgene || 'Nanog', gy = o.ygene || 'GFP', needG = gx === 'GFP' || gy === 'GFP';
    const cls = D.clones.filter(c => (c.group === 'WT' || c.group === 'locus') && c.chr === 'chr6' && c.pos != null && (!needG || c.has_gfp) && !(o.exclude || []).includes(c.clone));
    const A = new Map(ctx.cloneEffects(gx, cls, { shrunk: !!o.shrunk }).map(r => [r.clone, r])), B = new Map(ctx.cloneEffects(gy, cls, { shrunk: !!o.shrunk }).map(r => [r.clone, r]));
    const se = (v, e) => (Number.isFinite(e) ? v + e : null), col = o.color || (gy === 'GFP' ? ctx.geneColor('GFP') : ctx.pal.ink);
    const pts = [];
    cls.forEach(c => {
      const ea = A.get(c.clone), eb = B.get(c.clone); if (!ea || !eb || !Number.isFinite(ea.lfc) || !Number.isFinite(eb.lfc)) return;
      pts.push({ x: ea.lfc, y: eb.lfc, xlo: se(ea.lfc, -ea.se), xhi: se(ea.lfc, ea.se), ylo: se(eb.lfc, -eb.se), yhi: se(eb.lfc, eb.se), color: col, id: c.clone, label: c.clone, labelSig: !!o.cloneLabels,
        tip: { title: c.clone, rows: [[gx + ' mRNA log2FC', f2(ea.lfc) + (Number.isFinite(ea.se) ? ' ± ' + f2(ea.se) : '')], [gy + ' mRNA log2FC', f2(eb.lfc) + (Number.isFinite(eb.se) ? ' ± ' + f2(eb.se) : '')]] } });
    });
    if (!pts.length) return { pts: [], empty: 'No clones with both values' };
    const a = pts.map(p => p.x), b = pts.map(p => p.y), stats = [], curves = [];
    if (pts.length >= 3) {
      stats.push(`Pearson r = ${P.pearson(a, b).toFixed(2)}`, `Spearman ρ = ${P.spearman(a, b).toFixed(2)}`, `n = ${pts.length} clones`);
      if (o.showRms) stats.push(`RMS distance from y = x: ${Math.sqrt(a.reduce((q, v, i) => q + (b[i] - v) * (b[i] - v), 0) / a.length).toFixed(2)} log2`);
      if (o.lsFit !== false) { const L = P.fitLineXY(a, b, o.trendMethod || 'ols'), lo = Math.min(...a), hi = Math.max(...a); if (L) curves.push({ pts: [[lo, L.k * lo + L.b], [hi, L.k * hi + L.b]], color: o.fitColor || '#3366dd', width: 1 }); }
    }
    return { xlab: `${gx} mRNA, log2FC`, ylab: `${gy} mRNA, log2FC`, pts, curves, identity: o.identity !== false, hlines: [0], vlines: [], stats, xSE: true, ySE: true };
  };
  EP.proteinSpec = function (o, ctx) {
    if (o.yMode === 'mrna') return EP.mrnaPairSpec(o, ctx);
    // o.ssVersion 'orig': the sort-seq integrations as first processed (explorer_data.js); the default (new): the re-run (ss_protein_rerun.js, from data_rerun/)
    const ds = o.dataset || 'HP2396', RRS = o.ssVersion === 'rerun' ? window.FIG3_SORTSEQ_RERUN : (window.FIG3_SORTSEQ_TUBES || window.FIG3_SORTSEQ_RERUN), newSS = o.ssVersion !== 'orig' && RRS && RRS.sortseq && RRS.sortseq[ds],
      ss = newSS || (D.sortseq && D.sortseq[ds]);
    const readout = ds === 'HP2396_GFP' ? 'GFP' : 'Nanog', w = o.window || D.protein_window || 1500;
    if (!ss) return { pts: [], empty: 'No sort-seq data exported' };
    let pos = arr(ss.pos), val = arr(ss.lfc);
    // The GFP screen with what it has left out so far (4 Nov 2026; hop_ver.js has the same two settings for the hopping panels): the tables hold neither chr6:122,704,818,
    // the brightest integration (o.gfpOutlier 'excluded' = left out, as before; default = included) nor the integrations in the 5' UTR and exons of Nanog (o.nanogExons 'left' =
    // left out, as before; default = included). Their rows are extras of the same version (ss_protein_*.js .extra, .extra_orig; protein_extras.R); a median per window needs no order.
    if (ds === 'HP2396_GFP') {
      const XR = o.ssVersion === 'orig' ? (window.FIG3_SORTSEQ_RERUN || {}).extra_orig : RRS && RRS.extra;
      const ex = ((XR || {}).HP2396_GFP || []).filter(r => (r.k === 'o' ? o.gfpOutlier !== 'excluded' : o.nanogExons !== 'left'));
      if (ex.length) { pos = pos.concat(ex.map(r => r.pos)); val = val.concat(ex.map(r => r.lfc)); }
    }
    // a different autofluorescence for the GFP screen (o.gfpAf, hop_ver.js): every integration is recalculated before the median of its window is taken; one at or below it has no value and is left out
    const afMap = ds === 'HP2396_GFP' && window.HOP && window.HOP.gfpAfMap ? window.HOP.gfpAfMap(o) : null;
    if (afMap) val = val.map(afMap);
    const cls = D.clones.filter(c => (c.group === 'WT' || c.group === 'locus') && c.chr === 'chr6' && c.pos != null && (readout !== 'GFP' || c.has_gfp) && !(o.exclude || []).includes(c.clone));
    const eff = new Map(ctx.cloneEffects(readout, cls, { shrunk: !!o.shrunk }).map(r => [r.clone, r]));
    const pts = [];
    cls.forEach(c => {
      const e = eff.get(c.clone); if (!e) return;
      const v = []; for (let i = 0; i < pos.length; i++) if (Math.abs(pos[i] - c.pos) <= w && Number.isFinite(val[i])) v.push(val[i]);
      if (!v.length) return;
      const s = v.sort((a, b) => a - b), med = P.quantile(s, 0.5);
      pts.push({ x: e.lfc, y: med, xlo: e.lfc - (e.se || 0), xhi: e.lfc + (e.se || 0), ylo: s.length > 1 ? P.quantile(s, 0.25) : null, yhi: s.length > 1 ? P.quantile(s, 0.75) : null,
        color: readout === 'GFP' ? ctx.geneColor('GFP') : (o.color || ctx.pal.ink), id: c.clone, label: c.clone, labelSig: !!o.cloneLabels,
        tip: { title: c.clone, rows: [[readout + ' mRNA log2FC', f2(e.lfc) + (Number.isFinite(e.se) ? ' ± ' + f2(e.se) : '')], ['protein, median log2 MFI', f2(med)],
          ['integrations within ±' + (w / 1e3) + ' kb', v.length.toString()], ['interquartile range', s.length > 1 ? f2(P.quantile(s, 0.25)) + ' – ' + f2(P.quantile(s, 0.75)) : '—']] } });
    });
    const a = pts.map(p => p.x), b = pts.map(p => p.y), stats = [], curves = [];
    if (pts.length >= 3) {
      stats.push(`Pearson r = ${P.pearson(a, b).toFixed(2)}`, `Spearman ρ = ${P.spearman(a, b).toFixed(2)}`, `n = ${pts.length} clones`);
      if (afMap || (o.showRms && ds === 'HP2396_GFP')) stats.push(`RMS distance from y = x: ${Math.sqrt(a.reduce((q, v, i) => q + (b[i] - v) * (b[i] - v), 0) / a.length).toFixed(2)} log2`);   // a corrected GFP screen: how close it lands on the RNA-seq
      if (o.lsFit !== false) { const L = P.fitLineXY(a, b, o.trendMethod || 'ols'), lo = Math.min(...a), hi = Math.max(...a); if (L) curves.push({ pts: [[lo, L.k * lo + L.b], [hi, L.k * hi + L.b]], color: o.fitColor || '#3366dd', width: 1 }); }
    }
    return { xlab: `${readout} mRNA, log2(FC)${readout === 'Nanog' ? ' allele-specific' + (o.shrunk ? ', shrunken' : '') : ''}`,
             ylab: `${readout === 'Nanog' ? 'Nanog-mTurquoise' : 'GFP'} protein, log2(MFI)${ds === 'HP2715' ? ' [−45SE screen]' : ''}`,
             pts, curves, identity: o.identity !== false, hlines: [0], vlines: [], stats, xSE: true };
  };
})();
