/* Nanog Locus Explorer - the sentences of the figure legend (legend.js), one function per panel type: (opts, board, panel) -> text.
   They describe what the panel draws with its current settings; anything not covered falls back to the panel type's name. */
(function () {
  'use strict';
  const LG = window.LegendText = window.LegendText || { describe: {} };
  const d = LG.describe;
  const HOP = () => window.HOP || {}, SCR = k => ((HOP().SCREENS || {})[k] || {}).name || k;
  const mb = v => (v / 1e6).toFixed(2);
  const list = a => a.length < 2 ? a.join('') : a.slice(0, -1).join(', ') + ' and ' + a[a.length - 1];
  const XV = { rcmc: 'RCMC contact frequency with the TSS', rcmc_decay: 'the RCMC distance-decay expectation', rcmc_iaa: 'RCMC contact after RAD21 depletion',
               microc: 'micro-C contact frequency with the TSS (2-kb bins)', dist: 'distance to the TSS' };

  LG.fallback = p => { const T = window.Composer && window.Composer.TYPES[p.type]; return (T ? T.name : p.type) + '.'; };

  d.hoplocus = o => {
    const H = HOP(), k = H.key ? H.key(o.screen) : o.screen, els = H.elementsOf ? H.elementsOf(o) : [];
    const a = o.start || (H.D ? H.D.meta.zoom[0] : 122550000), b = o.end || (H.D ? H.D.meta.zoom[1] : 122850000), s = [];
    s.push(`${SCR(k)}: integrations of the enhancer along the Nanog locus (chr6:${mb(a)}–${mb(b)} Mb, mm10).`);
    if (els.includes('models')) s.push('Top, gene models.' + (o.lpGene ? ` The ${o.lpGeneName || 'GFP'} reporter is drawn as a gene of its own, over the launch pad.` : ''));
    if (els.includes('dots')) {
      const col = (o.colorBy || 'strand') === 'strand' ? ', coloured by the strand of the integration' : '';
      s.push(`Each square is one integration: ${o.yScale === 'linear' ? 'fold-change (linear axis)' : o.yScale === 'logfc' ? 'fold-change (log axis)' : 'log2 fold-change'} of the sorted reporter fluorescence (MFI) over integrations outside the locus${col}` +
        (o.errBars !== false ? ', with its bootstrap interval' : '') + '.' + ((window.HOP && window.HOP.splitDots ? window.HOP.splitDots(o) : o.splitStrand) ? ' Integrations on the plus and minus strand are shown in separate rows, each with its number of integrations.' : ''));
    }
    if (els.includes('interp')) {
      const spI = window.HOP && window.HOP.splitInterp ? window.HOP.splitInterp(o) : !!o.splitStrand;
      const extra = (Array.isArray(o.series) ? o.series : []).filter(x => x.screen !== k).map(x => x.label || ((H.SCREENS || {})[x.screen] || {}).label || x.screen);
      s.push(o.interpMethod === 'binned'
        ? `Line${spI ? 's' : ''}: median of 1,000 linear interpolations through bootstrap resamples of ${+o.interpBin || 2}-kb bins (median log2 fold-change per bin${spI ? ' and strand' : ''}, all bins drawn with replacement); band${spI ? 's' : ''}, 2.5–97.5% quantiles.`
        : o.interpMethod === 'bootstrap'
        ? `Line${spI ? 's' : ''}: median of 1,000 linear interpolations through bootstrap resamples (all integrations${spI ? ' of each strand' : ''}, drawn with replacement); band${spI ? 's' : ''}, 2.5–97.5% quantiles.`
        : spI
        ?'Lines: median of 1,000 linear interpolations through random subsets of one third of the integrations of each strand; bands, 5–95% quantiles.'
        : 'Line: median of 1,000 linear interpolations through random subsets of 5√n integrations; band, 2.5–97.5% quantiles.');
      if (extra.length) s.push(`Also shown: ${list(extra)} (same interpolation).`);
      const ax2 = (Array.isArray(o.series) ? o.series : []).filter(x => x && x.axis2 && o.yScale !== 'linear').map(x => x.label || ((H.SCREENS || {})[x.screen] || {}).label || x.screen);
      if (ax2.length) s.push(`${list(ax2)} ${ax2.length > 1 ? 'are' : 'is'} read on the right-hand axis (its own log2 fold-change; 0 level with 0 on the left${o.axis2Fit === 'factor' && +o.axis2K > 0 ? `, scaled ×${+o.axis2K}` : ', scaled so its peak is level with the other lines'}).`);
      if (o.yScale === 'linear' || o.yScale === 'logfc') s.push(`The interpolations were made on log2 fold-changes and are drawn as fold-change${o.yScale === 'logfc' ? ' on a log axis' : ''}.`);
      if (o.interpBand === 'ci' && o.interpMethod !== 'binned') { const li = s.findIndex(t => /^Lines?:/.test(t)); if (li >= 0) s[li] = s[li].replace(/; bands?, [0-9.–]+% quantiles/, ''); }
      if (o.interpBand === 'ci' && o.interpMethod !== 'binned') s.push(`Bands: 95% confidence interval of each line, from ${o.ciB || 200} bootstrap resamples of the integrations, each re-running the resampling above and taking its median line (percentile interval).`);
      if (els.includes('diff') && (o.diffMode === 'ratio' || o.diffMode === 'log2ratio')) s.push(`Lower track: ratio of two of the lines, ${o.diffMode === 'ratio' ? '(FC − 1) of one over (FC − 1) of the other (the ratio of the enhancers\' effects)' : 'log2FC of one over log2FC of the other'}, on a log axis, ` +
        'shown where the second line\'s effect is clearly above 0; horizontal line, the common ratio from the bins of the ratio panel' + (o.diffFillWhere === 'fdr' ? `; filled where the ratio differs from it significantly (z = log-ratio difference / bootstrap SE, Benjamini–Hochberg FDR < ${o.diffQ || 0.05} over the shown window)` : o.diffFillWhere === 'boot' ? '; filled where its pointwise 95% bootstrap interval excludes the common ratio' : '') + '.');
      else if (els.includes('diff')) s.push('Lower track: difference between two of the lines' + (o.diffFillWhere === 'fdr' ? `; filled where it differs significantly (z = difference / bootstrap SE, Benjamini–Hochberg FDR < ${o.diffQ || 0.05} over the shown window)` : o.diffFillWhere === 'boot' ? '; filled where its pointwise 95% bootstrap interval excludes 0' : '') + '.');
    }
    if (o.bgGenes !== false) s.push('Shaded, gene bodies.');
    if (o.bgLP !== false) s.push('Green band, the −5SE launch pad.');
    if (els.includes('cbs')) s.push('Triangles, CTCF motifs and their orientation.');
    const chips = els.filter(e => e.startsWith('chip:')).map(e => e.slice(5));
    if (chips.length) s.push(`${list(chips)} ChIP-seq in mESCs (500-bp rolling mean).`);
    const gn = gfpNote(o, [o.screen].concat((Array.isArray(o.series) ? o.series : []).map(q => q && q.screen)), true); if (gn) s.push(gn);
    return s.join(' ');
  };
  // the GFP screen and what it has left out so far (hop_ver.js): the settings "Brightest GFP integration" and "Integrations in the Nanog 5′ UTR and exons"
  const gfpNote = (o, keys, locus) => {
    if (!keys.includes('HP2396_GFP')) return '';
    const ex = o.nanogExons === 'left' || o.nanogExons === 'mark' ? o.nanogExons : 'normal', frame = 'break the reading frame of the Nanog-mTurquoise reporter, which does not affect the GFP reporter';
    return (o.gfpOutlier === 'excluded' ? 'The brightest integration of the GFP screen (chr6:122,704,818) is left out.' : 'The brightest integration of the GFP screen (chr6:122,704,818) is included.') + ' ' +
      (ex === 'left' ? 'Integrations in the 5′ UTR and exons of Nanog are left out of the GFP screen, as they are from the Nanog-mTurquoise screens, where they break the reading frame of the reporter.'
        : ex === 'mark' && locus ? `Diamonds, integrations in the 5′ UTR and exons of Nanog: they ${frame}, so they are kept in the GFP screen.`
        : `Integrations in the 5′ UTR and exons of Nanog are included in the GFP screen (they ${frame}).`);
  };
  d.hopratio = o => {
    const H = HOP(), RT = H.RATIO, kA = H.key ? H.key(o.a || 'HP2396') : o.a, kB = H.key ? H.key(o.b || 'HP2715') : o.b;
    const A = ((H.SCREENS || {})[kA] || {}).enh || kA, B = ((H.SCREENS || {})[kB] || {}).enh || kB, log2 = o.scale === 'log2';
    const eff = log2 ? 'log2 fold-change' : 'effect, FC − 1 = 2^log2FC − 1 (the expression the enhancer adds, in units of baseline)';
    const bins = o.binMode === 'fixed' ? `${o.binKb || 5}-kb bins with at least ${o.minN || 6} integrations of each screen` : `bins with at least ${o.minN || 6} integrations of each screen, from the Nanog TSS outwards`;
    const v = o.view || 'ratio', s = [];
    let S = null; try { if (RT) S = RT.summary(RT.analyse(o)); } catch (e) { S = null; }
    s.push(`${A} relative to ${B}: ${eff} per bin (${bins}; median log2FC of the bin's integrations, standard error by bootstrap of the integrations).`);
    if (v === 'scatter') s.push(`Each point is a bin, ± 1.96 SE on both axes; line through the origin, the common ratio (fitted with errors in both variables; band, 95% CI).`);
    else if (v === 'dist') s.push(`Ratio ${A} / ${B} per bin against its distance from the Nanog TSS (circles, upstream; triangles, downstream), with Fieller 95% intervals; solid line and band, the common ratio and its 95% CI; dashed, the fitted trend with log distance.`);
    else if (v === 'resid') s.push(`Deviation of each bin from the common ratio, in standard errors; dashed, ± 1.96 (the spread expected from measurement error alone).`);
    else s.push(`Ratio ${A} / ${B} per bin with Fieller 95% interval (open grey: undetermined, ${B}'s effect not clearly above 0); horizontal bars, bin extent; line and band, the common ratio and its 95% CI; dashed vertical line, the Nanog TSS.`);
    if (v !== 'dist' && (v !== 'scatter' || !o.colorBy || o.colorBy === 'class')) s.push(`Red, ${A} relatively stronger than the common ratio; blue, ${B} relatively stronger (the bin's ratio differs from the common ratio beyond its measurement error, Benjamini–Hochberg FDR < ${o.q || 0.05}).`);
    if (S) s.push(S.common.charAt(0).toUpperCase() + S.common.slice(1) + ' (block bootstrap of neighbouring bins); ' + S.fitTxt + '; ' + S.bins + (v === 'dist' ? '; trend ' + S.trend : '') + '.');
    const gn = gfpNote(o, [o.a || 'HP2396', o.b || 'HP2715']); if (gn) s.push(gn);
    return s.join(' ');
  };
  d.rnagene = o => {
    const RG = window.RNAG; if (!RG) return 'RNA-seq of single genes.';
    const R = RG.results(o), A = o.expr === 'total' ? 'total TPM' : `allele-specific TPM of the ${R.al === 'CAST' ? 'CAST/EiJ' : '129/Sv'} allele (total TPM × the allele's share of the reads over SNPs)`;
    const lab = l => l.length === 1 ? l[0] : `${l.length} clones (${l.join(', ')})`;
    return `RNA-seq, ${A}: ${lab(R.ctrl)} (grey: mean bar, points, clones) against ${lab(R.samp)}` + (R.samp.length > 1 ? ' (mean bar, points, clones)' : '') + '. ' +
      (R.method === 'deseq2' ? 'log2FC and p-values: DESeq2, allele-specific model of each clone against the Δ-5SE clones' : `log2FC: difference of the mean log2(TPM + 1); p: ${R.samp.length === 1 ? 'one clone against the control clones (t, prediction interval)' : "Welch's t-test"} on log2(TPM + 1), genes with mean TPM ≥ ${R.minTpm}`) +
      `; padj, Benjamini–Hochberg over ${o.scope === 'local' ? `the ${R.nLocal} tested genes within ±1 Mb of the enhancer` : `all ${R.nGenome.toLocaleString('en-US')} tested genes`}.`;
  };
  d.hopitr = o => { const S = window.ITR_DATA && window.ITR_DATA.screens[o.screen || 'HP2396'], lg2 = o.score !== 'mfi', u = o.unit === 'positions' ? 'distinct genomic positions' : o.unit === 'posstrand' ? 'positions with strand' : 'integrations (one value per replicate pool)';
    return (S ? S.label : 'The screen') + ': the score of each integration from the 5′ ITR library against the score from the 3′ ITR library of the same sorted cells (independent PCR and library reactions on the same tagmented DNA)' + (lg2 ? ', as log2 fold-change over the baseline of its pool' : ', as MFI') + '. Each point is one of the ' + u + ' mapped from both ITRs; dotted, y = x; r, Pearson correlation' + (lg2 ? '' : ' of the logarithms') + '; ρ, Spearman correlation; n, number of points.' + (o.single === 'show' ? ' Grey: integrations mapped from one ITR only, drawn on the axis and left out of r, ρ and n.' : '') + (o.colorBy === 'pool' ? ' Colors: replicate hopping pool.' : o.colorBy === 'steps' ? ' Colors: reads of the integration, in steps.' : (o.colorBy === 'log' || o.colorBy === 'linear') ? ' Colors: reads of the integration.' : '') + (o.shapeByPool ? ' Shapes: replicate hopping pool.' : ''); };
  d.hopstrand = o => `${SCR(HOP().key ? HOP().key(o.screen) : o.screen)}: integrations on the plus strand against the minus strand. Each point is a bin ` +
    `(${o.bins || 100} equal bins across the window) with the median log2 fold-change of each strand; dotted, y = x; line, least-squares fit with its 95% confidence band; r, Pearson correlation.` + (gfpNote(o, [o.screen]) ? ' ' + gfpNote(o, [o.screen]) : '');
  const binKb = o => (+o.binsKb > 0 ? +o.binsKb : 5);      // the bin size of the TSS-centred bins (kb): 5 = the Rmd's stored bins; any other is recalculated with 1,000 bootstrap draws
  d.hopcorr = o => {
    const x = SCR(o.x || 'HP2396'), y = SCR(o.y || 'HP2715'), plain = o.mode === 'plain';
    const pts = plain ? (+o.binBp === 1 || !o.binBp ? 'one point per integration site found in both screens' : `medians in ${o.binBp}-bp bins`)
      : `${binKb(o)}-kb bins centred on the Nanog TSS, median log2 fold-change of each screen, bins with at least two integrations in both`;
    const gn = gfpNote(o, [o.x || 'HP2396', o.y || 'HP2715']);
    return `${y} against ${x}: ${pts}. Line, least-squares fit with its 95% confidence band; dotted, y = x; Pearson r, Spearman ρ and the fitted line are given.` + (gn ? ' ' + gn : '');
  };
  d.hopalong = o => {
    const x = SCR(o.x || 'HP2396'), y = SCR(o.y || 'HP2715'), v = o.view || 'both', gn = gfpNote(o, [o.x || 'HP2396', o.y || 'HP2715']), gt = gn ? ' ' + gn : '';
    if (v === 'diff') return `Difference between ${y} and ${x} along the locus, per ${binKb(o)}-kb bin, after mapping ${y} onto the scale of ${x} with the least-squares fit; colour, z test on the bootstrap intervals.` + gt;
    return `Median log2 fold-change per ${binKb(o)}-kb bin along the locus for ${x} and ${y}` + (v === 'scaled' ? ` (${x} rescaled onto ${y} with the least-squares fit)` : '') +
      '; error bars, bootstrap 95% intervals of the median.' + gt;
  };
  const facsText = o => o.dataset === 'ctcf'
    ? ((window.HOP && window.HOP.ctcfVersion && window.HOP.ctcfVersion(o) === 'cal')
      ? (() => { const HP = window.HOP, top = HP.ctcfTop ? HP.ctcfTop(o) : 'clone7', ref = HP.ctcfRef ? HP.ctcfRef(o) : 'inert', A = HP.ctcfAlt ? HP.ctcfAlt() : null;
        const sd1 = k => (A && A[k] && A[k].n_clones === 1);
        return 'Reporter expression (FACS) of the CTCF-site constructs, calibrated across measurement days and normalized to the top bar, ' +
          (top === 'pMV001' ? 'pMV001, the 2.6 kb −5SE flipped into the launch pad by RMCE' : 'WT, clone #7 with the endogenous 2.6 kb −5SE') + '; bars, mean ± SD between clones' +
          (top === 'pMV001' ? (sd1('pMV001') ? ' (the SD of pMV001, a single clone, is between readings)' : '') : (!A || sd1('clone7') ? ' (the SD of clone #7, a single clone, is between readings)' : '')) +
          '; dashed line, the level of the top bar. The Δ−5SE bar is ' + (ref === 'del73' ? 'the deletion line #7-3, which has no cassette' : 'the inert 50-bp insert (pME037), not the deletion line') + '.'; })()
      : 'Reporter expression (FACS) of the CTCF-site constructs, normalised to WT; bars, mean ± SD; dashed line, WT level.')
      + (o.orient === 'h' && o.schematic !== false ? (window.GUIDE && o.look !== 'legacy'
        ? ' Left, the construct flipped into the −5SE position by RMCE, drawn in genomic order with the Nanog promoter (bent arrow) to the right: grey box, the 0.8 kb core −5SE; chevrons, the three tandem CTCF sites, pointing toward or away from the promoter; red, the FRT and F3 sites; dashed line, the rest of the 2.6 kb cassette, whose full length every construct restores. The inserts and the cassette are drawn to scale; // marks the 3.4 kb to the promoter, which is not.'
        : (() => { const C = (window.HOP || {}).CASS || {}, kb = (a, b) => ((b - a) / 1000).toFixed(1);
        return ` Left, the construct flipped into the −5SE position by RMCE, drawn in genomic order with the Nanog promoter to the right (green line): red, the ${kb(C.ca, C.cb)} kb core −5SE; blue arrow, three tandem CTCF sites, pointing toward or away from the promoter; pale box, the full −5SE of the WT allele; dashed outline, the ${kb(C.a, C.b)} kb RMCE cassette, whose length every construct restores`
          + (o.schemScale === 'true' ? ', all drawn to scale.' : '. The inserted pieces are drawn to be legible, not to scale; panel A gives their true sizes.'); })()) : '')
    : (window.HOP && window.HOP.facsVersion && window.HOP.facsVersion(o) !== 'orig')
      ? `Reporter expression (FACS) of single-copy inserts (inert 50-bp control, −5SE, −45SE), calibrated across measurement days and normalized to the inert insert; the −5SE bar is ${window.HOP.facsVersion(o) === 'pMV001' ? 'the 2.6 kb −5SE flipped in by RMCE (pMV001)' : 'clone #7, with the endogenous −5SE'}; bars, mean; error bars, ${o.facsErr === 'ci' ? '95% interval' : 'SD'}; dashed line, the inert insert.`
      : 'Reporter expression (FACS) of single-copy inserts (inert 50-bp control, −5SE, −45SE), normalised to the inert insert; bars, mean ± SD; dashed line, the inert insert.';
  // the bars can be shown relative to another bar (hop_plots.js o.normTo): say so where the sentence names the reference
  d.hopfacs = o => {
    const t = facsText(o), HP = window.HOP;
    if (!HP || !HP.normKey || !HP.normDefaultKey) return t;
    const k = HP.normKey(o);
    if (k === HP.normDefaultKey(o)) return t;
    const lab = HP.minusSign ? HP.minusSign(k) : k;
    return t.replace(/normali[sz]ed to [^;]+/, 'normalised to ' + lab)
            .replace(/dashed line, (the level of )?(the top bar|WT level|the inert insert|WT)/, 'dashed line, the level of ' + lab);
  };
  d.hopcass = o => {
    const C = (window.HOP || {}).CASS || {}, kb = (a, b) => ((b - a) / 1000).toFixed(1);
    if (window.GUIDE && o.look !== 'legacy')
      return `The −5SE and the sequences flipped into it.` + (o.showRow !== false ? ` Top, the ${o.geneName || 'Nanog'}-${o.reporterName || 'mTurq2'} reporter allele: the RMCE cassette sits in a Sleeping Beauty launch pad ${kb(C.b, C.tss)} kb upstream of the transcription start site.` : '')
        + ` Below, the cassette enlarged: the full −5SE (chr6:${(C.a || 0).toLocaleString('en-US')}–${(C.b || 0).toLocaleString('en-US')}, ${kb(C.a, C.b)} kb, mm10) between its FRT and F3 sites, with the ${kb(C.ca, C.cb)} kb core shaded. RMCE replaces it with the core −5SE, three tandem CTCF sites in either orientation, or both; every construct restores the full length of the cassette, so the distance to the promoter is the same throughout.`;
    return `The −5SE and the sequences flipped into it. The RMCE cassette (chr6:${(C.a || 0).toLocaleString('en-US')}–${(C.b || 0).toLocaleString('en-US')}, ${kb(C.a, C.b)} kb, mm10) lies ${kb(C.b, C.tss)} kb upstream of the ${o.geneName || 'Nanog'} transcription start site and contains the 0.8 kb core −5SE (red). `
      + 'Each construct replaces the cassette with the core −5SE, three tandem CTCF sites (blue; the arrow gives their orientation relative to the promoter), or both, and restores the cassette to its full length, so every construct keeps the same distance to the promoter.';
  };
  // the extra screens drawn as dots in the locus panel (hop.js o.dotSeries)
  { const f1 = d.hoplocus; if (typeof f1 === 'function') d.hoplocus = o => { const t = f1(o), HP = window.HOP || {}, sc = (Array.isArray(o.dotSeries) ? o.dotSeries : []).filter(q => q && HP.SCREENS && HP.SCREENS[q.screen]);
    return sc.length ? t + ' The integrations of ' + sc.map(q => q.label || HP.SCREENS[q.screen].label + (q.fold && q.fold !== 1 ? ' (log2 values ×' + q.fold + ')' : '')).join(', ') + ' are drawn on the same axis in their own symbols.' : t; }; }
  // the RNA-seq overlay of the locus panel (hop.js o.rna)
  { const f0 = d.hoplocus; if (typeof f0 === 'function') d.hoplocus = o => { const t = f0(o); if (!o.rna) return t; const HP = window.HOP || {};
    const g = o.rnaGene || (HP.baseOf && HP.baseOf(HP.key(o.screen)) === 'HP2396_GFP' ? 'GFP' : 'Nanog');
    return t + ` Overlaid points (${o.rnaLabel != null ? o.rnaLabel : 'RNA-seq'}): the ${o.rnaShrunk ? 'shrunken ' : ''}allele-specific ${g} log2 fold-change of each clone with the re-integrated −5SE against the Δ-5SE clones (DESeq2)` +
      `${o.rnaErr ? ', ± 1 SE' : ''}, placed at the clone’s integration site${o.rnaFold && o.rnaFold !== 1 ? `; values stretched ×${o.rnaFold}` : ''}.`; }; }
  // the reading converted with the inverse of the gate-weighted estimator (o.gfpCal, hop_ver.js)
  const calTxt = (cal, af) => (cal ? ` The mean MFI of each minCMV-GFP integration, the mean of the gate means weighted by the share of its cells in each gate, was converted back to the true mean of the cells with the inverse of that estimator (cells log-normal, σ = ${cal.sig}, the gates and gate means of the sort) before the autofluorescence (${af || (window.HOP && window.HOP.GFP_AF0)} a.u.) was subtracted; the values were recalculated from the stored ratios.` : '');
  // TEMPORARY (9 Nov 2026): a changed autofluorescence for the GFP screen (hop_ver.js); remove with it
  ['hoplocus', 'hopstrand', 'hopcorr', 'hopalong', 'hopratio'].forEach(n => { const f = d[n]; if (typeof f !== 'function') return;
    d[n] = o => { const t = f(o), HP = window.HOP, af = HP && HP.gfpAf && HP.gfpAf(o), g = HP && HP.gfpGamma && HP.gfpGamma(o), cal = HP && HP.gfpCal && HP.gfpCal(o);
      return t + calTxt(cal, af) + (af ? ` The autofluorescence subtracted from the minCMV-GFP values is ${af} a.u. instead of the measured ${HP.GFP_AF0} a.u.; the values were recalculated from the stored ratios (dots exactly, lines and bins approximately).` : '')
        + (g ? ` The minCMV-GFP log2 fold-changes are divided by ${g}, the exponent of a power-law response of the sort-seq to the RNA (MFI = autofluorescence + (M − autofluorescence)·F^${g}); the values were recalculated from the stored ratios.` : ''); }; });
  // lines of the GFP screen at their own floor (sr.gfpAf in o.series, hop.js; 12 Nov 2026)
  { const f = d.hoplocus; if (typeof f === 'function') d.hoplocus = o => { let t = f(o); const HP = window.HOP || {};
    const el = HP.elementsOf ? HP.elementsOf(o) : [], own = sr => (HP.gfpAf && HP.gfpAf(o)) || (HP.GFP_AF0 || 365);
    const dsF = (Array.isArray(o.dotSeries) ? o.dotSeries : []).filter(x => x && /^HP2396_GFP/.test(x.screen || '') && +x.gfpAf > 0);
    const tD = el.includes('dots') && dsF.length ? t + ` Overlaid dots: the same minCMV-GFP integrations with ${list(dsF.map(x => +x.gfpAf + ' a.u.' + (x.label ? ' (' + x.label + ')' : '')))} instead of ${own()} a.u. subtracted from each integration’s fluorescence before the log2 fold-change was taken, recalculated from the stored ratios; integrations reading below that floor have no value.` : t;
    const sers = (Array.isArray(o.series) ? o.series : []).filter(x => x && /^HP2396_GFP/.test(x.screen || ''));
    if (!el.includes('interp') || !sers.some(x => +x.gfpAf > 0)) return tD;
    t = tD;
    const lab = x => (x.label ? x.label + ', ' : '') + (+x.gfpAf > 0 ? +x.gfpAf : own(x)) + ' a.u.' + (x.dash ? ', dashed' : '');
    return t + ` The interpolated lines of the minCMV-GFP screen differ only in the floor subtracted from each integration’s fluorescence before the log2 fold-change was taken (${list(sers.map(lab))}); lines and bands were recalculated point by point from the stored ratios (approximately).`; }; }
  // the autofluorescence of the GFP screen in the Protein vs mRNA panel (o.gfpAf, hop_ver.js)
  { const f = d.protein; if (typeof f === 'function') d.protein = o => { const t = f(o), HP = window.HOP, af = o.dataset === 'HP2396_GFP' && HP && HP.gfpAf && HP.gfpAf(o);
    const g = o.dataset === 'HP2396_GFP' && HP && HP.gfpGamma && HP.gfpGamma(o), cal = o.dataset === 'HP2396_GFP' && HP && HP.gfpCal && HP.gfpCal(o);
    return t + calTxt(cal, af) + (af ? ` The autofluorescence subtracted from the minCMV-GFP values is ${af} a.u. instead of the measured ${HP.GFP_AF0} a.u.` : '')
      + (g ? ` The minCMV-GFP log2 values are divided by ${g}, the exponent of a power-law response of the sort-seq to the RNA (MFI = autofluorescence + (M − autofluorescence)·F^${g}).` : ''); }; }
  d.afit = o => {
    const A = window.AFIT, win = o.window || 1500, free = o.model === 'free', v = o.view || 'curve';
    const base = `The autofluorescence subtracted from the minCMV-GFP sort-seq values, fitted to the RNA-seq of the same clones. Each clone with a re-integrated −5SE near the locus gives one pair: the GFP mRNA log2 fold-change against the Δ-5SE clones (DESeq2) and the median MFI of the sort-seq integrations within ±${win} bp of its site. ` +
      (free ? 'Model: MFI = af + s F, F the RNA-seq fold-change, af and the log2 offset between the two baselines fitted. ' : 'Model: MFI = af + (M − af) F, with M the median MFI of the integrations outside the locus, so that the sort-seq log2FC log2((MFI − af)/(M − af)) equals the RNA-seq log2FC; af is the only parameter. ') +
      (o.weighted ? 'Clones are weighted by 1/SE² of the RNA-seq log2FC. ' : '');
    const sr = k => (o.ser || {})[k] || {}, vis = k => sr(k).show !== false, fill = (k, hollow) => ((sr(k).hollow == null ? hollow : sr(k).hollow) ? 'open' : 'filled');
    const tc = Array.isArray(o.trendCats) ? o.trendCats : [], lineOf = { meas: 'the measured 365 a.u.', fit: 'the fitted autofluorescence', cmp: (o.cmpAf || '') + ' a.u.' };
    const lines = ['meas', 'fit', 'cmp'].filter(k => tc.includes(k) && vis(k) && (k !== 'cmp' || o.cmpAf));
    const sc = [vis('fit') ? `at the fitted autofluorescence (${fill('fit', false)})` : '', vis('meas') ? `at the measured 365 a.u. (${fill('meas', true)})` : '', o.cmpAf && vis('cmp') ? `at ${o.cmpAf} a.u. (${fill('cmp', true)})` : ''].filter(Boolean);
    const what = v === 'scatter' ? 'Sort-seq against RNA-seq log2FC ' + (sc.length ? sc.join(', ').replace(/, ([^,]*)$/, ' and $1') : '') + '; dotted line, y = x; bars, ± 1 SE (RNA-seq) and the interquartile range of the integrations in the window' +
        (lines.length ? `; lines, ordinary least squares of the sort-seq on the RNA-seq log2FC for ${lines.map(k => lineOf[k]).join(lines.length > 2 ? ', ' : ' and ')}` + (o.trendCI === false ? '' : ', with 95% confidence bands') : '') + '.'
      : v === 'linear' ? 'The same fit on linear axes: the line meets zero expression (F = 0) at the autofluorescence' + (o.zeroMfi ? '; the triangle is the non-hopped launch site' : '') + '.'
      : v === 'boot' ? 'Curve, the fitted value over 1,000-fold bootstrap resamples of the clones; open circles, the fit with each clone left out.'
      : 'Root-mean-square distance between the sort-seq and RNA-seq log2FC for each autofluorescence tried; diamond, the minimum with its 95% bootstrap interval (clones resampled); open circle, the measured 365 a.u.' + (o.cmpAf ? '; orange, ' + o.cmpAf + ' a.u.' : '') + '.';
    return base + what + ' The fit assumes that protein is proportional to mRNA: a sublinear response would be read as a higher autofluorescence.';
  };
  d.hophist = o => {
    const H = HOP(), sets = (Array.isArray(o.datasets) && o.datasets.length ? o.datasets : Object.keys(H.HSETS || {})).map(k => ((H.HSETS || {})[k] || {}).label || k);
    return `Distribution of the sorted fluorescence of all integrations for ${list(sets)}` + (o.subtract !== false ? ' (log2 MFI minus log2 autofluorescence' + (() => { const mk = (Array.isArray(o.datasets) && o.datasets.length ? o.datasets : (H.HKEYS || [])).filter(k => (H.HSETS || {})[k] && H.afOf(k, o) !== H.HSETS[k].af); return mk.length ? '; a user-set value of ' + mk.map(k => H.afOf(k, o) + ' a.u. for ' + H.HSETS[k].label + ' instead of the measured ' + H.HSETS[k].af).join(', ') : ''; })() + ')' : ' (log2 MFI)') +
      ': grey, integrations outside the Nanog locus; coloured, inside the locus; darkest, within 5 kb upstream of the TSS. Dashed lines, baseline (median outside the locus) and maximum (median within 5 kb upstream).' +
      (!((Array.isArray(o.datasets) && o.datasets.length ? o.datasets : (H.HKEYS || [])).includes('HP2396_GFP')) ? '' :
        (o.gfpOutlier === 'excluded' ? ' The GFP histogram leaves out the brightest integration (chr6:122,704,818).' : ' The GFP histogram includes the brightest integration (chr6:122,704,818).') + ' It also holds the integrations in the 5′ UTR and exons of Nanog.');
  };
  const sideTxt = o => o.colorBy === 'side' ? ` Colour, integration upstream or downstream of the TSS${o.sideRef === 'coord' ? ' (by chr6 coordinate)' : ' (5′ or 3′ of the gene the screen reads out)'}.` : '';
  d.sortseq = o => `Sort-seq integrations (${list((o.datasets && o.datasets.length ? o.datasets : ['HP2396']).map(SCRss))}): log2 MFI relative to integrations outside the locus, against ${XV[o.x || 'rcmc'] || o.x}. ` +
    `Line, Hill fit; ρ, Spearman correlation.${sideTxt(o)}` + (o.intragenic && o.intragenic !== 'off' ? ' Diamonds, integrations inside gene bodies.' : '');
  const SCRss = k => ({ HP2396: '−5SE → Nanog', HP2715: '−45SE → Nanog', HP2396_GFP: '−5SE → GFP reporter' })[k] || k;
  d.dose = o => `Each clone with a re-integrated −5SE: log2 fold-change of ${o.readout === 'GFP' ? 'GFP' : 'allele-specific Nanog'} expression against the Δ-5SE clones (DESeq2), against ${XV[o.x || 'rcmc'] || o.x}; line, Hill fit.${sideTxt(o)}`;
  d.nonlinearity = o => `Sort-seq response (${list((o.screens && o.screens.length ? o.screens : ['HP2396']).map(SCRss))}) against ${o.x === 'rcmc' && window.SSP && window.SSP.hasHill ? 'the RCMC contact probability with the TSS (DMSO contacts divided by the viewpoint’s expected contact at 1 kb, at most 1)' : XV[o.x || 'microc'] || o.x}, with the Hill fit with a free exponent (solid; band, bootstrap interval)` +
    (o.lit !== false ? ', a Hill curve with the published exponent n = 2.8 (Zuin et al. 2022; dashed)' : '') + (o.mass !== false ? ' and mass action (n = 1; dotted)' : '') + '.';
  d.B = o => `${o.gene || 'Nanog'} expression in WT and Δ-5SE clones: TPM (total, and per allele), mean ± ${o.err === 'sem' ? 'SEM' : 'SD'}, points, clones` +
    (o.withBox ? '; right, allele-specific log2 fold-change (DESeq2).' : '.');
  d.box = o => {
    const rows = o.view === 'rows', ym = o.yMode || (o.sharedY === false ? 'gene' : 'row');
    const sc = rows ? '' : (ym === 'row' ? ' The y-axis is scaled per row of plots.' : ym === 'gene' ? ' Each plot has its own y-axis.' : ' All plots share one y-axis.');
    return `Allele-specific log2 fold-change of ${list((o.genes || ['Nanog']).map(g => g))} in WT against Δ-5SE clones (DESeq2); points, clones.` + sc;
  };
  d.locus = o => `Allele-specific log2 fold-change of ${list(o.genes || ['Nanog'])} in each re-integration clone against the Δ-5SE clones, placed at the clone's integration site` +
    (o.shrunk ? ' (apeglm-shrunken)' : '') + '; asterisks, adjusted p-values.' + (o.cbs ? ' Triangles, CTCF motifs.' : '') + ((o.chip || []).length ? ` ${list(o.chip)} ChIP-seq.` : '');
  // the line, interval and reference lines of the Protein vs mRNA panel (plots.js trendFit; 13 Nov 2026)
  // 15 Nov 2026: the default line (least squares) reads "least-squares fit of <y> on <x>", the wording of the other correlation panels of the paper (e.g. 6F); yN / xN name the two axes
  const protLines = (o, yN, xN) => {
    const lsYX = `least-squares fit of ${yN || 'y'} on ${xN || 'x'}`;
    const meth = { ols: lsYX, olsx: `least-squares fit of ${xN || 'x'} on ${yN || 'y'}`, rma: 'RMS line (reduced major axis)', tls: 'orthogonal (total least squares) line', ts: 'Theil–Sen line (median of the pairwise slopes)' }[o.trendMethod] || lsYX;
    const lvl = o.trendLevel && +o.trendLevel !== 95 ? +o.trendLevel : 95, B = o.trendBoot || 1000, ols = !o.trendMethod || o.trendMethod === 'ols';
    const bk = !ols && ['param', 'wh', 'pred'].includes(o.trendBand || 'param') ? 'boot' : (o.trendBand || 'param');
    const band = { param: `a ${lvl}% confidence band for the mean`, wh: `a ${lvl}% Working–Hotelling (simultaneous) confidence band`, pred: `a ${lvl}% prediction interval`,
      boot: `a ${lvl}% bootstrap band (${B} resamples of clones)`, bootse: `a ${lvl}% bootstrap band (${B} resamples of clones, each also perturbed by the standard errors of its two estimates)` }[bk] || '';
    const parts = [];
    if (o.lsFit !== false || o.trend) parts.push(`Line, ${meth}` + (o.trend && o.trendCI !== false && band ? `, with ${band}` : '') + (o.trend && o.trendStats && o.trendSlopeCI ? `; slope interval in square brackets (${lvl}%)` : ''));
    if (o.identity === true || (o.identity !== false && o.refLines !== false)) parts.push('dashed line, y = x');
    return parts.length ? ' ' + parts.join('; ') + '.' : '';
  };
  d.protein = o => (o.yMode === 'mrna' ? `${o.ygene || 'GFP'} mRNA against ${o.xgene || 'Nanog'} mRNA (allele-specific log2 fold-change against the Δ-5SE clones; GFP, total counts) per clone; bars, ± standard error.`
    : `Protein (sort-seq log2 MFI of integrations within ±${o.window || 1500} bp of each clone's site) against mRNA (log2 fold-change) per clone.`) + protLines(o, o.yMode === 'mrna' ? `${o.ygene || 'GFP'} mRNA` : 'protein', o.yMode === 'mrna' ? `${o.xgene || 'Nanog'} mRNA` : 'mRNA') + (o.yMode !== 'mrna' && o.dataset === 'HP2396_GFP' && gfpNote(o, ['HP2396_GFP']) ? ' ' + gfpNote(o, ['HP2396_GFP']) : '');
  // ---- the site × gene panels (ep.js pairs and baseline: Figure 6F, Supplementary Figure S3B and C; written 15 Nov 2026). The numbers come from the data and from the figure's
  // Nanog TAD range (EP.tadRange; the sites of each class are counted with EP.kindOf), so they follow the range the figure keeps.
  const pairFacts = o => {
    const EP = window.EP; if (!EP || !EP.pairsFiltered || !EP.sites) return null;
    const kinds = o.kinds && o.kinds.length ? o.kinds : ['ectopic', 'locus'], w = Math.min(o.window || EP.window(), EP.maxWindow()), Y = EP.PAIR_Y[o.y || 'shr_enh'];
    const inRange = EP.pairsFiltered(o), tested = inRange.filter(r => Number.isFinite(Y.get(r))), sig = r => { const q = Y.q(r); return q != null && q < EP.alpha; };
    const sites = (EP.sitesNow ? EP.sitesNow() : EP.sites).filter(s => kinds.includes(EP.kindOfClone(s.clone, s.kind)));
    const per = k => { const sk = sites.filter(s => EP.kindOfClone(s.clone, s.kind) === k), tk = tested.filter(r => EP.kindOf(r) === k);
      return { sites: sk.length, withPairs: new Set(tk.map(r => r.clone)).size, pairs: tk.length, sig: tk.filter(sig).length }; };
    const K = Object.fromEntries(kinds.map(k => [k, per(k)])), tad = EP.tadRange();
    return { kinds, w, inRange: inRange.length, tested: tested.length, nSig: tested.filter(sig).length, nSites: sites.length, withPairs: new Set(tested.map(r => r.clone)).size, K,
      span: `${(tad[0] / 1e6).toFixed(1)}-${(tad[1] / 1e6).toFixed(1)}`, noGene: kinds.map(k => [k, K[k].sites - K[k].withPairs]).filter(q => q[1] > 0) };
  };
  const NUMW = ['no', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten'], numw = n => NUMW[n] || String(n);
  const SHAPE_PL = { circle: 'Circles', triangle: 'Triangles', square: 'Squares', diamond: 'Diamonds' };
  const shapesTxt = (o, K) => { const EP = window.EP, nm = { ectopic: 'ectopic sites', locus: 'Nanog-TAD sites', WT: 'near-WT clones', 'second copy': 'second -5SE sites' };
    return Object.keys(K).filter(k => K[k].sites).map(k => `${(SHAPE_PL[EP.kindShape(o, k)] || 'Circles').toLowerCase()} are ${nm[k] || k}`).map((t, i) => (i ? t : t.charAt(0).toUpperCase() + t.slice(1))).join('; ') + '.'; };
  d.baseline = o => {
    const F = pairFacts(o); if (!F) return LG.fallback({ type: 'baseline' });
    const loc = F.K.locus, ect = F.K.ectopic, nm = o.base === 'total' || o.y === 'tot_lfc' ? 'both alleles' : 'the -5SE-carrying allele';
    const sitesTxt = loc && ect ? `${F.nSites} re-integration sites of the -5SE (${loc.sites} within chr6:${F.span} Mb around Nanog; ${ect.sites} elsewhere in the genome)` : `${F.nSites} re-integration sites of the -5SE`;
    const none = F.noGene.map(([k, n]) => `${numw(n)} ${k === 'locus' ? 'Nanog-TAD' : k} ${n === 1 ? 'site' : 'sites'} had no testable gene within ${F.w / 1e3} kb`);
    const cats = Array.isArray(o.trendCats) ? o.trendCats : [], band = o.trendCI !== false ? ', with a 95% confidence band' : '';
    const line = cats.length ? ` The line${cats.length > 1 ? 's show' : ' shows'} the ${o.trendMethod && o.trendMethod !== 'ols' ? 'fit (' + o.trendMethod + ')' : 'least-squares fit'} of log2 fold-change on log10 TPM through the pairs with ${cats.join(' and ')}${band}.` : '';
    return `For ${sitesTxt}, the ${(o.y || 'shr_enh') === 'shr_enh' ? 'shrunken ' : ''}log2 fold-change of genes with a TSS within ${F.w / 1e3} kb of the integration site is shown against the baseline expression of the gene. ` +
      `Baseline expression is that of ${nm} in the Δ-5SE reference clones, in transcripts per million (TPM). ${F.tested} site × gene pairs could be tested, from ${F.withPairs} sites${none.length ? '; ' + none.join('; ') : ''}. ` +
      `Pairs significant at padj < ${window.EP.alpha} are drawn in color (n = ${F.nSig}), the others in gray. ${shapesTxt(o, F.K)}${line}`;
  };
  d.pairs = (o, b, p) => {
    const F = pairFacts(o); if (!F) return LG.fallback({ type: 'pairs' });
    const loc = F.K.locus, ect = F.K.ectopic, X = (window.EP.PAIR_X[o.x || 'dist'] || {}).label || 'distance';
    // a second panel of this kind under the same letter (S3B and C share one description): only what is different
    const sibs = p && b ? Object.values(b.panels || {}).filter(q => q.type === 'pairs' && q.label === p.label && !(b.hidden || []).includes(q.id)) : [];
    if (sibs.length > 1 && sibs[0] !== p) return `The same against ${X}.`;
    const per = loc && ect ? `, ${loc.withPairs} in the Nanog TAD (chr6:${F.span} Mb) and ${ect.withPairs} ectopic` : '';
    const sg = loc && ect ? ` (${F.nSig} pairs: ${loc.sig} at Nanog-TAD sites, ${ect.sig} at ectopic sites)` : ` (${F.nSig} pairs)`;
    return `${(o.y || 'shr_enh') === 'shr_enh' ? 'Allele-specific log2 fold-change of the enhancer allele (apeglm-shrunken)' : 'Log2 fold-change'} of every gene with a TSS within ${F.w / 1e3} kb of a site, against ${X}. ` +
      `Each point is one site × gene pair: ${F.tested} pairs that could be tested (of ${F.inRange} within ${F.w / 1e3} kb) at ${F.withPairs} sites${per}. ${shapesTxt(o, F.K)} ` +
      `Colored, padj < ${window.EP.alpha}${sg}; gray, not significant.`;
  };
  d.damlocus = o => `pA-DamID ${o.mark || 'H3K27me3'} around the ${o.region || ''} integration site: the clone against the other clones, with micro-C contacts, gene models and RNA-seq of the nearby genes` + (o.rnaShrunk ? ' (log2 fold-change of the enhancer allele, apeglm-shrunken).' : '.');
  d.f_pos = o => `${o.xgene || 'Nanog'} and ${o.ygene || 'GFP'} log2 fold-change per clone, along the locus.`;
  d.f_scatter = o => `${o.ygene || 'GFP'} against ${o.xgene || 'Nanog'} log2 fold-change per clone.`;
  d.blank = () => '';
  // The nearest-gene ladder: one lane per clone (gw.js ladder; written 15 Nov 2026). The lanes are counted from the data (GW.ladderLanes), so the numbers follow the panel's
  // settings (kinds, window, gene types, the empty-lane switches). The grouped wording is that of the manuscript legend of Supplementary Figure S3A; the groups are always
  // named in the order near-WT, Nanog TAD, Δ-5SE reference, other ectopic integrations, whatever order the panel draws them in, because the last one is defined against the third.
  d.ladder = (o, b, p) => {
    const GW = window.GW; if (!GW || !GW.ladderLanes) return LG.fallback(p || { type: 'ladder' }, b);
    const L = GW.ladderLanes(o, (window.FIG3 || {}).clones), w = +L.windowKb.toPrecision(3), coding = o.types === 'coding';
    const genes = coding ? 'Protein-coding genes' : 'Genes', gene1 = coding ? 'protein-coding gene' : 'gene';
    const NW = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten'], nw = n => NW[n] || String(n), pl = (n, a, c) => (n === 1 ? a : c);
    const oxford = a => (a.length < 3 ? a.join(' and ') : a.slice(0, -1).join(', ') + ', and ' + a[a.length - 1]);
    const [Sh, sh] = { triangle: ['Triangles', 'triangle'], promoter: ['Promoter symbols', 'promoter symbol'] }[o.tssShape] || ['Circles', 'circle'];
    const mark = `${Sh} indicate a TSS position relative to the insertion site (filled ${sh}, significantly upregulated gene colored by log2 fold-change effect; empty ${sh}, not significant` +
      (o.untested === 'exclude' ? '' : '; cross (×), too few allelic reads for statistical testing') + ').';
    if (o.view === 'rank') return `${genes} within ±${w} kb of each integration site, ranked by ${o.ladderX && o.ladderX !== 'dist' ? 'micro-C contact with the site (highest first)' : 'distance of the TSS from the site (nearest first)'}: ` +
      'the fraction of tested genes significantly upregulated (padj < 0.05, log2 fold-change > 0) at each rank.';
    const lanes = L.lanes, names = o.catNames || {}, grp = !!o.ladderGroup, cat = k => lanes.filter(l => l.cat === k);
    let head;
    if (!grp) head = `${genes} within ±${w} kb of each integration site; one lane per site (${lanes.length} sites).`;
    else {
      const nWT = cat('wt').length, loc = cat('locus'), nL = loc.length, nD = cat('del').filter(l => !l.none).length, nN = cat('del').filter(l => l.none).length, nE = cat('ectopic').length, nS = cat('second').length;
      // the range of the Nanog TAD is the figure's setting (EP.tadRange: chr6:122.3-122.9 Mb unless the figure keeps the earlier 122.3-123.0), not the span of the sites found in it
      const tad = window.EP && window.EP.tadRange ? window.EP.tadRange() : null, pos = loc.map(l => L.site(l.c).pos).filter(Number.isFinite), chr = (loc.length && L.site(loc[0].c).chr) || 'chr6';
      const span = tad ? `${(tad[0] / 1e6).toFixed(1)}-${(tad[1] / 1e6).toFixed(1)}` : pos.length ? `${(Math.min(...pos) / 1e6).toFixed(1)}-${(Math.max(...pos) / 1e6).toFixed(1)}` : '';
      // the ectopic sites that have no gene in the window are told inside the group's bracket; empty lanes of other groups get a sentence of their own
      const empE = L.lanes.filter(l => l.empty && l.cat === 'ectopic').length;
      const parts = [];
      if (nWT) parts.push(`${names.wt || (b && b.groupLabels && b.groupLabels.WT) || 'near-WT'} group (${nWT} cell ${pl(nWT, 'line', 'lines')} with the -5SE at (or close to) its native position)`);
      if (nL) parts.push(`${names.locus || 'Nanog TAD integrations'} (${nL} ${pl(nL, 'clone', 'clones')}${span ? `; ${pl(nL, 'site', 'sites')} at ${chr}:${span} Mb` : ''})`);
      if (nD + nN) parts.push(`the ${names.del || 'Δ-5SE'} reference group (${nw(nD)} ${pl(nD, 'clone carries', 'clones carry')} a -5SE re-integration at an ectopic site` +
        (nN ? `; ${nw(nN)} ${pl(nN, 'clone', 'clones')} had no reintegration in the genome` : '') + ')');
      if (nE) parts.push(`${nw(nE)} ectopic ${pl(nE, 'integration', 'integrations')} that ${pl(nE, 'was', 'were')} not part of the ${names.del || 'Δ-5SE'} group (Methods` +
        (empE ? `; ${empE === nE ? (nE === 1 ? 'it' : 'all of these') : nw(empE) + ' of these'} ${pl(empE, 'has', 'have')} no ${gene1} within ±${w} kb and ${pl(empE, 'is', 'are')} drawn without genes` : '') + ')');
      if (nS) parts.push(`${nS} second-copy ${pl(nS, 'line', 'lines')} (MVS)`);
      head = `${genes} within ±${w} kb of each integration site; one lane per clone, divided across ${nw(parts.length)} ${pl(parts.length, 'group', 'groups')}: ${oxford(parts)}.`;
    }
    const rest = grp ? L.empty.filter(c => !L.lanes.some(l => l.c === c && l.cat === 'ectopic')) : L.empty;
    const emp = rest.length ? ` ${oxford(rest)} ${pl(rest.length, 'has', 'have')} no ${gene1} within ±${w} kb and ${pl(rest.length, 'is', 'are')} drawn without genes.` : '';
    return head + emp + ' ' + mark;
  };
  // RCMC virtual 4C (rcmc.js)
  const RCM = () => window.RCMC || {};
  const vpTxt = () => { const M = RCM().meta || {}; return `virtual 4C from the Nanog promoter (viewpoint chr6:${(M.vp || 0).toLocaleString('en-US')}, ${M.vpWidth || 3} bins of ${M.res || 500} bp; ${M.smoothK || 7}-bin rolling ${M.smoothMode || 'mean'}; ${M.norm || 'ICE'}-balanced RCMC)`; };
  d.rcmctracks = o => {
    const R = RCM(), els = R.trackElements ? R.trackElements(o) : [], A = o.nameA || 'DMSO', B = o.nameB || 'IAA', s = [];
    s.push(`RCMC ${vpTxt()} of RAD21-AID cells treated with ${A} or ${B} (RAD21 depleted).`);
    if (o.trackNums) { const nt = els.filter(k => !['genes', 'axis', 'cbs', 'note'].includes(k)).length, f0 = Math.round(+o.trackNumStart || 1); if (nt > 1) s.push(`Tracks are numbered ${(o.trackNumFmt || '({n})').replace('{n}', f0)}–${(o.trackNumFmt || '({n})').replace('{n}', f0 + nt - 1)} from top to bottom.`); }
    const isP = o.unit === 'p', ref = +o.pRef > 0 ? +o.pRef : 1000, rk = ref >= 1000 ? +(ref / 1000).toFixed(1) + ' kb' : ref + ' bp';
    if (isP) s.push(`Contacts as contact probability: each set's contacts divided by its own expected contact (distance decay) at ${rk} from the viewpoint${o.pCap === false ? '' : ', capped at 1'}; the differential 4C and ${A}'s decay on ${A}'s.`);
    if (els.includes('prof')) s.push(isP ? `Contact probability${o.profMaxP ? ` (axis cut at ${o.profMaxP})` : ''}; the viewpoint bins are masked.` : `Contacts per 1000${o.profMax ? ` (axis cut at ${o.profMax})` : ''}; the viewpoint bins are masked.`);
    if (els.includes('oe')) s.push('Observed/expected, each over its own distance decay.');
    if (els.includes('diff')) s.push(`log2 ${A}/${B} of the observed/expected.`);
    if (els.includes('dmod')) s.push(`Differential 4C: ${A}'s distance decay (dashed) × ${A}/${B}; filled in ${A}'s colour where contact is relatively higher in ${A}, in ${B}'s where it is higher in ${B}.`);
    const sg = { profA: `${A} contacts`, profB: `${B} contacts`, decay: `${A}'s distance decay`, oeA: `${A} observed/expected`, oeB: `${B} observed/expected`, d4only: 'the differential 4C' };
    const sh = els.filter(k => sg[k]).map(k => sg[k]);
    if (sh.length) s.push(`One row each: ${list(sh)}${o.singleShared !== false ? ' (rows of one kind on a common scale)' : ''}.`);
    if (els.includes('cbs')) s.push('CTCF motifs, triangles pointing along their strand.');
    const ch = els.filter(k => k.startsWith('chip:')).map(k => k.slice(5));
    if (ch.length) s.push(`ChIP-seq of ${list(ch)} (${o.chipSource === 'bins' ? '500-bp bins' : '500-bp rolling mean'}; axis from 0 to the window maximum).`);
    if (o.vpLine !== false) s.push('Dashed vertical line, the viewpoint.');
    return s.join(' ');
  };
  d.rcmcderiv = o => {
    const A = o.nameA || 'Control', B = o.nameB || 'RAD21-depleted', mk = o.eqBandMark || 'H3K27ac';
    return `How the differential 4C is made, read top to bottom as an equation. Top, ${A.toLowerCase()} contacts of the ${vpTxt()}, as measured. ` +
      `Middle, the ${B.toLowerCase()} profile divided by its own distance decay (observed/expected): what remains above 1 is contact that persists without cohesin. ` +
      `Bottom, the differential 4C: ${A.toLowerCase()} contacts divided by the middle row, which removes the cohesin-independent contact and leaves the distance decay (dashed) shaped by cohesin; ` +
      `filled where contact is lost (above the decay) or gained (below) without cohesin. Identical to distance decay × ${A} O/E ÷ ${B} O/E, as the decay cancels.` +
      (o.eqBands !== false ? ` Shaded bands, ${mk} peaks (top ${Math.round((1 - (+o.eqBandQ || 0.9)) * 100)}% of the window).` : '') + (o.vpLine !== false ? ' Dashed vertical line, the viewpoint.' : '');
  };
  d.rcmcdose = o => {
    const R = RCM(), bin = o.unit === 'bin', X = R.xOfO ? R.xOfO(o.x || 'c:DMSO', o) : (R.xOf ? R.xOf(o.x || 'c:DMSO') : null), sc = R.scaleOf ? R.scaleOf(o, X) : 'log2p1';
    const Yq = o.yVar === 'q' && R.xOfO ? R.xOfO(o.yq || 'resp', o) : null;
    const scr = (o.screens && o.screens.length ? o.screens.filter(k => bin || k !== 'both') : []).map(k => (R.SCREEN_NAME || {})[k] || k); if (!scr.length) scr.push((R.SCREEN_NAME || {}).HP2396 || 'HP2396');
    const bBp = Math.max(500, (+o.binKb || 7) * 1000), binTxt = (bBp >= 1000 ? +(bBp / 1000).toFixed(1) + '-kb' : bBp + '-bp') + ' bin', vpName = o.vp === '5SE' ? '−5SE' : 'Nanog promoter';
    const cap = t => t.charAt(0).toUpperCase() + t.slice(1), mkC = o.yChip || 'H3K27ac';
    const res = +o.c4res > 0 ? +o.c4res : 1000, resTxt = res >= 1000 ? res / 1000 + '-kb' : res + '-bp';
    // one quantity in words: a 4C dataset of Figure 1, the response, the integrations per bin, or an RCMC set at the bin of the integration
    const kbOf = r => (r >= 1000 ? +(r / 1000).toFixed(1) + '-kb' : r + '-bp'), nSetTxt = k => (k === 'both' ? '−5SE and −45SE (stacked)' : k === 'HP2715' ? '−45SE' : '−5SE');
    const qDesc = Q => (!Q ? 'the RCMC contact' : Q.m4c ? `the ${Q.full} virtual 4C from the ${vpName} (${((R.M_VAL || {})[Q.val] || [Q.val])[0]}; ${resTxt} bins${+o.c4smooth > 1 ? `, ${o.c4smooth}-bin rolling mean` : ''}; the bins at the viewpoint are masked)`
      : Q.resp ? `the ${bin ? (o.binStat === 'mean' ? 'mean' : 'median') + ' ' : ''}sort-seq response (log2 MFI)${bin ? ` of each ${binTxt}` : ''}` : Q.count ? `the number of ${nSetTxt(Q.nset)} integrations per ${kbOf(Q.res)} bin${Q.smooth > 1 ? ` (${Q.smooth}-bin rolling mean)` : ''}`
      : `the ${Q.label} of ${bin ? 'the bin (the mean of the 500-bp bins of the export inside it)' : 'its bin'} in the ${vpTxt()}`);
    const yTxt = o.yVar === 'chip' ? (bin ? `${mkC} ChIP-seq signal (the mean of the 500-bp bins inside it) of each ${binTxt} of the locus` : `${mkC} ChIP-seq signal at the position of each ${list(scr)} integration (${o.yChipSource === 'int' ? 'mean over the 500 bp centred on the integration' : o.yChipSource === 'bins' ? ((+o.yChipBin || 500) >= 1000 ? (+o.yChipBin / 1000) + '-kb' : '500-bp') + ' bins' + (o.yChipCentred ? ' centred on each integration' : '') : '500-bp rolling mean'}${o.yChipScale === 'lin' ? '' : o.yChipScale === 'log10' ? ', log axis' : ', log10(signal + 1)'})`)
      : Yq && !Yq.resp ? `${cap(qDesc(Yq))} at each ${bin ? binTxt + ' of the locus' : list(scr) + ' integration'}`
      : bin ? `Sort-seq response (${o.binStat === 'mean' ? 'mean' : 'median'} log2 MFI of the ${list(scr)} integrations) of each ${binTxt} of the locus`
      : `Sort-seq response (log2 MFI) of each ${list(scr)} integration`;
    const yS = Yq && !Yq.resp ? (o.yqs === 'log10' ? ', y on a log axis' : o.yqs === 'lin' ? '' : (o.yqs === 'log2p1' || (!Yq.count && !Yq.prob)) ? ', y on log2(y + 1)' : '') : '';
    const cnts = [X, Yq].filter(q => q && q.count), C0 = cnts[0];
    const anchTxt = a => (a === '5SE' ? '−5SE' : a === 'nanog' ? 'Nanog promoter' : vpName);
    const nPar = C0 ? ` Integrations per bin: the integrations of Figure 1E in ${kbOf(C0.res)} bins ${C0.anchor === 'start' ? 'from the left edge of the window' : `centred on the ${anchTxt(C0.anchor)}`} (chr6:${(+o.nFrom || 122475000).toLocaleString('en-US')}–${(+o.nTo || 122900000).toLocaleString('en-US')}; bins cut by the edge left out${+o.nMinReads > 0 ? `; at least ${o.nMinReads} reads` : ''}${o.nUnique === false ? '' : '; once per position and strand'})${C0.smooth > 1 ? `, as a ${C0.smooth}-bin rolling mean` : ''}, ` +
      `counted separately from the bins of the points: ${bin ? 'a bin takes the mean of the count bins whose centre lies inside it' : 'an integration takes the count of the bin it sits in'}.` : '';
    return `${yTxt} against ${qDesc(X)}` + (sc === 'log2p1' ? ', on log2(x + 1)' : '') + yS + '. ' +
      ((o.colorBy || 'side') === 'side' ? 'Colour, side of the viewpoint. ' : o.colorBy === 'body' ? `Colour, inside the ${o.bodyGene || 'Nanog'} gene body (TSS to transcript end) or elsewhere. ` :
        o.colorBy === 'chip' ? `Colour, ${o.colorChip || 'H3K27ac'} ChIP-seq signal at the ${bin ? 'bin (mean of the 500-bp bins inside it)' : 'integration (' + (o.colorChipSource === 'bins' ? ((+o.colorChipBin || 500) >= 1000 ? (+o.colorChipBin / 1000) + '-kb' : '500-bp') + ' bins' + (o.colorChipCentred ? ' centred on each integration' : '') : '500-bp rolling mean') + (o.chipScale === 'rank' ? ', by rank' : o.chipScale === 'lin' ? '' : ', log scale') + '; grey, no ChIP data)'}. ` : '') +
      `ρ, Spearman correlation${o.statPartial !== false && o.x !== 'dist' ? '; ρ | distance, the same with the distance to the viewpoint partialled out (on ranks)' : ''}` +
      (o.bodyStats === 'without' ? `, without the integrations in the ${o.bodyGene || 'Nanog'} gene body` : o.bodyStats === 'both' ? `, with and without the integrations in the ${o.bodyGene || 'Nanog'} gene body` : '') +
      (o.fit === 'loess' ? `; lines, loess (span ${o.span || 0.45})` : o.fit === 'hill' ? `; line${o.hillSplit ? 's' : ''}, Hill curve${o.hillSplit === 'side' ? 's fitted separately to the integrations upstream and downstream of the viewpoint,' : o.hillSplit === 'body' ? `s fitted separately inside and outside the ${o.bodyGene || 'Nanog'} gene body,` : ''} fitted by least squares, log2 MFI = log2(1 + Emax·xⁿ/(Kⁿ + xⁿ)), with n and its 95% interval` +
        (o.hillBoot === 'none' ? '' : `; band, 2.5–97.5% pointwise range of the curve over ${o.hillB || 200} bootstrap resamples (${o.hillBoot === 'case' ? 'single integrations' : `${o.hillBlock || 10}-kb blocks of ${bin ? 'bins' : 'integrations'}${o.hillBoot === 'block' ? '' : ', stratified by contact'}`}), each curve over its own resample's range`) : '') + '.' +
      (o.intragenic === 'exclude' ? ' Integrations inside gene bodies (TSS to transcript end) are left out.' : o.intragenic === 'excludeBody' ? ` Integrations inside the ${o.bodyGene || 'Nanog'} gene body (TSS to transcript end) are left out.` : '') +
      (bin ? ` One point per ${binTxt} of the locus (chr6:${(+o.start || 122475000).toLocaleString('en-US')}–${(+o.end || 122900000).toLocaleString('en-US')}; bins ${o.binAnchor === 'start' ? 'from the left edge of the window' : `centred on the ${anchTxt(o.binAnchor)} and in steps of ${bBp >= 1000 ? +(bBp / 1000).toFixed(1) + ' kb' : bBp + ' bp'}`}, bins cut by the edge left out): the integrations are those of the histogram of Figure 1E${+o.minReads > 0 ? ` (at least ${o.minReads} reads)` : ''}, counted once per position and strand${(o.screens || []).includes('both') ? '; pooled, both screens together (the stacked histogram’s total)' : ''}. The RCMC sets of the export are averaged over the 500-bp bins inside the bin that hold an integration.`
        : '') + nPar;
  };
  d.rcmcac = o => {
    const R = RCM(), Y = R.AC_Y || {}, mk = o.acMark || 'H3K27ac', yk = Y[o.acY] ? o.acY : 'oeB';
    const f2 = v => (Number.isFinite(v) ? v.toFixed(2) : 'NA');
    const nm = k => (Y[k] ? Y[k].lab(o) : k), st = k => (R.acStats ? R.acStats(o, k) : {});
    const w = Math.max(500, Math.round((+o.acBin || 500) / 500) * 500), bin = w >= 1000 ? w / 1000 + '-kb' : w + '-bp';
    const one = k => { const q = st(k); return `${nm(k)} (ρ = ${f2(q.rho)}${o.acStatPartial !== false ? `, ρ | distance = ${f2(q.partial)}` : ''})`; };
    return `${mk} ChIP-seq signal of each ${bin} bin of the ${vpTxt()} against ` + (o.acPair === true ? `${one(yk)} and ${one(Y[o.acY2] ? o.acY2 : 'l2d')}` : one(yk)) + '. ' +
      `One point per bin — the locus itself, not the integrations; the same n = ${st(yk).n} bins in every panel (a bin counts only where all 4C quantities are defined)` +
      (+o.acVpExclude > 0 ? `, excluding ±${+o.acVpExclude} kb around the viewpoint` : '') + '. ' +
      `${mk}, ${o.acHow === 'bin' ? '500-bp bins' : '7-bin rolling mean of 500-bp bins, as the 4C'}${w > 500 ? `, pooled to ${bin} bins` : ''}` + (o.acXs === 'rank' ? ', by rank' : o.acXs === 'lin' ? '' : o.acXs === 'log10' ? ', log scale' : ', on log2(x + 1)') + '. ' +
      ((o.acColorBy || 'side') === 'side' ? 'Colour, side of the viewpoint. ' : o.acColorBy === 'dist' ? 'Colour, distance to the viewpoint. ' : '') +
      `ρ, Spearman correlation${o.acStatPartial !== false ? '; ρ | distance, the same with the distance to the viewpoint partialled out (on ranks)' : ''}` +
      (o.acLoess === true ? `; line, loess (span ${o.acSpan || 0.45})` : '') + '.';
  };
  d.rcmccmp = o => {
    const R = RCM(), M = R.meta || { cmp: {} }, ids = o.entries && o.entries.length ? o.entries : ['DMSO', 'IAA', 'DMSO>IAA'], labs = ids.map(id => R.entryLabel ? R.entryLabel(id) : id);
    const scr = (R.SCREEN_NAME || {})[o.screen || 'HP2396'] || o.screen;
    if (o.view === 'resid') return `${scr}: for each RCMC set (${list(labs)}), the rank residual of the response after a straight line on the distance ranks against the set's log2 observed/expected at the integration (both standardised); line, least squares; r, Pearson correlation of the ranks.`;
    return `Which RCMC set explains the ${scr} response best (${list(labs)}; Δ4C, the differential 4C, its O/E the fold change). All sets are scored on the same integrations. ` +
      'Rho, Spearman correlation of contacts with the response; Rho | distance, the same with the distance to the viewpoint partialled out (Pearson partial correlation of the ranks); Rho O/E, Spearman correlation of observed/expected with the response. ' +
      `Points, estimates; bars, 95% intervals from ${o.reps || M.cmp.reps || 1000} paired block-bootstrap resamples (blocks of ${o.block || M.cmp.block || 10} kb along the locus); ` +
      (o.pairs !== false ? `below, each pair's difference in ${(R.STAT_NAME || {})[o.stat || M.cmp.stat || 'partial'] || 'Rho | distance'} with its interval and the bootstrap probability that the first is larger.` : '');
  };
  d.rcmc3d = o => {
    const R = RCM(), X = R.xOf ? R.xOf(o.x3 || 'oe:DMSO') : null, Z = R.xOf ? R.xOf(o.z3 || 'oe:IAA') : null;
    return `Sort-seq response (log2 MFI, vertical) of each integration against ${X ? X.label : ''} and ${Z ? Z.label : ''} of its bin in the ${vpTxt()}, in 3D (orthographic projection)` + ((o.colorBy || 'side') === 'side' ? '; colour, side of the viewpoint.' : '.');
  };

  // statistics note under the legend, when a panel carries adjusted p-values
  const PADJ = ['B', 'box', 'locus', 'damlocus', 'pairs', 'baseline', 'heatmap', 'distance', 'competence', 'responsiveness', 'ladder', 'ladder2', 'insulation', 'genepos'];
  LG.stats = b => {
    const types = Object.values(b.panels || {}).filter(p => String(p.label || '').trim() && !(b.hidden || []).includes(p.id)).map(p => p.type);
    if (!types.some(t => PADJ.includes(t))) return '';
    return 'Adjusted p-values: Benjamini–Hochberg over ' + (b.scope === 'genome' ? 'every gene the model tested (genome-wide)' : 'the genes within ±1 Mb of the enhancer (local)') +
      '; * padj < 0.05, ** < 0.01, *** < 0.001.';
  };
})();
