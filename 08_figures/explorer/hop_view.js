/* Nanog Locus Explorer - settings of the Figure 2 / 3 panels (hop.js, hop_plots.js), shown by inspector.js
   under "Content" and "Lines and marks". W holds the inspector's form widgets. */
(function () {
  'use strict';
  const HOP = window.HOP;
  if (!HOP || !HOP.ok) return;
  const H = HOP.D, { SCREENS, num } = HOP, KEYS = HOP.MENU_KEYS || HOP.KEYS;   // the menus list the screens, not the GFP variants (two settings below choose among those)
  // screens that only the re-run data hold (hop_ver.js) say so in the menus: they draw the re-run numbers whatever "Sort-seq data" is set to
  const RR_TAG = '  [re-run data only]';
  const SCR_OPTS = () => KEYS.map(k => [k, SCREENS[k].name + (SCREENS[k].rerunOnly ? RR_TAG : '')]);
  const SCR_LABELS = () => KEYS.map(k => [k, SCREENS[k].label + (SCREENS[k].rerunOnly ? RR_TAG : '')]);
  // "Sort-seq data": the version of the tables the panel draws (hop_ver.js). New (the re-run) is the default and is stored as nothing, so a figure
  // saved before this setting existed draws the re-run data; the old one is stored as 'orig'.
  const ssField = (W, o, set) => !HOP.hasRerun ? [] : [W.field('Sort-seq data', W.sel(Object.entries(HOP.SS_VERSIONS), HOP.ssVersion(o), v => set('ssVersion', v === 'new' ? null : v)), false,
    'New (the default): the sort-seq tables re-processed with 1,000 bootstraps, the read depth of each gate counted per gate, duplicate reads compared as numbers, and 50 MFI autofluorescence for the Nanog-mTurquoise pools. ' +
    'Old: the tables as first processed (mv20260812_hp_data_list.rds). Screens marked “re-run data only” have no old version and draw the re-run numbers either way.')];
  // The GFP screen and what it has left out so far (hop_ver.js, fig23_export.R): two menus on every panel that draws the GFP screen. The defaults are stored as
  // nothing, so a figure saved before the settings existed draws the GFP screen with both; the earlier drawing is gfpOutlier 'excluded' + nanogExons 'left'.
  const GFPK = 'HP2396_GFP';
  const usesGfp = (o, type) => type === 'hoplocus' ? (o.screen === GFPK || (Array.isArray(o.series) && o.series.some(q => q && q.screen === GFPK)))
    : type === 'hopstrand' ? o.screen === GFPK : type === 'hopcorr' || type === 'hopalong' ? (o.x === GFPK || o.y === GFPK)
    : type === 'hopratio' ? (o.a === GFPK || o.b === GFPK)
    : type === 'hophist' ? (Array.isArray(o.datasets) && o.datasets.length ? o.datasets : (HOP.HKEYS || [])).includes(GFPK) : type === 'protein' ? o.dataset === GFPK
    : type === 'afit' ? true : type === 'nonlinearity' ? (o.screens || []).includes(GFPK) && o.ssVersion !== 'orig' : false;   // the Hill panel (ss.js): the old data has no GFP variants
  const gfpFields = (W, o, set, type) => {
    if (!(HOP.hasGfpVariants && HOP.hasGfpVariants()) || !usesGfp(o, type)) return [];
    const loc = type === 'hoplocus', hist = type === 'hophist', ex = o.nanogExons === 'mark' || o.nanogExons === 'left' ? o.nanogExons : 'normal';
    const out = [
      W.field('Brightest GFP integration (chr6:122,704,818)', W.sel([['in', 'Included'], ['excluded', 'Excluded (old: as in the earlier figures)']], o.gfpOutlier === 'excluded' ? 'excluded' : 'in',
        v => set('gfpOutlier', v === 'excluded' ? 'excluded' : null)), false,
        'By far the brightest integration of the GFP screen (4.25 log2 in the current data, the next is 2.99; 267 of its 270 Tn5 ends are in the top gate, in all six library reactions). ' +
        'The counts cannot tell a very bright clone from an artifact, and nothing speaks for leaving it out, so it is included. Excluded draws the GFP screen as the earlier figures did. ' +
        'Acts on every panel that draws the GFP screen: dots, lines, bins, correlations, the histogram and the protein value of each clone (the integrations within its window).')];
    if (!hist && ['hoplocus', 'hopstrand', 'hopcorr', 'hopalong', 'hopratio', 'protein'].includes(type) && HOP.gfpAfBase) {            // TEMPORARY (9 Nov 2026), see hop_ver.js
      const m = HOP.GFP_AF0, cur = HOP.gfpAf(o), B = HOP.gfpAfBase(), row = W.el('div', 'row'), a = W.num(o.gfpAf, v => set('gfpAf', v && v !== m ? v : null), { placeholder: String(m), title: 'autofluorescence subtracted (a.u.)', min: 1, step: 'any' });
      a.style.width = '80px'; if (cur) a.style.outline = '2px solid #d95f02';
      const rs = W.el('button', null, 'Reset'); rs.type = 'button'; rs.disabled = !cur; rs.onclick = () => set('gfpAf', null); row.append(a, rs);
      // 28 Nov 2026: the floor of the paper (R's tables at 567) and the earlier one (569, drawn exactly as before), one click each
      [[HOP.GFP_AF_PAPER, ' (paper)', 'The floor of the paper, fitted in R on the scoring baseline of the pool (28 Nov 2026): dots, lines, bands and bins are R’s own numbers at this floor'],
       [HOP.GFP_AF_LEGACY, ' (legacy)', 'The earlier fit, made in the explorer with the GFP histogram’s median as the baseline (used before 28 Nov 2026): drawn exactly as then']].forEach(([v, s, t]) => {
        if (!v) return; const b = W.el('button', null, v + s); b.type = 'button'; b.title = t; b.disabled = cur === v; b.onclick = () => set('gfpAf', v); row.append(b); });
      // the least-squares estimate against the RNA-seq of the same clones (af_fit.js): a button and the numbers behind it
      const est = window.AFIT && window.AFIT.estimate ? window.AFIT.estimate(o) : null;
      if (est) { const fb = W.el('button', null, 'Use ' + est.af); fb.type = 'button'; fb.title = 'The autofluorescence that brings the sort-seq log2FC of each clone’s site onto its RNA-seq log2FC (least squares, anchored at the outside-locus median)';
        fb.onclick = () => set('gfpAf', est.af !== m ? est.af : null); row.append(fb); }
      const st = W.el('p', 'hint'); st.innerHTML = 'Measured: <b>' + m + '</b> a.u. · Subtracted from the GFP dots: ' + (cur && !(B > 0 && cur < B + m) ? '<b style="color:#b00020">' + cur + ' a.u. is not usable (it must stay below ' + (B > 0 ? (B + m).toFixed(0) : '?') + ', the median raw MFI outside the locus); drawn as measured</b>' : cur ? '<b style="color:#d95f02">' + cur + ' a.u. (modified)</b>' : '<b>' + m + ' a.u.</b> (as measured)');
      out.push(W.field('Floor (autofluorescence), minCMV-GFP', row, false,
        'The stored values are log2((MFI − 365) / B), B the median of MFI − 365 outside the locus (the scoring baseline, ' + (B > 0 ? B.toFixed(0) : '?') + ' a.u.). ' +
        HOP.GFP_AF_PAPER + ' a.u., the floor of the paper: R’s own tables at that floor (dots, lines, bands, 5-kb bins). ' + HOP.GFP_AF_LEGACY + ' a.u., legacy: the earlier fit, with B taken from the GFP histogram (2^baseline − 365 = ' +
        (HOP.gfpHistBase ? HOP.gfpHistBase().toFixed(0) : '?') + ' a.u.), drawn exactly as before 28 Nov 2026. Any other value: each value is recalculated as log2((B·2^y + (365 − af)) / (B + 365 − af)), exact for the dots and error bars; ' +
        'interpolated lines, bands and 5-kb bins were made in R from the resamples and are only moved point by point (approximate). ' +
        'Acts on the GFP screen of this panel (the GFP histogram has its own setting).' + (type === 'protein' ? ' Here every integration is recalculated before the median of each window is taken.' : '') +
        (est ? ' “Use ' + est.af + '” sets the value fitted to the RNA-seq of ' + est.n + ' clones (95% CI ' + Math.round(est.lo) + '–' + Math.round(est.hi) + '; see the panel “Autofluorescence of the GFP sort-seq, fitted to the RNA-seq”).' : '')), st);
      // the other reading of the same mismatch (11 Nov 2026): the sort-seq is a compressed (power-law) readout of the RNA, hop_ver.js o.gfpGamma
      const g = HOP.gfpGamma ? HOP.gfpGamma(o) : null, afNow = cur || m, cmp = window.AFIT && window.AFIT.compression ? window.AFIT.compression(o, afNow) : null;
      const gr = W.el('div', 'row');
      gr.append(W.sel([['off', 'No: proportional to the RNA'], ['on', 'Yes: power-law response']], g ? 'on' : 'off', v => set('gfpGamma', v === 'on' ? (cmp ? +cmp.gamma.toFixed(2) : 0.55) : null)));
      if (g) { const gn = W.num(g, v => set('gfpGamma', v && v > 0 && v !== 1 ? v : null), { placeholder: '1', title: 'exponent of the sort-seq response (1 = proportional)', min: 0.05, step: 0.01 }); gn.style.width = '70px'; gn.style.outline = '2px solid #d95f02'; gr.append(gn);
        if (cmp && Math.abs(cmp.gamma - g) > 0.004) { const gb = W.el('button', null, 'Use ' + cmp.gamma.toFixed(2)); gb.type = 'button'; gb.title = 'The exponent fitted at the autofluorescence set above'; gb.onclick = () => set('gfpGamma', +cmp.gamma.toFixed(2)); gr.append(gb); } }
      const gt = W.el('p', 'hint');
      gt.innerHTML = cmp ? 'Fitted at ' + afNow + ' a.u.: exponent <b>' + cmp.gamma.toFixed(2) + '</b> (95% CI ' + cmp.lo.toFixed(2) + '–' + cmp.hi.toFixed(2) + ', ' + cmp.n + ' clones)' + (g ? ' · Applied: <b style="color:#d95f02">log2FC ÷ ' + g + '</b>' : '') : (g ? 'Applied: <b style="color:#d95f02">log2FC ÷ ' + g + '</b>' : 'No fit available');
      out.push(W.field('Compression correction, minCMV-GFP (temporary)', gr, false,
        'TEMPORARY. The other way to read why the sort-seq log2FC is smaller than the RNA-seq log2FC of the same clones: not a higher autofluorescence, but a sort-seq that rises less than the RNA (a floor or ceiling of the gate-based MFI, saturation, a non-linear mRNA-to-protein step). ' +
        'Model: MFI = af + (M − af)·F^g, F the fold-change, M the median outside the locus; the stored log2((MFI − af)/(M − af)) is then g·log2 F, so every value is divided by g (0 stays 0: the outside-locus median). ' +
        'Keep the autofluorescence above at the measured ' + m + ' for this reading (at ' + (est ? est.af : 570) + ' the fitted exponent is 1: the two readings are alternatives, and the RNA-seq cannot tell them apart; see the figure “Offset or compression?”). ' +
        'Applied after the autofluorescence, to dots, error bars, lines, bands and bins (lines and bins approximately, as for the autofluorescence). The GFP histogram is not touched.'), gt);
      // the gate-weighted estimator itself as the source of the mismatch (12 Nov 2026): invert it instead of fitting an offset
      const cal = HOP.gfpCal ? HOP.gfpCal(o) : null, cr = W.el('div', 'row');
      cr.append(W.sel([['off', 'Reading minus the autofluorescence'], ['gate', 'Invert the gate-weighted estimator first']], cal ? 'gate' : 'off', v => set('gfpCal', v === 'gate' ? 'gate' : null)));
      if (cal) { const sn = W.num(cal.sig, v => set('gfpSig', v && v >= 0.1 && v <= 1.5 && v !== 0.38 ? v : null), { placeholder: '0.38', title: 'σ of the cells of one integration (natural log)', min: 0.1, max: 1.5, step: 0.01 }); sn.style.width = '70px'; if (o.gfpSig) sn.style.outline = '2px solid #d95f02'; cr.append(sn); }
      const ct = W.el('p', 'hint'), T0 = HOP.gfpGateTable ? HOP.gfpGateTable(cal ? cal.sig : 0.38) : null;
      ct.innerHTML = T0 ? 'A site without GFP (true mean ' + m + ' a.u.) would read <b>' + Math.round(T0.E[0]) + '</b> a.u.; the outside-locus median reads ' + (B > 0 ? Math.round(m + B) : '?') + ' and stands for a true mean of <b>' + (B > 0 ? Math.round(T0.inv(m + B)) : '?') + '</b>.' + (cal ? ' · Applied: <b style="color:#d95f02">gate inversion (σ ' + cal.sig + ')</b>' : '') : '';
      out.push(W.field('Reading to signal, minCMV-GFP (temporary)', cr, false,
        'TEMPORARY. The reading of an integration is the mean of the gate means weighted by the share of its cells in each gate, not the mean of its cells: for cells log-normal around the true mean (σ = 0.38, as the pooled sorted cells) a site without GFP reads more than its true mean, and a bright one less. ' +
        '“Invert the gate-weighted estimator first” converts every reading back to the true mean (the gates and their means are those of the sort) before the autofluorescence is subtracted: no fitted parameter. ' +
        'It is the test of whether the estimator, not the autofluorescence, makes the sort-seq log2FC smaller than the RNA-seq log2FC: at the outside-locus median it hardly matters (the estimator bends only below ~500 a.u.). ' +
        'Dots, error bars, lines, bands and bins follow as for the autofluorescence (lines and bins approximately). Combine with the autofluorescence above if you like.'), ct);
    }
    if (hist) { out.push(W.el('p', 'hint', 'The GFP histogram has always held the integrations in the 5′ UTR and exons of Nanog (the Rmd takes the whole table), so the setting for them, in the other panels, does not apply here.')); return out; }
    out.push(
      W.field('Integrations in the Nanog 5′ UTR and exons', W.sel(loc ? [['normal', 'Drawn as normal'], ['mark', 'Marked (own color and shape, with a legend entry)'], ['left', 'Left out (old: as in the earlier figures)']]
          : [['normal', 'Included'], ['left', 'Left out (old: as in the earlier figures)']], loc || ex !== 'mark' ? ex : 'normal', v => set('nanogExons', v === 'normal' ? null : v)), false,
        'An integration in the 5′ UTR or an exon of Nanog breaks the reading frame of the Nanog-mTurquoise reporter, which kills the protein, so the pipeline sets such integrations aside in the Nanog-mTurquoise screens ' +
        '(this setting does not touch those). In the GFP-sorted screen the mTurquoise frame does not matter, and one integration in the 5′ UTR (chr6:122,707,678) raises GFP expression: they are included here. ' +
        'Left out draws the GFP screen as the earlier figures did. ' + (loc ? 'Marked draws them as diamonds in their own color; the other panels draw them like the rest.' : 'Marking is a setting of the locus panel; here they are drawn like the rest.')
        + ' The histogram has always held them, as the Rmd takes the whole table.'));
    if (loc && ex === 'mark') out.push(W.field('Marked integrations: color', W.inp('color', o.exonColor || HOP.EXON_COLOR, v => set('exonColor', v === HOP.EXON_COLOR ? null : v)), true),
      W.field('Legend entry for the marked integrations', W.chk(o.exonLegend !== false, v => set('exonLegend', v ? null : false)), true, 'Drawn also when the strand legend is off'),
      W.field('Legend text', W.txt(o.exonLabel != null ? o.exonLabel : 'Nanog 5′ UTR / exon', v => set('exonLabel', v === 'Nanog 5′ UTR / exon' ? null : v)), true));
    return out;
  };
  const TYPES = ['hoplocus', 'hopstrand', 'hopcorr', 'hopalong', 'hopfacs', 'hopcass', 'hophist', 'hopratio'];
  // the bin size (kb) of the TSS-centred bins of Figure 3C/E (13 Nov 2026): 5 = the Rmd's stored bins and bootstrap CIs; any other size is recalculated here from the integrations
  const binsKbField = (W, o, set) => W.field('Bin size (kb)', W.num(+o.binsKb > 0 ? +o.binsKb : 5, v => set('binsKb', v > 0 && v !== 5 ? v : null), { min: 0.5, max: 200, step: 0.5 }), true,
    'Bins of this size counted outwards from the Nanog TSS on both sides; only bins with more than one integration in both screens. 5 kb: the values of the Rmd as exported (50-draw bootstrap intervals). Any other size is calculated here from the integrations, with 1,000 bootstrap draws of each bin’s median (95% interval).');
  const mbField = (W, label, o, k, def, set) => W.field(label, W.num(((o[k] != null ? o[k] : def) / 1e6).toFixed(3), v => set(k, v == null ? null : Math.round(v * 1e6)), { step: 0.01 }), true);
  const pair = (W, a, b) => { const r = W.el('div', 'row'); r.append(a, b); return r; };
  const optNum = (W, o, k, set, ph, a) => W.num(o[k], v => set(k, v), Object.assign({ placeholder: ph, title: ph, step: 'any' }, a || {}));
  const tick = (W, o, set) => (label, k, def, hint) => W.field(label, W.chk(o[k] != null ? o[k] : def, v => set(k, v === def ? null : v)), true, hint);
  const sub = (W, text) => { const h = W.el('p', 'hint', text); h.style.fontWeight = '600'; h.style.margin = '10px 0 2px'; return h; };

  // the window of the interpolation: the Rmds' (precomputed) or another one, recalculated in the page (HOP.gridOf, hop_ci.js line())
  function interpWindowFields(o, set, W) {
    const cust = o.interpWin === 'custom', GR = HOP.gridOf(o), mb = v => +(v / 1e6).toFixed(3), D = HOP.DEFAULT_GRID;
    const defTxt = `${mb(D.w0)}–${mb(D.w1)} Mb, as the Rmds (precomputed)`;
    const out = [W.field('Interpolation window', W.sel([['default', defTxt], ['custom', 'another window, recalculated here']], cust ? 'custom' : 'default', v => {
      if (v === 'custom') { o.interpFrom = mb(num(o.start, H.meta.zoom[0])); o.interpTo = mb(num(o.end, H.meta.zoom[1])); set('interpWin', 'custom'); }
      else resetWin(); }), false,
      'Recalculated: the same procedure as the precomputed lines (1,000 interpolations through floor(5√n) integrations, or the method chosen below), run in this page over the window you set, ' +
      'through every integration in it – also those outside the Nanog locus unless you untick that. Takes a few seconds; the figure is redrawn when it is ready. The line ends at the outermost integrations of the window.')];
    function resetWin() { delete o.interpFrom; delete o.interpTo; delete o.interpOut; set('interpWin', null); }
    if (!cust) return out;
    const r = W.el('div', 'row');
    r.append(W.num(o.interpFrom != null ? o.interpFrom : mb(GR.w0), v => set('interpFrom', v), { step: 0.01, title: 'from (Mb)', placeholder: 'from' }), W.el('span', 'hint', '–'),
      W.num(o.interpTo != null ? o.interpTo : mb(GR.w1), v => set('interpTo', v), { step: 0.01, title: 'to (Mb)', placeholder: 'to' }), W.el('span', 'hint', 'Mb'));
    const same = W.el('button', 'btn small', 'Use the plot’s From / To'); same.type = 'button';
    same.addEventListener('click', () => { o.interpFrom = mb(num(o.start, H.meta.zoom[0])); set('interpTo', mb(num(o.end, H.meta.zoom[1]))); });
    const rs = W.el('button', 'btn small', 'Reset to the default interpolation'); rs.type = 'button';
    rs.title = 'Back to the precomputed lines over ' + defTxt; rs.addEventListener('click', resetWin);
    const br = W.el('div', 'row'); br.append(same, rs);
    const nIn = HOP.rowsIn(o.screen === 'HP2396_GFP' && HOP.gfpKey ? HOP.gfpKey(o) : HOP.key(o.screen), null, GR).length;      // the GFP screen as the panel's two GFP settings draw it
    out.push(W.field('Window (Mb)', r, true), br,
      W.field('Include integrations outside the Nanog locus', W.chk(o.interpOut !== false, v => set('interpOut', v ? null : false)), true,
        'The Nanog locus is chr6:' + mb(HOP.LOCUS_WIN[0]) + '–' + mb(HOP.LOCUS_WIN[1]) + ' Mb'),
      W.el('p', 'hint', `Recalculated over ${mb(GR.w0)}–${mb(GR.w1)} Mb in ${GR.step}-bp steps, through ${nIn} integrations of this screen.`));
    return out;
  }

  function content(p, s, set, W) {
    const o = p.opts, t = tick(W, o, set);
    // y-axis scale of the dots and the interpolated lines (hop.js o.yScale): the typed limits are log2 in the default scale and fold-change (own keys …MinFc / …MaxFc) in the other two
    const ysc = o.yScale === 'linear' || o.yScale === 'logfc' ? o.yScale : 'log2', fcs = ysc === 'log2' ? '' : 'Fc';
    const yRange = k => W.field(ysc === 'log2' ? 'y range' : 'y range (fold-change)', pair(W, optNum(W, o, k + 'Min' + fcs, set, ysc === 'log2' ? 'min (−1)' : 'min (auto)'),
      optNum(W, o, k + 'Max' + fcs, set, ysc === 'log2' ? 'max (1.1 × highest)' : 'max (auto)')));
    // the two strand splits: a figure saved with the old single switch (splitStrand) is turned into the two settings on the first change
    const splitTick = (label, k, hint) => W.field(label, W.chk(HOP[k](o), v => {
      if (o.splitStrand != null) { o.splitDots = HOP.splitDots(o); o.splitInterp = HOP.splitInterp(o); delete o.splitStrand; }
      set(k, v || null); }), true, hint);
    switch (p.type) {
      case 'hoplocus': {
        // Data: what is plotted; then one section per track ("Plot elements"), the tracks that are off under "Not in the plot"
        const els = HOP.elementsOf(o), has = k => els.includes(k), hasChip = els.some(k => k.startsWith('chip:'));
        const enable = k => () => { const cur = els.slice(), ord = HOP.ELEMENTS, ks = Array.isArray(k) ? k : [k];
          ks.forEach(kk => { if (cur.includes(kk)) return; const at = cur.findIndex(x => ord.indexOf(x) > ord.indexOf(kk)); cur.splice(at < 0 ? cur.length : at, 0, kk); }); set('elements', cur); };
        const meta = (k, extra) => Object.assign({ keys: ['hop:' + k], inactive: !has(k), enable: enable(k) }, extra || {});
        s.append(...ssField(W, o, set), ...gfpFields(W, o, set, 'hoplocus'), W.field('Screen', W.sel(SCR_OPTS(), HOP.key(o.screen), v => set('screen', v))),
          mbField(W, 'From (Mb)', o, 'start', H.meta.zoom[0], set), mbField(W, 'To (Mb)', o, 'end', H.meta.zoom[1], set),
          W.field('Stretch this screen (× log2 values)', W.num(o.fold != null ? o.fold : 1, v => set('fold', v > 0 && v !== 1 ? v : null), { min: 0.01, max: 100, step: 0.05 }), true,
            'Multiplies this screen\'s log2 values: every dot, interval, line and band is stretched around 0 (the integrations outside the locus), so 0 stays 0 and, at 1.5, a peak of 2 becomes 3. ' +
            'For matching two screens\' trends at the baseline and at the peak. A line under “Screens drawn” can take its own factor.'),
          W.field('y-axis scale (dots and lines)', W.sel([['log2', 'log2 fold-change (as in the Rmds)'], ['logfc', 'log axis, ticks in fold-change (0.5, 1, 2, 4 …)'], ['linear', 'linear, fold-change']], ysc,
            v => set('yScale', v === 'log2' ? null : v)), false,
            'The values are log2 fold-changes of the sorted reporter fluorescence over the integrations outside the locus. Log2: as in the Rmds, ticks in log2 units, 0 = baseline. ' +
            'Log axis: the same positions with the ticks labelled as fold-change (the baseline is 1). Linear: fold-change (2^log2FC) on a linear axis that starts at 0; error bars, lines and bands are converted the same way, so a band that is symmetric in log2 is not symmetric here. ' +
            'Applies to the integrations and to the interpolated lines together; the difference track keeps its log2 axis. The y ranges you type for the two fold-change scales are kept apart from the log2 ones, and the y titles are not changed if you typed your own: retype them.'),
          W.field('Tracks, top to bottom', W.orderList(els, HOP.ELEMENTS, v => set('elements', v), false, HOP.ELEMENT_NAMES), false,
            '↑ ↓ move a track, × removes it, “add…” brings it back. Each track has its own settings under “Plot elements”; right-click a track in the figure to go straight to them.'),
          W.field('Gap under the data tracks (× font)', W.num(num(o.trackGap, 0.5), v => set('trackGap', v), { min: 0, max: 5, step: 0.1 }), true));
        W.elementSection('Gene models', b => b.append(
          W.field('At most this many rows', W.num(o.geneRows || 2, v => set('geneRows', v), { min: 1, max: 6, step: 1 }), true),
          W.field('Colour', W.inp('color', o.modelColor || HOP.MODEL_COLOR, v => set('modelColor', v)), true, 'Also the gene-body shading, unless that has its own colour'),
          t('Strand arrows in the gene names', 'modelArrows', true), t('Gene names in italics', 'italicGenes', false),
          t('The launch-pad reporter as a gene', 'lpGene', false),
          W.field('Its name', W.txt(o.lpGeneName || '', v => set('lpGeneName', v || null), { placeholder: 'GFP' }), true,
            'Drawn like the other genes — one exon (no introns) and a strand arrow — over the coordinates of the green launch-pad band'),
          W.field('Its strand', W.sel([['-', 'minus (←)'], ['+', 'plus (→)']], o.lpGeneStrand === '+' ? '+' : '-',
            v => set('lpGeneStrand', v === '+' ? '+' : null)), true)), meta('models'));
        W.elementSection('Integrations (dots)', b => b.append(
          W.field('Height (px)', W.num(num(o.dotsHeight, 150), v => set('dotsHeight', v), { min: 30, max: 600, step: 5 }), true),
          W.field('Colour', W.sel([['strand', 'by strand'], ['single', 'one colour']], o.colorBy || 'strand', v => set('colorBy', v)), true),
          W.field('Plus strand', W.inp('color', o.plusColor || '#000000', v => set('plusColor', v)), true),
          W.field('Minus strand', W.inp('color', o.minusColor || '#ff0000', v => set('minusColor', v)), true),
          W.field('One colour', W.inp('color', o.dotColor || '#000000', v => set('dotColor', v)), true),
          W.field('Legend entry for these dots (empty: none)', W.txt(o.dotsKeyLabel || '', v => set('dotsKeyLabel', v || null), { placeholder: 'e.g. floor 365 a.u.' }), false),
          t('Bootstrap interval per integration', 'errBars', true),
          W.field('Interval opacity', W.num(num(o.errAlpha, 0.5), v => set('errAlpha', v), { min: 0, max: 1, step: 0.05 }), true, 'Figure 2A: 0.5; Figure 3: 0.1'),
          yRange('dots'),
          W.field('Outside the y range', W.sel([['clip', 'cut off at the frame (coord_cartesian)'], ['drop', 'left out (scale limits)']], o.dotsDrop ? 'drop' : 'clip', v => set('dotsDrop', v === 'drop' || null)), false,
            'Figure 2A sets the range with coord_cartesian: everything is drawn and cut at the frame. Figure 3 sets it as scale limits: integrations outside it are dropped, and so is any interval reaching outside it.'),
          t('Count (“… integrations in Nanog locus”)', 'countLabel', true, H.meta.label_n ? 'The number the Rmd prints: distinct sites in chr6:122.3–122.9 Mb (the GFP screen: rows in 122.5–122.9 Mb)' : ''),
          W.field('Integrations outside the Nanog locus', W.sel([['grey', 'in their own colour'], ['same', 'like the others'], ['hide', 'not shown']], o.outMode || 'grey',
            v => set('outMode', v === 'grey' ? null : v)), true,
            'The Nanog locus is chr6:' + (HOP.LOCUS_WIN[0] / 1e6).toFixed(1) + '–' + (HOP.LOCUS_WIN[1] / 1e6).toFixed(1) + ' Mb. Integrations outside it are only drawn as dots: they are not in the count, the lines or any test. ' +
            'Widen “From / To” to see them. ' + (Object.values(HOP.ROWS_OUT).some(a => a.length) ? '' : 'This version of the data holds only the integrations in and right around the locus.')),
          ...((o.outMode || 'grey') === 'grey' ? [W.field('Their colour', W.inp('color', o.outColor || '#b3b3b3', v => set('outColor', v === '#b3b3b3' ? null : v)), true),
            t('In the legend', 'outLegend', true), W.field('Legend text', W.txt(o.outLabel != null ? o.outLabel : 'outside Nanog locus', v => set('outLabel', v)))] : []),
          t('Strand legend', 'legend', true), t('Zero line', 'zeroLine', false), t('Bottom axis line', 'dotsBottom', false),
          splitTick('One panel per strand', 'splitDots', 'As make_HP_plots() in mv202600903_data_analysis_v8.Rmd: the dots in two sub-panels (facet_wrap(~strand)), ' +
            'each with its number of integrations; without a set y range, 1.05 × the lowest to 1.15 × the highest value.'),
          t('Minus strand on top', 'minusFirst', false),
          W.field('Gap between the strand panels (× font)', W.num(num(o.strandGap, 0.5), v => set('strandGap', v), { min: 0, max: 5, step: 0.1 }), true),
          sub(W, 'More screens in this panel'),
          W.field('Overlay screens (dots)', dotSeriesList(o, set, W), false, 'Other sort-seq screens drawn as dots on the same axis, on top of this panel’s own dots, in list order; each with its own colour, shape, size, opacity and stretch (× log2). ' +
            'In the strand view each strand panel gets the integrations of its strand. The y range widens to hold them unless you type one.'),
          sub(W, 'RNA-seq overlay'),
          t('Draw the RNA-seq points of the clones', 'rna', false, 'Each clone with a re-integrated −5SE: its allele-specific log2 fold-change against the Δ-5SE clones (DESeq2, the data of the Locus view), at the clone’s integration site, on the axis of the dots. ' +
            'Without a typed y range the axis is widened to hold them. In the “one panel per strand” view the points are drawn in both panels (the clones have no strand).'),
          ...(o.rna ? (() => {
            const genes = ((window.NLE && window.NLE.D && window.NLE.D.meta.family_genes) || ['Nanog', 'GFP']), dg = HOP.baseOf(HOP.key(o.screen)) === 'HP2396_GFP' ? 'GFP' : 'Nanog';
            const colr = o.rnaColor || '#d95f02';
            return [
              W.field('Gene', W.sel(genes.map(g => [g, g + (g === dg ? ' (the readout of this screen)' : '')]), o.rnaGene || dg, v => set('rnaGene', v === dg ? null : v)), true),
              W.field('Drawn on', W.sel([['dots', 'the axis of the dots'], ['interp', 'the axis of the interpolated lines']], o.rnaTrack === 'interp' ? 'interp' : 'dots', v => set('rnaTrack', v === 'dots' ? null : v)), true,
                'The lines’ axis needs the bootstrap interpolation among the plot elements; useful for a panel of lines only'),
              t('Shrunken estimates (apeglm)', 'rnaShrunk', false, 'GFP stays unshrunken where the data have no shrunken value'),
              t('Include the WT clones', 'rnaWT', true, 'The WT clones carry the −5SE at its native site'),
              W.field('Shape', W.sel([['diamond', 'diamond'], ['circle', 'circle'], ['square', 'square'], ['triangle', 'triangle'], ['triangle-down', 'triangle, down'], ['cross', '× (cross)'], ['plus', '+ (plus)']], o.rnaShape || 'diamond', v => set('rnaShape', v === 'diamond' ? null : v)), true),
              W.field('Colour', W.inp('color', colr, v => set('rnaColor', v === '#d95f02' ? null : v)), true),
              W.field('Size (× the dots)', W.num(num(o.rnaSize, 1.6), v => set('rnaSize', v), { min: 0.2, max: 8, step: 0.1 }), true),
              W.field('Opacity', W.num(num(o.rnaAlpha, 1), v => set('rnaAlpha', v), { min: 0.05, max: 1, step: 0.05 }), true),
              W.field('Outline colour (empty: none)', (() => { const r = W.el('div', 'row'), c = W.inp('color', o.rnaOutline || '#000000', v => set('rnaOutline', v)), x = W.el('button', null, 'None'); x.type = 'button'; x.disabled = !o.rnaOutline; x.onclick = () => set('rnaOutline', null); r.append(c, x); return r; })(), true),
              ...(o.rnaOutline ? [W.field('Outline width', W.num(num(o.rnaOutlineW, 0.6), v => set('rnaOutlineW', v), { min: 0.1, max: 4, step: 0.1 }), true)] : []),
              t('Error bars (± 1 SE)', 'rnaErr', false, 'The standard error of the log2 fold-change, where the data have one'),
              ...(o.rnaErr ? [W.field('Error bar opacity', W.num(num(o.rnaErrAlpha, 0.7), v => set('rnaErrAlpha', v), { min: 0.05, max: 1, step: 0.05 }), true)] : []),
              t('Clone names next to the points', 'rnaLabels', false),
              t('In the legend', 'rnaLegend', true), W.field('Legend text', W.txt(o.rnaLabel != null ? o.rnaLabel : 'RNA-seq (' + (o.rnaGene || dg) + (o.rnaShrunk ? ', shrunken' : '') + ')', v => set('rnaLabel', v))),
              W.field('Stretch (× log2 values)', W.num(o.rnaFold != null ? o.rnaFold : 1, v => set('rnaFold', v > 0 && v !== 1 ? v : null), { min: 0.01, max: 100, step: 0.05 }), true,
                'Multiplies the RNA-seq log2 values, to match their scale to that of the MFI values. 1 = as measured.')]; })() : [])), meta('dots'));
        W.elementSection('Interpolated lines', b => b.append(
          W.field('Height (px)', W.num(num(o.interpHeight, 140), v => set('interpHeight', v), { min: 30, max: 600, step: 5 }), true),
          ...interpWindowFields(o, set, W),
          W.field('Resampling', W.sel([['subsample', 'subsets without replacement (as the Rmds)'], ['bootstrap', 'ordinary bootstrap: n of n, with replacement'], ['binned', 'ordinary bootstrap of binned data']],
            o.interpMethod === 'bootstrap' || o.interpMethod === 'binned' ? o.interpMethod : 'subsample', v => set('interpMethod', v === 'subsample' ? null : v)), false,
            'Subsets: 1,000 random subsets of floor(5√n) integrations (floor(n/3) per strand when split), without replacement, as in the Rmds. ' +
            'Ordinary bootstrap: 1,000 resamples of all n integrations drawn with replacement; the band is then the 2.5–97.5% quantiles, also per strand. ' +
            'Binned: the integrations in bins of the size below (from 122.5 Mb), each bin its median at the bin centre, then 1,000 resamples of all bins with replacement (computed in the page, seeded). ' +
            '(Resampling all n without replacement would give the same set every time, so no band.) The bootstrap methods draw the median line only.'),
          W.field('Bin size (kb), binned bootstrap', W.num(num(o.interpBin, 2), v => set('interpBin', v), { min: 0.1, max: 50, step: 0.5 }), true, 'e.g. 1, 2 or 3 kb'),
          W.field('Line', W.sel([['median', 'median'], ['mean', 'mean']], o.interpStat || 'median', v => set('interpStat', v === 'median' ? null : v)), true,
            `Per 100-bp step, of ${H.meta.n_boot} linear interpolations through floor(5√n) randomly chosen integrations (seed ${H.meta.seed}); the band is their 2.5–97.5% quantiles`),
          W.field('Band', W.sel([['spread', 'spread of the resampled lines (as the Rmds)'], ['ci', '95% confidence interval of the line']], o.interpBand === 'ci' ? 'ci' : 'spread',
            v => set('interpBand', v === 'ci' ? 'ci' : null)), false,
            'Spread: the 2.5–97.5% quantiles of the individual resampled interpolations, how much one line through a random subset varies; not the uncertainty of the plotted (median) line. ' +
            '95% confidence interval: the whole procedure repeated on bootstrap resamples of the integrations (n of n, with replacement), each giving its own median line; the 2.5–97.5% quantiles of those lines. ' +
            'Computed in this page in the background (seeded), a few seconds per line the first time; the figure is redrawn when it is ready. The binned method\'s band already is a bootstrap interval of its line.'),
          W.field('Resamples for the interval', W.sel([['200', '200 × 100 lines (about 2 s per line)'], ['500', '500 × 100 (about 5 s)'], ['1000', '1000 × 100 (about 10 s)']], String(num(o.ciB, 200)),
            v => set('ciB', +v === 200 ? null : +v)), true, 'Bootstrap resamples of the integrations × resampled lines in each; also used by the bootstrap of the difference'),
          yRange('interp'),
          W.field('Screens drawn', seriesList(o, set, W), false, 'The first is drawn on top. A line’s band shows when it is the only line, or when “show band” is ticked; a black line’s band is dark grey, a coloured line’s is in its colour unless set.'),
          t('Centre the plot (balance the y-axes)', 'axisBalance', false, 'The plot sits in the middle of the panel: the left and right margins are made equal, and the y-axis titles on both sides are equally far from the plot (the larger of the two distances). With a right-hand axis its numbers and title mirror the left ones; without one, the right margin matches the left. Applies to every track of this panel.'),
          (() => { const r = W.el('div', 'row');
            r.append(W.num(o.marginL, v => set('marginL', v), { min: 0, max: 300, step: 1, placeholder: 'auto', title: o.axisBalance ? 'both sides (px)' : 'left (px)' }));
            if (!o.axisBalance) r.append(W.el('span', 'hint', 'right'), W.num(o.marginR, v => set('marginR', v), { min: 0, max: 300, step: 1, placeholder: 'auto', title: 'right (px)' }));
            return W.field(o.axisBalance ? 'Room beside the plot, both sides (px)' : 'Room beside the plot: left, right (px)', r, false,
              'Empty = automatic. A smaller number stretches the plot towards the panel edges; the y-axis titles stay at the edges, the numbers stay next to their axis (too small and they touch the title). Applies to every track of the panel.'); })(),
          W.field('Legend title, left-axis lines', W.txt(o.interpLegendTitle || '', v => set('interpLegendTitle', v === '' ? null : v), { placeholder: 'e.g. Left axis' }), true, 'A title over the key of the interpolated lines; empty = none'),
          ...(HOP.seriesOf(o, HOP.key(o.screen)).some(q => q.axis2) ? [
            W.field('Legend title, right-axis line', W.txt(o.axis2LegendTitle || '', v => set('axis2LegendTitle', v === '' ? null : v), { placeholder: 'e.g. Right axis' }), true, 'A title over the separate key of the right-axis line; empty = none'),
            W.field('Right axis: scale', W.sel([['peak', 'automatic: its highest point level with the other lines'], ['factor', 'a fixed factor']], o.axis2Fit === 'factor' ? 'factor' : 'peak', v => set('axis2Fit', v === 'peak' ? null : v)), false,
              'The line(s) marked “right axis” keep their own values and are read on the right-hand axis; 0 is level on both axes. Automatic: the right axis is scaled so that the line’s highest point in the window is as high as the highest point of the other lines. Fixed factor: one unit on the right axis is that many units on the left (0.66 draws the line as “× 0.66” did).'),
            o.axis2Fit === 'factor' ? W.field('Right axis: factor (left units per right unit)', W.num(+o.axis2K > 0 ? +o.axis2K : 0.66, v => set('axis2K', v > 0 ? v : null), { min: 0.01, max: 100, step: 0.01 }), true) : W.el('span'),
            W.field('Right axis: title', W.txt(o.axis2Title != null ? o.axis2Title : '', v => set('axis2Title', v === '' ? null : v), { placeholder: 'the line’s legend label' }), true, 'Type a space for no title (the narrowest axis).'),
            W.field('Right axis: ticks', pair(W, W.num(o.axis2Ticks, v => set('axis2Ticks', v), { min: 2, max: 10, step: 1, placeholder: 'about 4' }), W.num(o.axis2Step, v => set('axis2Step', v > 0 ? v : null), { min: 0.01, step: 'any', placeholder: 'step: auto' })), true,
              'Number of ticks, or a fixed step in the line’s own units (e.g. 1 or 2). Negative numbers follow “Negative numbers on the axes” (Axes and text).'),
            t('Separate legend for the right-axis line, top right', 'axis2Legend', true, 'Its own key in the top-right corner of the plot, next to the axis it is read on; the other lines keep the legend on the left. Drag it to move it.'),
            ...(o.axis2Legend !== false ? [
              W.field('… key and text', W.sel([['', 'as the panel’s legend'], ['left', 'key, then text'], ['right', 'text, then key'], ['above', 'key above the text'], ['below', 'key below the text']], o.axis2LegendKey || '', v => set('axis2LegendKey', v || null)), true,
                'Settings of this legend only; the Legend section sets the others. “As the panel’s legend” follows its Key and text setting.'),
              W.field('… alignment', W.sel([['', 'right (default)'], ['start', 'left'], ['middle', 'centre'], ['end', 'right']], o.axis2LegendAlign || '', v => set('axis2LegendAlign', v || null)), true,
                'Which side of the plot the legend sits against, and how its entries line up: left puts it at the left of the plot, right against the right-hand axis'),
              W.field('… direction', W.sel([['', 'vertical (default)'], ['v', 'vertical (one column)'], ['h', 'horizontal (a row)']], o.axis2LegendDir || '', v => set('axis2LegendDir', v || null)), true),
              W.field('… size (×)', W.num(+o.axis2LegendScale > 0 ? +o.axis2LegendScale : 1, v => set('axis2LegendScale', v > 0 && v !== 1 ? v : null), { min: 0.4, max: 3, step: 0.05 }), true,
                'Empty/1: the size of the panel’s legend')] : [])] : []),
          W.field('Band opacity', W.num(num(o.bandAlpha, HOP.splitInterp(o) ? HOP.BAND_SPLIT : 0.07), v => set('bandAlpha', v), { min: 0, max: 1, step: 0.01 }), true,
            'Every band that has no opacity of its own: 7% by default as in the Rmds, 20% when split by strand (the pale strand colours barely show at 7%)'),
          t('Legend (with two or more screens)', 'interpLegend', true), t('Zero line', 'interpZero', false),
          splitTick('One line per strand (this screen)', 'splitInterp', 'As make_HP_plots(): this screen\'s interpolation per strand, in the strand colours (set under Integrations), in one panel. ' +
            'Its bootstrap follows that Rmd: floor(n/3) integrations per subsample, a 5–95% band; without a set y range, 1.05 × the lowest to 1.1 × the highest value.'),
          t('Bands of the strand lines', 'strandBands', true)), meta('interp', { keys: ['hop:interp', 'interpLegend'] }));
        {
          const labs = HOP.lineLabels(o), cols = HOP.lineColors(o), opts = labs.map((l, i) => [String(i), l]);
          W.elementSection('Difference or ratio track', b => b.append(
            W.field('Compare by', W.sel([['diff', 'difference, A − B (log2FC)'], ['ratio', 'ratio of effects, (FC − 1) A / B'], ['log2ratio', 'ratio of log2FC, A / B']], o.diffMode || 'diff',
              v => set('diffMode', v === 'diff' ? null : v)), false,
              'Difference: log2 of FC_A / FC_B; it shrinks towards 0 wherever both enhancers weaken. Ratio of effects: (FC − 1) of A divided by that of B, as in the ratio panels; ' +
              'a constant ratio is a flat line wherever the effects are. Ratio modes: log axis, filled around the common ratio (taken from a ratio panel of this figure with the same two screens, with its bin settings; 1 for two strands), ' +
              'and left out where B’s effect is not clearly above 0 (its band’s lower edge at or below 0), where a ratio is meaningless.'),
            W.field('Line A', W.sel(opts.length ? opts : [['0', '—']], String(Math.min(num(o.diffA, 0), Math.max(0, labs.length - 1))), v => set('diffA', +v || null)), true),
            W.field('minus line B', W.sel(opts.length ? opts : [['1', '—']], String(Math.min(num(o.diffB, 1), Math.max(0, labs.length - 1))), v => set('diffB', +v === 1 ? null : +v)), true),
            labs.length < 2 ? W.el('p', 'hint', 'Add a second screen under “Screens drawn” (or split the interpolation by strand) to have two lines to compare.') : W.el('span'),
            W.field('Height (px)', W.num(num(o.diffHeight, 80), v => set('diffHeight', v), { min: 20, max: 400, step: 5 }), true),
            t('Fill above / below 0', 'diffFill', true),
            W.el('p', 'hint', 'Ratio modes: the fill compares with the common ratio instead of 0 (red side: A relatively stronger); “bands do not overlap” and the rough band apply to the difference only.'),
            W.field('Fill only where', W.sel([['all', 'everywhere'], ['apart', 'the two lines\' bands do not overlap'], ['band', 'the rough band leaves out 0'],
              ['boot', 'bootstrap 95% interval of the difference leaves out 0 (each step, uncorrected)'], ['fdr', 'the difference is significant (bootstrap test, FDR over the window)']],
              o.diffFillWhere === 'sim' ? 'fdr' : o.diffFillWhere || 'all', v => set('diffFillWhere', v === 'all' ? null : v)), false,
              'Bands do not overlap: line A\'s band lies wholly above or below line B\'s, as drawn in the interpolation track. ' +
              'Bootstrap: the integrations of both lines are resampled (independently), the lines re-made each time and subtracted; the interval is the 2.5–97.5% quantiles of those differences at each step. ' +
              'Significant: at each step z = difference / bootstrap standard error (two-sided normal p), then the Benjamini–Hochberg false discovery rate over the steps of the shown window.'),
            W.field('… false discovery rate', W.num(num(o.diffQ, 0.05), v => set('diffQ', v && v !== 0.05 ? v : null), { min: 0.001, max: 0.5, step: 0.01 }), true, 'q-value cut-off, for “significant”'),
            W.field('… for at least (kb)', W.num(num(o.diffMinRun, 0), v => set('diffMinRun', v || null), { min: 0, max: 50, step: 0.5 }), true, 'Shorter stretches stay unfilled'),
            W.el('p', 'hint', 'For a test, use “significant”: of all the filled length, at most 5% is expected to be a false difference (FDR over the ~3,000 steps of the shown window; a wider window changes it). ' +
              'A family-wise band over the window is not offered: a few steps with heavy-tailed bootstrap distributions (one outlying integration drawn several times) make it either very wide everywhere or need far more resamples than a browser can draw. ' +
              'Both bootstrap options resample the integrations of each line independently: right for two screens or two strands, not for a screen and one of its own pools (HP2396 and its pool 3). ' +
              'The stretch is taken as fixed: set it before looking for differences, not to find them. Band overlap and the rough band are visual guides only. ' +
              'The bootstrap is computed in the background (a few seconds per line, once per session); the figure is redrawn when it is ready.'),
            W.field('Fill above 0 (A higher)', W.inp('color', o.diffPosColor || cols[Math.min(num(o.diffA, 0), cols.length - 1)] || '#000000', v => set('diffPosColor', v)), true, 'By default the colour of line A'),
            W.field('Fill below 0 (B higher)', W.inp('color', o.diffNegColor || cols[Math.min(num(o.diffB, 1), cols.length - 1)] || '#000000', v => set('diffNegColor', v)), true, 'By default the colour of line B'),
            W.field('Fill opacity', W.num(num(o.diffAlpha, 0.35), v => set('diffAlpha', v), { min: 0, max: 1, step: 0.05 }), true),
            W.field('Line colour', W.inp('color', o.diffLineColor || '#333333', v => set('diffLineColor', v)), true),
            W.field('Band', W.sel([['', 'none'], ['rough', 'rough (half-widths in quadrature)'], ['boot', 'bootstrap 95% interval (each step)']],
              o.diffBandType === 'sim' ? 'boot' : o.diffBandType || (o.diffBand ? 'rough' : ''), v => { delete o.diffBand; set('diffBandType', v || null); }), true),
            t('y range symmetric around 0', 'diffSym', true),
            W.field('y range', pair(W, optNum(W, o, 'diffMin', set, 'min (auto)'), optNum(W, o, 'diffMax', set, 'max (auto)'))),
            W.field('y title', W.txt(o.diffYlab != null ? o.diffYlab : '', v => set('diffYlab', v == null || v === '' ? null : v), { placeholder: 'Δ log2(FC)' }), true),
            t('“A − B” caption', 'diffKey', true)), meta('diff'));
        }
        W.elementSection('CTCF motifs', b => b.append(
          W.field('Triangle size (×)', W.num(o.cbsSize || 1, v => set('cbsSize', v), { min: 0.4, max: 3, step: 0.1 }), true),
          W.field('Colour', W.inp('color', o.cbsColor || '#3d3d3d', v => set('cbsColor', v)), true),
          W.field('Track label', W.txt(o.cbsLabel || '', v => set('cbsLabel', v || null), { placeholder: 'none' }), true)), meta('cbs'));
        W.elementSection('ChIP-seq tracks', b => b.append(
          W.field('Height of each track (px)', W.num(num(o.chipHeight, 30), v => set('chipHeight', v), { min: 12, max: 200, step: 2 }), true),
          t('Colour keys and names', 'chipKeys', true),
          W.el('p', 'hint', `Which ChIP tracks, and their order: “Tracks, top to bottom” under Data. ${H.meta.chip.smooth}-bp rolling mean every ${H.meta.chip.step} bp, as Signac's BigwigTrack(smooth = ${H.meta.chip.smooth}); colours are set for the whole figure (Figure settings → Colours).`)),
          { keys: ['hop:chip'], inactive: !hasChip, enable: enable(HOP.ELEMENTS.filter(k => k.startsWith('chip:')).slice(0, 2)) });
        W.elementSection('Background shading', b => b.append(
          t('Gene bodies (shaded)', 'bgGenes', true),
          ...(o.bgGenes === false ? [] : (() => {                          // which genes are shaded: the protein-coding genes in the window
            const a = num(o.start, H.meta.zoom[0]), z = num(o.end, H.meta.zoom[1]), L = (window.FIG3 || {}).locus || { genes: [] };
            const gs = [...new Set(L.genes.filter(q => q.type === 'protein_coding' && q.end > a && q.start < z).sort((p, q) => p.start - q.start).map(q => q.gene))];
            const off = Array.isArray(o.bgGeneOff) ? o.bgGeneOff : [];
            return [W.field('Shade these genes', W.checks(gs.map(g => [g, g]), gs.filter(g => !off.includes(g)), v => { const n = gs.filter(g => !v.includes(g)); set('bgGeneOff', n.length ? n : null); }), false,
              'Untick a gene to leave its body unshaded; the gene model above stays')]; })()),
          W.field('Gene-body colour', W.inp('color', o.bgGeneColor || o.modelColor || HOP.MODEL_COLOR, v => set('bgGeneColor', v)), true, 'By default the colour of the gene models'),
          W.field('Gene-body opacity', W.num(num(o.bgGeneAlpha, 0.1), v => set('bgGeneAlpha', v), { min: 0, max: 1, step: 0.01 }), true),
          t('−5SE launch pad', 'bgLP', true, 'chr6:' + H.meta.lp.map(v => v.toLocaleString('en-US')).join('–') + ', in the corrected coordinates of the pipeline'),
          W.field('Launch-pad colour', W.inp('color', o.lpColor || HOP.LP_COLOR, v => set('lpColor', v)), true),
          W.field('Launch-pad opacity', W.num(num(o.lpAlpha, 0.25), v => set('lpAlpha', v), { min: 0, max: 1, step: 0.05 }), true),
          t('CTCF motifs as grey lines (interpolation)', 'bgCtcf', true), t('… and under the dots', 'bgCtcfDots', false)), { keys: ['hop:bg', 'hop:dots', 'hop:interp', 'hop:diff'] });
        break;
      }
      case 'hopstrand':
        s.append(...ssField(W, o, set), ...gfpFields(W, o, set, 'hopstrand'), W.field('Screen', W.sel(SCR_OPTS(), HOP.key(o.screen), v => set('screen', v))),
          W.field('Bins', W.num(num(o.bins, H.meta.strand_bins), v => set('bins', v), { min: 5, max: 1000, step: 1 }), true, 'Equal bins across the window; each point is a bin with integrations on both strands (median log2 MFI per strand)'),
          mbField(W, 'From (Mb)', o, 'from', H.meta.zoom[0], set), mbField(W, 'To (Mb)', o, 'to', H.meta.zoom[1], set),
          t('“n = …” in the corner', 'nText', true),
          W.field('Point colour', W.inp('color', o.pointColor || '#000000', v => set('pointColor', v)), true),
          W.field('Point opacity', W.num(num(o.pointAlpha, 0.7), v => set('pointAlpha', v), { min: 0.05, max: 1, step: 0.05 }), true));
        aspect(o, s, set, W, 1);
        break;
      case 'hopcorr': {
        const mode = o.mode || 'bins';
        s.append(...ssField(W, o, set), ...gfpFields(W, o, set, 'hopcorr'), W.field('x', W.sel(SCR_OPTS(), HOP.key(o.x || 'HP2396'), v => set('x', v))), W.field('y', W.sel(SCR_OPTS(), HOP.key(o.y || 'HP2715'), v => set('y', v))),
          W.field('Points', W.sel([['bins', `bins around the Nanog TSS (bootstrap CIs)`], ['plain', 'bins of a set size from the window start']], mode, v => set('mode', v === 'bins' ? null : v)), false,
            'Bins: the medians of Figure 3C/E, bins with more than one integration in both screens. Set size 1 bp: one point per integration site found in both screens.'),
          ...(mode === 'plain' ? [] : [binsKbField(W, o, set)]));
        if (mode === 'plain') s.append(W.field('Bin size (bp)', W.num(num(o.binBp, 1), v => set('binBp', v), { min: 1, max: 100000, step: 1 }), true),
          mbField(W, 'From (Mb)', o, 'from', H.meta.zoom[0], set), mbField(W, 'To (Mb)', o, 'to', H.meta.zoom[1], set));
        else s.append(t('Bootstrap 95% CI bars', 'ciBars', false));
        s.append(W.field('Point colour', W.inp('color', o.pointColor || '#000000', v => set('pointColor', v)), true));
        aspect(o, s, set, W, 1);
        break;
      }
      case 'hopalong':
        s.append(...ssField(W, o, set), ...gfpFields(W, o, set, 'hopalong'), W.field('x screen (first)', W.sel(SCR_OPTS(), HOP.key(o.x || 'HP2396'), v => set('x', v))), W.field('y screen (second)', W.sel(SCR_OPTS(), HOP.key(o.y || 'HP2715'), v => set('y', v))),
          W.field('View', W.sel([['both', 'both screens, bootstrap CIs'], ['scaled', 'first screen scaled onto the second (fit)'], ['diff', 'difference, second − first (on the first’s scale)']], o.view || 'both', v => set('view', v === 'both' ? null : v)), false,
            'Scaled and difference use the least-squares fit of the second screen on the first over these bins. Difference: z = (y′ − x) / √(SEx² + SEy′²), SE = CI width / 3.92.'),
          W.field('First colour', W.inp('color', o.xColor || '#ff0000', v => set('xColor', v)), true),
          W.field('Second colour', W.inp('color', o.yColor || '#000000', v => set('yColor', v)), true),
          binsKbField(W, o, set),
          W.field('Cap width (bp)', W.num(num(o.capBp, 2000), v => set('capBp', v), { min: 0, max: 20000, step: 500 }), true),
          mbField(W, 'From (Mb)', o, 'from', H.meta.zoom[0], set), mbField(W, 'To (Mb)', o, 'to', H.meta.zoom[1], set));
        aspect(o, s, set, W, 0.4);
        break;
      case 'hopratio': {
        const view = o.view || 'ratio', exc = o.scale !== 'log2', fixedB = o.binMode === 'fixed';
        s.append(...ssField(W, o, set), ...gfpFields(W, o, set, 'hopratio'), W.field('View', W.sel([['ratio', 'ratio per bin along the locus'], ['scatter', 'effect of A against effect of B'], ['dist', 'ratio against distance from the TSS'],
            ['resid', 'deviation from the common ratio, along the locus']], view, v => set('view', v === 'ratio' ? null : v))),
          W.field('Enhancer A (numerator)', W.sel(SCR_OPTS(), HOP.key(o.a || 'HP2396'), v => set('a', v))),
          W.field('Enhancer B (denominator)', W.sel(SCR_OPTS(), HOP.key(o.b || 'HP2715'), v => set('b', v))),
          W.field('Effect', W.sel([['excess', 'FC − 1: expression added, in units of baseline'], ['log2', 'log2FC']], exc ? 'excess' : 'log2', v => set('scale', v === 'excess' ? null : v)), false,
            'FC − 1 = 2^log2FC − 1 is 0 at baseline. If position scales both enhancers by the same factor, FC = 1 + strength × position factor, and the ratio of FC − 1 is the ratio of strengths at every position. ' +
            'On log2FC a constant ratio means FC_A = FC_B^k instead.'),
          mbField(W, 'From (Mb)', o, 'start', H.meta.zoom[0], set), mbField(W, 'To (Mb)', o, 'end', H.meta.zoom[1], set));
        s.append(sub(W, 'Bins (the independent units)'),
          W.field('Bins', W.sel([['adaptive', 'adaptive: from the TSS outwards, closed at n of each screen'], ['fixed', 'fixed width, aligned to the TSS']], fixedB ? 'fixed' : 'adaptive', v => set('binMode', v === 'adaptive' ? null : v)), false,
            'Each bin holds its own integrations, so the measurement errors of bins are independent. The interpolated lines are not (neighbouring steps share integrations) and are not used here.'),
          W.field('At least n integrations of each screen', W.num(num(o.minN, 6), v => set('minN', v && v !== 6 ? v : null), { min: 2, max: 50, step: 1 }), true),
          fixedB ? W.field('Bin width (kb)', W.num(num(o.binKb, 5), v => set('binKb', v), { min: 0.5, max: 50, step: 0.5 }), true)
            : W.field('Bin at least (kb)', W.num(num(o.minKb, 1), v => set('minKb', v), { min: 0.25, max: 50, step: 0.25 }), true),
          W.field('Per bin', W.sel([['median', 'median log2FC (robust; as the Rmds)'], ['mean', 'mean log2FC']], o.binStat === 'mean' ? 'mean' : 'median', v => set('binStat', v === 'median' ? null : v)), true,
            'Its standard error: a bootstrap of the bin\'s integrations (2,000 resamples). Checked on random halves of one screen (true ratio 1): the median gives calibrated tests; the mean is slightly anti-conservative.'),
          W.field('Neighbouring bins per block', W.num(num(o.blockLen, 5), v => set('blockLen', v && v !== 5 ? v : null), { min: 2, max: 20, step: 1 }), true,
            'Deviations from the common ratio come in clusters of neighbouring bins. The 95% interval of the common ratio (block bootstrap) and the distance trend (block permutation) resample whole blocks so the clusters are not counted as independent evidence.'),
          W.field('False discovery rate, per-bin deviations', W.num(num(o.q, 0.05), v => set('q', v && v !== 0.05 ? v : null), { min: 0.001, max: 0.5, step: 0.01 }), true));
        s.append(sub(W, 'Drawing'),
          W.field('Height (px)', W.num(num(o.height, 200), v => set('height', v), { min: 60, max: 900, step: 5 }), true),
          ...(view === 'scatter'
            ? [W.field('Colour', W.sel([['class', 'as the ratio plot (which enhancer is relatively stronger)'], ['dist', 'distance from the TSS'], ['side', 'upstream / downstream']], o.colorBy || 'class', v => set('colorBy', v === 'class' ? null : v)), true),
               t('Log axes (bins with both effects > 0)', 'scatterLog', false)]
            : view === 'dist' ? [t('Trend with distance (fitted)', 'showTrend', true)]
            : [t('Bin extent as a horizontal bar', 'binBars', true), t('Line at the Nanog TSS', 'tssLine', true)]),
          W.field('Colours: A / B relatively stronger', (() => { const r = W.el('div', 'row'); r.append(W.inp('color', o.aboveColor || '#b2182b', v => set('aboveColor', v)), W.inp('color', o.belowColor || '#2166ac', v => set('belowColor', v))); return r; })(), true),
          t('All the numbers in the plot', 'statsDetail', false, 'Off: the plot keeps only what is needed to read it; the numbers are in the figure legend below the figure.'));
        s.append(W.el('p', 'hint', 'Per bin: ratio A / B with Fieller’s 95% interval (undetermined where B’s effect is not clearly above 0). Common ratio: minimises Σ (a − k b)² / (SE_a² + k² SE_b²), errors in both; bins near baseline add almost nothing, so they cannot pull it. ' +
          '“Relatively stronger”: the bin’s ratio differs from the common ratio beyond its measurement error (z test, Benjamini–Hochberg over the bins). Constant ratio: χ² lack of fit. The numbers are written into the figure legend.'));
        break;
      }
      case 'hophist': {
        const HS = HOP.HSETS || {}, keys = Object.keys(HS), side = o.arrange === 'side';
        const cur = (Array.isArray(o.datasets) && o.datasets.length ? o.datasets : keys).filter(k => HS[k]);
        const setIn = (key, k, f, v) => { const all = JSON.parse(JSON.stringify(o[key] || {})), e = all[k] = all[k] || {};
          if (v == null || v === '') delete e[f]; else e[f] = v; if (!Object.keys(e).length) delete all[k]; set(key, Object.keys(all).length ? all : null); };
        s.append(...ssField(W, o, set), ...gfpFields(W, o, set, 'hophist'), W.field('Screens, in order', W.orderList(cur, keys, v => set('datasets', v.length ? v : null), false, k => HS[k].name + (HS[k].rerunOnly ? RR_TAG : '')),
            false, 'Without a choice the first two are drawn (GFP, then Nanog-mTurq on HP2396#3-mT, rep2 of pool 3). The built-in Figure 3 draws the rep1 pool (HP2396#3-mT_rep1) for the mTurquoise histogram; both are in this list.'),
          W.field('Arrangement', W.sel([['stack', 'stacked'], ['side', 'side by side']], side ? 'side' : 'stack', v => set('arrange', v === 'stack' ? null : v)), true),
          W.field('Widths, side by side', W.txt(HOP.arr(o.widths).join(', '), v => { const w = String(v || '').split(/[ ,;]+/).map(Number).filter(x => x > 0); set('widths', w.length ? w : null); }, { placeholder: '1, 2' }), true,
            'Relative widths of the plots, in the order above (the Rmd: 1, 2)'),
          W.field('Height (px)', W.num(num(o.height, side ? 150 : 220), v => set('height', v), { min: 60, max: 900, step: 5 }), true, o.cartoon !== false ? 'Of the histograms; the construct cartoon adds its own room above them.' : ''),
          t('Construct cartoon above the plots', 'cartoon', true, 'The cartoon of the old Figure 3D (minCMV-GFP, 3 kb, Nanog-mTurquoise2), ported element by element: it is only ever scaled as a whole, never stretched. Drag it to move it.'),
          o.cartoon !== false ? W.field('Cartoon size', W.sel([['frame', 'as in the old Figure 3D, relative to the histogram'], ['exact', 'the same size as in the old Figure 3D (pt for pt)']], o.cartoonSize === 'exact' ? 'exact' : 'frame', v => set('cartoonSize', v === 'frame' ? null : v)), true,
            'Relative: as wide, compared with the histogram’s frame, as it was there, and placed the same way. Same size: its text stays at the 5.7 pt it had.') : W.el('span'),
          o.cartoon !== false ? W.field('Cartoon scale (×)', W.num(+o.cartoonScale > 0 ? +o.cartoonScale : 1, v => set('cartoonScale', v === 1 ? null : v), { min: 0.2, max: 4, step: 0.05 }), true) : W.el('span'),
          o.cartoon !== false && (o.cartoonDx || o.cartoonDy) ? (() => { const b = W.el('button', 'btn small', 'Put the cartoon back in its place'); b.type = 'button'; b.addEventListener('click', () => { delete o.cartoonDx; set('cartoonDy', null); }); return b; })() : W.el('span'),
          t('Subtract the autofluorescence', 'subtract', true, 'x = log2(MFI) − log2(autofluorescence): 365 for GFP and 50 for mTurquoise, as in the Rmd. The x ranges follow.'),
          W.field('y-axis title', W.sel([['first', 'first plot only'], ['all', 'every plot'], ['none', 'none']], o.yTitle || (side ? 'first' : 'all'), v => set('yTitle', v)), true));
        cur.forEach(k => {
          const m = HS[k], e = (o.sets || {})[k] || {}, sh = o.subtract === false ? Math.log2(m.af) : 0, r = W.el('div', 'orow');
          const b = W.num(e.bins, v => setIn('sets', k, 'bins', v), { placeholder: String(m.bins), title: 'bins', min: 1, max: 500, step: 1 });
          const lo = W.num(e.xmin, v => setIn('sets', k, 'xmin', v), { placeholder: (m.lim[0] + sh).toFixed(1), title: 'x min', step: 'any' });
          const hi = W.num(e.xmax, v => setIn('sets', k, 'xmax', v), { placeholder: (m.lim[1] + sh).toFixed(1), title: 'x max', step: 'any' });
          [b, lo, hi].forEach(x => { x.style.width = '54px'; });
          r.append(W.el('span', null, m.label), b, lo, hi); s.append(r);
          const c = W.el('div', 'opts');
          [['O', 'outside'], ['I', 'inside'], ['U', '<5 kb up']].forEach(([cc, lab]) => { const l = W.el('label');
            l.append(W.inp('color', ((o.colors || {})[k] || {})[cc] || m.col[cc], v => setIn('colors', k, cc, v)), document.createTextNode(lab)); c.appendChild(l); });
          s.append(c);
          const used = HOP.afOf(k, o), mod = used !== m.af, off = o.subtract === false;           // measured value vs the one typed in
          const row = W.el('div', 'orow'), a = W.num(e.af, v => setIn('sets', k, 'af', v && v !== m.af ? v : null), { placeholder: String(m.af), title: 'autofluorescence subtracted (a.u.)', min: 0.01, step: 'any' });
          a.style.width = '70px'; if (mod) a.style.outline = '2px solid #d95f02';
          const rs = W.el('button', null, 'Reset'); rs.type = 'button'; rs.disabled = !mod; rs.onclick = () => setIn('sets', k, 'af', null);
          row.append(W.el('span', null, 'Autofluorescence'), a, rs); s.append(row);
          const st = W.el('p', 'hint');
          st.innerHTML = 'Measured: <b>' + m.af + '</b> a.u. · Subtracted: ' + (off ? '<b>nothing</b> (subtraction is off)' : mod
            ? '<b style="color:#d95f02">' + used + ' a.u. (modified)</b>, a shift of ' + (Math.log2(m.af / used) >= 0 ? '+' : '−') + Math.abs(Math.log2(m.af / used)).toFixed(2) + ' in log2 units'
            : '<b>' + m.af + ' a.u.</b> (as measured)');
          s.append(st);
        });
        s.append(W.el('p', 'hint', 'Per screen: bins, x min, x max (empty = the Rmd’s), then the autofluorescence subtracted (empty = the measured one; a changed value is outlined in orange), then the colours of the three classes. The x limits are after subtraction, so they do not move with it. Bins are ggplot2’s: n bins centred on the ' +
          'two limits, so the half-bins at the ends fall outside and are not drawn. Baseline: median outside the Nanog locus; Max.: median of the integrations < 5 kb upstream of the TSS.'));
        break;
      }
      case 'hopfacs':
        {
          const ctcf = o.dataset === 'ctcf', bars = HOP.barData ? HOP.barData(o) : [];
          const vl = o.valueLabels === false ? 'none' : o.valueLabels === true || o.valueLabels == null ? 'notfirst' : o.valueLabels;
          const horiz = o.orient === 'h';
          s.append(W.field('Data', W.sel(Object.entries(HOP.BARSETS || {}).filter(([k2]) => k2 !== 'ctcf' || (H.bars && H.bars.ctcf)), ctcf ? 'ctcf' : 'fig3a', v => set('dataset', v === 'fig3a' ? null : v))));
          const facsVer = HOP.facsVersion ? HOP.facsVersion(o) : 'orig';
          if (!ctcf && H.facs_cal) {
            s.append(W.field('Version of the bars', W.sel(Object.entries(HOP.FACS_VERSIONS), facsVer, v => set('facsVersion', v === 'pMV001' ? null : v)), false,
              'Calibrated: all measurement days on one scale (FACS_calibrated_overview.xlsx). Old: the values as first drawn in Figure 3A.'));
            if (facsVer !== 'orig') s.append(W.field('Error bars', W.sel([['sd', 'SD'], ['ci', '95% interval']], o.facsErr === 'ci' ? 'ci' : 'sd', v => set('facsErr', v === 'sd' ? null : v)), true,
              'The interval carries clone spread, autofluorescence, the gain between days and the difference between the two series. The SD is only the spread between clones, or between readings for a line with one clone.'));
          }
          if (ctcf && H.bars && H.bars.ctcf_cal) s.append(W.field('Version of the bars', W.sel(Object.entries(HOP.CTCF_VERSIONS), HOP.ctcfVersion(o), v => set('facsVersion', v === 'cal' ? null : v)), false,
            'Calibrated: FACS_calibrated_overview.xlsx, #7 series, SD between clones. Clone #7 is one clone, so its SD is between readings.'));
          if (ctcf && HOP.ctcfAlt && HOP.ctcfAlt() && HOP.ctcfVersion(o) === 'cal') {                     // the two bars the others are measured against (3 Nov 2026)
            const A = HOP.ctcfAlt(), d = k => (A[k] ? `${A[k].n_clones} clone${A[k].n_clones === 1 ? '' : 's'}, ${A[k].n_readings} readings` : '');
            s.append(W.field('Top bar (set to 1.0)', W.sel(Object.entries(HOP.CTCF_TOPS), HOP.ctcfTop(o), v => set('ctcfTop', v === 'clone7' ? null : v)), false,
                `Every bar is divided by the top bar, and the dashed line is its level. Clone #7 (${d('clone7')}) is the unedited line in which the cassette was built, with the endogenous 2.6-kb −5SE; ` +
                `pMV001 (${d('pMV001')}) is the 2.6-kb −5SE flipped into the launch pad by RMCE, as in Figure 3A. Choosing pMV001 rescales every bar to it and names the bar “−5SE (2.6 kb)”; ` +
                `edits made to the text “WT” keep their size and position on it. Note: if “WT” was retyped as “−5SE (2.6 kb)”, as in the saved Figure 5, that name belongs to pMV001, not to clone #7: with clone #7 on top, retype it (for example “−5SE (endogenous)”).`),
              W.field('Reference bar (named Δ−5SE)', W.sel(Object.entries(HOP.CTCF_REFS), HOP.ctcfRef(o), v => set('ctcfRef', v === 'inert' ? null : v)), false,
                `The second bar, the level without an enhancer. As drawn so far it is the inert 50-bp insert (pME037; ${d('inert')}), which the name Δ−5SE does not say; the deletion line #7-3 ` +
                `(${d('del73')}; no cassette) is the real Δ−5SE. The bar is called Δ−5SE either way: retype it (click the text) to name the inert insert.`));
          }
          if (HOP.normKey && bars.length) {                                                       // which bar is 1.0 (8 Nov 2026)
            const raw = HOP.barDataRaw(o), dflt = HOP.normDefaultKey(o), cur = HOP.normKey(o);
            const nameOf = k => { const b2 = raw.find(x => x.key === k); return b2 ? b2.lab : k; };
            s.append(W.field('Bars relative to (set to 1.0)', W.sel(raw.map(b2 => [b2.key, b2.lab + (b2.key === dflt ? ' \u2014 as exported' : '')]), cur,
              v => set('normTo', v === dflt ? null : v)), false,
              `Every bar, its error bar and the numbers in its tooltip are divided by this bar, and the dashed line marks it. The data come normalised to ${nameOf(dflt)}` +
              (ctcf && HOP.ctcfTop ? ', which “Top bar” above chooses' : '') + `; picking another bar reads the constructs against that one instead (for example \u0394\u22125SE, to see how far each construct climbs back from no enhancer). ` +
              'The value label of this bar is the one “all but the first” leaves out, and the y-axis title does not change: retype it if it names the old reference.'));
          }
          s.append(W.field('Bars run', W.sel([['v', 'upright (value on y)'], ['h', 'horizontal (value on x)']], horiz ? 'h' : 'v', v => set('orient', v === 'v' ? null : v)), true,
              'Horizontal leaves room for a schematic of each construct beside its own bar'),
            W.field('Height (px)', W.num(num(o.height, horiz ? 230 : 200), v => set('height', v), { min: 80, max: 600, step: 5 }), true),
            W.field('Space between groups (bar slots)', W.num(num(o.groupGap, ctcf ? 0.5 : 0), v => set('groupGap', v), { min: 0, max: 5, step: 0.1 }), true,
              ctcf ? 'Groups are the blocks of rows between blank rows in the sheet. 0 = even spacing.' : 'Figure 3A has one group'),
            W.field('Bar width (× slot)', W.num(num(o.barWidth, 0.65), v => set('barWidth', v), { min: 0.1, max: 1, step: 0.05 }), true),
            W.field('Bar labels', W.sel([['', 'level, turned 45° when they do not fit'], ['0', 'level'], ['45', 'turned 45°'], ['90', 'vertical']], o.labelAngle == null ? '' : String(o.labelAngle),
              v => set('labelAngle', v === '' ? null : +v)), true),
            W.field('Colour of every bar', W.inp('color', o.barColor || '#bebebe', v => set('barColor', v)), true, 'The colour of each bar below overrides this'),
            W.field('Bar opacity', W.num(num(o.barAlpha, 0.4), v => set('barAlpha', v), { min: 0, max: 1, step: 0.05 }), true));
          const bc = W.el('div', 'opts');
          bars.forEach(b => { const l = W.el('label');
            l.append(W.inp('color', (o.barColors || {})[b.key] || o.barColor || '#bebebe', v => { const all = Object.assign({}, o.barColors || {}); all[b.key] = v; set('barColors', all); }),
              document.createTextNode(b.lab)); bc.appendChild(l); });
          const rs = W.el('button', 'btn small', 'All bars back to the one colour'); rs.type = 'button'; rs.addEventListener('click', () => set('barColors', null));
          s.append(W.field('Colour per bar', bc), rs,
            W.field('Values over the bars', W.sel([['notfirst', 'all but the first (the reference)'], ['all', 'all'], ['none', 'none']], vl, v => set('valueLabels', v === 'notfirst' ? null : v)), true),
            W.field('Decimals', W.num(num(o.valueDigits, ctcf ? 2 : 1), v => set('valueDigits', v), { min: 0, max: 4, step: 1 }), true),
            t('Individual clones as points', 'clonePts', false),
            W.field('… point radius (px)', W.num(num(o.ptsSize, 1.3), v => set('ptsSize', v), { min: 0.5, max: 6, step: 0.1 }), true,
              'Points are the clones (the readings of a day when the line is one clone); the bar stays the mean ± SD'),
            W.field('… point opacity', W.num(num(o.ptsAlpha, 0.45), v => set('ptsAlpha', v), { min: 0.05, max: 1, step: 0.05 }), true),
            W.field('… spread across the bar (× bar)', W.num(num(o.ptsSpread, 0.5), v => set('ptsSpread', v), { min: 0, max: 1, step: 0.05 }), true),
            W.field('… point colour', W.inp('color', o.ptsColor || '#000000', v => set('ptsColor', v)), true),
            t('Dashed reference line', 'refLine', true), W.field('… at', W.num(num(o.refValue, 1), v => set('refValue', v), { step: 'any' }), true), t('Grid lines', 'grid', false),
            W.el('p', 'hint', ctcf ? (HOP.ctcfVersion(o) === 'cal' ? 'FACS on the calibrated scale, normalized to WT, ± SD between clones, from fig5b_calibrated.csv. Re-run fig23_export.R after updating it.'
              : 'FACS normalised to WT, ± SD, from FACS_comparison_CTCF.xlsx (Sheet1: label, value, SD). Re-run fig23_export.R after editing the sheet.')
              : facsVer === 'orig' ? 'FACS of single-copy inserts, normalised to the inert 50-bp insert, ± SD: the values typed into mv20260924_Figure3_A-D.Rmd from mv20260830_analysis.xlsx.'
              : 'FACS of single-copy inserts on the calibrated scale, normalized to the inert 50-bp insert. The inert and −5SE lines are from the #7 series, the −45SE from the CM2430 series. Re-run fig23_export.R after updating fig3a_calibrated.csv.'));
          if (horiz) {
            const guide = ctcf && window.GUIDE && o.look !== 'legacy';
            if (ctcf) s.append(W.field('Style', W.sel([['guide', 'the paper’s own shapes'], ['legacy', 'the earlier cartoon']], guide ? 'guide' : 'legacy',
              v => set('look', v === 'guide' ? null : v)), true, 'The paper style draws the cassette, the FRT/F3 sites and the CTCF chevrons exactly as the style guide does'));
            s.append(W.field('Value axis: maximum', W.num(o.xmax == null ? '' : o.xmax, v => set('xmax', v), { step: 'any', placeholder: 'automatic' }), true),
              W.field('Value axis: ticks', W.num(num(o.xTicks, guide ? 2 : 4), v => set('xTicks', v === (guide ? 2 : 4) ? null : v), { min: 2, max: 10, step: 1 }), true));
            if (!guide) s.append(t('Construct names beside the bars', 'axisLabels', true));
            if (guide) W.elementSection('Constructs', b => b.append(
              W.field('Constructs, top to bottom', W.orderList((HOP.barData ? HOP.barData(o) : []).map(x => x.key),
                ((H.bars && H.bars.ctcf && H.bars.ctcf.label) || []).slice(), vv => set('rowOrder', vv.length ? vv : null), false,
                k => (HOP.minusSign ? HOP.minusSign(k) : k)), false, 'Remove one and it drops off the bottom of the panel; the × puts it back at the end'),
              W.field('Space between constructs (px)', W.num(o.rowGap == null ? '' : o.rowGap, v => set('rowGap', v), { min: 0, max: 80, step: 0.5, placeholder: o.height != null ? 'fills the height' : 'automatic' }), true,
                'Leave it empty and the rows share out the panel height; set it and the panel grows or shrinks to fit'),
              W.field('Extra space between groups (px)', W.num(o.grpGapPx == null ? '' : o.grpGapPx, v => set('grpGapPx', v), { min: 0, max: 60, step: 0.5, placeholder: 'automatic' }), true),
              W.field('Width of the schematic (× panel)', W.num(num(o.cassFrac, o.labelPos === 'left' ? 0.27 : 0.38), v => set('cassFrac', v), { min: 0.1, max: 0.7, step: 0.01 }), true),
              W.field('Construct names', W.sel([['above', 'above each insert'], ['left', 'in a column on the left']], o.labelPos || 'above', v => set('labelPos', v === 'above' ? null : v)), true),
              t('CTCF sites in a block', 'ctcfBox', false),
              W.field('Line width (pt)', W.num(num(o.lineWpt, 0.5), v => set('lineWpt', v === 0.5 ? null : v), { min: 0.1, max: 2, step: 0.05 }), true),
              W.field('Hairline width (pt)', W.num(num(o.thinWpt, 0.25), v => set('thinWpt', v === 0.25 ? null : v), { min: 0.1, max: 2, step: 0.05 }), true),
              W.field('Axis width (pt)', W.num(num(o.axisWpt, 1), v => set('axisWpt', v === 1 ? null : v), { min: 0.1, max: 3, step: 0.05 }), true),
              W.field('CTCF blocks drawn wider (×)', W.num(num(o.ctcfWide, 1), v => set('ctcfWide', v === 1 ? null : v), { min: 1, max: 4, step: 0.1 }), true,
                '1 keeps them at 0.32 kb of the cassette; above that they are no longer to scale, but the three sites stay legible'),
              W.field('Fill of the bars', W.inp('color', o.barFill || '#d9d9d9', v => set('barFill', v)), true),
              W.field('Fill of the −5SE', W.inp('color', o.coreFill || '#e8e8e8', v => set('coreFill', v)), true),
              W.el('p', 'hint', 'Each row is the construct flipped into the −5SE position, in genomic order, with the FRT and F3 sites (48 bp) flanking the insert and the Nanog promoter beyond the // break. Dashed line, the rest of the cassette, whose full length every construct restores.')),
              { keys: ['facs:schem'] });
            if (ctcf && !guide) W.elementSection('Construct schematic', b => b.append(
              t('Draw each construct beside its bar', 'schematic', true),
              W.field('Its width (px)', W.num(o.schemWidth == null ? '' : o.schemWidth, v => set('schemWidth', v), { min: 30, max: 300, step: 2, placeholder: 'automatic' }), true),
              W.field('CTCF sites drawn as', W.sel([['arrow', 'one arrow'], ['chevrons', 'three chevrons']], o.schemCtcf || 'arrow', v => set('schemCtcf', v === 'arrow' ? null : v)), true),
              W.field('Sizes of the inserted pieces', W.sel([['cartoon', 'drawn to be legible'], ['true', 'to scale (0.8 and 0.32 kb in 2.5 kb)']], o.schemScale || 'cartoon', v => set('schemScale', v === 'cartoon' ? null : v)), true,
                'The WT row is always to scale; at this width the inserts are only a few pixels wide if drawn to scale'),
              t('Dashed outline of the 2.5 kb cassette', 'schemSlot', true),
              W.field('Header over the schematic', W.txt(o.schemHeader || '', v => set('schemHeader', v || null), { placeholder: 'none' })),
              ...cassColours(o, set, W),
              W.el('p', 'hint', 'Each row reads left to right and ends at the promoter line, in the order the construct names give. The cassette is the 2.5 kb that RMCE swaps out; every construct restores its full length, so the distance to the promoter is the same in all of them.')),
              { keys: ['facs:schem'] });
          }
        }
        break;
      case 'hopcass': {
        const C = HOP.CASS || {}, guide = window.GUIDE && o.look !== 'legacy';
        s.append(W.field('Style', W.sel([['guide', 'the paper’s own shapes'], ['legacy', 'the earlier cartoon']], guide ? 'guide' : 'legacy',
          v => set('look', v === 'guide' ? null : v)), true));
        if (guide) {
          s.append(t('The locus row at the top', 'showRow', true),
            W.field('The enlarged cassette sits', W.sel([['pad', 'under the launch pad'], ['center', 'in the middle of the panel']], o.cassPos || 'pad',
              v => set('cassPos', v === 'pad' ? null : v)), true),
            t('Band behind the inserted pieces', 'inBand', false),
            W.field('Its colour', W.inp('color', o.bandFill || '#f1f1f1', v => set('bandFill', v)), true),
            W.field('It grows upwards (px)', W.num(num(o.bandTop, 0), v => set('bandTop', v || null), { min: -40, max: 80, step: 1 }), true),
            W.field('It grows downwards (px)', W.num(num(o.bandBottom, 0), v => set('bandBottom', v || null), { min: -40, max: 80, step: 1 }), true,
              'Text you have made larger is not measured, so set the room it needs here'),
            W.field('Inset at the sides (px)', W.num(num(o.bandSide, 0), v => set('bandSide', v || null), { min: 0, max: 60, step: 1 }), true),
            W.field('Corner radius (px)', W.num(o.bandRound == null ? '' : o.bandRound, v => set('bandRound', v), { min: 0, max: 30, step: 0.5, placeholder: 'automatic' }), true),
            t('FRT/F3 sites on its sides', 'bandSites', false),
            W.field('Their height (px)', W.num(o.bandSiteH == null ? '' : o.bandSiteH, v => set('bandSiteH', v), { min: 3, max: 60, step: 1, placeholder: 'half the band' }), true),
            W.field('Space above the RMCE arrows (px)', W.num(o.gapRmce == null ? '' : o.gapRmce, v => set('gapRmce', v), { min: 0, max: 80, step: 1, placeholder: 'automatic' }), true),
            W.field('Space below them (px)', W.num(o.gapIn == null ? '' : o.gapIn, v => set('gapIn', v), { min: 0, max: 80, step: 1, placeholder: 'automatic' }), true),
            W.field('Names of the pieces', W.sel([['below', 'below the shapes'], ['above', 'above the shapes']], o.inLabelPos || 'below',
              v => set('inLabelPos', v === 'below' ? null : v)), true, 'The sizes stay on the other side of the shapes'),
            W.field('Height (px)', W.num(o.height == null ? '' : o.height, v => set('height', v), { min: 40, max: 400, step: 2, placeholder: 'automatic' }), true),
            W.field('Width of the cassette (× panel)', W.num(num(o.cassFrac, 0.38), v => set('cassFrac', v), { min: 0.1, max: 0.7, step: 0.01 }), true,
              'Keep it the same as in the bar panel so the pieces are drawn at one scale'),
            W.field('Gene name', W.txt(o.geneName || '', v => set('geneName', v || null), { placeholder: 'Nanog' }), true),
            W.field('Reporter name', W.txt(o.reporterName || '', v => set('reporterName', v || null), { placeholder: 'mTurq2' }), true),
            W.field('Name of the replaced element', W.txt(o.fullLabel || '', v => set('fullLabel', v || null), { placeholder: 'full −5SE' })),
            W.field('Name of the enhancer', W.txt(o.coreLabel || '', v => set('coreLabel', v || null), { placeholder: '−5SE' })),
            W.field('Name of the CTCF sites', W.txt(o.ctcfLabel || '', v => set('ctcfLabel', v || null), { placeholder: 'CTCF-binding sites (CBS)' })),
            t('CTCF sites in a block', 'ctcfBox', true),
            W.field('Line width (pt)', W.num(num(o.lineWpt, 0.5), v => set('lineWpt', v === 0.5 ? null : v), { min: 0.1, max: 2, step: 0.05 }), true,
              'The style guide uses 0.5 pt for the shapes and 0.25 pt for the hairlines'),
            W.field('Hairline width (pt)', W.num(num(o.thinWpt, 0.25), v => set('thinWpt', v === 0.25 ? null : v), { min: 0.1, max: 2, step: 0.05 }), true),
            W.field('Fill of the −5SE', W.inp('color', o.coreFill || '#e8e8e8', v => set('coreFill', v)), true),
            W.el('p', 'hint', `mm10: the RMCE cassette is chr6:${(C.a || 0).toLocaleString('en-US')}–${(C.b || 0).toLocaleString('en-US')} (2.6 kb), the core −5SE chr6:${(C.ca || 0).toLocaleString('en-US')}–${(C.cb || 0).toLocaleString('en-US')} (0.8 kb), and the Nanog TSS chr6:${(C.tss || 0).toLocaleString('en-US')}. The shapes of the locus row are the style guide’s own.`));
          break;
        }
        s.append(mbField(W, 'From (Mb)', o, 'from', 122700500, set), mbField(W, 'To (Mb)', o, 'to', 122709400, set),
          W.field('Height (px)', W.num(o.height == null ? '' : o.height, v => set('height', v), { min: 30, max: 300, step: 2, placeholder: 'automatic' }), true),
          W.field('Height of the map row (px)', W.num(o.mapHeight == null ? '' : o.mapHeight, v => set('mapHeight', v), { min: 5, max: 60, step: 1, placeholder: 'automatic' }), true),
          t('Sizes and distances (2.5 kb, 0.8 kb, 3.4 kb)', 'schemSizes', true),
          t('Key of the building blocks', 'schemKey', true),
          W.field('CTCF sites drawn as', W.sel([['arrow', 'one arrow, to scale'], ['chevrons', 'three chevrons']], o.schemCtcf || 'arrow', v => set('schemCtcf', v === 'arrow' ? null : v)), true),
          W.field('Gene name', W.txt(o.geneName || '', v => set('geneName', v || null), { placeholder: 'Nanog' }), true),
          W.field('Label of the cassette', W.txt(o.cassLabel || '', v => set('cassLabel', v || null), { placeholder: 'RMCE cassette, 2.5 kb' })),
          W.field('Label of the core', W.txt(o.coreLabel || '', v => set('coreLabel', v || null), { placeholder: 'core −5SE, 0.8 kb' })),
          W.field('Label of the gap', W.txt(o.gapLabel || '', v => set('gapLabel', v || null), { placeholder: '3.4 kb' })),
          W.field('Key: core', W.txt(o.keyCore || '', v => set('keyCore', v || null), { placeholder: 'core −5SE (0.8 kb)' })),
          W.field('Key: CTCF', W.txt(o.keyCtcf || '', v => set('keyCtcf', v || null), { placeholder: '3× CTCF site (0.32 kb)' })),
          W.field('Note under the key', W.txt(o.schemNote != null ? o.schemNote : '', v => set('schemNote', v === '' ? null : v), { placeholder: 'Arrows point toward the promoter…' })),
          ...cassColours(o, set, W),
          W.el('p', 'hint', `mm10: the RMCE cassette is chr6:${(C.a || 0).toLocaleString('en-US')}–${(C.b || 0).toLocaleString('en-US')} (2.5 kb), the core −5SE chr6:${(C.ca || 0).toLocaleString('en-US')}–${(C.cb || 0).toLocaleString('en-US')} (0.8 kb), and the Nanog TSS chr6:${(C.tss || 0).toLocaleString('en-US')}.`));
        break;
      }
    }
  }
  // the colours shared by the cassette map and the per-bar schematic
  function cassColours(o, set, W) {
    return [W.field('Flanking sequence', W.inp('color', o.flankColor || '#e8c9a0', v => set('flankColor', v)), true),
      W.field('Core −5SE', W.inp('color', o.coreColor || '#c0392b', v => set('coreColor', v)), true),
      W.field('CTCF sites', W.inp('color', o.ctcfColor || '#2c7fb8', v => set('ctcfColor', v)), true),
      W.field('Promoter and gene', W.inp('color', o.promColor || '#2f7a34', v => set('promColor', v)), true)];
  }
  function aspect(o, s, set, W, def) {
    s.append(W.field('Plot area, height / width', W.num(o.aspect != null ? o.aspect : def, v => set('aspect', v === def ? null : v), { min: 0, max: 3, step: 0.05 }), true,
      '1 = square (coord_equal). 0 = use the height below.'),
      W.field('Height (px), when the ratio is 0', W.num(num(o.height, 240), v => set('height', v), { min: 60, max: 900, step: 10 }), true));
  }
  // the screens of the interpolation track: [{screen, color, dash, ribbon, alpha, label}]
  // One block per line, two rows, so nothing is squeezed in the 300-px settings column:
  //   screen ................................ ×
  //   [colour] line [band colour] band ☐   opacity [ ]   ☐ dashed   legend label [.........]
  // Split by strand, this panel's own screen is drawn per strand (colours and bands under "Split by strand"), so its row is not listed.
  // the extra screens drawn as dots (o.dotSeries): like seriesList, for the dots
  function dotSeriesList(o, set, W) {
    const cur = (Array.isArray(o.dotSeries) ? o.dotSeries : []).map(x => Object.assign({}, x)), wrap = W.el('div', 'olist'), put = v => set('dotSeries', v.length ? v : null);
    const fixed = (e, w) => { e.style.flex = '0 0 ' + w + 'px'; e.style.width = w + 'px'; e.style.minWidth = w + 'px'; return e; };
    const lab = (text, ...kids) => { const l = W.el(kids.length === 1 && kids[0].type === 'checkbox' ? 'label' : 'span'); l.style.display = 'inline-flex'; l.style.alignItems = 'center'; l.style.gap = '4px'; l.style.fontSize = '12px'; l.append(...kids, document.createTextNode(text)); return l; };
    const PALETTE = ['#0072b2', '#e69f00', '#009e73', '#cc79a7', '#56b4e9', '#d55e00', '#7f3c8d'];
    const SH = [['circle', 'circle'], ['square', 'square'], ['diamond', 'diamond'], ['triangle', 'triangle'], ['triangle-down', 'triangle, down'], ['cross', '× (cross)'], ['plus', '+ (plus)']];
    cur.forEach((sr, i) => {
      if (!SCREENS[sr.screen]) return;
      const box = W.el('div'); box.style.cssText = 'border:1px solid var(--line-2);border-radius:6px;padding:6px;display:flex;flex-direction:column;gap:5px';
      const upd = (k, v) => { const n = cur.map(x => Object.assign({}, x)); if (v == null || v === '') delete n[i][k]; else n[i][k] = v; put(n); };
      const r1 = W.el('div'); r1.style.cssText = 'display:flex;gap:6px;align-items:center';
      const sl = W.sel(SCR_LABELS(), sr.screen, v => upd('screen', v)); sl.style.flex = '1 1 auto'; sl.style.minWidth = '0';
      const x = W.el('button', 'btn small', '×'); x.type = 'button'; x.title = 'Remove this screen'; x.setAttribute('aria-label', 'Remove ' + SCREENS[sr.screen].label);
      x.addEventListener('click', () => put(cur.filter((_, j) => j !== i)));
      r1.append(sl, x);
      const r2 = W.el('div'); r2.style.cssText = 'display:flex;flex-wrap:wrap;gap:5px 10px;align-items:center';
      const shp = W.sel(SH, sr.shape || 'circle', v => upd('shape', v === 'circle' ? null : v)); shp.style.width = '96px';
      const sz = fixed(W.num(num(sr.size, 1), v => upd('size', v === 1 ? null : v), { min: 0.2, max: 8, step: 0.1, title: 'size, × the dots of this panel' }), 58);
      const al = fixed(W.num(num(sr.alpha, 1), v => upd('alpha', v == null || v >= 1 ? null : v), { min: 0.05, max: 1, step: 0.05, title: 'opacity' }), 58);
      const fd = fixed(W.num(sr.fold != null ? sr.fold : 1, v => upd('fold', v > 0 && v !== 1 ? v : null), { min: 0.01, max: 100, step: 0.05, title: 'Multiplies this screen’s log2 values (stretched around 0)' }), 58);
      const lb = W.txt(sr.label || '', v => upd('label', v || null), { placeholder: SCREENS[sr.screen].label, title: 'legend label' }); lb.style.flex = '1 1 120px'; lb.style.minWidth = '100px';
      r2.append(lab('colour', fixed(W.inp('color', sr.color || PALETTE[i % PALETTE.length], v => upd('color', v)), 30)), lab('shape', shp), lab('size', sz), lab('opacity', al), lab('× log2', fd),
        lab('intervals', W.chk(!!sr.err, v => upd('err', v || null))), lb);
      if (/^HP2396_GFP/.test(HOP.key(sr.screen))) r2.append(lab('floor (a.u.)', fixed(W.num(sr.gfpAf, v => upd('gfpAf', v > 0 ? v : null), { min: 1, max: 5000, step: 1, placeholder: 'panel',
        title: 'Floor subtracted from the fluorescence for these dots only (a.u.; 365 = measured). Empty: the panel’s own floor. Recalculated exactly from the stored ratios.' }), 64)));   // 12 Nov 2026
      box.append(r1, r2); wrap.appendChild(box);
    });
    const used = new Set(cur.map((x, i) => String(x.color || PALETTE[i % PALETTE.length]).toLowerCase()));
    wrap.appendChild(W.sel([['', 'add a screen…']].concat(SCR_LABELS()), '', v => { if (v) put(cur.concat([{ screen: v, color: PALETTE.find(c => !used.has(c)) || PALETTE[cur.length % PALETTE.length] }])); }));
    if (cur.length) wrap.appendChild(lab('legend entries for these screens', W.chk(o.dotSeriesLegend !== false, v => set('dotSeriesLegend', v ? null : false))));
    return wrap;
  }
  function seriesList(o, set, W) {
    const own = HOP.key(o.screen), split = HOP.splitInterp(o);
    const cur = HOP.seriesOf(o, own).map(x => Object.assign({}, x)), wrap = W.el('div', 'olist');
    const put = v => set('series', v.length ? v : null);
    const fixed = (e, w) => { e.style.flex = '0 0 ' + w + 'px'; e.style.width = w + 'px'; e.style.minWidth = w + 'px'; return e; };
    // a group of controls with a caption (a span, so a click on the caption does not reach the first control); a checkbox gets its own label
    const lab = (text, ...kids) => { const l = W.el(kids.length === 1 && kids[0].type === 'checkbox' ? 'label' : 'span'); l.style.display = 'inline-flex'; l.style.alignItems = 'center'; l.style.gap = '4px'; l.style.fontSize = '12px'; l.append(...kids, document.createTextNode(text)); return l; };
    cur.forEach((sr, i) => {
      if (split && sr.screen === own) return;
      const box = W.el('div'); box.style.cssText = 'border:1px solid var(--line-2);border-radius:6px;padding:6px;display:flex;flex-direction:column;gap:5px';
      const upd = (k, v) => { const n = cur.map(x => Object.assign({}, x)); if (v == null || v === '') delete n[i][k]; else n[i][k] = v; put(n); };
      const r1 = W.el('div'); r1.style.cssText = 'display:flex;gap:6px;align-items:center';
      const sl = W.sel(SCR_LABELS(), sr.screen, v => upd('screen', v)); sl.style.flex = '1 1 auto'; sl.style.minWidth = '0';
      const x = W.el('button', 'btn small', '×'); x.type = 'button'; x.title = 'Remove this line'; x.setAttribute('aria-label', 'Remove ' + SCREENS[sr.screen].label);
      x.addEventListener('click', () => put(cur.filter((_, j) => j !== i)));
      r1.append(sl, x);
      const r2 = W.el('div'); r2.style.cssText = 'display:flex;flex-wrap:wrap;gap:5px 10px;align-items:center';
      const lineC = fixed(W.inp('color', sr.color || '#000000', v => upd('color', v)), 30);
      const bandOn = sr.ribbon === true || (!split && sr.ribbon !== false && cur.length === 1);
      const bandC = fixed(W.inp('color', sr.ribbonColor || (!sr.color || /^#0{3}(0{3})?$/i.test(sr.color) ? '#333333' : sr.color), v => upd('ribbonColor', v)), 30);
      const al = fixed(W.num(num(sr.alpha, 1), v => upd('alpha', v == null || v >= 1 ? null : v), { min: 0.05, max: 1, step: 0.05, title: 'line opacity' }), 58);
      const fd = fixed(W.num(sr.fold != null ? sr.fold : (sr.screen === own && o.fold ? o.fold : 1), v => upd('fold', v > 0 ? v : null), { min: 0.01, max: 100, step: 0.05,
        title: 'Multiplies this line and its band on the log2 axis (stretched around 0). Empty: 1, or the panel’s stretch for its own screen' }), 58);
      const lb = W.txt(sr.label || '', v => upd('label', v || null), { placeholder: SCREENS[sr.screen].label, title: 'legend label' }); lb.style.flex = '1 1 120px'; lb.style.minWidth = '100px';
      const a2 = W.chk(!!sr.axis2, v => upd('axis2', v || null)); a2.title = 'Draw this line against a second y-axis on the right, in its own values (its “× log2” stretch is then not used)';
      if (sr.axis2) fd.disabled = true;
      r2.append(lab('line', lineC), lab('band', bandC), lab('show band', W.chk(bandOn, v => upd('ribbon', v))), lab('opacity', al), lab('dashed', W.chk(!!sr.dash, v => upd('dash', v || null))), lab('× log2', fd), lab('right axis', a2), lb);
      // the minCMV-GFP screen: this line at its own floor (12 Nov 2026), e.g. the measured 365 a.u. next to the panel's fitted floor
      if (/^HP2396_GFP/.test(HOP.key(sr.screen))) {
        const fl = fixed(W.num(sr.gfpAf, v => upd('gfpAf', v > 0 ? v : null), { min: 1, max: 5000, step: 1, placeholder: 'panel',
          title: 'Floor subtracted from the fluorescence for this line only (a.u.; 365 = measured in cells without GFP). Empty: the panel’s own floor (Reading to signal). The stored line is moved point by point, as for the panel floor.' }), 64);
        r2.append(lab('floor (a.u.)', fl));
      }
      box.append(r1, r2); wrap.appendChild(box);
    });
    // a new line gets a colour no line of this panel has yet (the strand colours count when split), solid and opaque, so it is seen
    const PALETTE = ['#0072b2', '#e69f00', '#009e73', '#cc79a7', '#56b4e9', '#d55e00', '#7f3c8d', '#000000', '#ff0000'];
    const used = new Set(cur.map(x => String(x.color || '#000000').toLowerCase()).concat(split ? [String(o.plusColor || '#000000').toLowerCase(), String(o.minusColor || '#ff0000').toLowerCase()] : []));
    const add = W.sel([['', 'add a screen…']].concat(SCR_LABELS()), '', v => { if (v) put(cur.concat([{ screen: v, color: PALETTE.find(c => !used.has(c)) || PALETTE[0] }])); });
    wrap.appendChild(add);
    if (split) wrap.appendChild(W.el('p', 'hint', 'Split by strand: this panel’s own screen (' + SCREENS[HOP.key(o.screen)].label + ') is drawn per strand, in the strand colours; every other screen listed here is drawn as one line, in its own style.'));
    return wrap;
  }
  function lines(p, s, set, W) {
    const o = p.opts, t = tick(W, o, set);
    if (p.type === 'hopstrand' || p.type === 'hopcorr')
      s.append(t('Least-squares line', 'fit', true), t('95% confidence band', 'band', true),
        W.field('Line colour', W.inp('color', o.fitColor || (p.type === 'hopcorr' ? '#0000ff' : '#3366ff'), v => set('fitColor', v)), true),
        t('y = x line', 'identity', true), t('Grid lines', 'grid', false));
    else if (p.type === 'hopalong') s.append(t('Error bars (bootstrap 95% CI)', 'errorBars', true), t('Zero line', 'refLines', true), t('Grid lines', 'grid', false));
    else if (p.type === 'hoplocus') s.append(t('Right-hand frame line', 'rightLine', true), W.el('p', 'hint', 'Everything else is under Content.'));
    else if (p.type === 'hophist') s.append(t('Baseline and Max. lines', 'marks', true), t('Their labels above the plot', 'markLabels', true), t('Key to the three classes', 'key', false));
    else s.append(W.el('p', 'hint', 'Everything is under Content.'));
  }
  Object.assign(HOP, { TYPES, content, lines, seriesList, interpWindowFields, ssField, gfpFields });
})();
