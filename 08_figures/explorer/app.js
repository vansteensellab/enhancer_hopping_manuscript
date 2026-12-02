/* Nanog Locus Explorer - application. Data: window.FIG3 (explorer_data.js, written by
   export_explorer.R). Plotting: window.Plots (plots.js). */
(function () {
  'use strict';
  const D = window.FIG3, P = window.Plots;
  const $ = (s, r) => (r || document).querySelector(s);
  const $$ = (s, r) => Array.from((r || document).querySelectorAll(s));
  if (!D) {
    $('#statusbar').textContent = 'explorer/explorer_data.js was not found. Knit Figure3_DESeq2.Rmd to create it.';
    return;
  }

  // ------------------------------------------------------------------ data prep
  const arr = x => Array.isArray(x) ? x : (x == null ? [] : [x]);
  const rowsOf = obj => { if (!obj) return []; const k = Object.keys(obj); const n = arr(obj[k[0]]).length;
    return Array.from({ length: n }, (_, i) => Object.fromEntries(k.map(kk => [kk, arr(obj[kk])[i]]))); };
  // allelic copy-number shifts: clone x chromosome (R may serialise the matrix flat, column-major)
  (function () {
    const rn = arr(D.cn.clones), cn = arr(D.cn.chroms), sh = D.cn.shift;
    const flat = Array.isArray(sh) && !Array.isArray(sh[0]);
    D.cn.at = (r, c) => flat ? sh[c * rn.length + r] : sh[r][c];
    D.cn.clones = rn; D.cn.chroms = cn;
    D.clones.forEach(c => {
      c.libs = arr(c.libs); c.runs = arr(c.runs); c.cn = {};
      const r = rn.indexOf(c.clone); if (r < 0) return;
      cn.forEach((ch, k) => { const v = D.cn.at(r, k); if (v != null && Math.abs(v) > D.meta.cn_threshold) c.cn[ch] = v; });
    });
  })();
  ['ctrl_clones', 'wt_clones', 'others', 'ase_clones', 'genes_C', 'genes_D', 'family_genes'].forEach(k => D.meta[k] = arr(D.meta[k]));
  const LIBS = rowsOf(D.libraries);
  const STATS_B = Object.fromEntries(rowsOf(D.stats_B).map(r => [r.type, r]));
  const FAM_M3 = new Map(rowsOf(D.fam_m3).map(r => [r.gene, r]));
  const FAM_D = new Map(rowsOf(D.fam_d).map(r => [r.gene + '|' + r.clone, r]));
  const M4SE = new Map(rowsOf(D.m4_se).map(r => [r.gene + '|' + r.clone, r.se]));
  const M5 = new Map(rowsOf(D.m5_loc).map(r => [r.gene + '|' + r.clone, r]));
  if (D.locus.motifs) { D.locus.motifs.pos = arr(D.locus.motifs.pos); D.locus.motifs.strand = arr(D.locus.motifs.strand); D.locus.motifs.score = arr(D.locus.motifs.score); }
  D.locus.genes.forEach(g => { g.exons = Array.isArray(g.exons) && g.exons.length && !Array.isArray(g.exons[0]) ? [g.exons] : (g.exons || []); });
  const aseIdx = new Map(D.ase.gene.map((g, i) => [g, i]));
  const totIdx = new Map(); D.total.gene.forEach((g, i) => { if (g != null && !totIdx.has(g)) totIdx.set(g, i); });
  const CL = new Map(D.clones.map(c => [c.clone, c]));
  const CTRL = new Set(D.meta.ctrl_clones), WTS = new Set(D.meta.wt_clones);
  const perClone = D.per_clone || {};
  const unlog = v => (v == null ? null : Math.pow(10, -v));
  const ALPHA = D.meta.alpha || 0.05;

  function groupOf(cl) { const c = CL.get(cl); if (!c) return 'other'; if (c.group === 'WT') return 'WT'; if (c.control) return 'Δ-5SE'; if (c.group === 'locus') return 'locus'; return 'other'; }
  const GROUP_LABEL = { 'WT': 'WT', 'Δ-5SE': 'Δ-5SE (controls)', 'locus': 'Re-integrated in locus', 'other': 'Other (excluded Δ, double enhancer)' };
  function cnShift(cl, chr) { const c = CL.get(cl); return (D.meta.cn_correct && c && c.cn && c.cn[chr] != null) ? c.cn[chr] : 0; }
  function aseRatio(gene, cl) {
    const i = aseIdx.get(gene); if (i == null || !D.ase.c129[cl]) return null;
    const a = D.ase.c129[cl][i], b = D.ase.cast[cl][i];
    return { lr: Math.log2((a + 0.5) / (b + 0.5)) - cnShift(cl, D.ase.chr[i]), a, b, cn: cnShift(cl, D.ase.chr[i]) };
  }

  // ------------------------------------------------------------------ state
  // Views and theme live here; the figure boards live in composer.js (NLE.board() is the current one).
  const UI_STORE = 'nanog-explorer-v3-ui';
  const loadUI = () => { try { return JSON.parse(localStorage.getItem(UI_STORE) || localStorage.getItem('nanog-explorer-v2') || 'null'); } catch (e) { return null; } };
  const save = () => { try { localStorage.setItem(UI_STORE, JSON.stringify({ theme: THEME, view: VIEW })); } catch (e) { /* storage unavailable */ } };
  const ui = loadUI();
  let THEME = (ui && ui.theme) || 'system';
  let VIEW = (location.hash.replace('#', '') || (ui && ui.view) || 'figure');
  let HIGHLIGHT = null;
  let GENE = 'Nanog';
  const NLE = window.NLE = window.NLE || {};
  const BRD = () => (NLE.board && NLE.board()) || { scope: D.meta.padj_scope || 'locus', wtColor: '#87ceeb', delColor: '#fa8072', geneColors: Object.assign({}, D.meta.gene_cols) };

  // ------------------------------------------------------------------ palettes & ctx
  const PAPER = { bg: '#ffffff', ink: '#111111', ink2: '#333333', muted: '#777777', grid: '#e8e8e8', axis: '#222222',
                  box: '#d4d4d4', gene: '#0b1f7a', na: '#eeeeee', divNeg: '#2a78d6', divMid: '#f0efec', divPos: '#e34948',
                  font: 'Arial, Helvetica, sans-serif' };
  function themePal() {
    const cs = getComputedStyle(document.documentElement), v = n => cs.getPropertyValue(n).trim();
    return { bg: v('--surface'), ink: v('--ink'), ink2: v('--ink-2'), muted: v('--muted'), grid: v('--grid'), axis: v('--axis'),
             box: v('--line'), gene: v('--accent'), na: v('--line-2'), divNeg: v('--div-neg'), divMid: v('--div-mid'), divPos: v('--div-pos'),
             font: '"IBM Plex Sans", system-ui, sans-serif',
             g: { 'WT': v('--g-wt'), 'Δ-5SE': v('--g-del'), 'locus': v('--g-locus'), 'other': v('--g-other') } };
  }
  const FALLBACK_GENE = '#8c8c8c';
  // One statistic per clone × gene in every per-clone panel (Figure 6 D, heatmap, effect vs distance, protein vs mRNA, the Locus
  // view): the per-site DESeq2 fit of EP_rules_DESeq2.Rmd (allele-specific; total counts for GFP), the same numbers the genome-wide
  // and pA-DamID panels use. padj comes from the family the figure's switch picks (EP.q: local ±1 Mb, or genome-wide per site).
  // Figure3_DESeq2.Rmd's joint M4 model has the same fold-changes but its own dispersion estimates, so its p-values differ by up to ~25% in SE.
  // Without ep_data.js the panels fall back to M4 (null here).
  let SITE_IDX = null;
  // shrunk: the apeglm estimate (ase_shr, as in the genome-wide panels) instead of the MLE. padj stays the Wald test's; there is
  // no SE for the shrunken value (se NaN, so no error bars). GFP is tested on total counts, which have no shrunken estimate.
  function siteStat(clone, gene, shrunk) {
    const E = window.EP; if (!E || !E.ok || !E.pairs) return null;
    if (!SITE_IDX) SITE_IDX = new Map(E.pairs.map(r => [r.clone + '|' + r.gene, r]));
    const r = SITE_IDX.get(clone + '|' + gene); if (!r) return { none: true };
    if (gene === 'GFP') return Number.isFinite(r.tot_lfc) ? { lfc: r.tot_lfc, se: r.tot_se, q: E.q(r, 'tot') } : { none: true };
    if (!Number.isFinite(r.ase_lfc)) return { none: true };
    if (shrunk && Number.isFinite(r.ase_shr)) return { lfc: r.ase_shr, se: NaN, q: E.q(r, 'ase'), mle: r.ase_lfc, mleSe: r.ase_se };
    return { lfc: r.ase_lfc, se: r.ase_se, q: E.q(r, 'ase') };
  }
  const siteStats = () => !!(window.EP && window.EP.ok && window.EP.pairs);
  function makeCtx(o) {
    const scope = o.scope || BRD().scope;
    // WT vs Δ-5SE (panels B right, C): local = every gene within ±1 Mb of the native −5SE (q_local; older exports: the pre-specified figure genes, q_locus)
    const qOf = (famRow, genomeMlq) => famRow ? (scope === 'locus' ? (famRow.q_local !== undefined ? famRow.q_local : famRow.q_locus) : famRow.q_genome) : unlog(genomeMlq);
    return {
      D, width: o.width, pal: o.pal, font: o.font, alpha: ALPHA, highlight: HIGHLIGHT,
      aseIndex: g => aseIdx.get(g),
      groupColor: g => o.groupColors ? o.groupColors[g] : (g === 'WT' ? BRD().wtColor : BRD().delColor),
      groupLabel: g => ((o.groupLabels || BRD().groupLabels || {})[g]) || g,      // the figure's name for a group, e.g. "near-WT" (Figure settings)
      aseLow: g => (window.NLE_ASE_LOW && window.NLE_ASE_LOW.genes || {})[g] || null,   // locus genes with too few allelic reads to test (ase_lowcount.js)
      geneColor: g => (o.geneColors || BRD().geneColors)[g] || FALLBACK_GENE,
      onClone: o.onClone, onGene: o.onGene,
      tpmData: gene => {
        const tp = D.lib_tpm[gene], fr = (D.lib_frac || {})[gene];
        const by = {};
        LIBS.forEach((l, i) => {
          const gp = WTS.has(l.clone) ? 'WT' : CTRL.has(l.clone) ? 'Δ-5SE' : null; if (!gp || !tp) return;
          const t = tp[i], f = fr ? fr[i] : null;
          const e = by[l.clone] || (by[l.clone] = { grp: gp, T: [], A: [], C: [] });
          if (t != null) e.T.push(t);
          if (t != null && f != null) { e.A.push(t * f); e.C.push(t * (1 - f)); }
        });
        const rows = [];
        Object.entries(by).forEach(([cl, e]) => {
          rows.push({ type: 'Total', grp: e.grp, clone: cl, v: P.mean(e.T) });
          if (e.A.length) { rows.push({ type: '129/Sv', grp: e.grp, clone: cl, v: P.mean(e.A) }); rows.push({ type: 'CAST/EiJ', grp: e.grp, clone: cl, v: P.mean(e.C) }); }
        });
        const stB = Object.fromEntries(Object.entries(STATS_B).map(([k, r]) => [k, Object.assign({}, r, { padj: scope === 'locus' && r.padj_local != null ? r.padj_local : r.padj })]));
        return { rows, stats: gene === 'Nanog' ? stB : {} };
      },
      aseBoxData: gene => {
        const pts = [];
        D.meta.ase_clones.forEach(cl => {
          const gp = WTS.has(cl) ? 'WT' : CTRL.has(cl) ? 'Δ-5SE' : null; if (!gp) return;
          const r = aseRatio(gene, cl); if (!r) return;
          pts.push({ clone: cl, grp: gp, lr: r.lr, reads: r.a + ' / ' + r.b, cn: r.cn ? r.cn.toFixed(2) : null });
        });
        const mu = P.mean(pts.filter(p => p.grp === 'WT').map(p => p.lr));
        pts.forEach(p => p.y = p.lr - mu);
        const i = aseIdx.get(gene), fr = FAM_M3.get(gene);
        const stat = fr ? { lfc: fr.lfc_del_vs_WT, se: fr.se, q: qOf(fr) } : (i != null && D.ase.lfc[i] != null ? { lfc: -D.ase.lfc[i], se: D.ase.lfcSE ? D.ase.lfcSE[i] : NaN, q: unlog(D.ase.mlq[i]) } : null);
        return { pts, stat };
      },
      cloneEffects: (gene, clones, eo) => clones.map(c => {
        if (siteStats()) {                                     // the per-site fits (see siteStat); eo.shrunk: apeglm estimates
          if (gene === 'GFP' && !c.has_gfp) return null;
          const st = siteStat(c.clone, gene, !!(eo && eo.shrunk)); if (!st || st.none) return null;
          const sh = gene === 'GFP' ? null : cnShift(c.clone, 'chr6');
          return { clone: c.clone, x: c.pos, lfc: st.lfc, se: st.se, q: st.q, cn: sh ? sh.toFixed(2) : null, mle: st.mle, mleSe: st.mleSe };
        }
        const fam = FAM_D.get(gene + '|' + c.clone);          // figure genes: 4-decimal log2FC, exact padj
        if (gene === 'GFP') {
          if (!c.has_gfp) return null;
          const r = M5.get('GFP|' + c.clone); if (!r || r.lfc == null) return null;
          return { clone: c.clone, x: c.pos, lfc: fam ? fam.lfc : r.lfc, se: r.se, q: qOf(fam, r.mlq) };
        }
        const pc = perClone[c.clone], i = aseIdx.get(gene); if (!pc || i == null || pc.lfc[i] == null) return null;
        const sh = cnShift(c.clone, 'chr6');
        return { clone: c.clone, x: c.pos, lfc: fam ? fam.lfc : pc.lfc[i], se: M4SE.has(gene + '|' + c.clone) ? M4SE.get(gene + '|' + c.clone) : NaN,
                 q: qOf(fam, pc.mlq[i]), cn: sh ? sh.toFixed(2) : null };
      }).filter(Boolean),
      pairData: (ga, gb, excl, shrunk) => {                    // shrunk: apeglm log2FC (GFP stays unshrunken)
        const cls = D.clones.filter(c => c.has_gfp && (c.group === 'WT' || c.group === 'locus') && c.pos != null && !(excl || []).includes(c.clone));
        const ctx = makeCtx(o);
        const A = new Map(ctx.cloneEffects(ga, cls, { shrunk }).map(r => [r.clone, r])), B = new Map(ctx.cloneEffects(gb, cls, { shrunk }).map(r => [r.clone, r]));
        return cls.filter(c => A.has(c.clone) && B.has(c.clone)).map(c => ({ clone: c.clone, x: c.pos, a: A.get(c.clone).lfc, b: B.get(c.clone).lfc }));
      },
      heatData: ho => {                                        // ho.shrunk: apeglm log2FC (also for distData)
        const x0 = ho.start != null ? ho.start : D.meta.window[0], x1 = ho.end != null ? ho.end : D.meta.window[1];
        const genes = D.locus.genes.filter(g => g.tss >= x0 && g.tss <= x1 && aseIdx.has(g.gene)).sort((a, b) => a.tss - b.tss).map(g => g.gene);
        const clones = D.clones.filter(c => c.chr === 'chr6' && c.pos >= x0 && c.pos <= x1 && perClone[c.clone]).sort((a, b) => a.pos - b.pos).map(c => ({ clone: c.clone, x: c.pos }));
        return { genes, clones, v: (gi, ci) => {
          if (siteStats()) { const st = siteStat(clones[ci].clone, genes[gi], !!ho.shrunk); return st && !st.none ? { lfc: st.lfc, q: st.q } : null; }
          const pc = perClone[clones[ci].clone], i = aseIdx.get(genes[gi]); return pc && pc.lfc[i] != null ? { lfc: pc.lfc[i], q: unlog(pc.mlq[i]) } : null; } };
      },
      distData: dO => {
        const hd = makeCtx(o).heatData(dO), out = [];
        hd.genes.forEach((g, gi) => { const gn = D.locus.genes.find(q => q.gene === g); hd.clones.forEach((c, ci) => {
          const v = hd.v(gi, ci); if (!v) return;
          out.push({ gene: g, clone: c.clone, d: (c.x - gn.tss) * (gn.strand === '-' ? -1 : 1), lfc: v.lfc, q: v.q });
        }); });
        return out;
      },
    };
  }

  // ------------------------------------------------------------------ tooltip
  const TIP = $('#tip');
  function showTip(t, x, y) {
    TIP.replaceChildren();
    const h = document.createElement('div'); h.className = 't'; h.textContent = t.title; TIP.appendChild(h);
    (t.rows || []).forEach(r => { const d = document.createElement('div'); d.className = 'r';
      const a = document.createElement('span'); a.textContent = r[0]; const b = document.createElement('span'); b.textContent = r[1];
      d.append(a, b); TIP.appendChild(d); });
    // t.extra (11 Nov 2026): a node drawn under the rows, e.g. the gate histogram of a sort-seq integration (gate_hist.js); built once per element
    if (typeof t.extra === 'function') { try { if (t.__node === undefined) t.__node = t.extra() || null; if (t.__node) TIP.appendChild(t.__node); } catch (e) { t.__node = null; } }
    TIP.hidden = false;
    const w = TIP.offsetWidth, hh = TIP.offsetHeight;
    TIP.style.left = Math.min(window.innerWidth - w - 8, x + 14) + 'px';
    TIP.style.top = (y + hh + 20 > window.innerHeight ? y - hh - 12 : y + 14) + 'px';
  }
  document.addEventListener('pointermove', e => {
    let el = e.target; while (el && el !== document && !el.__tip) el = el.parentNode;
    if (el && el.__tip) showTip(el.__tip, e.clientX, e.clientY); else if (!e.target.__canvasTip) TIP.hidden = true;
  });
  document.addEventListener('click', e => { let el = e.target; while (el && el !== document && !el.__click) el = el.parentNode; if (el && el.__click) el.__click(); });
  function toast(msg) { const t = document.createElement('div'); t.className = 'toast'; t.textContent = msg; document.body.appendChild(t); setTimeout(() => t.remove(), 2200); }

  // ------------------------------------------------------------------ status bar
  function statusBar() {
    const sb = $('#statusbar'); sb.replaceChildren();
    const chip = (html, cls) => { const s = document.createElement('span'); s.className = 'chip' + (cls ? ' ' + cls : ''); s.innerHTML = html; sb.appendChild(s); };
    const nCtrlAse = D.meta.ctrl_clones.filter(c => D.meta.ase_clones.includes(c)).length;
    chip(`<b>${D.meta.ase_clones.length}</b> clones with allele counts`);
    chip(`<b>${nCtrlAse}</b> of ${D.meta.ctrl_clones.length} Δ-5SE controls in the allele-specific models`);
    chip(`<b>${D.clones.length}</b> clones, <b>${LIBS.length}</b> libraries`);
    if (!D.meta.run2_ase) chip('Run-2 allele table missing: allele-specific results use run 1 only', 'warn');
    chip(`DESeq2 ${D.meta.deseq2}`);
    $('#gen-stamp').textContent = 'Data: ' + D.meta.generated;
  }

  // ------------------------------------------------------------------ views
  function setView(v) {
    if (!document.getElementById('view-' + v)) v = 'figure';
    VIEW = v; save();
    $$('nav.views button').forEach(b => b.setAttribute('aria-current', b.dataset.view === v ? 'page' : 'false'));
    $$('.view').forEach(s => s.classList.toggle('on', s.id === 'view-' + v));
    if (location.hash !== '#' + v) history.replaceState(null, '', '#' + v);
    renderView();
  }
  function renderView() {
    ({ figure: () => NLE.renderBoard(), saved: () => (window.SavedFigs ? window.SavedFigs.render() : null), savedu: () => (window.SavedFigsU ? window.SavedFigsU.render() : null), ep: () => NLE.renderEP(), dam: () => NLE.renderDAM(), locus: renderLocus, gene: renderGene, genome: renderGenome, qc: renderQC, samples: renderSamples, notes: renderNotes, todo: () => NLE.renderTodo() })[VIEW]();
  }
  $$('nav.views button').forEach(b => b.addEventListener('click', () => setView(b.dataset.view)));
  document.addEventListener('keydown', e => {
    if (e.target.closest('input, select, textarea') || e.metaKey || e.ctrlKey || e.altKey) return;
    if (e.key === 't' || e.key === 'T') { setView('todo'); return; }      // the number keys are taken, so the to-do list gets a letter
    if (e.key === 'u' || e.key === 'U') { setView('savedu'); return; }    // Saved figures (updated)
    const k = ['figure', 'saved', 'ep', 'dam', 'locus', 'gene', 'genome', 'qc', 'samples', 'notes'][e.key === '0' ? 9 : +e.key - 1];
    if (k) setView(k);
  });
  function applyTheme() {
    if (THEME === 'system') document.documentElement.removeAttribute('data-theme'); else document.documentElement.setAttribute('data-theme', THEME);
    $('#theme-btn').textContent = 'Theme: ' + THEME;
  }
  $('#theme-btn').addEventListener('click', () => { THEME = { system: 'light', light: 'dark', dark: 'system' }[THEME]; applyTheme(); save(); renderView(); });
  try { matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { if (THEME === 'system') renderView(); }); } catch (e) { /* old browser */ }
  let rsz; window.addEventListener('resize', () => { clearTimeout(rsz); rsz = setTimeout(() => { if (VIEW !== 'figure') renderView(); }, 150); });

  const cw = el => Math.max(280, Math.floor(el.getBoundingClientRect().width));
  const place = (host, svg) => { host.replaceChildren(svg); };
  function legend(host, items) {
    host.replaceChildren();
    items.forEach(it => { const s = document.createElement('span'); const i = document.createElement('i'); if (it.square) i.className = 'sq';
      i.style.background = it.color; s.append(i, document.createTextNode(it.label)); host.appendChild(s); });
  }
  function table(host, cols, rows, onRow) {
    const t = document.createElement('table'); t.className = 'data';
    const th = t.createTHead().insertRow();
    let sortK = null, dir = 1;
    cols.forEach(c => { const h = document.createElement('th'); h.textContent = c.label; h.addEventListener('click', () => { dir = sortK === c.key ? -dir : 1; sortK = c.key; fill(); }); th.appendChild(h); });
    const tb = t.createTBody();
    function fill() {
      const rs = sortK ? [...rows].sort((a, b) => { const x = a[sortK], y = b[sortK]; return (x == null) - (y == null) || (x < y ? -dir : x > y ? dir : 0); }) : rows;
      tb.replaceChildren();
      rs.forEach(r => { const tr = tb.insertRow(); if (onRow) { tr.className = 'click'; tr.addEventListener('click', () => onRow(r)); }
        cols.forEach(c => { const td = tr.insertCell(); const v = r[c.key]; td.textContent = c.fmt ? c.fmt(v, r) : (v == null ? '' : v); if (c.num) td.className = 'num'; }); });
    }
    fill(); host.replaceChildren(t);
  }
  const f2 = v => v == null || !Number.isFinite(v) ? '' : v.toFixed(2);
  const fq = v => v == null ? '' : P.fmtP(v);

  // ================================================================== LOCUS VIEW
  let LOC = { start: D.meta.window[0], end: D.meta.window[1], genes: D.meta.genes_D.concat(['GFP']), dist: 'abs' };
  function renderLocus() {
    $('#loc-start').value = (LOC.start / 1e6).toFixed(3); $('#loc-end').value = (LOC.end / 1e6).toFixed(3);
    const gh = $('#loc-genes'); gh.replaceChildren();
    const pal = themePal();
    regionGenes().concat(['GFP']).forEach(g => { const l = document.createElement('label'); l.className = 'ctl';
      const c = document.createElement('input'); c.type = 'checkbox'; c.id = 'lg-' + g; c.checked = LOC.genes.includes(g);
      c.addEventListener('change', () => { LOC.genes = c.checked ? LOC.genes.concat([g]) : LOC.genes.filter(x => x !== g); renderLocus(); });
      const dot = document.createElement('span'); dot.className = 'dot'; dot.style.background = BRD().geneColors[g] || FALLBACK_GENE;
      l.append(c, dot, document.createTextNode(g)); gh.appendChild(l); });
    const f = 12, host = $('#loc-tracks');
    const ctx = makeCtx({ width: cw(host), pal, font: f, groupColors: pal.g, onClone: cl => { HIGHLIGHT = HIGHLIGHT === cl ? null : cl; renderLocus(); }, onGene: g => { GENE = g; setView('gene'); } });
    const order = regionGenes().concat(['GFP']);
    place(host, P.locusTracks({ genes: order.filter(g => LOC.genes.includes(g)), start: LOC.start, end: LOC.end, geneTrack: true, cbs: true,
      chip: Object.keys(D.locus.chip || {}), trackHeight: 88, minRange: [-1, 2], stars: true, errorBars: true, boxes: true }, ctx));
    const hh = $('#loc-heat');
    place(hh, P.heatmap({ start: LOC.start, end: LOC.end, limit: 3 }, Object.assign({}, ctx, { width: cw(hh) })));
    const lg = $('#loc-heat-legend'); lg.replaceChildren();
    [-3, -1.5, 0, 1.5, 3].forEach(v => { const s = document.createElement('span'); const i = document.createElement('i'); i.className = 'sq'; i.style.background = P.diverging(v, 3, pal); s.append(i, document.createTextNode((v > 0 ? '+' : '') + v)); lg.appendChild(s); });
    lg.append(' log2FC vs Δ-5SE; stars: genome-wide padj');
    const dh = $('#loc-dist');
    place(dh, P.distance({ start: LOC.start, end: LOC.end, mode: LOC.dist, height: 300 }, Object.assign({}, ctx, { width: cw(dh) })));
    const shown = makeCtx({ width: 100, pal, font: f }).heatData({ start: LOC.start, end: LOC.end }).genes;
    legend($('#loc-dist-legend'), shown.filter(g => BRD().geneColors[g]).map(g => ({ color: BRD().geneColors[g], label: g })).concat(shown.some(g => !BRD().geneColors[g]) ? [{ color: FALLBACK_GENE, label: 'other genes' }] : []));
    // table twin of the heatmap
    const hd = ctx.heatData({ start: LOC.start, end: LOC.end }), rows = [];
    hd.genes.forEach((g, gi) => hd.clones.forEach((c, ci) => { const v = hd.v(gi, ci); if (v) rows.push({ gene: g, clone: c.clone, site: c.x, lfc: v.lfc, q: v.q }); }));
    table($('#tbl-heat'), [{ key: 'gene', label: 'Gene' }, { key: 'clone', label: 'Clone' }, { key: 'site', label: 'Site (chr6)', num: true, fmt: v => v.toLocaleString('en-US') },
      { key: 'lfc', label: 'log2FC', num: true, fmt: f2 }, { key: 'q', label: 'padj (genome)', num: true, fmt: fq }], rows, r => { GENE = r.gene; setView('gene'); });
  }
  $('#loc-start').addEventListener('change', e => { LOC.start = Math.round(+e.target.value * 1e6); renderLocus(); });
  $('#loc-end').addEventListener('change', e => { LOC.end = Math.round(+e.target.value * 1e6); renderLocus(); });
  $('#loc-reset').addEventListener('click', () => { LOC.start = D.meta.window[0]; LOC.end = D.meta.window[1]; renderLocus(); });
  $$('#dist-mode button').forEach(b => b.addEventListener('click', () => { LOC.dist = b.dataset.v; $$('#dist-mode button').forEach(x => x.setAttribute('aria-pressed', x === b)); renderLocus(); }));
  $$('[data-table]').forEach(b => b.addEventListener('click', () => { const t = $('#tbl-' + b.dataset.table); t.hidden = !t.hidden; b.textContent = t.hidden ? 'Table' : 'Hide table'; }));

  // ================================================================== GENE VIEW
  const ALL_GENES = Array.from(new Set(D.ase.gene.concat(D.total.gene.filter(Boolean)))).sort((a, b) => a.localeCompare(b));
  function suggest(q) {
    const dl = $('#gene-list'); dl.replaceChildren(); q = (q || '').toLowerCase(); if (!q) return;
    let n = 0; for (const g of ALL_GENES) { if (g.toLowerCase().startsWith(q)) { const o = document.createElement('option'); o.value = g; dl.appendChild(o); if (++n >= 40) break; } }
  }
  $('#gene-q').addEventListener('input', e => { suggest(e.target.value); const g = e.target.value.trim(); if (aseIdx.has(g) || totIdx.has(g)) { GENE = g; renderGene(); } });
  $('#gene-q').addEventListener('change', e => { const g = e.target.value.trim(); if (aseIdx.has(g) || totIdx.has(g)) { GENE = g; renderGene(); } else if (g) toast(g + ' is not in the tested gene set'); });

  function statTile(label, main, sub) {
    const d = document.createElement('div'); d.className = 'card'; d.style.padding = '10px 14px'; d.style.minWidth = '200px'; d.style.flex = '1';
    const a = document.createElement('div'); a.className = 'hint'; a.textContent = label;
    const b = document.createElement('div'); b.style.fontSize = '22px'; b.style.fontWeight = '600'; b.textContent = main;
    const c = document.createElement('div'); c.className = 'hint mono'; c.textContent = sub;
    d.append(a, b, c); return d;
  }
  function card(title, sub) { const c = document.createElement('div'); c.className = 'card'; const h = document.createElement('header');
    const t = document.createElement('h3'); t.textContent = title; h.appendChild(t); if (sub) { const s = document.createElement('span'); s.className = 'sub'; s.textContent = sub; h.appendChild(s); }
    const b = document.createElement('div'); b.className = 'body'; c.append(h, b); c.bodyEl = b; c.headEl = h; return c; }

  function renderGene() {
    const out = $('#gene-out'); out.replaceChildren();
    $('#gene-q').value = GENE;
    const pal = themePal(), g = GENE, ai = aseIdx.get(g), ti = totIdx.get(g);
    const gn = D.locus.genes.find(q => q.gene === g);
    const loc = ai != null ? D.ase.chr[ai] + ':' + (D.ase.tss[ai] || 0).toLocaleString('en-US') : ti != null ? (D.total.chr[ti] || '') + ':' + (D.total.tss[ti] || 0).toLocaleString('en-US') : '';
    const tiles = document.createElement('div'); tiles.className = 'row'; tiles.style.alignItems = 'stretch';
    const h = document.createElement('div'); h.style.minWidth = '200px';
    const hn = document.createElement('div'); hn.style.fontSize = '24px'; hn.style.fontWeight = '600'; hn.style.fontStyle = 'italic'; hn.textContent = g;
    const hl = document.createElement('div'); hl.className = 'mono hint'; hl.textContent = loc + (ti != null && D.total.type[ti] ? ' · ' + D.total.type[ti] : '');
    h.append(hn, hl); tiles.appendChild(h);
    if (ai != null) tiles.appendChild(statTile('Allele-specific, Δ-5SE vs WT', (D.ase.lfc[ai] != null ? (-D.ase.lfc[ai]).toFixed(2) : 'NA') + ' log2FC',
      'padj ' + fq(unlog(D.ase.mlq[ai])) + ' genome-wide' + (FAM_M3.has(g) ? ' · ' + fq(FAM_M3.get(g).q_locus) + ' locus' : '')));
    if (ti != null) tiles.appendChild(statTile('Total counts, Δ-5SE vs WT', (D.total.lfc[ti] != null ? (-D.total.lfc[ti]).toFixed(2) : 'NA') + ' log2FC',
      'padj ' + fq(unlog(D.total.mlq[ti])) + ' · mean count ' + (D.total.baseMean[ti] != null ? Math.round(D.total.baseMean[ti]).toLocaleString('en-US') : 'NA')));
    out.appendChild(tiles);
    const grid = document.createElement('div'); grid.className = 'grid2'; out.appendChild(grid);
    const cats = [{ key: 'WT', label: 'WT', color: pal.g.WT }, { key: 'Δ-5SE', label: 'Δ-5SE', color: pal.g['Δ-5SE'] }, { key: 'locus', label: 'locus', color: pal.g.locus }, { key: 'other', label: 'other', color: pal.g.other, shape: 'square' }];
    const tableRows = [];
    const clickClone = cl => () => { HIGHLIGHT = HIGHLIGHT === cl ? null : cl; renderGene(); };
    // create every card first so each is measured at its final grid width
    const c1 = ai != null ? card('Allelic ratio per clone', 'log2(129/CAST), copy-number corrected; bar = group mean') : null;
    const c2 = ai != null ? card('Effect by re-integration site', 'allele-specific log2FC of each clone vs Δ-5SE') : null;
    const c3 = ti != null ? card('Expression per clone', 'TPM, mean of technical replicates') : null;
    [c1, c2, c3].filter(Boolean).forEach(c => grid.appendChild(c));
    if (ai != null) {
      const rows = D.meta.ase_clones.map(cl => { const r = aseRatio(g, cl); if (!r) return null; const c = CL.get(cl);
        tableRows.push({ clone: cl, group: groupOf(cl), site: c && c.pos != null ? c.chr + ':' + c.pos.toLocaleString('en-US') : '—', r129: r.a, rcast: r.b, lr: r.lr, cn: r.cn || null,
                         lfc: perClone[cl] ? perClone[cl].lfc[ai] : null, q: perClone[cl] ? unlog(perClone[cl].mlq[ai]) : null, tpm: ti != null && D.total.tpm[cl] ? D.total.tpm[cl][ti] : null });
        return { cat: groupOf(cl), id: cl, y: r.lr, tip: [['log2(129/CAST)', r.lr.toFixed(2)], ['129 / CAST reads', r.a + ' / ' + r.b]].concat(r.cn ? [['copy-number shift removed', r.cn.toFixed(2)]] : []), click: clickClone(cl) }; }).filter(Boolean);
      place(c1.bodyEl, P.strip({ cats, rows, ylab: 'log2(129/CAST)', height: 260, refLine: 0 }, { pal, font: 12, width: cw(c1.bodyEl) - 28, highlight: HIGHLIGHT }));
      const ctx = makeCtx({ width: cw(c2.bodyEl) - 28, pal, font: 12, groupColors: pal.g, geneColors: Object.assign({}, BRD().geneColors, { [g]: BRD().geneColors[g] || pal.gene }), onClone: cl => clickClone(cl)() });
      place(c2.bodyEl, P.locusTracks({ genes: [g], geneTrack: !!gn || g === 'Nanog', cbs: false, chip: [], trackHeight: 170, minRange: [-1, 2], stars: true, errorBars: true, cloneLabels: false, ylab: 'log2FC vs Δ-5SE' }, ctx));
    }
    if (ti != null) {
      const rows = Object.keys(D.total.tpm).map(cl => ({ cat: groupOf(cl), id: cl, y: D.total.tpm[cl][ti], tip: [['TPM', D.total.tpm[cl][ti] != null ? D.total.tpm[cl][ti].toString() : 'NA']], click: clickClone(cl) }));
      if (ai == null) Object.keys(D.total.tpm).forEach(cl => { const c = CL.get(cl); tableRows.push({ clone: cl, group: groupOf(cl), site: c && c.pos != null ? c.chr + ':' + c.pos.toLocaleString('en-US') : '—', tpm: D.total.tpm[cl][ti] }); });
      place(c3.bodyEl, P.strip({ cats, rows, ylab: 'TPM', height: 260, zero: true }, { pal, font: 12, width: cw(c3.bodyEl) - 28, highlight: HIGHLIGHT }));
    }
    const leg = document.createElement('div'); leg.className = 'legend';
    legend(leg, cats.map(c => ({ color: c.color, label: GROUP_LABEL[c.key], square: c.shape === 'square' })));
    out.appendChild(leg);
    const tc = card('Per clone', 'click a column header to sort'); tc.bodyEl.remove();
    const tw = document.createElement('div'); tw.className = 'tablewrap'; tc.appendChild(tw); out.appendChild(tc);
    table(tw, [{ key: 'clone', label: 'Clone' }, { key: 'group', label: 'Group' }, { key: 'site', label: 'Re-integration site' },
      { key: 'r129', label: '129 reads', num: true }, { key: 'rcast', label: 'CAST reads', num: true }, { key: 'lr', label: 'log2(129/CAST)', num: true, fmt: f2 },
      { key: 'cn', label: 'CN shift removed', num: true, fmt: f2 }, { key: 'lfc', label: 'log2FC vs Δ-5SE', num: true, fmt: f2 }, { key: 'q', label: 'padj (genome)', num: true, fmt: fq },
      { key: 'tpm', label: 'TPM', num: true }], tableRows);
    if (ai == null && ti == null) { const p = document.createElement('p'); p.textContent = g + ' is not in the tested gene set.'; out.appendChild(p); }
  }

  // ================================================================== GENOME VIEW
  // shrink: apeglm log2FC of the Δ-5SE vs WT model. prior 'one' (default, 24 Nov 2026): the one prior scale of every allele-specific shrunken
  // estimate (lfc_shrunk); 'own': the scale apeglm estimates on this model alone (lfc_shrunk_own, at its lower bound: every gene but Nanog is 0)
  const GW = { contrast: 'ase', kind: 'ma', shrink: true, prior: 'one' };
  (function initGW() {
    const s = $('#gw-contrast');
    [['ase', 'Allele-specific: Δ-5SE vs WT'], ['total', 'Total counts: Δ-5SE vs WT']].concat(D.meta.others.filter(c => perClone[c]).map(c => ['clone:' + c, 'Allele-specific: ' + c + ' vs Δ-5SE']))
      .forEach(([v, l]) => { const o = document.createElement('option'); o.value = v; o.textContent = l; s.appendChild(o); });
    s.addEventListener('change', () => { GW.contrast = s.value; renderGenome(); });
    $$('#gw-kind button').forEach(b => b.addEventListener('click', () => { GW.kind = b.dataset.v; $$('#gw-kind button').forEach(x => x.setAttribute('aria-pressed', x === b)); renderGenome(); }));
    $('#gw-shrink').addEventListener('change', e => { GW.shrink = e.target.checked; renderGenome(); });
    const sp = $('#gw-shrink-prior');
    if (sp) { if (!D.ase.lfc_shrunk_own) sp.closest('label').style.display = 'none'; sp.addEventListener('change', () => { GW.prior = sp.value; renderGenome(); }); }
  })();
  function gwData() {
    const c = GW.contrast, shr = GW.prior === 'own' && D.ase.lfc_shrunk_own ? D.ase.lfc_shrunk_own : D.ase.lfc_shrunk;
    if (c === 'ase') return D.ase.gene.map((g, i) => ({ g, base: D.ase.baseMean[i], lfc: -(GW.shrink && shr[i] != null ? shr[i] : D.ase.lfc[i]), mlq: D.ase.mlq[i], mlp: D.ase.mlp[i] }));
    if (c === 'total') return D.total.gene.map((g, i) => ({ g: g || D.total.gene_id[i], base: D.total.baseMean[i], lfc: D.total.lfc[i] == null ? null : -D.total.lfc[i], mlq: D.total.mlq[i], mlp: D.total.mlp[i] }));
    const pc = perClone[c.slice(6)];
    return D.ase.gene.map((g, i) => ({ g, base: D.ase.baseMean[i], lfc: pc.lfc[i], mlq: pc.mlq[i], mlp: pc.mlp[i] }));
  }
  function renderGenome() {
    const pal = themePal(), host = $('#gw-plot');
    const rows = gwData().filter(r => r.lfc != null && r.base != null && r.base > 0);
    $('#gw-shrink').disabled = GW.contrast !== 'ase';
    if ($('#gw-shrink-prior')) $('#gw-shrink-prior').disabled = GW.contrast !== 'ase' || !GW.shrink;
    const sig = r => r.mlq != null && r.mlq > -Math.log10(ALPHA);
    const nsig = rows.filter(sig).length;
    $('#gw-count').textContent = `${rows.length.toLocaleString('en-US')} genes · ${nsig} with padj < ${ALPHA}`;
    const W = cw(host), H = Math.min(520, Math.max(320, W * 0.55)), dpr = window.devicePixelRatio || 1, f = 12;
    const cv = document.createElement('canvas'); cv.width = W * dpr; cv.height = H * dpr; cv.style.height = H + 'px'; cv.__canvasTip = true;
    const g2 = cv.getContext('2d'); g2.scale(dpr, dpr);
    const m = { l: 56, r: 14, t: 12, b: 42 };
    const xv = r => GW.kind === 'ma' ? Math.log10(r.base) : r.lfc;
    const yv = r => GW.kind === 'ma' ? r.lfc : (r.mlp == null ? 0 : Math.min(r.mlp, 60));
    const [xl, xh] = P.extent(rows.map(xv)), [yl, yh] = P.extent(rows.map(yv));
    const x = P.lin(xl, xh, m.l, W - m.r), y = P.lin(GW.kind === 'ma' ? Math.min(yl, -1) : 0, Math.max(yh, GW.kind === 'ma' ? 1 : 3), H - m.b, m.t);
    g2.font = `${f}px ${pal.font}`; g2.fillStyle = pal.ink2; g2.strokeStyle = pal.grid; g2.lineWidth = 1;
    P.ticks(y.domain[0], y.domain[1], 6).forEach(v => { g2.beginPath(); g2.moveTo(m.l, y(v) + .5); g2.lineTo(W - m.r, y(v) + .5); g2.stroke(); g2.textAlign = 'right'; g2.fillText(v.toString(), m.l - 6, y(v) + 4); });
    P.ticks(xl, xh, 7).forEach(v => { g2.textAlign = 'center'; g2.fillText(GW.kind === 'ma' ? (Math.pow(10, v) >= 1000 ? (Math.pow(10, v) / 1000) + 'k' : +Math.pow(10, v).toPrecision(2)).toString() : v.toString(), x(v), H - m.b + 16); });
    g2.fillStyle = pal.ink2; g2.textAlign = 'center';
    g2.fillText(GW.kind === 'ma' ? 'mean normalized count (log scale)' : 'log2 fold-change', (m.l + W - m.r) / 2, H - 8);
    g2.save(); g2.translate(14, (m.t + H - m.b) / 2); g2.rotate(-Math.PI / 2); g2.fillText(GW.kind === 'ma' ? 'log2 fold-change' : '−log10 p-value', 0, 0); g2.restore();
    g2.strokeStyle = pal.axis; g2.beginPath(); if (GW.kind === 'ma') { g2.moveTo(m.l, y(0)); g2.lineTo(W - m.r, y(0)); } else { g2.moveTo(x(0), m.t); g2.lineTo(x(0), H - m.b); } g2.stroke();
    const others = rows.filter(r => !sig(r)), hits = rows.filter(sig);
    g2.fillStyle = pal.muted; g2.globalAlpha = 0.35; others.forEach(r => { g2.beginPath(); g2.arc(x(xv(r)), y(yv(r)), 1.6, 0, 7); g2.fill(); });
    g2.globalAlpha = 0.95; g2.fillStyle = pal.g['Δ-5SE']; hits.forEach(r => { g2.beginPath(); g2.arc(x(xv(r)), y(yv(r)), 3, 0, 7); g2.fill(); });
    g2.globalAlpha = 1; g2.fillStyle = pal.ink; g2.textAlign = 'left';
    const lab = new Set(D.meta.family_genes.concat(hits.sort((a, b) => b.mlq - a.mlq).slice(0, 12).map(r => r.g)));
    rows.filter(r => lab.has(r.g)).forEach(r => { g2.beginPath(); g2.strokeStyle = pal.ink; g2.arc(x(xv(r)), y(yv(r)), 3.4, 0, 7); g2.stroke(); g2.fillText(r.g, x(xv(r)) + 5, y(yv(r)) - 4); });
    // nearest-point hover
    const cell = 12, gridIdx = new Map();
    rows.forEach((r, i) => { const k = Math.floor(x(xv(r)) / cell) + ',' + Math.floor(y(yv(r)) / cell); (gridIdx.get(k) || gridIdx.set(k, []).get(k)).push(i); });
    const near = (px, py) => { let best = null, bd = 144; const cx = Math.floor(px / cell), cy = Math.floor(py / cell);
      for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) (gridIdx.get((cx + i) + ',' + (cy + j)) || []).forEach(k => { const r = rows[k]; const d = (x(xv(r)) - px) ** 2 + (y(yv(r)) - py) ** 2; if (d < bd) { bd = d; best = r; } }); return best; };
    cv.addEventListener('pointermove', e => { const b = cv.getBoundingClientRect(), r = near(e.clientX - b.left, e.clientY - b.top);
      if (r) showTip({ title: r.g, rows: [['log2FC', f2(r.lfc)], ['padj', fq(unlog(r.mlq))], ['mean count', Math.round(r.base).toLocaleString('en-US')]] }, e.clientX, e.clientY); else TIP.hidden = true; });
    cv.addEventListener('pointerleave', () => TIP.hidden = true);
    cv.addEventListener('click', e => { const b = cv.getBoundingClientRect(), r = near(e.clientX - b.left, e.clientY - b.top); if (r && (aseIdx.has(r.g) || totIdx.has(r.g))) { GENE = r.g; setView('gene'); } });
    host.replaceChildren(cv);
    legend($('#gw-legend'), [{ color: pal.g['Δ-5SE'], label: `padj < ${ALPHA}` }, { color: pal.muted, label: 'not significant' }]);
    const top = rows.filter(r => r.mlq != null).sort((a, b) => b.mlq - a.mlq).slice(0, 200).map(r => ({ gene: r.g, base: r.base, lfc: r.lfc, q: unlog(r.mlq) }));
    table($('#gw-table'), [{ key: 'gene', label: 'Gene' }, { key: 'base', label: 'Mean count', num: true, fmt: v => Math.round(v).toLocaleString('en-US') },
      { key: 'lfc', label: 'log2FC', num: true, fmt: f2 }, { key: 'q', label: 'padj', num: true, fmt: fq }], top, r => { GENE = r.gene; setView('gene'); });
  }

  // ================================================================== QC VIEW
  const QC = { depth: 'Mreads' };
  $('#pca-x').addEventListener('change', renderQC); $('#pca-y').addEventListener('change', renderQC);
  $$('#depth-kind button').forEach(b => b.addEventListener('click', () => { QC.depth = b.dataset.v; $$('#depth-kind button').forEach(x => x.setAttribute('aria-pressed', x === b)); renderQC(); }));
  function renderQC() {
    const pal = themePal(), f = 12;
    const px = $('#pca-x').value, py = $('#pca-y').value, pve = arr(D.meta.pve);
    const h1 = $('#qc-pca');
    place(h1, P.scatterSvg({ height: 340, xlab: `PC${px} (${pve[px - 1]}%)`, ylab: `PC${py} (${pve[py - 1]}%)`,
      pts: LIBS.map(l => ({ id: l.library, x: l['pc' + px], y: l['pc' + py], color: pal.g[groupOf(l.clone)], shape: l.run === 'run1' ? 'circle' : 'tri',
        tip: [['clone', l.clone], ['group', GROUP_LABEL[groupOf(l.clone)]], ['run', l.run], ['million reads', l.Mreads]] })) }, { pal, font: f, width: cw(h1) - 28 }));
    const pl = $('#qc-pca-legend'); legend(pl, ['WT', 'Δ-5SE', 'locus', 'other'].map(k => ({ color: pal.g[k], label: GROUP_LABEL[k] })));
    pl.append(document.createTextNode('● run 1 (GCF 7615) · ▲ run 2 (GCF 7751)'));
    const h2 = $('#qc-depth');
    const libs = [...LIBS].sort((a, b) => (a.run + a.library).localeCompare(b.run + b.library, 'en', { numeric: true }));
    place(h2, P.bars({ height: 340, ylab: QC.depth === 'Mreads' ? 'million reads' : 'million allele-assigned reads',
      items: libs.map(l => ({ label: l.library, v: l[QC.depth] == null ? NaN : l[QC.depth], color: pal.g[groupOf(l.clone)],
        tip: [['total (M)', l.Mreads], ['allele-assigned (M)', l.ase_Mreads == null ? 'not available' : l.ase_Mreads], ['run', l.run]] })) }, { pal, font: f, width: cw(h2) - 28 }));
    const h3 = $('#qc-cn');
    place(h3, P.cnHeat({ rows: D.cn.clones, cols: D.cn.chroms, v: D.cn.at, threshold: D.meta.cn_threshold }, { pal, font: f, width: cw(h3) - 28 }));
    const cl = $('#qc-cn-legend'); cl.replaceChildren();
    [-1, -0.5, 0, 0.5, 1].forEach(v => { const s = document.createElement('span'); const i = document.createElement('i'); i.className = 'sq'; i.style.background = P.diverging(v, 1.2, pal); s.append(i, document.createTextNode((v > 0 ? '+' : '') + v)); cl.appendChild(s); });
    cl.append(`numbers mark shifts beyond ±${D.meta.cn_threshold}; −1 = one extra CAST copy, +1 = one extra 129 copy` + (D.meta.cn_correct ? ' (divided out in the models)' : ''));
    const h4 = $('#qc-chr6'), pr = D.chr6_profile;
    const flagged = new Set(D.clones.filter(c => c.cn && c.cn.chr6 != null).map(c => c.clone));
    const series = arr(pr.clones).map(c => ({ name: c, y: arr(pr.lr[c]), color: flagged.has(c) ? pal.g['Δ-5SE'] : pal.muted, emph: flagged.has(c) }));
    place(h4, P.lines({ x: arr(pr.bins).map(b => b + 1), series, xlab: 'chr6 (Mb)', ylab: 'log2(129/CAST) vs controls', vline: 122.7, height: 260 }, { pal, font: f, width: cw(h4) - 28 }));
    legend($('#qc-chr6-legend'), [{ color: pal.g['Δ-5SE'], label: 'flagged on chr6: ' + ([...flagged].join(', ') || 'none') }, { color: pal.muted, label: 'other clones' }]);
  }

  // ================================================================== SAMPLES & NOTES
  function renderSamples() {
    const rows = D.clones.map(c => ({ clone: c.clone, group: GROUP_LABEL[groupOf(c.clone)], control: c.control ? 'yes' : '', site: c.pos != null ? c.chr + ':' + c.pos.toLocaleString('en-US') : '—',
      allele: c.allele || '', gfp: c.has_gfp ? 'yes' : 'no', libs: c.libs.join(', '), ase: c.ase ? 'yes' : 'no',
      cn: Object.entries(c.cn).map(([k, v]) => k + ' ' + (v > 0 ? '+' : '') + v.toFixed(2)).join('; ') }));
    table($('#samples-table'), [{ key: 'clone', label: 'Clone' }, { key: 'group', label: 'Group' }, { key: 'control', label: 'Δ-5SE reference' }, { key: 'site', label: 'Re-integration site' },
      { key: 'allele', label: 'Allele' }, { key: 'gfp', label: 'GFP reporter' }, { key: 'libs', label: 'Libraries' }, { key: 'ase', label: 'Allele counts' },
      { key: 'cn', label: 'Allelic copy-number flags' }], rows, r => { HIGHLIGHT = r.clone; setView('locus'); });
  }
  let notesDone = false;
  function renderNotes() {
    if (notesDone) return; notesDone = true;
    $('#notes').innerHTML = `
      <h3>What the numbers are</h3>
      <p>Every test is a DESeq2 Wald test (DESeq2 ${D.meta.deseq2}). The allele-specific models put the two alleles of each clone side by side
      with a <em>clone</em> term, so library size, batch and anything acting on both alleles cancels. Only the 129/CAST ratio is compared, against the
      ratio in the Δ-5SE clones.</p>
      <ul>
        <li><b>WT vs Δ-5SE</b> (Figure 6 panels B right, C): <code>~ clone + allele + allele:WT</code>, using the WT and Δ-5SE clones.</li>
        <li><b>Each clone vs Δ-5SE</b> (Gene and Genome views): every other clone gets its own allele coefficient in one model (M4); the dispersion comes from the Δ-5SE clones.</li>
        <li><b>GFP</b> has no CAST copy, so it is tested on total counts: <code>~ run + clone</code>, genome-wide size factors.</li>
        <li><b>Panel B left</b>: total counts and each allele separately, <code>~ run + group</code>. The runs differ measurably, so the run term matters.</li>
      </ul>
      <p><b>One statistic per clone × gene.</b> Every figure panel that shows a clone against the Δ-5SE clones (Figure 6 panel D, the locus heatmap,
      effect vs distance, protein vs mRNA, the two-readout panels, the Locus view) uses the per-site DESeq2 fit of <code>EP_rules_DESeq2.Rmd</code>,
      the same numbers as the genome-wide, E–P and pA-DamID panels. (Allele-specific; GFP on total counts.) The joint M4 model gives the same
      fold-changes but estimates the dispersions in a different model, so its standard errors differ by up to about 25% either way. It remains
      in the Gene and Genome views, which cover every gene.</p>
      <h3>Multiple testing: the padj switch above each figure</h3>
      <p>A p-value never depends on this switch. Each comes from a DESeq2 model fitted to all expressed genes (about 10,000): every gene gets its
      own dispersion, its variation across the reference clones, shrunk towards the trend over all genes. The switch only chooses the set of
      tests that Benjamini–Hochberg runs over, and it applies to every panel of the figure (and to the E–P and pA-DamID views, which follow the
      current figure):</p>
      <ul>
        <li><b>Local</b> (default): the genes within ±1 Mb of the enhancer. For a clone against the Δ-5SE clones, every site × gene pair within
        ±1 Mb, all sites and gene types pooled into one family (about 630 allele-specific tests), so a count over all sites stays at 5% FDR.
        For WT vs Δ-5SE (Figure 6 panels B, C), every gene within ±1 Mb of the native −5SE.</li>
        <li><b>Genome-wide</b>: every gene the model tested (the DESeq2 default), per clone or per contrast (about 10,000 tests each).</li>
      </ul>
      <p>The local family is fixed by distance alone, before any result is seen, the same rule as cis-windows in enhancer screens and eQTL
      mapping. A local padj supports claims about genes near the enhancer only. The panels' “genes within” and “gene types” settings only choose
      what is drawn; a gene's padj is the same whatever is shown. The Rmds' own analyses use the local family. Until 25 Sep 2026 the local family
      was the pairs within 200 kb; until 27 Sep, the local option for panels B and C was the twelve pre-specified figure genes.</p>
      <h3>Copy number</h3>
      <p>A gained or lost chromosome shifts every allelic ratio on it. Each clone's median log2(129/CAST) per chromosome is compared with the controls
      (Quality control view). Shifts beyond ±${D.meta.cn_threshold} are ${D.meta.cn_correct ? 'divided out through DESeq2 normalization factors' : 'flagged but not corrected'}.
      cl90 carries an extra CAST chr6 (≈ −1), which is why its old values needed a manual +1.</p>
      <h3>Main corrections to the original analysis (Figure 6, called Figure 3 until 27 Sep 2026)</h3>
      <ul>
        <li>The Fisher test on pooled reads (panel C) ignored clone-to-clone variation and gave padj = 2e-18 for Slc2a3's −0.21 log2FC.</li>
        <li>Panel D's stars came from a prediction-interval t-test, Bonferroni ×12 for 13 genes, uncorrected across clones.</li>
        <li>Panels C and D used different pseudocounts; +1 on TPM compressed weak genes and GFP.</li>
        <li>The total-count comparison ignored the sequencing run although the Δ-5SE group is mostly run 2.</li>
        <li>TPM joined counts to lengths by gene symbol; the 110 duplicated symbols were double-counted.</li>
        <li>Hard-coded row and column positions (GFP row 28668, columns 17:42 running into summary columns) and objects that the Rmd never defines.</li>
      </ul>
      <p>The full list, with the reasoning, is in <code>CORRECTIONS.md</code> next to the Rmd.</p>
      <h3>Regenerating this page</h3>
      <p>Knit <code>Figure3_DESeq2.Rmd</code> (or run <code>Rscript run_fig3.R</code>); it rewrites <code>explorer/explorer_data.js</code> and
      <code>output/core_data.rds</code>. Then knit <code>EP_rules_DESeq2.Rmd</code> (<code>Rscript run_ep.R</code>), which rewrites <code>explorer/ep_data.js</code>
      for the E–P rules view and the distance/contact panels. After that, knit <code>padamid/pADamID_panels.Rmd</code> (<code>Rscript padamid/run_panels.R</code>):
      its RNA-seq bars take their log2FC and padj from the E–P pairs. Micro-C contacts come from <code>tools/microc_v4c.py</code> (the 15.6-billion-pair mm39 map). Reload this page.</p>
      <h3>E–P rules</h3>
      <p>Genes near every re-integration site are tested per site against the Δ-5SE controls, leaving out the tested clone and any control within 1 Mb.
      Effects are shown on the allele that carries the enhancer (recorded, or inferred from the strongest response at the site). What changed relative to the
      older distance/contact scripts, and why, is in <code>EP_NOTES.md</code>.</p>
      ${window.HOP_DATA ? `<h3>Figures 2 and 3: the hopping screens</h3>
      <p>Drawn from <code>${window.HOP_DATA.meta.rds}</code>, the list <code>mv20260924_Figure2A-B.Rmd</code> and <code>mv20260924_Figure3_A-D.Rmd</code> read,
      by <code>fig23_export.R</code> (writes <code>explorer/hop_data.js</code>; run it with Rscript, about 10 s). The random parts of those Rmds run in R with fixed seeds
      (the Rmds set none): the bootstrap interpolation (${window.HOP_DATA.meta.n_boot} subsamples of floor(5√n) integrations, on a 100-bp grid instead of 10 bp) and the
      ${window.HOP_DATA.meta.n_boot_bin}-draw bootstrap CIs of the ${window.HOP_DATA.meta.bin_bp / 1000}-kb bin medians. The strand correlations, the joins, correlations and
      least-squares fits are computed in the page and equal R's to about 1e-15. Where the page differs from the Rmds: the gene models, gene-body shading, CTCF motifs and the
      −5SE launch-pad band are the explorer's own annotation (the Rmds' <code>a_l</code> and <code>plot_*</code> annotation objects live on the server); the ChIP tracks are the
      500-bp rolling mean of <code>BigwigTrack(smooth = 500)</code> every 100 bp rather than 3,000 random positions; ext_data_files_ls[1] and [8] are taken to be CTCF and RAD21.
      Figure 3D, the histograms of <code>mv20260908_(Figure3D)_integration_histograms.Rmd</code>, is binned in the page as ggplot2 4.0 bins it (n bins centred on the two
      scale limits, so the half-bins at the ends are dropped); its bars equal <code>ggplot_build</code>'s.
      Figure 4: HP2712 (<code>HP2712#1-slanted</code>; <code>#1-hist</code> is selectable) split by strand as <code>make_HP_plots()</code> in
      <code>mv202600903_data_analysis_v8.Rmd</code>: its interpolation per strand subsamples floor(n/3) integrations and shows a 5–95% band. The CTCF bars are read
      from <code>FACS_comparison_CTCF.xlsx</code> (label, value, SD; blank rows separate the groups).
      Figure 3A draws the calibrated FACS values by default (<code>FACS_calibrated_overview.xlsx</code>: raw median minus the day's autofluorescence, divided by the day's gain), with pMV001 as the −5SE bar;
      the panel's “Version of the bars” menu brings back clone #7 or the original values (11.20, 4.26).
      The CTCF-site bars also draw the calibrated values by default, with the single-site labels corrected (<code>pEC002</code> is &lt;&lt;&lt;, <code>pEC003</code> is &gt;&gt;&gt;); the same menu brings back the bars as first drawn.</p>
      <h3>Sort-seq data: three versions (1-2 Nov 2026)</h3>
      <p><b>New</b> (the default) is the re-run described below with five library reactions left out: HP2712 gate 4 reactions 1-3, HP2709 gate 4 reaction 2 and HP2396#2-mT_rep1 gate 5 reaction 1. In these tubes integrations sit in only some reactions of a gate, are missing from the separately sorted hist library of the same pool, and are faint copies of sites that are deep in other pools, which points to carry-over during library preparation (<code>mv20261101_data_processing_script_v9.rmd</code>). <b>Sort-seq data</b> also offers the first re-run and the old tables.</p>
      <p>The sort-seq tables were re-processed with 1,000 bootstraps instead of 100, the read depth of each gate counted per gate, duplicate reads compared as numbers (which adds
      integrations to the GFP, HP2712, HP2709, HP2711 and HP2476 screens) and 50 MFI autofluorescence for the Nanog-mTurquoise pools (<code>hp_data_list_rerun.rds</code>). The panels draw the
      re-run by default; each one has a setting <b>Sort-seq data</b> whose “Old: as first processed” brings back the tables of <code>mv20260812_hp_data_list.rds</code> exactly as before
      (a figure saved before the setting existed draws the re-run). It is in the hopping-screen panels (locus, strand, correlation, binned medians, histograms, ratio), in the hopping-screen row of the
      RCMC track panels, in the RCMC dose / cross-compare / 3D panels, and in the protein-against-mRNA panels (Figure 6).
      Data files: <code>hop_data_rerun.js</code>, <code>hop_out_rerun.js</code> (made by <code>fig23_export.R rerun</code> and <code>fig23_export_out.R rerun</code>), <code>rcmc_rows_rerun.js</code>,
      <code>ss_protein_rerun.js</code> (from <code>data_rerun/*_all.csv.gz</code>); the old ones are untouched. Extra screens that exist only in the re-run (HP2709, and the offset-corrected HP2709, HP2712 and
      HP2396 pool-2 repeat) are marked “re-run data only” in the screen menus and draw the re-run numbers whatever the setting says; so does the rep1 pool-3 histogram.
      <b>Hill-exponent panel (4 Nov 2026):</b> it has the <b>Sort-seq data</b> setting too (New: re-run with the flagged library reactions left out, the default; Old: as first processed), the two GFP settings, and its own fits (<code>sortseq_hill.R</code>, <code>window.SS_HILL</code> at the end of <code>ss_data.js</code>). Its RCMC predictor is a contact probability, as in the virtual-4C panels.
      <b>Still on the old data, with no menu:</b> the contact and distance dose–response curves and the other sort-seq panels fed by <code>ss_data.js</code> (strength, two promoters, locus map, chromatin, orientation) and the sort-seq part of <code>ep_data.js</code>
      (<code>output/ep/EP_dose_sortseq.tsv</code>, <code>sortseq_panels.R</code>): they were not re-run, so any such panel still shows the first processing. Do not read them as re-run results.
      The text overrides of a saved figure are keyed by the drawn text, so a label that holds a count or a statistic (for example “+ (41 integrations in Nanog locus)”) stops applying when the number changes.</p>` : ''}
      <p class="hint">Data generated ${D.meta.generated}.</p>`;
  }

  // ------------------------------------------------------------------ shared with ep_view.js / composer.js
  const regionGenes = () => D.locus.genes.filter(g => aseIdx.has(g.gene)).sort((a, b) => a.tss - b.tss).map(g => g.gene);
  const figClones = () => D.clones.filter(c => c.chr === 'chr6' && c.pos != null && (perClone[c.clone] || M5.has('GFP|' + c.clone))).sort((a, b) => a.pos - b.pos).map(c => c.clone);
  Object.assign(NLE, {
    D, P, $, $$, arr, makeCtx, themePal, PAPER, FALLBACK_GENE, ALPHA, aseIdx, totIdx, M5, perClone, CL,
    regionGenes, figClones, toast, suggest, legend, table, card, cw, place, f2, fq, setView, renderView, save,
    getHighlight: () => HIGHLIGHT, setHighlight: v => { HIGHLIGHT = v; },
    openGene: g => { GENE = g; setView('gene'); },
    view: () => VIEW,
    boot: () => { applyTheme(); statusBar(); suggest(''); setView(VIEW); },
  });
})();
