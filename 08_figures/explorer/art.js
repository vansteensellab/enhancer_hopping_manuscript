/* Nanog Locus Explorer - imported artwork as a panel ("art"): a part of a drawing (NLE_ART, e.g. Figure 1, ported from an SVG) shown
   as it is. The part is a viewBox on the original drawing, so every stroke, text and bitmap keeps its own size relative to the rest:
   only the panel's width scales it (native size when width = the part's width in pt). svg.__art = { x0, y0, k } maps the drawing's
   units to the panel (connectors between panels use it).
   Two optional additions (29 Nov 2026), both written in the drawing's own units (pt), never touching the drawing itself:
   - o.replace: { "text in the drawing": "new text" } rewrites the text of a <text> or <tspan> whose own text is exactly that;
   - o.added: [{ t, x, y, size, anchor, weight, style, fill }] draws extra labels on top (x, y in the drawing's units; size in pt).
   The settings box edits both as lines of text (see lines()). */
(function () {
  'use strict';
  const P = window.Plots;
  if (!P) return;
  const NS = 'http://www.w3.org/2000/svg';
  const CACHE = {};
  const part = o => { const a = window.NLE_ART && window.NLE_ART[o.src]; return a && a.parts && a.parts[o.part]; };
  function parsed(o, pt) {                                  // parsed once: the drawings are large (bitmaps)
    const key = o.src + '/' + o.part;
    if (!CACHE[key]) {
      const doc = new DOMParser().parseFromString(`<svg xmlns="${NS}" xmlns:xlink="http://www.w3.org/1999/xlink"><defs>${pt.defs}</defs><g>${pt.body}</g></svg>`, 'image/svg+xml');
      CACHE[key] = doc.documentElement.querySelector('parsererror') ? null : doc.documentElement;
    }
    return CACHE[key];
  }
  // rewrite the text of every <text>/<tspan> whose own (direct) text equals a key of o.replace
  function rewrite(root, map) {
    const keys = Object.keys(map || {}); if (!keys.length) return;
    root.querySelectorAll('text, tspan').forEach(n => {
      const own = Array.from(n.childNodes).filter(c => c.nodeType === 3);
      if (!own.length) return;
      const txt = own.map(c => c.nodeValue).join('').trim();
      if (Object.prototype.hasOwnProperty.call(map, txt)) { own[0].nodeValue = String(map[txt]); own.slice(1).forEach(c => { c.nodeValue = ''; }); }
    });
  }
  function panel(o, ctx) {
    const pt = part(o);
    if (!pt) return P.emptyPanel(ctx.width, 80, ctx.pal, ctx.font, 'Artwork "' + o.src + '" is not loaded');
    const W = ctx.width, vb = pt.vb, k = W / vb[2], H = vb[3] * k;
    const s = P.svgRoot(W, H, ctx.pal);
    const inner = P.S('svg', { x: 0, y: 0, width: W, height: H, viewBox: vb.join(' '), overflow: 'hidden' }, s);
    const src = parsed(o, pt);
    if (!src) return P.emptyPanel(W, 80, ctx.pal, ctx.font, 'Artwork could not be read');
    Array.from(src.childNodes).forEach(n => inner.appendChild(document.importNode(n, true)));
    rewrite(inner, o.replace);
    (Array.isArray(o.added) ? o.added : []).forEach(a => {
      if (!a || a.t == null || a.t === '') return;
      const t = P.S('text', { x: +a.x || 0, y: +a.y || 0, 'font-size': (+a.size || 7) + 'px', 'text-anchor': a.anchor || 'start', 'font-family': 'ArialMT, Arial, Helvetica, sans-serif',
        'font-weight': a.weight || 'normal', 'font-style': a.style || 'normal', fill: a.fill || '#231f20' }, inner);
      t.textContent = String(a.t);
    });
    s.__art = { x0: vb[0], y0: vb[1], k };
    P.panelLabel(s, o.label, P.sty(o, ctx, 'circle'), ctx.pal);
    return s;
  }
  // the settings box: one line per item.   replace | old text | new text      add | text | x | y | size | anchor (start, middle, end) | weight | style | colour
  const toLines = o => Object.keys(o.replace || {}).map(k => 'replace | ' + k + ' | ' + o.replace[k])
    .concat((o.added || []).map(a => ['add', a.t, a.x, a.y, a.size, a.anchor || 'start', a.weight || 'normal', a.style || 'normal', a.fill || ''].join(' | '))).join('\n');
  function fromLines(txt) {
    const replace = {}, added = [];
    String(txt || '').split('\n').forEach(l => {
      const p = l.split('|').map(x => x.trim()); if (!p[0]) return;
      if (p[0] === 'replace' && p.length >= 3) replace[p[1]] = p.slice(2).join(' | ');
      else if (p[0] === 'add' && p.length >= 5) added.push({ t: p[1], x: +p[2], y: +p[3], size: +p[4], anchor: p[5] || 'start', weight: p[6] || 'normal', style: p[7] || 'normal', fill: p[8] || '' });
    });
    return { replace: Object.keys(replace).length ? replace : null, added: added.length ? added : null };
  }
  window.ART = { panel, part, toLines, fromLines };
})();
