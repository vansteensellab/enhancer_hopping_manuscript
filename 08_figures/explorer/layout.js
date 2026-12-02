/* Figure layout as a tree:  {k:'col', c:[...]} stacks children vertically, {k:'row', c:[...]} places them
   side by side (each child has a width weight w), {k:'p', id} is a panel. The root is always a 'col'.
   All operations mutate the tree in place and keep it normalised (no empty or single-child containers,
   no row directly inside a row or col inside a col). */
(function () {
  'use strict';
  const L = {};

  L.leaf = id => ({ k: 'p', id, w: 1 });
  L.panels = function (node, out) {           // panel ids in reading order
    out = out || [];
    if (node.k === 'p') out.push(node.id); else node.c.forEach(ch => L.panels(ch, out));
    return out;
  };
  L.find = function (node, id, parent) {       // -> {node, parent, index}
    if (node.k === 'p') return node.id === id ? { node, parent, index: parent ? parent.c.indexOf(node) : -1 } : null;
    for (const ch of node.c) { const r = L.find(ch, id, node); if (r) return r; }
    return null;
  };
  L.parentOf = function (root, target) {       // container that holds `target` (a node)
    if (root.k === 'p') return null;
    if (root.c.includes(target)) return root;
    for (const ch of root.c) { const r = L.parentOf(ch, target); if (r) return r; }
    return null;
  };
  L.normalise = function (node, isRoot) {
    if (node.k === 'p') return node;
    node.c = node.c.map(ch => L.normalise(ch, false)).filter(ch => ch && (ch.k === 'p' || ch.c.length));
    // lift grandchildren of the same kind (row in row, col in col)
    const flat = [];
    node.c.forEach(ch => {
      if (ch.k === node.k) {
        const s = ch.c.reduce((a, g) => a + (g.w || 1), 0);
        ch.c.forEach(g => { g.w = (g.w || 1) / s * (ch.w || 1); flat.push(g); });
      }
      else flat.push(ch);
    });
    node.c = flat;
    if (!isRoot && node.c.length === 1) { const only = node.c[0]; only.w = node.w || 1; return only; }
    return node;
  };
  L.remove = function (root, id) {
    const f = L.find(root, id); if (!f || !f.parent) return null;
    f.parent.c.splice(f.index, 1);
    const r = L.normalise(root, true);
    if (r !== root) Object.assign(root, r);
    return f.node;
  };
  // the smallest node holding exactly these panels (a panel, or a row / column of several)
  L.nodeOf = function (root, ids) {
    const want = ids.slice().sort().join('|');
    let best = null;
    (function walk(n) { const have = L.panels(n).slice().sort().join('|'); if (have === want) best = n; if (n.k !== 'p') n.c.forEach(walk); })(root);
    return best;
  };
  // the chain of nodes from a panel up to the root: [panel, its container, ...]
  L.chain = function (root, id) {
    const out = []; let f = L.find(root, id); if (!f) return out;
    let n = f.node; out.push(n);
    while (n !== root) { const par = L.parentOf(root, n); if (!par) break; out.push(par); n = par; }
    return out;
  };
  // put panel `id` next to the node holding the panels `tIds` (one panel, or a whole row / column): side = 'left' | 'right' | 'above' | 'below'
  L.placeAt = function (root, id, tIds, side) {
    if (!tIds.length || tIds.includes(id)) return false;
    const moved = L.remove(root, id) || L.leaf(id);
    moved.w = 1;
    const node = L.nodeOf(root, tIds); if (!node) { root.c.push(moved); return true; }
    const kind = side === 'left' || side === 'right' ? 'row' : 'col';
    const before = side === 'left' || side === 'above';
    if (node === root) {                                   // the whole figure
      if (kind === 'col') { if (before) root.c.unshift(moved); else root.c.push(moved); }
      else { const inner = { k: 'col', c: root.c, w: 1 }; root.c = [{ k: 'row', c: before ? [moved, inner] : [inner, moved], w: 1 }]; }
    } else {
      const par = L.parentOf(root, node), index = par.c.indexOf(node);
      if (par.k === kind) par.c.splice(index + (before ? 0 : 1), 0, moved);
      else {
        const wrap = { k: kind, c: before ? [moved, node] : [node, moved], w: node.w || 1 };
        node.w = 1;
        par.c[index] = wrap;
      }
    }
    const r = L.normalise(root, true); if (r !== root) Object.assign(root, r);
    return true;
  };
  // put panel `id` next to panel `targetId`: side = 'left' | 'right' | 'above' | 'below'
  L.place = function (root, id, targetId, side) {
    if (id === targetId) return;
    if (!L.find(root, targetId)) { const moved = L.remove(root, id) || L.leaf(id); moved.w = 1; root.c.push(moved); return; }
    L.placeAt(root, id, [targetId], side);
  };
  L.swap = function (root, a, b) {
    const fa = L.find(root, a), fb = L.find(root, b); if (!fa || !fb) return;
    fa.node.id = b; fb.node.id = a;
  };
  // move a panel one step within the nearest container of the given kind ('row' for left/right, 'col' for up/down)
  L.step = function (root, id, dir) {
    const kind = dir === 'left' || dir === 'right' ? 'row' : 'col', d = dir === 'left' || dir === 'up' ? -1 : 1;
    let f = L.find(root, id); if (!f) return false;
    let node = f.node, par = f.parent;
    while (par && par.k !== kind) { node = par; par = L.parentOf(root, par); }
    if (!par) return false;
    const i = par.c.indexOf(node), j = i + d;
    if (j < 0 || j >= par.c.length) return false;
    [par.c[i], par.c[j]] = [par.c[j], par.c[i]];
    return true;
  };
  // the node whose width weight controls a panel's width: the panel itself or its nearest ancestor inside a row
  L.widthNode = function (root, id) {
    let f = L.find(root, id); if (!f) return null;
    let node = f.node, par = f.parent;
    while (par && par.k !== 'row') { node = par; par = L.parentOf(root, par); }
    return par ? { node, row: par } : null;
  };

  // Layout geometry: returns {boxes: [{id, x, y, w, h}], H} given a function height(id, width) and gaps (px).
  // Optional settings on any node (all in mm, `mm` = pixels per mm): node.m = {t, r, b, l} extra space around it (negative pulls it closer),
  // node.gap = the gap between the children of this row / column (instead of the figure's), node.va = 'top' | 'middle' | 'bottom' (how it sits in a row taller than itself).
  L.geometry = function (root, W, heightOf, gapX, gapY, mm) {
    const out = [], u = mm || 0;
    function lay(node, x, y, w) {
      const mg = node.m || {}, ml = (mg.l || 0) * u, mr = (mg.r || 0) * u, mt = (mg.t || 0) * u, mb = (mg.b || 0) * u;
      x += ml; y += mt; w = Math.max(20, w - ml - mr);
      let h;
      if (node.k === 'p') { h = heightOf(node.id, w); out.push({ id: node.id, x, y, w, h }); }
      else if (node.k === 'col') {
        const g = node.gap != null ? node.gap * u : gapY;
        let yy = y; node.c.forEach((ch, i) => { yy += lay(ch, x, yy, w) + (i < node.c.length - 1 ? g : 0); });
        h = yy - y;
      } else {
        const g = node.gap != null ? node.gap * u : gapX;
        const tot = node.c.reduce((s, ch) => s + (ch.w || 1), 0), avail = w - g * (node.c.length - 1);
        let xx = x, hmax = 0; const spans = [];
        node.c.forEach(ch => { const cw = avail * (ch.w || 1) / tot, i0 = out.length, hh = lay(ch, xx, y, cw); spans.push([ch, i0, out.length, hh]); hmax = Math.max(hmax, hh); xx += cw + g; });
        spans.forEach(([ch, i0, i1, hh]) => { const d = ch.va === 'bottom' ? hmax - hh : ch.va === 'middle' ? (hmax - hh) / 2 : 0; if (d) for (let i = i0; i < i1; i++) out[i].y += d; });
        h = hmax;
      }
      return h + mt + mb;
    }
    const H = lay(root, 0, 0, W);
    return { boxes: out, H };
  };

  // Convert the v2 board (columns + span) into a tree
  L.fromColumns = function (panels, ncols, widths) {
    const root = { k: 'col', c: [] };
    let band = null;
    panels.forEach(p => {
      if (p.hidden) return;
      if (p.span === 'all') { root.c.push(L.leaf(p.id)); band = null; return; }
      if (!band) {
        band = { k: 'row', c: Array.from({ length: ncols }, (_, i) => ({ k: 'col', c: [], w: (widths || [])[i] || 1 })) };
        root.c.push(band);
      }
      band.c[Math.min(p.col || 0, ncols - 1)].c.push(L.leaf(p.id));
    });
    const r = L.normalise(root, true);
    return r.k === 'col' ? r : { k: 'col', c: [r] };
  };

  window.Layout = L;
})();
