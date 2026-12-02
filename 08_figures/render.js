/* Renders one saved figure of the figure tool for printing: every panel on a page of its own, at the size it has in the figure.
   render.html loads the figure tool (explorer/) and the figure (figures/<name>.js, which sets window.NLE_FIGURE); render_figures.R
   prints the page to PDF with headless Chrome.

   The figure is composed exactly as the figure tool composes it (Composer.boardSvg: the same panels, layout, fonts and text edits)
   and then cut along the boxes of its layout: a page shows what the figure shows inside one panel's box (the part of a panel that
   reaches out of its box on the left included). A legend or key that was moved out of its panel appears on the page of the box it
   was moved into, as in the figure; a blank box that holds such legends gets a page of its own ("keys"), blank boxes without any
   are left out, and anything moved outside the figure stays invisible, as it is in the figure. Pages come in the order of the panel
   letters. Each page is as large as its box, in millimetres, so a panel prints at the size it has in the figure.
   ?full=1 prints the whole figure on one page instead. */
(function () {
  'use strict';
  const SVGNS = 'http://www.w3.org/2000/svg';
  const done = (msg, ok) => { document.title = (ok ? 'READY ' : 'ERROR ') + msg; const p = document.createElement('pre'); p.id = 'RENDER_STATUS'; p.textContent = msg; p.style.display = 'none'; document.body.appendChild(p); };
  function render() {
    const F = window.NLE_FIGURE, C = window.Composer, L = window.Layout;
    if (!F || !F.board) return done('no figure (figures/<name>.js sets window.NLE_FIGURE)', false);
    if (!C || !C.boardSvg || !L) return done('the figure tool did not load', false);
    const b = JSON.parse(JSON.stringify(F.board)), MM = C.MM;
    const { svg, W, H } = C.boardSvg(b);
    // the panels in the order the composer appends them (the layout's box order does not depend on the panel heights)
    const ids = L.geometry(b.root, W, () => 10, 1, 1, MM).boxes.map(bx => bx.id);
    const nested = Array.from(svg.children).filter(e => e.tagName.toLowerCase() === 'svg');
    if (nested.length !== ids.length) return done(`panels: ${nested.length} drawn, ${ids.length} in the layout`, false);
    // measure in a live copy
    const host = document.createElement('div'); host.style.cssText = 'position:absolute;left:0;top:0;visibility:hidden';
    svg.setAttribute('width', W); svg.setAttribute('height', H); host.appendChild(svg); document.body.appendChild(host);
    const rectOf = el => {
      if (el.tagName.toLowerCase() === 'svg') { const x = +el.getAttribute('x') || 0, y = +el.getAttribute('y') || 0; return { x0: x, y0: y, x1: x + (+el.getAttribute('width') || 0), y1: y + (+el.getAttribute('height') || 0) }; }
      let bb; try { bb = el.getBBox(); } catch (e) { return null; }
      const m = /translate\(\s*([-\d.e]+)[ ,]+([-\d.e]+)\s*\)/.exec(el.getAttribute && el.getAttribute('transform') || ''), dx = m ? +m[1] : 0, dy = m ? +m[2] : 0;
      return { x0: bb.x + dx, y0: bb.y + dy, x1: bb.x + bb.width + dx, y1: bb.y + bb.height + dy };
    };
    const meets = (a, r) => a && a.x1 > r.x0 && a.x0 < r.x1 && a.y1 > r.y0 && a.y0 < r.y1 && a.x1 > a.x0 && a.y1 > a.y0;
    const children = Array.from(svg.children).filter(e => e.tagName.toLowerCase() !== 'rect' || e !== svg.firstElementChild);
    const items = children.map(el => ({ el, r: rectOf(el), panel: el.tagName.toLowerCase() === 'svg' ? ids[nested.indexOf(el)] : el.__panel || null }));
    const pages = [];
    if (new URLSearchParams(location.search).get('full') === '1') {
      pages.push({ id: 'figure', label: '', type: 'figure', r: { x0: 0, y0: 0, x1: W, y1: H }, nodes: Array.from(svg.childNodes) });
    } else ids.forEach((id, i) => {
      const p = b.panels[id]; if (!p) return;
      const box = items.find(it => it.el === nested[i]).r;
      const r = { x0: Math.max(0, box.x0), y0: Math.max(0, box.y0), x1: Math.min(W, box.x1), y1: Math.min(H, box.y1) };
      // what the figure draws inside this box: the panel itself, and whatever was moved into it from elsewhere
      const inside = items.filter(it => it.el === nested[i] || (it.el.tagName.toLowerCase() !== 'svg' && meets(it.r, r)));
      if (p.type === 'blank' && !inside.some(it => it.el !== nested[i])) return;     // an empty blank box
      // a legend that starts in this box but runs out of it is shown whole (within the figure's edges)
      inside.forEach(it => { if (it.el !== nested[i] && it.el.__panel && it.r) { r.x0 = Math.max(0, Math.min(r.x0, it.r.x0)); r.y0 = Math.max(0, Math.min(r.y0, it.r.y0)); r.x1 = Math.min(W, Math.max(r.x1, it.r.x1)); r.y1 = Math.min(H, Math.max(r.y1, it.r.y1)); } });
      pages.push({ id, label: p.type === 'blank' ? '' : (p.label || ''), type: p.type === 'blank' ? 'keys' : p.type, r, nodes: inside.map(it => it.el) });
    });
    // pages in the order of the panel letters (A, B, C ...); unlettered panels and the keys after them, in the order of the layout
    const key = pg => (pg.label ? '0' + pg.label.toUpperCase().padStart(4, ' ') : '1');
    pages.forEach((pg, k) => { pg.k = k; });
    pages.sort((a, c) => (key(a) < key(c) ? -1 : key(a) > key(c) ? 1 : a.k - c.k));
    // the print document: one page per box, sized to it
    const css = ['html, body { margin: 0; padding: 0; background: #fff; }', '.page { display: block; overflow: hidden; break-after: page; }', '.page:last-child { break-after: auto; }'];
    const out = document.createElement('div');
    pages.forEach((pg, k) => {
      const w = pg.r.x1 - pg.r.x0, h = pg.r.y1 - pg.r.y0, wMM = w / MM, hMM = h / MM, name = 'p' + k;
      css.push(`@page ${name} { size: ${wMM.toFixed(3)}mm ${hMM.toFixed(3)}mm; margin: 0; }`, `.page.${name} { page: ${name}; width: ${wMM.toFixed(3)}mm; height: ${hMM.toFixed(3)}mm; }`);
      const root = document.createElementNS(SVGNS, 'svg');
      root.setAttribute('xmlns', SVGNS); if (svg.getAttribute('font-family')) root.setAttribute('font-family', svg.getAttribute('font-family'));
      root.setAttribute('viewBox', `${pg.r.x0} ${pg.r.y0} ${w} ${h}`);
      root.setAttribute('width', wMM.toFixed(3) + 'mm'); root.setAttribute('height', hMM.toFixed(3) + 'mm'); root.style.display = 'block';
      const bg = document.createElementNS(SVGNS, 'rect');
      bg.setAttribute('x', pg.r.x0); bg.setAttribute('y', pg.r.y0); bg.setAttribute('width', w); bg.setAttribute('height', h); bg.setAttribute('fill', '#ffffff');
      root.appendChild(bg); pg.nodes.forEach(n => root.appendChild(n.cloneNode(true)));
      const div = document.createElement('div'); div.className = 'page ' + name; div.setAttribute('data-panel', pg.id); div.setAttribute('data-label', pg.label);
      div.appendChild(root); out.appendChild(div);
    });
    host.remove();
    document.body.innerHTML = '';
    const st = document.createElement('style'); st.textContent = css.join('\n'); document.head.appendChild(st);
    document.body.appendChild(out);
    done(`${F.name}: ${pages.length} pages (${pages.map(p => (p.label || '-') + ' ' + p.type + ' ' + ((p.r.x1 - p.r.x0) / MM).toFixed(1) + 'x' + ((p.r.y1 - p.r.y0) / MM).toFixed(1) + 'mm').join(', ')})`, true);
  }
  // the figure tool draws once all of its data scripts have run; give it the time the page needs to settle
  window.addEventListener('load', () => setTimeout(() => { try { render(); } catch (e) { done(e.message + ' ' + (e.stack || ''), false); } }, 3000));
})();
