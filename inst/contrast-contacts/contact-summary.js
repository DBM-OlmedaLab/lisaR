/* Copyright (C) 2026 CSIC. Author: David Olmeda Casadomé. GPL-3. */
(() => {
  'use strict';
  const el = id => document.getElementById(id);
  const data = JSON.parse(el('contrast-contact-summary').textContent);
  const categories = new Map(data.categories.map(row => [row.category_id, row]));
  const parents = new Map(data.categories.filter(row => row.macrogroup_id)
    .map(row => [row.macrogroup_id, row.macrogroup_name || row.macrogroup_id]));
  const query = new URLSearchParams(location.search);
  const select = el('summary-direction');
  const direction = () => select.value;
  const geneDirection = el('gene-direction');
  const start = query.get('module_view');
  geneDirection.value = ['all', 'same', 'opposite'].includes(start) ? start : data.expected_direction;
  const cardParams = params => new URLSearchParams({...params, module_view:geneDirection.value});
  if (query.get('direction') === 'negative') select.value = 'negative';
  const endpointLabels = `A: ${data.labels.A} · B: ${data.labels.B}`;
  el('contrast-labels').textContent = endpointLabels;
  const geneLabels = document.createElement('p');
  geneLabels.textContent = endpointLabels;
  el('contact-genes').querySelector('h2').after(geneLabels);
  el('gene-query').value = query.get('gene') || '';
  const target = query.has('embedded') ? '_parent' : '_self';
  document.querySelector('header > a').target = target;
  for (const [id, name] of parents) {
    const a = document.createElement('a');
    a.textContent = name;
    a.href = 'index.html#' + cardParams({supercategory:id});
    a.target = target;
    const li = document.createElement('li');
    li.append(a);
    el('summary-parents').append(li);
    geneDirection.addEventListener('change', () => {
      a.href = 'index.html#' + cardParams({supercategory:id});
    });
  }
  el('summary-parents').parentElement.hidden = !parents.size;
  let page = 0;
  const sort = window.lisaContrastGeneSort();
  window.lisaContactHelp(document.querySelector('main'));

  function link(text, category, gene, title = '') {
    const node = document.createElement('a');
    const params = cardParams({category_id: category});
    if (gene) params.set('gene', gene);
    node.href = 'index.html#' + params;
    node.target = target;
    node.textContent = text;
    if (title) node.title = title;
    return node;
  }
  function plotTable(id, empty, rows) {
    const root = el(id);
    root.replaceChildren();
    if (!rows.length) {
      const p = document.createElement('p');
      p.textContent = empty;
      root.append(p);
      return null;
    }
    const table = document.createElement('table');
    root.append(table);
    return table;
  }
  function header(row, text, axis = 'col') {
    const th = document.createElement('th');
    th.scope = axis;
    if (text instanceof Node) th.append(text);
    else th.textContent = text;
    row.append(th);
    return th;
  }
  function tile(cell, value, max) {
    if (value == null) { cell.classList.add('unmeasured'); return; }
    const fraction = max > 0 ? value / max : 0;
    const low = [244,248,252], high = [33,101,164];
    cell.style.backgroundColor = 'rgb(' + low.map((v, i) =>
      Math.round(v + fraction * (high[i] - v))).join(',') + ')';
    cell.style.color = fraction > .65 ? '#fff' : '#203847';
  }
  function splitMatrix() {
    const rows = data.matrix.filter(x => x.direction === direction());
    const table = plotTable('matrix-results', 'No categories in this direction.', rows);
    const max = rows[0]?.scale_max || 0;
    el('matrix-scale').textContent = '0 to ' + (max * 100).toFixed(0) + '%';
    if (!table) return;
    const axis = rows.filter(row => row.side === 'diagonal');
    const head = table.createTHead().insertRow();
    header(head, 'Category');
    axis.forEach(row => header(head, link(row.column_position, row.column, '', row.column_name)));
    const body = table.createTBody();
    for (const category of axis) {
      const row = body.insertRow();
      header(row, link(category.row_name, category.row), 'row');
      for (const x of rows.filter(x => x.row === category.row)) {
        const cell = row.insertCell();
        if (x.side === 'diagonal') {
          cell.className = 'matrix-diagonal';
          continue;
        }
        const measure = x.between_share == null ? 'Unavailable' :
          (100 * x.between_share).toFixed(1) + '% distinct-set share';
        const label = `${x.side}: ${x.row_name} × ${x.column_name} · ${measure}`;
        tile(cell, x.between_share, max);
        const a = link(x.n_between_sets ?? '×', x.column, '', label);
        a.setAttribute('aria-label', label);
        cell.append(a);
      }
    }
  }
  function recurrence() {
    const rows = data.recurrence.filter(x => x.direction === direction());
    const table = plotTable('recurrence-results', 'No measurable leading-edge genes in this direction.', rows);
    const max = Math.max(0, ...rows.map(x => x.n_sets_with_gene ?? 0));
    el('recurrence-scale').textContent = '0 to ' + max + ' gene sets';
    if (!table) return;
    const axis = rows.filter(row => row.gene_position === 1);
    const head = table.createTHead();
    const groups = head.insertRow(), sides = head.insertRow();
    header(groups, 'Category'); header(sides, 'Gene');
    for (const x of axis) {
      if (x.side === 'A') header(groups, link(x.category_position, x.category_id, '', x.category_name)).colSpan = 2;
      header(sides, x.side).title = x.category_name;
    }
    const body = table.createTBody();
    const byGene = new Map();
    for (const x of rows) {
      if (!byGene.has(x.gene)) byGene.set(x.gene, []);
      byGene.get(x.gene).push(x);
    }
    for (const [gene, entries] of byGene) {
      const row = body.insertRow();
      const present = entries.find(x => x.n_sets_with_gene > 0);
      header(row, present ? link(gene, present.category_id, gene) : gene, 'row');
      for (const x of entries) {
        const cell = row.insertCell();
        const n = x.n_sets_with_gene;
        tile(cell, n, max);
        if (x.side === 'A') cell.classList.add('pair-start');
        const label = `${x.category_name}, ${x.side}, ${gene}: ${n ?? 'unavailable'}`;
        const a = link(n ?? '×', x.category_id, gene, label);
        a.setAttribute('aria-label', label);
        cell.append(a);
      }
    }
  }
  function geneTable() {
    const term = el('gene-query').value.trim().toLowerCase();
    const view = geneDirection.value;
    const visible = data.genes.filter(x => (view === 'all' || x.sign_class === view + ' sign') &&
      x.gene.toLowerCase().includes(term));
    const rows = sort.rows(visible);
    const size = 35;
    const table = plotTable('gene-results', 'No matching genes in this direction.', rows);
    el('gene-previous').disabled = page === 0;
    el('gene-next').disabled = (page + 1) * size >= rows.length;
    el('gene-page').textContent = rows.length ? `${page * size + 1} to ${Math.min(rows.length, (page + 1) * size)} of ${rows.length}` : '0 genes';
    if (!table) return;
    const head = table.createTHead().insertRow();
    const measures = ['log2FC_a', 'padj_a', 'log2FC_b', 'padj_b'];
    const deLabel = key => {
      const [field, side] = key.split('_');
      return field + ' ' + side.toUpperCase();
    };
    const columns = [['Gene', 'gene'], ...measures.map(key => [deLabel(key), key, true]),
      ['A sets', 'n_sets_a', true], ['B sets', 'n_sets_b', true], ['Sign class', 'sign_class'],
      ['Core', 'class'], ['Categories', 'categories']];
    for (const [label, key, numeric] of columns) {
      const th = header(head, label);
      sort.header(th, label, key, () => { page = 0; geneTable(); }, numeric);
      if (measures.includes(key)) {
        const side = key.slice(-1).toUpperCase();
        const fullLabel = label + ': ' + data.labels[side];
        th.title = fullLabel;
        th.firstChild.setAttribute('aria-label', fullLabel);
      }
    }
    const body = table.createTBody();
    for (const x of rows.slice(page * size, (page + 1) * size)) {
      const ids = x.categories.split(';').filter(Boolean);
      const row = body.insertRow();
      const gene = row.insertCell();
      if (ids.length) gene.append(link(x.gene, ids[0], x.gene));
      else gene.textContent = x.gene;
      for (const key of measures) {
        const value = window.lisaContactDEValue(x[key], key);
        const td = row.insertCell();
        td.append(value);
        if (value.title) td.title = value.title;
      }
      [x.n_sets_a, x.n_sets_b, x.sign_class, x.class]
        .forEach(text => { row.insertCell().textContent = text; });
      const cell = row.insertCell();
      cell.className = 'gene-categories';
      const names = ids.map(id => categories.get(id)?.category_display_name || id);
      cell.title = names.join(', ');
      const appendNames = (node, start, end) => {
        for (let i = start; i < end; i++) {
          if (i > start) node.append(', ');
          node.append(link(names[i], ids[i], x.gene, names[i]));
        }
      };
      const preview = 3;
      appendNames(cell, 0, Math.min(ids.length, preview));
      if (ids.length > preview) {
        const details = document.createElement('details');
        const more = document.createElement('summary');
        more.textContent = '+' + (ids.length - preview) + ' more';
        const remaining = document.createElement('div');
        appendNames(remaining, preview, ids.length);
        details.append(more, remaining);
        cell.append(' ', details);
      }
    }
  }
  function render() { page = 0; splitMatrix(); recurrence(); geneTable(); }
  select.onchange = () => { splitMatrix(); recurrence(); };
  geneDirection.addEventListener('change', render);
  el('gene-query').oninput = () => { page = 0; geneTable(); };
  el('gene-next').onclick = () => { page++; geneTable(); };
  el('gene-previous').onclick = () => { page--; geneTable(); };
  render();
})();
