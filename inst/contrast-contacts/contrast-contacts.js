/* Copyright (C) 2026 CSIC. Author: David Olmeda Casadomé. GPL-3. */
(() => {
  'use strict';
  const data = JSON.parse(document.getElementById('contrast-contacts-data').textContent);
  const node = (tag, text, css) => {
    const element = document.createElement(tag);
    if (text != null) element.textContent = text;
    if (css) element.className = css;
    return element;
  };
  const svg = (tag, attrs) => {
    const element = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (const [key, value] of Object.entries(attrs)) element.setAttribute(key, value);
    return element;
  };
  const panel = node('section', null, 'panel');
  panel.id = 'contact-modules';
  panel.hidden = true;
  panel.innerHTML = `<div class="contrast-contact-heading">
    <h2>Joint contrast modules <span data-help="contrastModules"></span></h2>
    <label>Direction view <select id="contact-direction"><option value="all">All</option>
    <option value="same">Same direction</option><option value="opposite">Opposite direction</option></select></label>
    <a id="contact-across" href="contacts.html">Gene contacts across categories</a></div>
    <p id="contact-sides"></p>
    <p id="contact-set-count" aria-live="polite"></p>
    <p id="contact-network-note"></p>
    <label id="contact-module-label">Module <select id="contact-module"></select></label>
    <div id="joint-card"></div>
    <p id="joint-figures"></p>
    <dialog id="contact-help" aria-labelledby="contact-help-title"><h2 id="contact-help-title"></h2>
    <div id="contact-help-text"></div><form method="dialog"><button autofocus>Close</button></form></dialog>`;
  const find = id => panel.querySelector('#' + id);
  const dropdown = find('contact-direction');
  const picker = find('contact-module');
  const card = find('joint-card');
  const categoryInfo = document.getElementById('category-info');
  dropdown.value = data.expected_direction;
  find('contact-sides').textContent = `A: ${data.labels.A} · B: ${data.labels.B}`;
  find('contact-network-note').textContent = data.network_note;
  document.getElementById('counts').after(panel);
  const aligned = document.getElementById('view-counts').closest('section');
  const details = node('details', null, 'panel');
  aligned.before(details);
  details.append(node('summary', 'Aligned leading-edge evidence'), aligned);
  aligned.classList.remove('panel');
  const formatHelp = (_, paragraphs) => paragraphs.join('').replaceAll('{core}',
    data.core_fraction === .5 ? 'half' : new Intl.NumberFormat('en', {style:'percent', maximumFractionDigits:12}).format(data.core_fraction));
  window.lisaContactHelp(panel, formatHelp);

  const categories = new Map(data.categories.map(row => [row.category_id, row]));
  const groups = new Map(data.categories.filter(row => row.macrogroup_id)
    .map(row => [row.macrogroup_id, row.macrogroup_name || row.macrogroup_id]));
  const link = (text, params) => {
    const a = node('a', text);
    a.href = '#' + new URLSearchParams({...params, module_view: dropdown.value});
    return a;
  };
  const fmt = x => x == null ? '-' : Number(x.toPrecision(4));
  const fraction = x => (x * 100).toLocaleString('en', {maximumFractionDigits:1}) + '%';
  function table(headers, rows, sortable) {
    const wrap = node('div', null, 'table-wrap');
    const t = node('table');
    const head = t.createTHead().insertRow();
    headers.forEach((text, i) => {
      const th = node('th', text);
      th.scope = 'col';
      head.append(th);
      sortable?.(th, text, i);
    });
    const body = t.createTBody();
    for (const values of rows) {
      const tr = body.insertRow();
      for (const value of values) {
        const td = tr.insertCell();
        if (value instanceof Node) {
          td.append(value);
          if (value.title) td.title = value.title;
        } else td.textContent = value;
      }
    }
    wrap.append(t);
    return wrap;
  }
  const measures = ['log2FC_a', 'padj_a', 'log2FC_b', 'padj_b'];
  const deLabels = measures.map(key => {
    const [field, side] = key.split('_');
    return field + ' ' + data.labels[side.toUpperCase()];
  });
  const fields = ['gene', 'n_sets_with_gene', 'fraction', 'fraction_a', 'fraction_b',
    'is_core', ...measures, 'statistic_a', 'statistic_b', 'gene_rank_a', 'gene_rank_b',
    'stat_source_a', 'stat_source_b', 'sign_class'];
  function download(name, columns, rows, label = name + ' TSV') {
    const a = node('button', label, 'link');
    a.type = 'button';
    const clean = value => String(value ?? 'NA').replace(/[\t\r\n]/g, ' ');
    a.onclick = () => {
      const tsv = [columns, ...rows()].map(row => row.map(clean).join('\t')).join('\n') + '\n';
      const url = URL.createObjectURL(new Blob([tsv], {type:'text/tab-separated-values;charset=utf-8'}));
      const file = node('a');
      file.href = url;
      file.download = [selection.type, selection.id, dropdown.value, picker.value,
        name.toLowerCase().replaceAll(' ', '-')].join('_') + '.tsv';
      document.body.append(file);
      file.click();
      file.remove();
      setTimeout(() => URL.revokeObjectURL(url), 5000);
    };
    return a;
  }
  function network(module) {
    const graph = svg('svg', {viewBox:'0 0 440 440', role:'img',
      'aria-label':'Joint contrast gene set network'});
    const byId = new Map(module.nodes.map(n => [n.set_id, n]));
    const x = n => n.draw_x * 440, y = n => (1 - n.draw_y) * 440;
    for (const e of module.edges) {
      const a = byId.get(e.set_a), b = byId.get(e.set_b);
      graph.append(svg('line', {x1:x(a), y1:y(a), x2:x(b), y2:y(b),
        stroke:'#9caebc', 'stroke-width':.6 + 3 * e.similarity}));
    }
    const max = Math.max(1, ...module.nodes.map(n => n.le_n));
    for (const n of module.nodes) {
      const cx = x(n), cy = y(n), r = 6 + 11 * Math.sqrt(n.le_n / max);
      const group = svg('g', {class:'joint-node'});
      const title = svg('title', {});
      title.textContent = `#${n.node_number} ${n.set_label}, NES A ${fmt(n.nes_a)}, NES B ${fmt(n.nes_b)}`;
      group.append(title);
      for (const [side, sweep] of [['a', 0], ['b', 1]]) {
        group.append(svg('path', {d:`M ${cx} ${cy-r} A ${r} ${r} 0 0 ${sweep} ${cx} ${cy+r} Z`,
          fill:n['colour_' + side], 'data-side':side}));
      }
      group.append(svg('circle', {cx, cy, r, fill:'none', stroke:'#263d51',
        'stroke-width':n.medoid ? 3 : 1}));
      graph.append(group);
    }
    for (const n of module.nodes) {
      const bx = n.badge_x * 440, by = (1 - n.badge_y) * 440;
      graph.append(svg('line', {x1:x(n), y1:y(n), x2:bx, y2:by, stroke:'#687785'}));
      graph.append(svg('circle', {cx:bx, cy:by, r:8, fill:'white', stroke:'#687785'}));
      const label = svg('text', {x:bx, y:by, 'text-anchor':'middle', 'dominant-baseline':'central', 'font-size':10});
      label.textContent = n.node_number;
      graph.append(label);
    }
    return graph;
  }
  let selection, modules = [];
  function moduleCard(module) {
    const description = node('h3', module.id + ' · ' + module.label);
    const graph = node('div', null, 'joint-network');
    const legend = node('p', 'Left = A; right = B. ');
    for (const [css, text] of [['pos','Positive NES'], ['neg','Negative NES'], ['none','Not significant']]) {
      legend.append(' ', node('span', text, 'joint-legend-' + css));
    }
    graph.append(legend, network(module), table(['#', 'Gene set', 'Collection', 'NES A', 'NES B', 'LE A', 'LE B'],
      module.nodes.map(n => [n.node_number, n.set_label, n.collection_tag,
        fmt(n.nes_a), fmt(n.nes_b), fmt(n.le_a), fmt(n.le_b)])));
    const nodeFields = Object.keys(module.nodes[0]);
    const edgeFields = ['set_a', 'set_b', 'intersection_n', 'jaccard', 'overlap_coef', 'similarity'];
    graph.append(download('Network', ['record', ...nodeFields, ...edgeFields], () => [
      ...module.nodes.map(n => ['node', ...nodeFields.map(key => n[key]), ...edgeFields.map(() => null)]),
      ...module.edges.map(e => ['edge', ...nodeFields.map(() => null), ...edgeFields.map(key => e[key])])
    ], 'Download data (TSV)'));
    const coreHeading = node('h3', 'Core genes ');
    const slot = node('span');
    slot.dataset.help = 'contrastCore';
    coreHeading.append(slot);
    const core = module.genes.filter(g => g.is_core);
    const coreTable = node('div');
    const expanded = node('details');
    expanded.append(node('summary', 'Show all genes'));
    const extendedTable = node('div');
    const leading = Object.fromEntries(['a','b'].map(side => [side, new Map(module.nodes.map(n =>
      [n.set_id, new Set([data.leading[side]?.[n.set_id] ?? []].flat())]))]));
    const edge = (g, n) => ['', 'A', 'B', 'both'][Number(leading.a.get(n.set_id).has(g)) +
      2 * Number(leading.b.get(n.set_id).has(g))];
    const metrics = g => [g.gene, fraction(g.fraction_a), fraction(g.fraction_b),
      ...measures.map(key => window.lisaContactDEValue(g[key], key)), g.sign_class];
    const headers = () => ['Gene', 'Fraction A', 'Fraction B', ...deLabels, 'Class'];
    const coreSort = window.lisaContrastGeneSort(), extendedSort = window.lisaContrastGeneSort();
    const keys = ['gene', 'fraction_a', 'fraction_b', ...measures, 'sign_class'];
    const value = (row, key) => typeof key === 'number' ? edge(row.gene, module.nodes[key]) :
      row[key];
    const sortHeader = (sort, render) => (th, label, i) =>
      sort.header(th, label, keys[i] ?? i - keys.length, render, i >= 1 && i <= 6);
    function drawExtended() {
      extendedTable.replaceChildren(table([...headers(), ...module.nodes.map(n => String(n.node_number))],
        extendedSort.rows(module.genes, value).map(g => [...metrics(g), ...module.nodes.map(n => edge(g.gene, n))]),
        sortHeader(extendedSort, drawExtended)));
    }
    function drawCore() {
      coreTable.replaceChildren(core.length ? table(headers(), coreSort.rows(core, value).map(metrics),
        sortHeader(coreSort, drawCore)) :
        node('p', 'No core genes in this module.'));
      if (expanded.open) drawExtended();
    }
    expanded.ontoggle = () => { if (expanded.open) drawExtended(); };
    const values = g => fields.map(key => g[key]);
    expanded.append(extendedTable, download('All genes', [...fields, ...module.nodes.map(n => n.set_id)],
      () => module.genes.map(g => [...values(g), ...module.nodes.map(n => edge(g.gene, n))])));
    card.replaceChildren(description, graph, coreHeading, coreTable,
      download('Core genes', fields, () => core.map(values)), expanded);
    window.lisaContactHelp(card, formatHelp, panel);
    drawCore();
  }
  function render(type, id, gene) {
    selection = {type, id, gene};
    panel.hidden = false;
    const view = data.cards[type]?.[id]?.[dropdown.value];
    modules = view?.cards ?? [];
    find('contact-set-count').textContent = `${view?.n_sets ?? 0} gene sets · ${modules.length} modules`;
    find('contact-module-label').hidden = !modules.length;
    find('contact-network-note').hidden = !modules.length;
    picker.replaceChildren(...modules.map(m => new Option(m.id + ' · ' + m.label +
      ' (' + m.nodes.length + ')', m.id)));
    const match = gene && modules.find(m => m.genes.some(g => g.gene === gene));
    if (match) picker.value = match.id;
    if (modules.length) moduleCard(match || modules[0]);
    else card.replaceChildren(node('p', 'No significant gene sets in this view.'));
    find('contact-across').href = 'contacts.html?' + new URLSearchParams({module_view:dropdown.value});
    const stem = 'joint_' + type + '_' + dropdown.value;
    const full = stem + '_full';
    const links = [['Module PDF', stem + '.pdf'], ['PNG preview', stem + '.png'],
      ['Source TSV', data.figure_sources[stem + '.pdf']], ['Extended PDF', full + '.pdf'],
      ['Extended PNG preview', full + '.png'], ['Extended source TSV', data.figure_sources[full + '.pdf']]];
    find('joint-figures').replaceChildren(...links.flatMap(([text, file], i) => {
      const a = node('a', text);
      a.href = 'figures/' + file;
      return i ? [' · ', a] : [a];
    }));
  }
  picker.onchange = () => moduleCard(modules[picker.selectedIndex]);
  dropdown.onchange = () => {
    if (!selection) return;
    const params = new URLSearchParams(location.hash.slice(1));
    params.set('module_view', dropdown.value);
    try { history.replaceState(null, '', '#' + params); } catch (_) { /* Offline URL may be fixed. */ }
    render(selection.type, selection.id, selection.gene);
  };

  window.lisaContrastContactView = {
    view(value) {
      if (['all', 'same', 'opposite'].includes(value)) dropdown.value = value;
      return dropdown.value;
    },
    category(id, gene) {
      document.querySelector('main').classList.remove('contrast-supercategory');
      const category = categories.get(id);
      const group = category?.macrogroup_id;
      if (groups.has(group)) {
        const parentLink = document.createElement('p');
        parentLink.append(link(groups.get(group) + ' → open supercategory card', {supercategory: group}));
        categoryInfo.append(parentLink);
      }
      render('category', id, gene);
    },
    gene(gene) {
      if (selection) render(selection.type, selection.id, gene);
    },
    supercategory(id, gene) {
      if (!groups.has(id)) return null;
      document.querySelector('main').classList.add('contrast-supercategory');
      const title = document.createElement('h2');
      title.textContent = groups.get(id);
      const list = document.createElement('ul');
      for (const child of categories.values()) {
        if (child.macrogroup_id !== id) continue;
        const item = document.createElement('li');
        item.append(link(child.category_display_name, {category_id: child.category_id, ...(gene && {gene})}));
        list.append(item);
      }
      categoryInfo.replaceChildren(title, list);
      render('supercategory', id, gene);
      return groups.get(id);
    },
    clear() {
      panel.hidden = true;
      selection = null;
      document.querySelector('main').classList.remove('contrast-supercategory');
    }
  };
})();
