/* Copyright (C) 2026 CSIC. Author: David Olmeda Casadomé. GPL-3. */
(() => {
  'use strict';
  const byId = id => document.getElementById(id);
  const read = name => JSON.parse(byId('contact-' + name).textContent);
  function el(tag, content, className) {
    const node = document.createElement(tag);
    if (content != null) node.textContent = content;
    if (className) node.className = className;
    return node;
  }

  function svg(tag, attrs, text) {
    const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
    Object.entries(attrs).forEach(([key, value]) => node.setAttribute(key, value));
    if (text != null) node.textContent = text;
    return node;
  }

  function button(text, action, className = 'link') {
    const node = el('button', text, className);
    node.type = 'button';
    node.addEventListener('click', action);
    return node;
  }

  // One help dictionary serves the collection viewer and both kinds of module cards.
  const helpContent = {
    ordering: ["Gene order",
      "<p><strong>Recurrence.</strong> Genes are listed by how many enriched gene sets have them in their leading edge, and in how many categories those gene sets fall. Genes that belong to many annotated pathways, such as TNF or STAT3, tend to come first.</p>",
      "<p><strong>Specificity.</strong> Genes are listed by how much more often they appear in leading edges than you would expect from the number of gene sets they belong to. A value of 2 means the gene is in twice as many leading edges as expected. This brings forward genes that are less annotated but repeatedly appear in enriched sets’ leading edges.</p>",
      "<p><em>How the expected count is calculated:</em> for each enriched gene set that contains the gene, the chance that the gene is in its leading edge is the leading-edge size divided by the set size. The expected count adds up these chances. To keep small counts stable, 0.5 is added to the observed and the expected count before dividing.</p>"],
    genes: ["Genes table",
      "<p>Each row is a gene found in the leading edge of at least one enriched gene set in this collection.</p>",
      "<ul><li><strong>log2FC:</strong> log2 fold change in the differential expression table. <strong>padj:</strong> its adjusted P value.</li><li><strong>Leading-edge sets:</strong> enriched gene sets that have the gene in their leading edge. <strong>Categories</strong> and <strong>Supercategories</strong> count where those gene sets belong.</li><li><strong>Modules:</strong> groups of similar gene sets that contain the gene (see the category cards). The number in brackets counts the modules where it is a core gene, that is, present in at least {core} of the module's gene sets.</li><li><strong>Between-set contacts:</strong> pairs of categories that share the gene through different gene sets.</li></ul>",
      "<p>Select a gene to see every gene set that contains it, grouped by category.</p>"],
    matrix: ["Category matrix",
      "<p>Each tile compares two categories. <strong>The number</strong> counts the genes that appear in the leading edges of both categories, counting only genes supported by a different gene set on each side.</p>",
      "<p><strong>The colour</strong> shows that number as a fraction of all the leading-edge genes of the two categories together, so that large categories do not dominate. Darker tiles share a larger part of their signal.</p>",
      "<p>Click a tile to list the shared genes and, for each gene, the gene sets that contain it on each side. A gene marked <strong>same set only</strong> is shared only because one gene set is assigned to both categories.</p>",
      "<p><strong>Order:</strong> <em>Similarity</em> places categories that share more genes next to each other. <em>Supercategory</em> follows the LISA dictionary.</p>"],
    modules: ["Category card modules",
      "<p>A <strong>module</strong> is a group of gene sets in this category whose leading edges contain many of the same genes.</p>",
      "<p>In the network, each dot is one gene set, numbered as in the list beside it. Bigger dots have more leading-edge genes. A line joins two gene sets when they share at least {threshold} of all the genes in their two leading edges, and thicker lines mean more genes in common. For example, leading edges of 15 and 10 genes that share 9 genes contain 16 different genes, so they share 9 of 16 (0.56; this is the Jaccard index).</p>",
      "<p>Gene sets that share more genes sit closer together. Positions are an approximation in two dimensions, so the axes have no meaning.</p>",
      "<p>The ringed gene set is the one most similar to the rest of the module, and it gives the module its name. <strong>Core genes</strong> are present in at least {core} of the module's gene sets. <strong>Show all genes</strong> lists every leading-edge gene of the module and marks which gene sets contain it.</p>"],
    supermodules: ["Supercategory card modules",
      "<p>Modules here are built from all gene sets of the categories in this supercategory, so one module can join gene sets from different categories. Dot colour shows the category each gene set comes from; black dots belong to more than one category. Everything else reads as in the category cards.</p>"],
    contrastModules: ["Joint contrast modules",
      "<p>A joint module groups gene sets that share many leading-edge genes. Each set contributes its leading-edge genes from every side where it is significant.</p>",
      "<p>Each circle is one numbered gene set. Its left half shows A and its right half shows B. Red means positive NES, blue means negative NES, and grey means the set is not significant on that side.</p>",
      "<p><strong>All</strong> includes sets significant in either analysis. <strong>Same direction</strong> and <strong>Opposite direction</strong> include sets significant on both sides, grouped by whether their NES signs agree or differ. Modules are built anew in each view. The report starts with All unless the contrast specifies a different starting view.</p>"],
    contrastCore: ["Contrast core genes",
      "<p>A core gene appears in the combined leading edges of at least {core} of the module's gene sets. The A and B fractions show how many of all the module's sets have that gene in their leading edge on each side.</p>",
      "<p>log2FC is the log2 fold change in each differential expression table. padj is its adjusted P value. The class compares the signs of the fold changes. A only and B only mean a fold change is available on just that side.</p>",
      "<p>Genes start in sign-class order, then by the smaller padj and larger absolute log2FC across A and B. Click a column header to re-sort.</p>",
      "<p><strong>Show all genes</strong> lists every leading-edge gene and marks which sets contain it in A, B, or both.</p>"],
    contrastMatrix: ["Split category matrix",
      "<p>The number counts genes in both categories' leading edges, supported by a different gene set on each side. The colour shows that count as a fraction of all the leading-edge genes in the two categories together. Both halves use the same scale: darker tiles share a larger part of their signal. × marks a pair where one category has no measurable sets.</p>"],
    contrastRecurrence: ["Paired recurrence map",
      "<p>Each category has two columns, A and B. The map selects genes from both analyses, starting with genes shared by more pairs of categories through different gene sets. Darker tiles mean more gene sets with that gene in their leading edge. × marks a category with no measurable sets on that side.</p>"],
    contrastGenes: ["Genes in A and B",
      "<p>Each row is a gene found in the leading edge of at least one enriched gene set in A or B. log2FC is the log2 fold change in each differential expression table. padj is its adjusted P value. Sign class compares log2FC on the two sides; A only and B only mean a fold change is available on just that side. Same direction and Opposite direction filter by sign class. A sets and B sets count the enriched gene sets with the gene in their leading edge.</p>",
      "<p>Genes start in sign-class order, then by the smaller padj and larger absolute log2FC across A and B. Click a column header to re-sort.</p>",
      "<ul><li><strong>Core in both:</strong> the gene is core in at least one module on each side.</li><li><strong>Core in A only:</strong> the gene is core in an A module but in no B module.</li><li><strong>Core in B only:</strong> the gene is core in a B module but in no A module.</li><li><strong>Leading edge only:</strong> the gene is in a leading edge but is not core in any module on either side.</li></ul>"]
  };
  const missingDEHelp = "<p>NA: the differential expression table gives no value for this gene; DESeq2, for example, sets padj to NA for genes removed by independent filtering.</p>";
  const deHelpTopics = new Set(['genes', 'modules', 'supermodules', 'contrastCore', 'contrastGenes']);
  const percent = new Intl.NumberFormat('en', {style: 'percent', maximumFractionDigits: 12});

  function helpMarkup(paragraphs) {
    const {min_similarity, core_fraction, similarity, min_intersection} = catalog.meta;
    const share = (value, fallback) => value == null || !Number.isFinite(Number(value)) ?
      fallback : percent.format(Number(value));
    const core = Number(core_fraction) === 0.5 ? 'half' : share(core_fraction, 'the recorded fraction');
    let markup = paragraphs.join('').replaceAll('{core}', core)
      .replaceAll('{threshold}', share(min_similarity, 'the recorded fraction'));
    if (similarity === 'overlap') {
      markup = markup.replace('of all the genes in their two leading edges',
        'of the genes in the smaller leading edge');
    }
    if (Number(min_intersection) > 1) {
      markup = markup.replace('For example, leading edges',
        'A line also requires at least ' + Number(min_intersection) + ' shared genes. For example, leading edges');
    }
    return markup;
  }

  function installHelp(root, format = (_, paragraphs) => helpMarkup(paragraphs), dialogRoot = root) {
    const helpDialog = dialogRoot.querySelector('#contact-help');
    root.querySelectorAll('[data-help]').forEach(slot => {
      const topic = () => slot.dataset.help === 'modules' &&
        root.dataset.moduleScope === 'supercategory' ? 'supermodules' : slot.dataset.help;
      const trigger = button('?', () => {
        const [title, ...paragraphs] = helpContent[topic()];
        helpDialog.onclose = () => trigger.focus();
        byId('contact-help-title').textContent = title;
        // Only the static help dictionary and formatted numeric settings enter this markup.
        byId('contact-help-text').innerHTML = format(slot, paragraphs) + (deHelpTopics.has(topic()) ? missingDEHelp : '');
        helpDialog.showModal();
      }, 'help-button');
      trigger.setAttribute('aria-haspopup', 'dialog');
      trigger.setAttribute('aria-label', 'Help: ' + (slot.dataset.help === 'modules' ? 'Gene contact modules' : helpContent[slot.dataset.help][0]));
      trigger.setAttribute('aria-controls', helpDialog.id);
      slot.append(trigger);
    });
    helpDialog.onclick = event => {
      if (event.target !== helpDialog) return;
      const bounds = helpDialog.getBoundingClientRect();
      if (event.clientX < bounds.left || event.clientX > bounds.right ||
          event.clientY < bounds.top || event.clientY > bounds.bottom) helpDialog.close();
    };
  }

  // The same formatter is used by the single and paired endpoint views.
  const isDEField = field => typeof field === 'string' && /^(log2FC|padj)(_[ab])?$/.test(field);
  function deValue(value, field) {
    const node = el('span', null, 'de-value');
    if (!Number.isFinite(value)) {
      node.textContent = 'NA';
      node.title = 'Not available in the differential expression table';
      node.classList.add('de-unavailable');
      return node;
    }
    if (field.startsWith('log2FC')) {
      node.textContent = (value >= 0 ? '+' : '') + value.toFixed(2);
      if (value !== 0) node.classList.add(value > 0 ? 'stat-pos' : 'stat-neg');
    } else {
      node.textContent = value === 0 ? '0' : value < 0.001 ?
        value.toExponential(1).replace(/e([+-])(\d)$/, (_, sign, digit) => 'e' + sign + '0' + digit) : value.toPrecision(2);
    }
    return node;
  }
  window.lisaContactDEValue = deValue;
  window.lisaContrastGeneSort = () => {
    let key, descending;
    return {
      header(th, label, field, refresh, numeric = false) {
        if (isDEField(field)) th.classList.add('de-value');
        if (key === field) th.setAttribute('aria-sort', descending ? 'descending' : 'ascending');
        th.replaceChildren(button(label, () => {
          descending = key === field ? !descending : numeric && !String(field).startsWith('padj');
          key = field;
          const container = th.closest('table').parentElement;
          const parent = container.parentElement;
          refresh();
          // Redrawing replaces the button; keep keyboard focus on the header.
          (container.isConnected ? container : parent)?.querySelector('[aria-sort] button')?.focus();
        }));
      },
      rows(rows, value = (row, field) => row[field]) {
        if (key == null) return rows;
        return [...rows].sort((a, b) => {
          const x = value(a, key), y = value(b, key);
          const missing = v => v == null || (isDEField(key) && !Number.isFinite(v));
          if (missing(x) || missing(y)) return Number(missing(x)) - Number(missing(y));
          return (descending ? -1 : 1) * (x < y ? -1 : Number(x > y));
        });
      }
    };
  };
  if (document.currentScript.dataset.helpOnly) {
    window.lisaContactHelp = (root, format = (_, paragraphs) => paragraphs.join(''), dialogRoot = root) =>
      installHelp(root, format, dialogRoot);
    return;
  }
  const {catalog, directions} = window.lisaContactData;
  const geometry = window.lisaContactGeometry;
  const cardMode = Boolean(geometry);
  const {collectionViewer: collectionHref} = document.currentScript.dataset;
  const panelNames = ['genes', 'matrix'];
  const directionCache = new Map();
  const pageSize = 40;
  const palette = ['#3b7498', '#946c33', '#477865', '#74589b', '#a05265', '#547c36', '#6a7581', '#337f82', '#b0643a', '#5a689e', '#956f81'];
  const count = new Intl.NumberFormat('en', {maximumFractionDigits: 0});
  const cmp = (a, b) => (a > b) - (a < b);
  function displayNames(names, ids) {
    const labels = names.map((name, i) => name || ids[i]);
    const usage = new Map();
    labels.forEach(label => usage.set(label, (usage.get(label) || 0) + 1));
    return labels.map((label, i) => usage.get(label) > 1 ? label + ' (' + ids[i] + ')' : label);
  }
  const categoryNames = displayNames(catalog.categories.category_name, catalog.categories.category_id);
  const parentNames = displayNames(catalog.parents.supercategory_name, catalog.parents.supercategory_id);
  const category = id => categoryNames[id];
  const parent = id => id == null ? 'No supercategory' : parentNames[id];
  const parentOf = id => catalog.categories.parent[id];
  const symbol = id => catalog.symbols[id];
  const scopeKey = (type, id) => type + ':' + id;
  const pairKey = (view, a, b) => view + ':' + Math.min(a, b) + ':' + Math.max(a, b);
  const color = id => id == null ? '#7d8792' : palette[id % palette.length];
  let data, view = 'genes', page = 0, selectedGene = null, selectedCell = null;
  let sortField = 'default', sortAscending = false;
  const geneOrder = cardMode ? null : byId('gene-order');
  if (geneOrder) geneOrder.value = catalog.meta.gene_order === 'specificity' ? 'specificity' : 'recurrence';

  const directionName = () => byId('direction').value;
  const directionTag = () => directionName().slice(0, 3);
  const viewName = mode => mode === 0 ? 'all' : 'core';
  const catId = id => catalog.categories.category_id[id];
  const parentId = id => catalog.parents.supercategory_id[id];
  const setId = id => catalog.set_ids[id];

  function cardHref(type, id, gene) {
    if (!catalog.category_evidence || id == null) return null;
    const params = new URLSearchParams({direction: directionName()});
    if (gene != null) params.set('gene', symbol(gene));
    const hash = type === 0 ? 'category-' + encodeURIComponent(catId(id)) :
      'supercategory=' + encodeURIComponent(parentId(id));
    return catalog.category_evidence + '?' + params + '#' + hash;
  }

  function cardLink(type, id, label, gene) {
    const href = cardHref(type, id, gene);
    const node = el(href ? 'a' : 'span', label);
    if (href) node.href = href;
    return node;
  }

  function makeTsv(fields, records) {
    const escape = value => value == null ? '' : typeof value === 'boolean' ? String(value).toUpperCase() :
      String(value).replaceAll('\t', '\\t').replaceAll('\r', '\\r').replaceAll('\n', '\\n');
    return fields.join('\t') + '\n' +
      records.map(row => fields.map(field => escape(row[field])).join('\t') + '\n').join('');
  }

  function saveTsv(name, fields, rows) {
    const url = URL.createObjectURL(new Blob([makeTsv(fields, rows)], {type: 'text/tab-separated-values;charset=utf-8'}));
    const link = el('a');
    link.href = url;
    link.download = name + '.tsv';
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function downloadButton(action) {
    return button('Download data (TSV)', action, 'download-data');
  }

  function focusDetail(node, scroll) {
    node.hidden = false;
    if (scroll) {
      node.tabIndex = -1;
      node.focus({preventScroll: true});
      node.scrollIntoView({block: 'start'});
    }
  }

  function table(labels, rows) {
    const grid = el('table');
    const head = grid.createTHead().insertRow();
    labels.forEach(label => {
      const th = el('th', typeof label === 'string' ? label : null);
      th.scope = 'col';
      if (typeof label !== 'string') th.append(label.node);
      if (label.de) th.classList.add('de-value');
      if (label.sort) th.setAttribute('aria-sort', label.sort);
      head.append(th);
    });
    const body = grid.createTBody();
    rows.forEach(cells => {
      const row = body.insertRow();
      cells.forEach(value => {
        const td = row.insertCell();
        if (value instanceof Node) {
          td.append(value);
          if (value.classList.contains('de-unavailable')) td.title = value.title;
        }
        else if (typeof value === 'number') {
          td.className = 'num';
          td.textContent = count.format(value);
        } else {
          td.textContent = value == null ? '-' : value;
        }
      });
    });
    return grid;
  }

  const traceFields = ['gene_stat', 'gene_rank', 'stat_source', 'log2FC', 'padj'];
  const trace = row => Object.fromEntries(traceFields.map(key => [key, row?.[key]]));
  const deValues = row => [deValue(row?.log2FC, 'log2FC'), deValue(row?.padj, 'padj')];
  const compareDE = (a, b) => {
    const q = row => row?.padj ?? Infinity;
    const magnitude = (row, key) => row?.[key] == null ? -Infinity : Math.abs(row[key]);
    return cmp(q(a), q(b)) || cmp(magnitude(b, 'log2FC'), magnitude(a, 'log2FC')) ||
      (catalog.meta.padj_status === 'available' ? 0 :
        cmp(magnitude(b, 'gene_stat'), magnitude(a, 'gene_stat')));
  };

  function appendAt(map, key, item) {
    if (!map.has(key)) map.set(key, []);
    map.get(key).push(item);
  }

  // Materialize rows only in the small lookup tables. Keep shared genes and
  // witness sets in the packed columns until the reader asks for a cell.
  function unpack(columns) {
    const keys = Object.keys(columns);
    return columns[keys[0]].map((_, i) =>
      Object.fromEntries(keys.map(key => [key, columns[key][i]])));
  }

  const assignments = new Map();
  unpack(catalog.assign).forEach(row => appendAt(assignments, row.set_id, row.category_id));
  function openDirection(direction) {
    if (!directionCache.has(direction)) {
      const block = JSON.parse(directions[direction]);
      if (cardMode) Object.assign(block, JSON.parse(geometry[direction]));
      else Object.assign(block, read(direction));
      const sets = new Map(unpack(block.sets).map(row => [row.set_id, row]));
      const genes = new Map(unpack(block.genes).map(row => [row.gene, row]));
      const leads = new Map(), leadingBySet = new Map();
      block.leading.gene.forEach((gene, i) => {
        const id = block.leading.set_id[i];
        appendAt(leads, gene, id);
        appendAt(leadingBySet, id, gene);
      });
      const modules = new Map(), moduleBySet = new Map();
      unpack(block.modules).forEach(row => {
        row.scope = scopeKey(row.scope_type, row.scope_id);
        appendAt(modules, row.scope, row);
        moduleBySet.set(row.scope + ':' + row.set_id, row.module_id);
      });
      const labels = new Map(), layout = new Map(), edges = new Map(), core = new Map();
      if (cardMode) {
        unpack(block.labels).forEach(row => labels.set(scopeKey(row.scope_type, row.scope_id) + ':' + row.module_id, row));
        unpack(block.layout).forEach(row => appendAt(layout, scopeKey(row.scope_type, row.scope_id) + ':' + row.module_id, row));
        unpack(block.edges).forEach(row => {
          const scope = scopeKey(row.scope_type, row.scope_id);
          appendAt(edges, scope + ':' + moduleBySet.get(scope + ':' + row.set_a), row);
        });
      }
      const coreByModule = new Map();
      const k = block.core;
      k.gene.forEach((gene, i) => {
        const key = scopeKey(k.scope_type[i], k.scope_id[i]) + ':' + k.module_id[i];
        appendAt(core, key, i);
        if (!coreByModule.has(key)) coreByModule.set(key, new Set());
        coreByModule.get(key).add(gene);
      });
      const result = {sets, genes, geneFields: block.genes, leads, leadingBySet, modules, moduleBySet,
        labels, layout, edges, core, coreByModule, coreColumns: k, scopes: unpack(block.scopes)};
      if (!cardMode) {
        const cells = unpack(block.cells);
        const cellIndex = new Map(cells.map((row, i) => [pairKey(row.view, row.category_a, row.category_b), i]));
        const byCell = new Map(), contacts = new Map();
        block.shared.cell.forEach((cell, i) => {
          appendAt(byCell, cell, i);
          if (cells[cell].view === 0 && block.shared.between[i])
            appendAt(contacts, block.shared.gene[i], cell);
        });
        Object.assign(result, {cells, cellIndex, byCell, contacts, shared: block.shared,
          witness: block.witness, order: unpack(block.order)});
      }
      directionCache.set(direction, result);
    }
    return directionCache.get(direction);
  }

  function showView(name) {
    view = name;
    panelNames.forEach(panel => { byId('view-' + panel).hidden = panel !== name; });
    document.querySelectorAll('[data-view]').forEach(tab => {
      if (tab.dataset.view === name) tab.setAttribute('aria-current', 'page');
      else tab.removeAttribute('aria-current');
    });
    if (name === 'genes') renderGenes();
    if (name === 'matrix') renderMatrix();
  }

  function search() {
    const query = byId('query').value.trim();
    const results = byId('suggestions');
    const status = byId('search-status');
    results.replaceChildren();
    results.className = 'suggestions';
    selectedGene = null;
    byId('gene-detail').hidden = true;
    if (!query) {
      status.textContent = '';
      return;
    }
    const exact = catalog.symbols.indexOf(query);
    if (data.genes.has(exact)) {
      status.textContent = '';
      openGene(exact);
      return;
    }
    const prefix = query.toUpperCase();
    const suggestions = Array.from(data.genes.keys()).filter(id => symbol(id).toUpperCase().startsWith(prefix));
    status.textContent = suggestions.length ?
      'No exact match. Choose a prefix suggestion.' + (suggestions.length > 15 ? ' Showing the first 15.' : '') :
      'No gene with this symbol or prefix in this direction.';
    suggestions.slice(0, 15).forEach(id => results.append(button(symbol(id), () => openGene(id), '')));
  }

  const geneFields = [
    ['gene', 'Gene'], ['log2FC', 'log2FC'], ['padj', 'padj'], ['n_sets_le', 'Leading-edge sets'],
    ['specificity_value', 'Specificity (observed / expected)'], ['n_categories', 'Categories'], ['n_supercategories', 'Supercategories'],
    ['n_modules_category', 'Category modules (core)'],
    ['n_modules_supercategory', 'Supercategory modules (core)'], ['n_cells_between', 'Between-set contacts']
  ];
  const compareGenes = (a, b) => compareDE(data.genes.get(a), data.genes.get(b));
  function renderGenes() {
    const specific = geneOrder.value === 'specificity';
    const rows = Array.from(data.genes.values()).filter(row => !specific ||
      (row.specificity != null && row.observed_le >= 3 && row.n_cells_between >= 1));
    rows.sort((a, b) => {
      if (sortField === 'default') {
        return (specific ? b.specificity - a.specificity : 0) || b.n_cells_between - a.n_cells_between || b.n_categories - a.n_categories ||
          compareGenes(a.gene, b.gene) || a.gene - b.gene;
      }
      const field = sortField === 'specificity_value' ? 'specificity' : sortField;
      const x = a[field], y = b[field];
      const missing = v => v == null || (isDEField(field) && !Number.isFinite(v));
      return cmp(missing(x), missing(y)) || (sortAscending ? cmp(x, y) : cmp(y, x)) || a.gene - b.gene;
    });
    byId('download-genes').onclick = () => {
      const records = rows.map(row => ({...row, gene: symbol(row.gene), direction: directionName(), gene_order: geneOrder.value}));
      saveTsv('genes-' + directionTag() + '-' + geneOrder.value,
        ['direction', 'gene_order', ...Object.keys(data.genes.values().next().value || data.geneFields)], records);
    };
    const start = page * pageSize;
    const labels = geneFields.map(([field, label]) => ({
      node: button(label, () => {
        sortAscending = field === sortField ? !sortAscending : ['gene', 'padj'].includes(field);
        sortField = field;
        page = 0;
        renderGenes();
        byId('gene-table').querySelectorAll('th button')[geneFields.findIndex(entry => entry[0] === field)].focus();
      }, ''),
      de: isDEField(field),
      sort: field === sortField ? (sortAscending ? 'ascending' : 'descending') : undefined
    }));
    const results = rows.slice(start, start + pageSize).map(row => [
      button(symbol(row.gene), () => openGene(row.gene)),
      ...deValues(row), row.n_sets_le,
      row.specificity == null ? 'Unavailable' :
        row.specificity.toPrecision(3) + ' (' + row.observed_le + ' / ' + row.expected_le.toPrecision(3) + ')',
      row.n_categories, row.n_supercategories,
      row.n_modules_category + ' (' + row.n_modules_core_category + ')',
      row.n_modules_supercategory + ' (' + row.n_modules_core_supercategory + ')', row.n_cells_between
    ]);
    byId('gene-table').replaceChildren(results.length ? table(labels, results) :
      el('p', specific ? 'No genes have measurable specificity and meet both support criteria.' :
        'No genes from measurable leading edges in this direction.'));
    byId('page').textContent = results.length ?
      count.format(start + 1) + ' to ' + count.format(start + results.length) + ' of ' + count.format(rows.length) : '';
    byId('previous').disabled = page === 0;
    byId('next').disabled = start + pageSize >= rows.length;
  }

  function setLabel(id) {
    return data.sets.get(id)?.set_name || catalog.set_ids[id];
  }

  function moduleText(type, id, set, gene) {
    const key = scopeKey(type, id);
    const module = data.moduleBySet.get(key + ':' + set);
    if (module == null) return '-';
    const isCore = data.coreByModule.get(key + ':' + module)?.has(gene);
    return catalog.module_ids[module] + (isCore ? ' · core' : ' · not core');
  }

  function genePanelRows(gene, groups, links) {
    const base = {gene: symbol(gene), direction: directionName(), ...trace(data.genes.get(gene))};
    const rows = [];
    for (const [cat, sets] of groups) {
      const id = parentOf(cat);
      for (const set of sets) {
        const info = data.sets.get(set);
        const categoryModule = data.moduleBySet.get(scopeKey(0, cat) + ':' + set);
        const parentModule = data.moduleBySet.get(scopeKey(1, id) + ':' + set);
        rows.push({...base, record_type: 'leading_edge', category_id: catId(cat), category_name: category(cat),
          supercategory_id: parentId(id), supercategory_name: parent(id), set_id: setId(set), set_name: setLabel(set),
          nes: info.nes, gsea_padj: info.padj, category_module: catalog.module_ids[categoryModule],
          category_core: data.coreByModule.get(scopeKey(0, cat) + ':' + categoryModule)?.has(gene) ?? false,
          supercategory_module: catalog.module_ids[parentModule],
          supercategory_core: parentModule == null ? null :
            data.coreByModule.get(scopeKey(1, id) + ':' + parentModule)?.has(gene) ?? false});
      }
    }
    for (const index of links) {
      const cell = data.cells[index];
      rows.push({...base, record_type: 'between_sets_contact', category_a: catId(cell.category_a),
        category_b: catId(cell.category_b), between_share: cell.between_share});
    }
    return rows;
  }

  function openGene(gene, scroll = true) {
    selectedGene = gene;
    byId('query').value = symbol(gene);
    byId('suggestions').replaceChildren();
    byId('search-status').textContent = '';
    const target = byId('gene-detail');
    target.className = 'detail';
    const row = data.genes.get(gene);
    target.replaceChildren(el('h3', symbol(gene)), el('p'));
    const [fc, q] = deValues(row);
    const metric = (label, value) => {
      const group = el('span', label + ': ', 'de-value');
      group.append(value);
      return group;
    };
    target.lastChild.append(metric('log2FC', fc), ' · ', metric('padj', q));
    if (catalog.gene_evidence) {
      const params = new URLSearchParams({gene: symbol(gene),
        analysis_id: catalog.meta.analysis_id, collection: catalog.meta.collection, tier: catalog.meta.tier});
      const back = el('a', 'Open gene evidence');
      back.href = catalog.gene_evidence + '?' + params;
      target.append(back);
    }
    const links = data.contacts.get(gene) || [];
    if (links.length) {
      const contacts = el('details');
      contacts.append(el('summary', count.format(links.length) + ' category contacts supported by distinct sets'));
      const choices = el('ul');
      links.forEach(index => {
        const cell = data.cells[index];
        const item = el('li');
        item.append(button(category(cell.category_a) + ' × ' + category(cell.category_b), () => {
          byId('matrix-view').value = '0';
          showView('matrix');
          openCell(index, gene);
        }));
        choices.append(item);
      });
      contacts.append(choices);
      target.append(contacts);
    } else {
      target.append(el('p', 'No category contacts supported by distinct sets in the all-genes view.', 'muted'));
    }

    const groups = new Map();
    (data.leads.get(gene) || []).forEach(set =>
      (assignments.get(set) || []).forEach(cat => appendAt(groups, cat, set)));
    const parents = new Map();
    Array.from(groups.keys()).sort((a, b) => cmp(category(a), category(b)) || a - b)
      .forEach(cat => appendAt(parents, parentOf(cat), cat));
    target.append(downloadButton(() => saveTsv('gene-' + directionTag() + '-' + gene,
      ['record_type', 'gene', 'direction', ...traceFields, 'category_id', 'category_name',
        'supercategory_id', 'supercategory_name', 'set_id', 'set_name', 'nes', 'gsea_padj', 'category_module',
        'category_core', 'supercategory_module', 'supercategory_core', 'category_a', 'category_b', 'between_share'],
      genePanelRows(gene, groups, links))));
    const sorted = Array.from(parents.keys()).sort((a, b) =>
      cmp(a == null, b == null) || cmp(parent(a), parent(b)) || cmp(a, b));
    sorted.forEach((id, i) => {
      const group = el('details');
      group.open = i === 0;
      group.append(el('summary', parent(id)));
      if (cardHref(1, id, gene))
        group.append(cardLink(1, id, 'Open supercategory card', gene));
      const wrap = el('div', null, 'table-wrap');
      parents.get(id).forEach(cat => {
        const records = groups.get(cat).map(set => {
          const info = data.sets.get(set);
          return [setLabel(set), info.nes?.toPrecision(4), info.padj?.toPrecision(4),
            cardLink(0, cat, moduleText(0, cat, set, gene), gene),
            id == null ? '-' : cardLink(1, id, moduleText(1, id, set, gene), gene)];
        });
        const heading = el('h4');
        heading.append(cardLink(0, cat, category(cat), gene));
        wrap.append(heading, table(
          ['Gene set', 'NES', 'Adjusted P', 'Category module', 'Supercategory module'], records));
      });
      group.append(wrap);
      target.append(group);
    });
    focusDetail(target, scroll);
  }

  function naReason(cell) {
    if (cell.status === 'diagonal') return 'Diagonal: a category is not compared with itself.';
    return cell.na_reason.split(';').map(reason => {
      const [side, code] = reason.split(':');
      return category(side === 'a' ? cell.category_a : cell.category_b) + ': ' +
        (code === 'no_core_genes' ? 'no module-core genes' : 'no measurable gene sets');
    }).join('; ');
  }

  function fill(value, maximum) {
    const low = [244, 248, 252], high = [33, 101, 164];
    const ratio = maximum ? value / maximum : 0;
    return 'rgb(' + low.map((v, i) => Math.round(v + (high[i] - v) * ratio)).join(',') + ')';
  }

  const cellFields = ['view', 'direction', 'category_a', 'category_a_name', 'category_b', 'category_b_name',
    'status', 'na_reason', 'genes_a_n', 'genes_b_n', 'intersection_n', 'union_n', 'jaccard',
    'n_between_sets', 'n_multiassign_only', 'between_share'];

  function cellRecord(cell, a = cell.category_a, b = cell.category_b) {
    const reverse = a !== cell.category_a;
    const reason = reverse ? cell.na_reason.replace(/(^|;)([ab]):/g,
      (_, prefix, side) => prefix + (side === 'a' ? 'b' : 'a') + ':').split(';').sort().join(';') : cell.na_reason;
    return {...cell, view: viewName(cell.view), direction: directionName(),
      category_a: catId(a), category_b: catId(b), category_a_name: category(a), category_b_name: category(b),
      genes_a_n: reverse ? cell.genes_b_n : cell.genes_a_n, genes_b_n: reverse ? cell.genes_a_n : cell.genes_b_n,
      na_reason: reason};
  }

  function matrixRows(mode, order, ids, max) {
    const rows = [];
    ids.forEach((a, r) => ids.forEach((b, c) => {
      const cell = data.cells[data.cellIndex.get(pairKey(mode, a, b))];
      if (cell) rows.push({...cellRecord(cell, a, b), order_type: order,
        row_position: r + 1, column_position: c + 1, between_share_scale_max: max});
    }));
    return rows;
  }

  function renderMatrix() {
    const mode = Number(byId('matrix-view').value);
    const order = byId('matrix-order').value;
    const display = byId('heatmap');
    const caption = byId('matrix-caption');
    const legend = byId('matrix-legend');
    display.replaceChildren();
    legend.replaceChildren();
    legend.className = 'matrix-key';
    const ordered = data.order.filter(row => row.view === mode && row.order_type === order)
      .sort((a, b) => a.position - b.position).map(row => row.category_id);
    const supported = new Set(data.scopes.filter(row => row.scope_type === 0 && row.n_measurable > 0)
      .map(row => row.scope_id));
    const ids = ordered.filter(id => supported.has(id));
    const dropped = ordered.filter(id => !supported.has(id));
    const omitted = dropped.length ? 'Not shown (no measurable sets): ' + dropped.map(category).join('; ') + '.' : '';
    caption.textContent = omitted;
    const evaluated = data.cells.filter(cell => cell.view === mode && cell.status === 'evaluated');
    const maxValue = evaluated.reduce((max, row) => Math.max(max, row.between_share), 0);
    const max = Math.ceil(maxValue * 100) / 100;
    byId('download-matrix').onclick = () => saveTsv(
      'matrix-' + directionTag() + '-' + viewName(mode) + '-' + order,
      ['order_type', 'row_position', 'column_position', 'between_share_scale_max', ...cellFields],
      matrixRows(mode, order, ids, max));
    if (!ids.length) {
      const reason = catalog.meta.contacts_status === 'not_evaluable' ? 'Category inference is unavailable.' :
        ordered.length ? 'No selected categories have measurable sets in this direction.' :
          'No categories met the selection criterion.';
      display.append(el('p', reason));
      return;
    }
    legend.append(el('span', 'Distinct-set share: 0'));
    if (max > 0) legend.append(el('span', null, 'gradient'), el('span', max.toFixed(2)));
    legend.append(el('span', '· Number = genes shared by distinct sets'),
      el('span', '· × = Not evaluable'));
    if (!evaluated.length) legend.append(el('span', '· No evaluated off-diagonal cells'));
    const groupKey = el('div', null, 'matrix-key');
    Array.from(new Set(ids.map(parentOf))).forEach(id => {
      const key = el('span');
      const dot = el('span', '●');
      dot.setAttribute('aria-hidden', 'true');
      dot.style.color = color(id);
      key.append(dot, ' ', cardLink(1, id, parent(id)));
      groupKey.append(key);
    });
    legend.append(groupKey);
    // Preserve legible category labels on large dictionaries: scroll rather
    // than scaling down the tiles and truncating the names.
    const labelSize = Math.max(...ids.map(id => category(id).length));
    const gutter = Math.max(135, labelSize * 6.6 + 16);
    const size = 35, span = size * ids.length;
    const graph = svg('svg', {class: 'heatmap', width: gutter + span + 8,
      height: gutter + span + 8, role: 'group', 'aria-label': 'Symmetric category heatmap'});
    ids.forEach((id, pos) => {
      const mid = gutter + pos * size + size / 2;
      const xLabel = svg('text', {x: mid, y: gutter - 9, transform: 'rotate(-90 ' + mid + ' ' + (gutter - 9) + ')',
        'font-size': 11, 'dominant-baseline': 'middle'}, category(id));
      const yLabel = svg('text', {x: gutter - 9, y: mid, 'text-anchor': 'end', 'font-size': 11,
        'dominant-baseline': 'middle'}, category(id));
      for (const [label, band, group] of [
        [xLabel, svg('rect', {x: gutter + pos * size, y: gutter - 4, width: size - 1, height: 3, fill: color(parentOf(id))}), true],
        [yLabel, svg('rect', {x: gutter - 4, y: gutter + pos * size, width: 3, height: size - 1, fill: color(parentOf(id))}), false]
      ]) {
        const href = cardHref(0, id);
        const parentHref = cardHref(1, parentOf(id));
        graph.append(href ? svg('a', {href, tabindex: group ? -1 : 0, class: 'matrix-category-link'}) : label);
        if (href) graph.lastChild.append(label);
        graph.append(parentHref ? svg('a', {href: parentHref, tabindex: -1,
          'aria-label': parent(parentOf(id))}) : band);
        if (parentHref) graph.lastChild.append(band);
      }
    });
    ids.forEach((a, r) => ids.forEach((b, c) => {
      const index = data.cellIndex.get(pairKey(mode, a, b));
      const cell = data.cells[index];
      if (!cell) return;
      const x = gutter + c * size, y = gutter + r * size;
      const measured = cell.status === 'evaluated';
      const diagonal = cell.status === 'diagonal';
      const label = category(a) + ' × ' + category(b) + ': ' +
        (measured ? count.format(cell.n_between_sets) + ' between-set genes; distinct-set share ' + cell.between_share.toPrecision(3) : naReason(cell));
      const tile = svg('g', {class: diagonal ? 'diagonal' : 'tile', 'data-cell': index});
      tile.append(svg('title', {}, label), svg('rect', {x, y, width: size - 1, height: size - 1,
        fill: measured ? fill(cell.between_share, max) : diagonal ? '#e1e5e9' : '#f1e9e3'}));
      if (!diagonal) {
        tile.setAttribute('role', 'button');
        tile.setAttribute('tabindex', r <= c ? '0' : '-1');
        tile.setAttribute('aria-label', label);
        tile.setAttribute('aria-pressed', String(selectedCell === index));
        tile.append(svg('text', {x: x + size / 2, y: y + size / 2, 'font-size': 11,
          'text-anchor': 'middle', 'dominant-baseline': 'central',
          fill: measured && cell.between_share > .65 * max ? '#fff' : '#253641'},
        measured ? cell.n_between_sets : '×'));
        tile.addEventListener('click', () => openCell(index));
        tile.addEventListener('keydown', event => {
          if (event.key === 'Enter' || event.key === ' ') {
            event.preventDefault();
            openCell(index);
          }
        });
      }
      graph.append(tile);
    }));
    display.append(graph);
    graph.addEventListener('keydown', event => {
      const delta = {ArrowUp: [-1, 0], ArrowDown: [1, 0], ArrowLeft: [0, -1], ArrowRight: [0, 1]}[event.key];
      if (!delta || !event.target.matches('.tile')) return;
      const tiles = Array.from(graph.querySelectorAll('[data-cell]'));
      let pos = tiles.indexOf(event.target);
      let r = Math.floor(pos / ids.length) + delta[0], c = pos % ids.length + delta[1];
      if (r === c) { r += delta[0]; c += delta[1]; }
      if (r >= 0 && c >= 0 && r < ids.length && c < ids.length) {
        event.preventDefault();
        tiles[r * ids.length + c].focus();
      }
    });
  }

  function cellRows(cell, indices) {
    const base = cellRecord(cell);
    if (!indices.length) return [base];
    const shared = data.shared;
    return indices.flatMap(i => ['left', 'right'].flatMap((side, ordinal) =>
      data.witness[shared[side][i]].map(set => ({...base, gene: symbol(shared.gene[i]),
        ...trace(data.genes.get(shared.gene[i])),
        class: shared.between[i] ? 'between_sets' : 'multiassign_only',
        has_identical_set_witness: shared.has_identical_set_witness[i], side: ordinal === 0 ? 'a' : 'b',
        set_id: setId(set), set_name: setLabel(set)}))));
  }

  function openCell(index, linkedGene = null) {
    const cell = data.cells[index];
    const target = byId('cell-detail');
    target.className = 'detail';
    selectedCell = index;
    byId('heatmap').querySelectorAll('.tile').forEach(tile =>
      tile.setAttribute('aria-pressed', String(Number(tile.dataset.cell) === index)));
    const heading = el('h3');
    heading.append(cardLink(0, cell.category_a, category(cell.category_a)), ' × ',
      cardLink(0, cell.category_b, category(cell.category_b)));
    target.replaceChildren(heading);
    const shared = data.shared;
    const rows = (data.byCell.get(index) || []).slice().sort((i, j) =>
      Number(shared.between[j]) - Number(shared.between[i]) ||
      compareGenes(shared.gene[i], shared.gene[j]) || shared.gene[i] - shared.gene[j]);
    target.append(downloadButton(() => saveTsv('cell-' + directionTag() + '-' + viewName(cell.view) + '-' + index,
      [...cellFields, 'gene', ...traceFields, 'class', 'has_identical_set_witness', 'side', 'set_id', 'set_name'],
      cellRows(cell, rows))));
    if (cell.status !== 'evaluated') {
      target.append(el('p', 'Not evaluable. ' + naReason(cell) + '.'));
      focusDetail(target, true);
      return;
    }
    target.append(el('p', 'Distinct-set share ' + cell.between_share.toPrecision(4) +
      ' · Raw Jaccard ' + cell.jaccard.toPrecision(4) + ' · ' +
      cell.intersection_n + ' shared / ' + cell.union_n + ' unique genes · ' +
      cell.n_between_sets + ' different sets · ' + cell.n_multiassign_only + ' same set only.'));
    if (!rows.length) target.append(el('p', 'No shared genes in this view.'));
    function support(index, side, label) {
      const list = el('ul', null, 'witness');
      data.witness[shared[side][index]].forEach(id => list.append(el('li', setLabel(id))));
      const section = el('div');
      section.append(el('h4', label), list);
      return section;
    }
    const fields = ['log2FC', 'padj'].filter(field =>
      !(field === 'padj' && catalog.meta.padj_status === 'unavailable') &&
      rows.some(i => Number.isFinite(data.genes.get(shared.gene[i])?.[field])));
    if (rows.length) target.append(el('p', 'Supporting gene sets: A = ' +
      category(cell.category_a) + ' · B = ' + category(cell.category_b) + '.', 'muted'));
    const sharedList = el('div', null, 'shared-list');
    let linkedDetail;
    rows.forEach(i => {
      const gene = shared.gene[i];
      const detail = el('details');
      const summary = el('summary');
      const line = el('span', null, 'contact-line');
      line.append(el('strong', symbol(gene)));
      const row = data.genes.get(gene);
      fields.forEach(field => {
        const metric = el('span', field + ' ', 'de-value');
        metric.append(deValue(row?.[field], field));
        line.append(metric);
      });
      const nA = data.witness[shared.left[i]].length;
      const nB = data.witness[shared.right[i]].length;
      line.append(el('span', 'A: ' + nA + ' · B: ' + nB),
        el('span', shared.between[i] ? 'different sets' : 'same set only'));
      summary.append(line);
      detail.append(summary);
      function showWitness() {
        if (!detail.open || detail.childElementCount > 1) return;
        const columns = el('div', null, 'detail-head');
        columns.append(support(i, 'left', category(cell.category_a)), support(i, 'right', category(cell.category_b)));
        detail.append(el('p', 'Identical set supports both sides: ' +
          (shared.has_identical_set_witness[i] ? 'yes' : 'no') + '.'),
        button('Open ' + symbol(gene) + ' in Genes', () => {
          showView('genes');
          openGene(gene);
        }), columns);
      }
      detail.addEventListener('toggle', showWitness);
      if (gene === linkedGene) {
        linkedDetail = detail;
        detail.open = true;
        showWitness();
      }
      sharedList.append(detail);
    });
    if (rows.length) target.append(sharedList);
    focusDetail(target, true);
    if (linkedDetail) {
      sharedList.scrollTop += linkedDetail.getBoundingClientRect().top -
        sharedList.getBoundingClientRect().top - 42;
      linkedDetail.querySelector('summary').focus({preventScroll: true});
    }
  }

  function network(key, title, type, scope, medoid) {
    const rows = (data.layout.get(key) || []).slice().sort((a, b) => a.node_number - b.node_number);
    const side = 300;
    const graph = svg('svg', {class: 'network', viewBox: '0 0 300 300', role: 'group', 'aria-label': title});
    const positions = new Map(rows.map(row => [row.set_id, [side * row.draw_x, side * (1 - row.draw_y)]]));
    const names = new Map();
    const tooltip = el('div', null, 'network-tooltip');
    const tooltipId = ['network-tooltip', key.replaceAll(':', '-')].filter(Boolean).join('-');
    tooltip.id = tooltipId;
    tooltip.hidden = true;
    let hovered, focused, pinned, shown;

    function showTooltip() {
      const next = pinned || hovered || focused;
      tooltip.classList.toggle('pinned', Boolean(pinned));
      tooltip.tabIndex = pinned ? 0 : -1;
      if (shown === next) return;
      if (shown) shown.removeAttribute('aria-describedby');
      shown = next;
      tooltip.hidden = !next;
      if (next) {
        next.setAttribute('aria-describedby', tooltipId);
        tooltip.setAttribute('role', 'tooltip');
        tooltip.replaceChildren(...next.networkDetails());
        tooltip.scrollTop = 0;
      }
    }

    function interactive(target, label, details) {
      target.setAttribute('tabindex', '0');
      target.setAttribute('role', 'button');
      target.setAttribute('aria-label', label);
      target.setAttribute('aria-pressed', 'false');
      target.networkDetails = details;
      target.addEventListener('pointerenter', () => { hovered = target; showTooltip(); });
      target.addEventListener('pointerleave', () => { hovered = null; showTooltip(); });
      target.addEventListener('focus', () => { focused = target; showTooltip(); });
      target.addEventListener('blur', () => { focused = null; showTooltip(); });
      function pin() {
        if (pinned) pinned.setAttribute('aria-pressed', 'false');
        pinned = pinned === target ? null : target;
        if (pinned) pinned.setAttribute('aria-pressed', 'true');
        showTooltip();
      }
      target.addEventListener('click', pin);
      target.addEventListener('keydown', event => {
        if (event.key === 'Enter' || event.key === ' ') {
          event.preventDefault();
          pin();
        }
      });
    }

    function genesText(genes, limit = genes.length) {
      const visible = genes.slice(0, limit).map(symbol).join(', ');
      return 'Genes: ' + visible + (genes.length > limit ? ' +' + (genes.length - limit) + ' more' : '');
    }
    const precision = value => value == null ? '-' : value.toPrecision(4);
    const edges = svg('g', {'aria-label': 'Connections'});
    const pairs = data.edges.get(key) || [];
    pairs.forEach(edge => {
      const a = positions.get(edge.set_a), b = positions.get(edge.set_b);
      const ends = {x1: a[0], y1: a[1], x2: b[0], y2: b[1]};
      const edgeTarget = svg('g', {class: 'network-edge'});
      edgeTarget.append(svg('line', {...ends, class: 'edge-hit'}),
        svg('line', {...ends, class: 'edge-visible',
          'stroke-width': 5.7 * edge.jaccard, 'stroke-opacity': .85 * edge.jaccard}));
      const left = data.sets.get(edge.set_a), right = data.sets.get(edge.set_b);
      const label = left.set_label + ' × ' + right.set_label;
      interactive(edgeTarget, label, () => {
        const first = data.leadingBySet.get(edge.set_a);
        const second = new Set(data.leadingBySet.get(edge.set_b));
        const shared = first.filter(gene => second.has(gene));
        const union = first.length + second.size - shared.length;
        const overlap = shared.length / Math.min(first.length, second.size);
        return [el('strong', label),
          el('p', setLabel(edge.set_a) + ' × ' + setLabel(edge.set_b), 'muted'),
          el('p', 'Jaccard ' + precision(edge.jaccard) + ' · Overlap coefficient ' +
            precision(overlap) + ' · ' + shared.length + ' shared / ' + union + ' in union'),
          el('p', genesText(shared))];
      });
      edges.append(edgeTarget);
    });
    graph.append(edges);
    const maxLE = Math.max(1, ...rows.map(row => data.sets.get(row.set_id).le_n));
    const setList = el('ol', null, 'network-sets');
    const records = pairs.map(edge => ({record: 'edge', set_a: setId(edge.set_a),
      set_b: setId(edge.set_b), jaccard: edge.jaccard}));
    rows.forEach(row => {
      const info = data.sets.get(row.set_id);
      const [cx, cy] = positions.get(row.set_id);
      const x = side * row.badge_x, y = side * (1 - row.badge_y);
      const children = assignments.get(row.set_id).filter(cat => parentOf(cat) === scope);
      const child = children.length === 1 ? children[0] : null;
      const shade = type === 1 ? color(child) : color(row.module_id);
      if (type === 1) names.set(child, child == null ? 'Multiple child categories' : category(child));
      const isMedoid = row.set_id === medoid;
      const radius = 12 * Math.sqrt(info.le_n / maxLE);
      records.push({...row, record: 'node', set_id: setId(row.set_id), set_label: info.set_label,
        nes: info.nes, gsea_padj: info.padj, le_n: info.le_n, fill: shade, radius, medoid: isMedoid});
      const node = svg('g', {class: 'network-node'});
      node.append(svg('circle', {cx, cy, r: radius, fill: shade, class: isMedoid ? 'medoid' : 'dot'}),
        svg('line', {x1: cx, y1: cy, x2: x, y2: y, class: 'badge-leader'}),
        svg('circle', {cx: x, cy: y, r: 8.5, class: 'number-badge'}),
        svg('text', {x, y, 'text-anchor': 'middle', 'dominant-baseline': 'central',
          'aria-hidden': 'true'}, row.node_number));
      const name = row.node_number + ' · ' + info.set_label + (isMedoid ? ' (medoid)' : '');
      interactive(node, name, () =>
        [el('strong', name),
          el('p', setLabel(row.set_id), 'muted'),
          el('p', info.collection_tag + ' · NES ' + precision(info.nes) +
            ' · padj ' + precision(info.padj) + ' · LE ' + count.format(info.le_n)),
          el('p', genesText(data.leadingBySet.get(row.set_id), 30))]);
      graph.append(node);
      const entry = el('li');
      entry.append(el('span', info.set_label),
        el('span', info.collection_tag + ' · NES ' + precision(info.nes) + ' · LE ' + count.format(info.le_n), 'muted'));
      setList.append(entry);
    });

    const wrap = el('div');
    const networkPanel = el('div', null, 'network-panel');
    networkPanel.append(graph, tooltip);
    wrap.append(networkPanel, setList, downloadButton(() => saveTsv(
      'network-' + directionTag() + '-' + key.replaceAll(':', '-'),
      ['record', 'set_id', 'set_label', 'node_number', 'nes', 'gsea_padj', 'le_n', 'fill', 'radius',
        'medoid', 'draw_x', 'draw_y', 'badge_x', 'badge_y', 'set_a', 'set_b', 'jaccard'], records)));
    networkPanel.addEventListener('keydown', event => {
      if (event.key !== 'Escape' || !shown) return;
      event.preventDefault();
      if (document.activeElement === tooltip && pinned) pinned.focus();
      if (pinned) pinned.setAttribute('aria-pressed', 'false');
      pinned = hovered = focused = null;
      showTooltip();
    });
    if (names.size) {
      const key = el('div', null, 'matrix-key');
      names.forEach((name, id) => {
        const item = el('span');
        const point = el('span', '●');
        point.setAttribute('aria-hidden', 'true');
        point.style.color = color(id);
        item.append(point, ' ' + name);
        key.append(item);
      });
      wrap.append(key);
    }
    return wrap;
  }

  function moduleGenes(sets, leadingBySet, genes, isCore, symbols) {
    const incidence = new Map();
    sets.forEach(set => (leadingBySet.get(set.set_id) || []).forEach(gene => {
      if (!incidence.has(gene)) incidence.set(gene, new Set());
      incidence.get(gene).add(set.set_id);
    }));
    return Array.from(incidence, ([gene, present]) => ({
      gene: symbols[gene], present, n_sets_with_gene: present.size, n_sets_measurable: sets.length,
      fraction: present.size / sets.length, is_core: isCore?.has(gene) ?? false, ...trace(genes.get(gene))
    })).sort((a, b) => b.n_sets_with_gene - a.n_sets_with_gene ||
      compareDE(a, b) ||
      cmp(a.gene, b.gene));
  }

  function moduleRows(sets, genes, context) {
    return genes.flatMap(({present, ...row}) => sets.map(set => ({
      ...context, ...row, set_number: set.node_number, set_id: setId(set.set_id),
      set_name: data.sets.get(set.set_id).set_label, in_leading_edge: present.has(set.set_id)
    })));
  }

  function extendedModule(module, type, scope, id, label, selectedGene, initiallyOpen) {
    const sets = (data.layout.get(module) || []).slice().sort((a, b) => a.node_number - b.node_number);
    let genes;
    const getGenes = () => genes ??= moduleGenes(sets, data.leadingBySet, data.genes,
      data.coreByModule.get(module), catalog.symbols);
    const details = el('details', null, 'module-full');
    const summary = el('summary', 'Show all genes');
    details.append(summary);
    details.addEventListener('toggle', () => {
      summary.textContent = details.open ? 'Hide all genes' : 'Show all genes';
      if (!details.open || details.childElementCount > 1) return;
      const wrap = el('div', null, 'table-wrap incidence');
      wrap.tabIndex = 0;
      wrap.setAttribute('role', 'region');
      wrap.setAttribute('aria-label', 'All genes in ' + label);
      const columns = sets.map(set => {
        const header = el('span', set.node_number);
        header.title = data.sets.get(set.set_id).set_label;
        return {node: header};
      });
      const sort = window.lisaContrastGeneSort();
      const keys = ['gene', ...sets.map(set => set.set_id), 'n_sets_with_gene', 'fraction', 'is_core', 'log2FC', 'padj'];
      let grid, index;
      function draw() {
        const headers = ['Gene', ...columns, 'Sets with gene / total', 'Fraction', 'Core', 'log2FC', 'padj'];
        const rows = sort.rows(getGenes(), (row, field) => typeof field === 'number' ?
          Number(row.present.has(field)) : row[field]);
        grid = table(headers, rows.map(row => [row.gene, ...sets.map(set => {
          const dot = el('span', row.present.has(set.set_id) ? '●' : '', 'incidence-dot');
          dot.setAttribute('aria-label', row.present.has(set.set_id) ? 'Present' : 'Absent');
          dot.setAttribute('role', 'img');
          return dot;
        }), row.n_sets_with_gene + ' / ' + row.n_sets_measurable,
        (row.fraction * 100).toLocaleString('en', {maximumFractionDigits: 1}) + '%',
        row.is_core ? 'Yes' : 'No', ...deValues(row)]));
        grid.querySelectorAll('th').forEach((th, i) => {
          sort.header(th, headers[i].node?.textContent ?? headers[i], keys[i], draw, i !== 0);
          if (headers[i].node) th.title = headers[i].node.title;
        });
        index = rows.findIndex(row => row.gene === selectedGene);
        if (index >= 0) grid.tBodies[0].rows[index].classList.add('contact-selected-gene');
        wrap.replaceChildren(grid);
      }
      draw();
      if (details.open && index >= 0) {
        requestAnimationFrame(() => {
          wrap.scrollTop = grid.tBodies[0].rows[index].offsetTop - wrap.clientHeight / 2;
        });
      }
      details.append(el('p', catalog.extended_note, 'muted'), wrap);
    });
    details.open = initiallyOpen;
    const download = downloadButton(() => saveTsv('module-' + directionTag() + '-' + type + '-' + scope + '-' +
      catalog.module_ids[id], ['scope_type', 'scope_id', 'direction', 'module_id', 'module_label',
      'set_number', 'set_id', 'set_name', 'gene', 'in_leading_edge', 'n_sets_with_gene', 'n_sets_measurable',
      'fraction', 'is_core', ...traceFields], moduleRows(sets, getGenes(), {scope_type: type === 0 ? 'category' : 'supercategory',
      scope_id: type === 0 ? catId(scope) : parentId(scope), direction: directionName(), module_id: catalog.module_ids[id],
      module_label: label})));
    const wrap = el('div', null, 'module-actions');
    wrap.append(download, details);
    return wrap;
  }

  function renderModules(target, type, exactId, selectedGene, networkNote = catalog.network_note) {
    const scope = (type === 0 ? catalog.categories.category_id : catalog.parents.supercategory_id).indexOf(exactId);
    data = openDirection(directionName());
    const key = scopeKey(type, scope);
    const members = data.modules.get(key) || [];
    target.replaceChildren();
    if (!members.length) {
      target.append(el('p', 'No measurable sets in this group and direction.'));
      return;
    }
    if (networkNote) target.append(el('p', networkNote, 'muted network-note'));
    const modules = new Map();
    members.forEach(row => appendAt(modules, row.module_id, row));
    const singleton = [];
    const geneIndex = catalog.symbols.indexOf(selectedGene);
    let firstMatch;
    modules.forEach((rows, id) => {
      if (rows.length === 1) {
        singleton.push(rows[0]);
        return;
      }
      const module = key + ':' + id;
      const details = data.labels.get(module);
      const title = catalog.module_ids[id] + ' · ' + details.label + ' · ' + count.format(rows.length) + ' sets';
      const card = el('article', null, 'module-card');
      card.append(el('h4', title));
      if (details.keywords) card.append(el('p', details.keywords, 'muted'));
      const grid = el('div', null, 'module-grid');
      const left = network(module, title, type, scope, details.medoid_set_id);
      const right = el('div');
      right.append(el('h5', 'Core genes'));
      const core = data.coreColumns;
      const indices = (data.core.get(module) || []).slice().sort((i, j) => core.fraction[j] - core.fraction[i] ||
        compareGenes(core.gene[i], core.gene[j]) || core.gene[i] - core.gene[j]);
      if (indices.length) {
        if (indices.every(i => core.fraction[i] === 1))
          right.append(el('p', 'All core genes occur in every set.', 'muted'));
        const wrap = el('div', null, 'table-wrap');
        const sort = window.lisaContrastGeneSort();
        const headers = ['Gene', 'Sets with gene / total', 'Fraction', 'log2FC', 'padj'];
        const keys = ['gene', 'n_sets_with_gene', 'fraction', 'log2FC', 'padj'];
        function draw() {
          const rows = sort.rows(indices, (i, key) => key in core ? core[key][i] :
            data.genes.get(core.gene[i])?.[key]);
          const grid = table(headers, rows.map(i => {
            const gene = core.gene[i];
            const fraction = el('span', (core.fraction[i] * 100).toLocaleString('en', {maximumFractionDigits: 1}) + '%');
            const bar = el('span', null, 'core-bar');
            bar.style.width = (core.fraction[i] * 40) + 'px';
            fraction.append(bar);
            const evidence = el('a', symbol(gene));
            evidence.href = collectionHref + '?' + new URLSearchParams({
              gene: symbol(gene), direction: directionName()
            });
            return [evidence,
              core.n_sets_with_gene[i] + ' / ' + core.n_sets_measurable[i], fraction,
              ...deValues(data.genes.get(gene))];
          }));
          grid.querySelectorAll('th').forEach((th, i) =>
            sort.header(th, headers[i], keys[i], draw, i !== 0));
          wrap.replaceChildren(grid);
        }
        draw();
        right.append(wrap);
      } else {
        right.append(el('p', 'No genes meet the recorded core fraction.'));
      }
      grid.append(left, right);
      const first = !firstMatch && geneIndex >= 0 && data.layout.get(module)?.some(row =>
        data.leadingBySet.get(row.set_id)?.includes(geneIndex));
      const actions = extendedModule(module, type, scope, id, details.label, selectedGene, Boolean(first));
      card.append(grid, actions);
      if (first) firstMatch = actions.querySelector('details');
      target.append(card);
    });
    if (singleton.length) {
      const list = el('details');
      const items = el('ul');
      singleton.forEach(row => items.append(el('li', setLabel(row.set_id) +
        (row.isolated ? ' (isolated)' : ' (singleton)'))));
      list.append(el('summary', count.format(singleton.length) + ' singleton or isolated sets'), items);
      target.append(list);
    }
    return firstMatch;
  }

  function clearCell() {
    selectedCell = null;
    byId('cell-detail').hidden = true;
  }

  function changeDirection() {
    data = openDirection(byId('direction').value);
    page = 0;
    if (data.genes.has(selectedGene)) openGene(selectedGene, false);
    else {
      selectedGene = null;
      byId('gene-detail').hidden = true;
      byId('search-status').textContent = '';
      byId('suggestions').replaceChildren();
      byId('query').value = '';
    }
    clearCell();
    showView(view);
  }

  if (cardMode) {
    window.lisaContactCards = {installHelp, render: renderModules};
    return;
  }
  installHelp(document);
  document.querySelectorAll('[data-view]').forEach(tab =>
    tab.addEventListener('click', () => showView(tab.dataset.view)));
  byId('direction').addEventListener('change', changeDirection);
  byId('search').addEventListener('submit', event => { event.preventDefault(); search(); });
  geneOrder.addEventListener('change', () => {
    sortField = 'default';
    page = 0;
    renderGenes();
  });
  byId('previous').addEventListener('click', () => { page--; renderGenes(); });
  byId('next').addEventListener('click', () => { page++; renderGenes(); });
  byId('matrix-view').addEventListener('change', () => { clearCell(); renderMatrix(); });
  byId('matrix-order').addEventListener('change', renderMatrix);
  const query = new URLSearchParams(location.search);
  const gene = query.get('gene');
  const direction = byId('direction');
  const requested = query.get('direction');
  if ([...direction.options].some(option => option.value === requested))
    direction.value = requested;
  if (gene) {
    const index = catalog.symbols.indexOf(gene);
    const other = direction.value === 'positive' ? 'negative' : 'positive';
    if (!openDirection(direction.value).genes.has(index) && openDirection(other).genes.has(index))
      direction.value = other;
  }
  if (query.get('view') === 'matrix') view = 'matrix';
  const order = query.get('order');
  if ([...byId('matrix-order').options].some(option => option.value === order))
    byId('matrix-order').value = order;
  changeDirection();
  if (gene) {
    byId('query').value = gene;
    search();
  }
})();
