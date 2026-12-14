# lisaR 1.1.1 (2026-12-14)

- `run_lisa_de()` now reads numeric factors by their labels rather than by
  the internal codes of their levels. Invalid P values and adjusted P values
  are rejected before enrichment. If you supplied factors or out-of-range
  probabilities, check the original table and rerun the analysis.
- Open `report_index.html` next to `run/`. The private folder keeps the
  original run records, figures, tables and recipes. Pass the same
  `result$output_dir` as before to verify, explore or export the result.
  Scripts that read internal files directly should now look under `run/`.
  Older runs do not need to be moved.
- Portable reports keep their supporting files under `files/`. Extract the
  entire ZIP before opening the report.
- Portable reports keep dynamically loaded figures with their pages when
  paths are shortened, and opening a complete copy no longer triggers a
  spurious missing-files warning.
- Category cards show the number of significant sets in each direction
  next to the mean NES. In the contact matrix, select a cell to compare each
  gene's log2 fold change, adjusted P value (when available), and supporting
  set counts in the two categories. Expand the gene to see the set names.
- Figure recipes resolve correctly with relative as well as absolute output
  paths. On Unix, NES figures and their source files are private by default.
- Building a family with one result per hypothesis no longer requires
  splitting the full table into one-row groups. The inference is unchanged.

# lisaR 1.1.0 (2026-12-03)

- Gene contacts, a new optional part of the report, show which genes hold
  related gene sets together and which genes connect categories. Turn them on
  with `run_lisa(..., gene_contacts = TRUE)` or a `gene_contacts:` block in
  the study file. Reports made without them are the same as in 1.0.5.
- Each category evidence page now starts with the category's modules: groups
  of gene sets whose leading edges share many genes, drawn as a numbered
  network with the gene-set names beside it, their core genes, and a table of
  every leading-edge gene of the module. Each supercategory has a page of the
  same kind, linked from its categories.
- Under the LISA plots, each collection has a summary: a map of the genes that
  recur in the leading edges of many categories, a matrix of the genes shared
  by each pair of categories, and a searchable gene table.
- In a contrast, modules are built from the gene sets of both analyses
  together. Each gene set is drawn as a circle split into A and B, and you can
  show all gene sets or only those whose NES has the same or the opposite sign
  in A and B. `run_lisa(..., contrast_direction = "opposite")`, or
  `expected_direction` in the study file, sets the view the report opens with.
- Gene tables in modules, gene contacts and contrasts show the log2 fold
  change and adjusted P value of each gene from the differential-expression
  table, and list genes by adjusted P value.
- Every new figure and table can be downloaded with the data behind it.
- The "Historical lollipops" section is now called "Lollipop graphs" and also
  shows the NES of each gene set by category.
- Help texts and figure notes in the report were rewritten to say how to read
  each graphic.
- On Windows, building a large report no longer stops with
  `LISA-REPORT-SHARE-012` when only the file information of a report file
  changes while lisaR records its checksum, for example when another program
  reads it. If the content of a file changes, the message now names the file.

# lisaR 1.0.5 (2026-11-18)

- Bug fixes.
- Nine new user guides replace the previous 25.
- lisaR stops before the analysis when no gene in a table is in the gene
  sets, and the message shows a few names from each side.
- `prepare_lisa_msigdb_resource()` tries an interrupted download up to three
  times.
- On Linux, a FULL report with several workers no longer stops responding
  while it draws its figures. The figures are now drawn one at a time; the
  analysis still uses the workers.
- Reports fit Windows path limits on every system: lisaR checks before the
  analysis that no path inside a report is longer than 200 characters, and on
  Windows it builds FULL reports in short temporary folders.
- Shorter file names in FULL reports: gene heatmaps no longer repeat the
  analysis name, contrast category cards end in `_card`, and the gene products
  of a contrast are in `outputs/gene_level/contrasts/<contrast>/` without
  repeating the contrast name. Reports made with earlier versions keep their
  names.

# lisaR 1.0.4 (2026-11-05)

- Bug fixes.

# lisaR 1.0.3 (2026-10-30)

- Bug fixes.

# lisaR 1.0.2 (2026-10-29)

- Bug fixes.

# lisaR 1.0.1 (2026-10-26)

- Bug fixes.
