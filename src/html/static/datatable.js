// html/static/datatable.js
//
// The site's data table (UX.41), taking over the table a list page rendered
// (partials/datatable.html, web/lib/datatable.py). The page already shows
// its first rows, sort links and filter form without scripts; this file
// makes them live:
//
//   - TanStack Table (vendor/tanstack/table-core.min.js) holds the sort and
//     the filters, and builds the rows and cells that are on screen.
//   - TanStack Virtual (vendor/tanstack/virtual-core.min.js) works out which
//     rows are on screen, so the table scrolls through every row while only
//     a few dozen are in the page.
//   - The rows come from the table's JSON route, one server page (50 rows)
//     at a time, as they scroll into view. Sorting or filtering starts over
//     from the first row. datatablestate.js keeps the fetched pages.
//
// Cells are filled with textContent and href only, never innerHTML. The
// address bar follows the sort and the filters (history.replaceState), so a
// reload or a shared link gives the same table.

// Imported with this module's own `?v=` query, as galaxymap3d.js explains.
const VERSION_QUERY = new URL(import.meta.url).search;
const { createTable, getCoreRowModel } = await import(`./vendor/tanstack/table-core.min.js${VERSION_QUERY}`);
const { Virtualizer, elementScroll, observeElementOffset, observeElementRect } =
  await import(`./vendor/tanstack/virtual-core.min.js${VERSION_QUERY}`);
const { PAGE_SIZE, createPageStore, dataQuery, fetchWhileBusy, pageAddress, pagesFor } =
  await import(`./datatablestate.js${VERSION_QUERY}`);
const { formatNumber } = await import(`./numberformat.js${VERSION_QUERY}`);
const { embedTree } = await import(`./objecttree.js${VERSION_QUERY}`);

// A row's height in pixels, until `start` has measured the first real row.
const ROW_HEIGHT_ESTIMATE = 37;
// How many rows beyond each edge of the view are drawn as well, so that a scroll shows no gap.
const OVERSCAN = 8;
// The namespace an SVG element is created in.
const SVG_NS = "http://www.w3.org/2000/svg";

// A new element with a class and a text, each when given.
function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) {
    node.className = className;
  }
  if (text !== undefined) {
    node.textContent = text;
  }
  return node;
}

// The "Show on map" button of a cell with a `map_target` (the sector page's
// Contents). Hidden until the Sector Map, which listens for the
// "datatable:rows" event, knows the target.
function mapButton(cell, iconUrl) {
  const button = el("button", "icon-btn");
  button.type = "button";
  button.hidden = true;
  button.title = "Show on map";
  button.setAttribute("aria-label", `Show ${cell.text} on the map`);
  button.dataset.mapTarget = cell.map_target;
  const svg = document.createElementNS(SVG_NS, "svg");
  svg.setAttribute("class", "icon");
  svg.setAttribute("aria-hidden", "true");
  svg.setAttribute("focusable", "false");
  const use = document.createElementNS(SVG_NS, "use");
  use.setAttribute("href", `${iconUrl}#show-on-map`);
  svg.append(use);
  button.append(svg);
  return button;
}

// The PHI-6 symbols of a `symbols` cell: `[{name, tier, label}]`, tier 0 to 3 (Blue to Red), each an `icons.svg`
// symbol with the rating's color class, the same markup `web/lib/habitability_symbols.py` draws.
const TIER_CLASSES = ["tier-blue", "tier-green", "tier-yellow", "tier-red"];

// A symbol or chip that links to its section of the habitability page (UX.181), as `help_link` draws it.
function helpLink(helpUrl, anchor, node) {
  if (!helpUrl || !anchor) return node;
  const link = el("a", "help-link");
  link.href = `${helpUrl}#${anchor}`;
  link.append(node);
  return link;
}

// The four life scores of a `symbols` cell: `[{name, score, label, anchor}]`, the markup `habitability_symbols.life_html` draws.
function lifeCluster(life, iconUrl, helpUrl) {
  const cluster = el("span", "hab-life-cluster");
  life.forEach((entry) => {
    const node = el("span", entry.score === 0 ? "hab-life hab-life-none" : "hab-life");
    node.setAttribute("role", "img");
    node.setAttribute("aria-label", entry.label);
    node.title = entry.label;
    const svg = document.createElementNS(SVG_NS, "svg");
    svg.setAttribute("class", "icon hab-life-shape");
    svg.setAttribute("aria-hidden", "true");
    svg.setAttribute("focusable", "false");
    const use = document.createElementNS(SVG_NS, "use");
    use.setAttribute("href", `${iconUrl}#life-${entry.name}`);
    svg.append(use);
    const score = el("span", "hab-life-score", String(entry.score));
    score.append(el("span", "hab-life-of", "/9"));    // the scale: a bare 3 says nothing
    score.setAttribute("aria-hidden", "true");
    node.append(svg, score);
    cluster.append(helpLink(helpUrl, entry.anchor, node));
  });
  return cluster;
}

// The habitability symbols of a `symbols` cell (see `TIER_CLASSES`), each linked to its section of the habitability page when it
// has an anchor, with the life scores after them when the cell has any.
function symbolRow(symbols, iconUrl, helpUrl, life) {
  const row = el("span", "hab-symbols");
  symbols.forEach((symbol) => {
    const svg = document.createElementNS(SVG_NS, "svg");
    svg.setAttribute("class", `icon hab-symbol ${TIER_CLASSES[symbol.tier]}`);
    svg.setAttribute("role", "img");
    svg.setAttribute("aria-label", symbol.label);
    const title = document.createElementNS(SVG_NS, "title");
    title.textContent = symbol.label;
    const use = document.createElementNS(SVG_NS, "use");
    use.setAttribute("href", `${iconUrl}#hab-${symbol.name}`);
    svg.append(title, use);
    row.append(helpLink(helpUrl, symbol.anchor, svg));
  });
  if (life) row.append(lifeCluster(life, iconUrl, helpUrl));
  return row;
}

// The equipment chips of a `chips` cell: `[{text, severity, tier, anchor}]`, the same markup `partials/datatable.html` draws.
function chipRow(chips, helpUrl) {
  const row = el("span", "eq-chips");
  chips.forEach((chip) => {
    const node = el("span", `flag flag-eq flag-eq-${chip.severity} flag-tier-${chip.tier}`,
      chip.text.charAt(0).toUpperCase() + chip.text.slice(1));
    if (chip.severity === "recommended") {
      node.append(" ", el("span", "sr-only", "(recommended)"));
    }
    row.append(helpLink(helpUrl, chip.anchor, node));
  });
  return row;
}

// The summary trees opened in a table's cells (a cell with `expand: {ref, url, label}`, the sector page's systems): kept by
// reference across redraws, because drawing replaces the rows, so an opened row stays opened as it scrolls out and in.
const embedded = new Map();

// Puts the arrow button of an `expand` cell at the front of the cell. The first press fetches the summary tree (`embedTree`) and
// shows it under the cell's text; later presses hide it and show it. A fetch that fails says so for four seconds and can be tried
// again. A row that is drawn again while its tree is open gets the tree back.
function expandToggle(td, expand) {
  const state = embedded.get(expand.ref) || { open: false, host: null, busy: false };
  embedded.set(expand.ref, state);
  const button = el("button", "tree-toggle");
  button.type = "button";
  button.setAttribute("aria-label", expand.label);
  button.setAttribute("aria-expanded", state.open ? "true" : "false");
  button.addEventListener("click", () => {
    if (state.busy) {
      return;
    }
    if (state.open) {
      state.open = false;
      state.host.remove();
      button.setAttribute("aria-expanded", "false");
      return;
    }
    // Puts the fetched tree into the cell and marks the button expanded.
    const show = () => {
      state.open = true;
      td.append(state.host);
      button.setAttribute("aria-expanded", "true");
    };
    if (state.host) {
      show();
      return;
    }
    state.busy = true;
    embedTree(expand.url, expand.label).then((root) => {
      state.host = el("div", "tree-embed");
      state.host.append(root);
      show();
    }, () => {
      const note = el("p", "tree-error", "Could not load this level. Press the arrow again to retry.");
      td.append(note);
      setTimeout(() => note.remove(), 4000);
    }).then(() => {
      state.busy = false;
    });
  });
  td.prepend(button, " ");
  if (state.open) {
    td.append(state.host);
  }
}

// One table cell from a served cell: `{text, href?, muted?, swatch?, symbols?, parts?, map_target?, expand?, form?}`.
function cellNode(cell, iconUrl, helpUrl) {
  const td = el("td");
  if (!cell) {
    td.className = "datatable-pending";
    td.textContent = "…";
    return td;
  }
  if (cell.swatch) {
    // A polity's map color: a small square, as the page draws it with no scripts.
    const svg = document.createElementNS(SVG_NS, "svg");
    svg.setAttribute("class", "polity-swatch");
    svg.setAttribute("viewBox", "0 0 10 10");
    svg.setAttribute("aria-hidden", "true");
    svg.setAttribute("focusable", "false");
    const square = document.createElementNS(SVG_NS, "rect");
    square.setAttribute("width", "10");
    square.setAttribute("height", "10");
    square.setAttribute("fill", cell.swatch);
    svg.append(square);
    td.append(svg, " ");
  }
  if (cell.form) {
    // A POST button, as the admin's API keys Revoke; its fields carry the CSRF token.
    const form = el("form", "table-form");
    form.method = "post";
    form.action = cell.form.action;
    cell.form.fields.forEach(([name, value]) => {
      const input = el("input");
      input.type = "hidden";
      input.name = name;
      input.value = value;
      form.append(input);
    });
    const button = el("button", "btn", cell.form.button);
    button.type = "submit";
    button.setAttribute("aria-label", cell.form.label);
    form.append(button);
    td.append(form);
  } else if (cell.symbols) {
    // The habitability symbols (UX.100), drawn from the icon sprite as the page draws them with no scripts.
    td.append(symbolRow(cell.symbols, iconUrl, cell.page || helpUrl, cell.life));
  } else if (cell.chips) {
    // The equipment chips (UX.154): solid for a required item, outlined for a recommended one, in the color of the
    // PHI-6 domain it comes from.
    td.append(chipRow(cell.chips, helpUrl));
  } else if (cell.parts) {
    // Text and links, as a Location cell lists its nearest systems.
    cell.parts.forEach((part) => {
      if (typeof part === "string") {
        td.append(part);
      } else {
        const link = el("a", "", part.text);
        link.href = part.href;
        td.append(link);
      }
    });
    td.classList.add("inline-links");
  } else if (cell.href) {
    const link = el("a", "", cell.text);
    link.href = cell.href;
    if (cell.label) {
      link.setAttribute("aria-label", cell.label);
    }
    td.append(link);
  } else if (cell.muted) {
    td.append(el("em", "", cell.text));
  } else {
    td.append(cell.text);
  }
  if (cell.map_target) {
    td.append(" ", mapButton(cell, iconUrl));
  }
  if (cell.expand) {
    expandToggle(td, cell.expand);
  }
  return td;
}

// Makes one table live. `root` is the `[data-datatable]` wrapper the page drew. Its data attributes give the JSON route
// (`data-source`), the sort the page came with (`data-sort`, `data-descending`) and the page's default sort, the prefix of the
// table's query parameters, the word for one row and for many, the icon sprite and the help page, the total and whether it is
// capped, and where the list starts (`data-start`). The script sets `data-enhanced` once the table has rows of its own.
function enhance(root) {
  const scroller = root.querySelector(".datatable-scroll");
  const tableEl = scroller.querySelector("table");
  const tbody = tableEl.querySelector("tbody");
  const headers = Array.from(tableEl.querySelectorAll("th[data-col]"));
  const countLine = root.querySelector(".datatable-count-line");
  const busyLine = root.querySelector(".datatable-busy");
  const jobPanel = root.querySelector("[data-table-job]");
  const filterForm = root.querySelector(".datatable-filters");
  const facetNodes = Array.from(root.querySelectorAll(".datatable-facet"));
  // The word for `count` rows: the page's singular or its plural.
  const noun = (count) => (count === 1 ? root.dataset.nounOne : root.dataset.nounMany);
  const clearLink = root.querySelector(".datatable-clear");
  const source = root.dataset.source;
  const defaultSort = root.dataset.defaultSort;
  const prefix = root.dataset.prefix || "";
  const iconUrl = root.dataset.icons || "";
  const helpUrl = root.dataset.helpUrl || "";
  const jumpForm = root.querySelector(".datatable-jump");
  const jumpHints = jumpForm ? JSON.parse(jumpForm.dataset.hints || "{}") : {};
  // The query parameters that are this table's own; the address keeps every other one as it is.
  const owned = [`${prefix}sort`, `${prefix}order`, `${prefix}page`, `${prefix}from`]
    .concat(facetNodes.map((node) => node.dataset.param));
  let rowHeight = ROW_HEIGHT_ESTIMATE;

  // One column per header cell of the page's table: a row's cell is found by the column's position, and a column sorts when its
  // header carries a sort link.
  const columns = headers.map((th, index) => ({
    id: th.dataset.col,
    header: th.textContent.trim(),
    accessorFn: (row) => (row.cells ? row.cells[index] : null),
    enableSorting: Boolean(th.querySelector(".datatable-sort")),
  }));

  // --- TanStack Table: the sort and the filters ------------------------
  const table = createTable({
    data: [],
    columns,
    state: {},
    onStateChange: () => {},
    renderFallbackValue: null,
    manualSorting: true,
    manualFiltering: true,
    manualPagination: true,
    autoResetAll: false,
    enableMultiSort: false,
    enableSortingRemoval: false,
    sortDescFirst: false,
    getRowId: (row) => String(row.index),
    getCoreRowModel: getCoreRowModel(),
  });
  // The table's state, kept here (TanStack Table is told of every change): at first the sort and the ticked filter values the page
  // came with.
  let tableState = {
    ...table.initialState,
    sorting: [{ id: root.dataset.sort, desc: root.dataset.descending === "true" }],
    columnFilters: facetNodes.map((node) => ({ id: node.dataset.param, value: checkedValues(node) }))
      .filter((filter) => filter.value.length > 0),
  };
  table.setOptions((previous) => ({
    ...previous,
    state: tableState,
    // Takes a change of state from TanStack Table, hands the new state back to it, and fetches again when the sort or a filter
    // changed (`stateChanged`).
    onStateChange: (updater) => {
      tableState = typeof updater === "function" ? updater(tableState) : updater;
      table.setOptions((options) => ({ ...options, state: tableState }));
      stateChanged();
    },
  }));

  // The values ticked in one filter menu.
  function checkedValues(node) {
    // A box the page has not upgraded yet has no `checked` property: its attribute is what the server drew.
    return Array.from(node.querySelectorAll("sl-checkbox"))
      .filter((box) => box.checked ?? box.hasAttribute("checked")).map((box) => box.getAttribute("value") ?? box.value);
  }

  // The jump-by-value box (PERF.75): where the list begins, in the sort it was typed under; another sort drops it.
  let startValue = root.dataset.start || "";
  let startSort = root.dataset.sort;

  // The state datatablestate.js works with: `{sort, descending, filters, start}`. The start applies only under the sort it was
  // typed for, and only when that sort has a jump box.
  function currentState() {
    const sorting = tableState.sorting[0] || { id: defaultSort, desc: false };
    const filters = {};
    tableState.columnFilters.forEach((filter) => {
      filters[filter.id] = filter.value;
    });
    const start = startValue && startSort === sorting.id && jumpHints[sorting.id] ? startValue : "";
    return { sort: sorting.id, descending: Boolean(sorting.desc), filters, start };
  }

  // --- Fetched pages -----------------------------------------------------
  // The pages of rows fetched so far. The function fetches one page from the table's JSON route.
  const store = createPageStore(PAGE_SIZE, (page, generation, after) => {
    // The filter-menu counts come in a request of their own (loadFacets), so a slow count never holds the rows back.
    const address = `${source}${source.includes("?") ? "&" : "?"}${dataQuery(currentState(), page * PAGE_SIZE, PAGE_SIZE, false, after)}`;
    // A database too busy to answer (a 504) keeps the rows already loaded and asks again after a growing pause (UX.96).
    // A slow answer (a 202) is built by a queued job: the table shows its progress and asks again when it is ready (UX.136).
    const retry = retryJob;
    retryJob = false;
    return fetchWhileBusy((again) => fetch(address, { headers: again ? { Accept: "application/json", "X-Slow-Retry": "1" } : { Accept: "application/json" } }),
      () => !store.stale(generation), (busy) => showBusy(page, busy), undefined, jobs(retry));
  });

  let retryJob = false;       // the next fetch replaces a failed job (Try again)
  // True once Stop waiting was pressed: the table no longer follows the job that builds its rows, until Check again or Try again.
  let stoppedWaiting = false;
  // What `fetchWhileBusy` needs to show a job that builds a slow answer and to know when to stop following it.
  function jobs(retry) {
    return { retry, show: showJob, stopped: () => stoppedWaiting };
  }
  // The element of the job panel marked `data-job-<name>`.
  function jobPart(name) {
    return jobPanel && jobPanel.querySelector(`[data-job-${name}]`);
  }
  // Shows the job that is building the rows in the job panel (hidden for null): the bar and the percent, a status sentence, the
  // error of a failed or canceled job, and whichever of Stop waiting, Check again and Try again applies.
  function showJob(job) {
    if (!jobPanel) {
      return;
    }
    jobPanel.hidden = !job;
    if (!job) {
      return;
    }
    const failed = job.state === "failed" || job.state === "canceled";
    const bar = jobPart("bar");
    if (job.percent == null) {
      bar.removeAttribute("value");
    } else {
      bar.value = job.percent;
    }
    jobPart("percent").textContent = job.percent == null ? "" : `${job.percent}%`;
    const left = job.eta_seconds == null ? "still working" : `about ${Math.max(1, Math.round(job.eta_seconds))} s left`;
    jobPart("status").textContent = failed || stoppedWaiting ? "" : job.state === "running" && job.percent != null
      ? `About ${job.percent}% (an estimate), ${left}.` : job.state === "queued" ? "Waiting for a worker to start building these rows." : "Building these rows.";
    const error = jobPart("error");
    error.hidden = !failed;
    error.textContent = !failed ? "" : job.state === "failed" ? job.error || "These rows could not be built." : "An administrator stopped building these rows.";
    jobPart("stop").hidden = failed || stoppedWaiting;
    jobPart("resume").hidden = !stoppedWaiting;
    jobPart("retry").hidden = !failed;
    if (stoppedWaiting) {
      jobPart("status").textContent = "Stopped waiting. The rows are still being built for anyone else who asked; check again when you like.";
    }
  }
  if (jobPanel) {
    jobPart("stop").addEventListener("click", () => {
      stoppedWaiting = true;
    });
    // Before the table has its own rows (the first fetch was slow) asking again is the first fetch again.
    const askAgain = () => (root.dataset.enhanced === "true" ? reload() : start());
    jobPart("resume").addEventListener("click", () => {
      stoppedWaiting = false;
      askAgain();
    });
    jobPart("retry").addEventListener("click", () => {
      stoppedWaiting = false;
      retryJob = true;
      askAgain();
    });
  }

  // The pages (and "facets", the filter counts) whose fetch is waiting on a busy database. The busy line shows while there is one.
  const busyPages = new Set();
  // Notes that a fetch began or stopped waiting on a busy database, and shows or hides the busy line.
  function showBusy(page, busy) {
    if (busy) {
      busyPages.add(page);
    } else {
      busyPages.delete(page);
    }
    if (busyLine) {
      busyLine.hidden = busyPages.size === 0;
    }
  }

  // --- TanStack Virtual: which rows are on screen -------------------------
  const virtualizer = new Virtualizer({
    count: Number(root.dataset.total) || 0,
    getScrollElement: () => scroller,
    estimateSize: () => rowHeight,
    overscan: OVERSCAN,
    scrollToFn: elementScroll,
    observeElementRect,
    observeElementOffset,
    onChange: () => scheduleRender(),
  });
  virtualizer._didMount();

  // The virtualizer reports a change for every row it measures, and rows of uneven
  // height (a Location cell that wraps) make those changes feed back into the render;
  // one render per frame lets them settle.
  let frame = 0;
  function scheduleRender() {
    if (!frame) {
      frame = requestAnimationFrame(() => {
        frame = 0;
        render();
      });
    }
  }

  // What the last draw showed, as `render` sums it up.
  let drawn = "";
  // Draws the rows on screen. Asks the store for the pages they need (and draws again when one arrives), builds a row per item (a
  // row whose page has not come yet is drawn as pending), with a spacer row above and below standing in for the rows not drawn, or
  // the one cell "None" for an empty table. Then the virtualizer measures the rows and the page is told (`datatable:rows`).
  function render() {
    const items = virtualizer.getVirtualItems();
    // Drawing replaces the rows, and the new rows are measured again, which reports another
    // change; skipping a draw that would look the same ends that loop.
    const signature = `${virtualizer.getTotalSize()}|${table.options.state.sorting.map((s) => s.id + s.desc)}|` +
      items.map((item) => `${item.index}:${item.start}:${store.row(item.index) ? 1 : 0}`).join(",");
    if (signature === drawn) {
      return;
    }
    drawn = signature;
    const rows = items.map((item) => ({ index: item.index, cells: store.row(item.index) }));
    table.setOptions((options) => ({ ...options, data: rows }));
    if (items.length) {
      pagesFor(items[0].index, items[items.length - 1].index, PAGE_SIZE)
        .filter((page) => !store.has(page))
        .forEach((page) => store.ensure(page).then((loaded) => loaded && render()));
    }
    const nodes = [];
    const colSpan = columns.length;
    // A row of the given height that stands in for the rows not drawn.
    const spacer = (height) => {
      const tr = el("tr", "datatable-spacer");
      tr.setAttribute("aria-hidden", "true");
      const td = el("td");
      td.colSpan = colSpan;
      td.style.height = `${height}px`;
      tr.append(td);
      return tr;
    };
    if (items.length && items[0].start > 0) {
      nodes.push(spacer(items[0].start));
    }
    const built = table.getRowModel().rows.map((row, position) => {
      const tr = el("tr");
      const index = items[position].index;
      tr.dataset.index = String(index);
      tr.setAttribute("aria-rowindex", String(index + 2));
      if (!row.original.cells) {
        tr.className = "datatable-pending";
        tr.setAttribute("aria-busy", "true");
      }
      row.getVisibleCells().forEach((cell) => tr.append(cellNode(cell.getValue(), iconUrl, helpUrl)));
      return tr;
    });
    nodes.push(...built);
    if (items.length) {
      const tail = virtualizer.getTotalSize() - items[items.length - 1].end;
      if (tail > 0) {
        nodes.push(spacer(tail));
      }
    }
    if (!items.length) {
      const tr = el("tr");
      const td = el("td", "", "None");
      td.colSpan = colSpan;
      td.className = "datatable-none";
      tr.append(td);
      nodes.push(tr);
    }
    tbody.replaceChildren(...nodes);
    built.forEach((tr) => virtualizer.measureElement(tr));
    document.dispatchEvent(new CustomEvent("datatable:rows"));
  }

  // --- Keeping the page around the table in step -------------------------
  // Marks the sorted column: `aria-sort` on each sortable header and the arrow in its link. Then the jump box (`showJump`).
  function showHeaders() {
    const state = currentState();
    headers.forEach((th) => {
      const link = th.querySelector(".datatable-sort");
      if (!link) {
        return;
      }
      const active = th.dataset.col === state.sort;
      th.setAttribute("aria-sort", active ? (state.descending ? "descending" : "ascending") : "none");
      link.querySelector(".datatable-arrow").textContent = active ? (state.descending ? "▼" : "▲") : "";
    });
    showJump(state);
  }

  // The jump box shows under the sorts that have one, with that sort's hint, holding the start that applies.
  function showJump(state) {
    if (!jumpForm) {
      return;
    }
    const hint = jumpHints[state.sort];
    jumpForm.hidden = !hint;
    const input = jumpForm.querySelector("sl-input");
    input.placeholder = hint || "";
    input.value = state.start;
    jumpForm.querySelector(".datatable-jump-clear").hidden = !state.start;
  }

  // Writes the count line: the total (with a + when the count is capped) and the noun, "match" when a filter is on, then the
  // server's note or where the list starts. Shows Clear filters only while a filter is on, and keeps `aria-rowcount` right.
  function showCount() {
    const state = currentState();
    const filtered = Object.keys(state.filters).some((param) => state.filters[param].length > 0);
    const more = root.dataset.capped === "true" || store.capped ? "+" : "";
    countLine.textContent = `${formatNumber(store.total)}${more} ${noun(store.total + (more ? 1 : 0))}${filtered ? " match" : ""}` +
      (store.note ? `. ${store.note}` : state.start ? ` from \u201c${state.start}\u201d` : "");
    if (clearLink) {
      clearLink.hidden = !filtered;
    }
    tableEl.setAttribute("aria-rowcount", String(store.total + 1));
  }

  // Brings the filter menus up to date with the counts the server sent: each value's count, a new box for a value the page did not
  // have (placed in alphabetical order), a value that has no rows any more shown as (0) and hidden unless it is ticked, and
  // "(N chosen)" in the menu's summary.
  function updateFacets(facets) {
    facetNodes.forEach((node) => {
      const options = (facets && facets[node.dataset.param]) || [];
      const list = node.querySelector(".datatable-options");
      const items = new Map(Array.from(list.children).map((li) => [li.querySelector("sl-checkbox").value, li]));
      options.forEach((option) => {
        let li = items.get(option.value);
        if (!li) {
          li = el("li");
          const box = el("sl-checkbox");
          box.name = node.dataset.param;
          box.value = option.value;
          box.append(el("span", "datatable-option-label", option.label), document.createTextNode(" "),
            el("span", "datatable-count", ""));
          li.append(box);
          const after = Array.from(list.children).find((other) =>
            other.querySelector(".datatable-option-label").textContent.localeCompare(option.label) > 0);
          list.insertBefore(li, after || null);
          items.set(option.value, li);
        }
        li.querySelector(".datatable-count").textContent = `(${option.count})`;
        li.hidden = false;
      });
      const present = new Set(options.map((option) => option.value));
      items.forEach((li, value) => {
        if (!present.has(value)) {
          li.querySelector(".datatable-count").textContent = "(0)";
          li.hidden = !li.querySelector("sl-checkbox").checked;
        }
      });
      const chosen = checkedValues(node).length;
      const summary = node.querySelector("summary");
      let note = summary.querySelector(".datatable-selected");
      if (chosen && !note) {
        note = el("span", "datatable-selected");
        summary.append(document.createTextNode(" "), note);
      }
      if (note) {
        note.textContent = chosen ? `(${chosen} chosen)` : "";
      }
    });
  }

  // Makes the address bar say the sort, the start and the filters, leaving the page's other parameters and its fragment alone.
  function showAddress() {
    try {
      history.replaceState(history.state, "", pageAddress(location.pathname, location.search, currentState(),
        defaultSort, prefix, owned) + location.hash);
    } catch (error) {
      // The address bar is only a convenience.
    }
  }

  // Everything has to be fetched again from the first row.
  let loadToken = 0;
  // True after a reload that got no rows, so Apply filters can ask again.
  let reloadFailed = false;

  // Starts over from the first row after the sort, the start or a filter changed: forgets the fetched pages, fetches the first one
  // and, when it has come and no newer reload has begun (`loadToken` counts them), scrolls to the top, draws, and asks for the
  // filter menus' counts.
  function reload() {
    stoppedWaiting = false;
    loadToken += 1;
    const mine = loadToken;
    store.reset();
    drawn = "";
    root.setAttribute("aria-busy", "true");
    return store.ensure(0).then((loaded) => {
      if (mine !== loadToken) {
        return;
      }
      reloadFailed = !loaded;
      if (!loaded) {
        return;
      }
      root.removeAttribute("aria-busy");
      virtualizer.setOptions({ ...virtualizer.options, count: store.total });
      virtualizer._willUpdate();
      scroller.scrollTop = 0;
      virtualizer.scrollToOffset(0);
      showHeaders();
      showCount();
      render();
      loadFacets(mine);
    });
  }

  // The filter menus' counts for the current sort and filters, fetched after the rows are painted. The old counts
  // read "..." until the new ones arrive; an answer for a table that has been reloaded since is dropped.
  function loadFacets(mine) {
    facetNodes.forEach((node) => {
      node.querySelectorAll(".datatable-count").forEach((count) => {
        count.textContent = "...";
      });
    });
    const address = `${source}${source.includes("?") ? "&" : "?"}${dataQuery(currentState(), 0, 1, true)}`;
    return fetchWhileBusy(() => fetch(address, { headers: { Accept: "application/json" } }),
      () => mine === loadToken, (busy) => showBusy("facets", busy))
      .then((body) => {
        if (mine === loadToken && !body.pending) {
          updateFacets(body.facets);
        }
      }, () => {});
  }

  // TanStack Table also reports state this table doesn't use; only a new
  // sort or filter fetches again.
  let shown = JSON.stringify(currentState());
  function stateChanged() {
    const now = JSON.stringify(currentState());
    if (now === shown) {
      return;
    }
    shown = now;
    showAddress();
    reload();
  }

  // --- Events ---------------------------------------------------------------
  // A click on a header's sort link sorts by that column, or turns the order round when it is the sorted one.
  tableEl.querySelector("thead").addEventListener("click", (event) => {
    const link = event.target.closest && event.target.closest(".datatable-sort");
    if (!link) {
      return;
    }
    event.preventDefault();
    table.getColumn(link.closest("th").dataset.col).toggleSorting(undefined, false);
  });

  // Makes the list begin at `text` under the present sort ("" for the beginning).
  function startAt(text) {
    startValue = text;
    startSort = currentState().sort;
    stateChanged();
  }

  if (jumpForm) {
    jumpForm.addEventListener("submit", (event) => {
      if (root.dataset.enhanced !== "true") {
        return;
      }
      event.preventDefault();
      startAt(jumpForm.querySelector("sl-input").value.trim());
    });
    jumpForm.querySelector(".datatable-jump-clear").addEventListener("click", (event) => {
      event.preventDefault();
      startAt("");
    });
  }

  // Hands the ticked filter values to TanStack Table, which reports the change of state.
  function filtersFromForm() {
    table.setColumnFilters(facetNodes.map((node) => ({ id: node.dataset.param, value: checkedValues(node) }))
      .filter((filter) => filter.value.length > 0));
  }

  if (filterForm) {
    filterForm.addEventListener("sl-change", filtersFromForm);
    // Apply filters: before the table has its own rows (still loading, or the load failed) the form goes to the
    // server as it always did; once it is live the button applies the filters here, and asks again if the last
    // fetch failed.
    filterForm.addEventListener("submit", (event) => {
      if (root.dataset.enhanced !== "true") {
        return;
      }
      event.preventDefault();
      filtersFromForm();
      if (reloadFailed) {
        reload();
      }
    });
    if (clearLink) {
      clearLink.addEventListener("click", (event) => {
        event.preventDefault();
        filterForm.querySelectorAll("sl-checkbox").forEach((box) => {
          box.checked = false;
        });
        filtersFromForm();
      });
    }
  }

  // The first fetch decides it: the rows the server rendered stay until the
  // table has its own, so a failed fetch leaves a working static table.
  function start() {
    return store.ensure(0).then((loaded) => {
      if (!loaded) {
        return;
      }
      root.classList.add("datatable-enhanced");
      root.dataset.enhanced = "true";
      virtualizer.setOptions({ ...virtualizer.options, count: store.total });
      virtualizer._willUpdate();
      showCount();
      render();
      const first = tbody.querySelector("tr[data-index]");
      if (first) {
        rowHeight = first.getBoundingClientRect().height || ROW_HEIGHT_ESTIMATE;
      }
    });
  }
  start();
}

// Every table the page drew is made live.
document.querySelectorAll("[data-datatable]").forEach(enhance);
